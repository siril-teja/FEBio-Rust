//! Plot (`.xplt` or ASCII `.vtk`) and log file output of the static solver (ROADMAP 4.9).
//!
//! The plot format follows `<plotfile type>` (`febio`: `.xplt`, `vtk`: legacy ASCII VTK)
//! unless the caller overrides it ([`PlotFormat`]). States are written as `<plot_level>`
//! and `<plot_stride>` select (`<output_level>` / `<output_stride>` for the log), with
//! FEBio's rules: every `stride`-th converged step, must points and the last step.
//!
//! The VTK output mirrors FEBio's VTKPlotFile: one file per state, `stem.N.vtk`
//! (N = 0, 1, ...), with the reference coordinates, the cells of every solid and spring
//! domain, nodal variables as POINT_DATA and per-element variables (stress, relative
//! volume) as CELL_DATA after `part_id`; field values are float32 (the `.xplt` precision),
//! printed as the shortest decimal that reads back exactly. `stem.vtk.series` lists the
//! files and their times (ParaView reads it as a time series). Region and surface
//! variables (rigid-body and contact data) are not part of the VTK output, as in FEBio.
//!
//! The plot file follows FEBioPlotFile (format version 0x0035, uncompressed): the root
//! section (header and dictionary), the mesh section (nodes, one domain per `<Elements>`
//! block and per `<discrete>` entry, surfaces, node / element / facet sets, parts and one
//! point object per rigid body) and one state per output time. Supported variables:
//!
//! | class   | variables                                                          |
//! |---------|--------------------------------------------------------------------|
//! | nodal   | displacement, reaction forces                                      |
//! | domain  | stress, relative volume, Euler angle, rigid force, rigid torque    |
//! | surface | contact force, contact gap, contact pressure, contact traction     |
//!
//! Other `<var>` types are skipped with a warning. Without `<var>`s the plot holds
//! displacement and stress (FEBio's default dictionary).
//!
//! The log file holds FEBio's data records (`<logfile>`: `node_data`, `element_data`,
//! `face_data` (contact gap and pressure), `rigid_body_data`), in FEBio's format, at t = 0 and after every converged step (or as
//! `<output_level>` / `<plot_level>` select).

use crate::model::{ElemType, Model, Node};
use crate::rigid::Quat;
use crate::solver::{Reactions, StaticSolver};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// When states are written (FEBio's plot_level / output_level).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    Never,
    MajorIterations,
    MustPoints,
    Final,
}

impl Level {
    fn parse(s: &str) -> Result<Level, String> {
        let t = s.trim();
        let t = t
            .strip_prefix("PLOT_")
            .or_else(|| t.strip_prefix("OUTPUT_"))
            .unwrap_or(t);
        match t {
            "NEVER" => Ok(Level::Never),
            "MAJOR_ITRS" => Ok(Level::MajorIterations),
            "MUST_POINTS" => Ok(Level::MustPoints),
            "FINAL" => Ok(Level::Final),
            o => Err(format!("output level '{o}' not supported")),
        }
    }
    /// FEBioModel's plot rule: the initial state, every `stride`-th step, must points and
    /// the last step
    fn writes(self, step: usize, last: bool, must: bool, stride: usize) -> bool {
        match self {
            Level::Never => false,
            _ if step == 0 => true,
            Level::MajorIterations => step.is_multiple_of(stride.max(1)) || must || last,
            Level::MustPoints => must || last,
            Level::Final => last,
        }
    }
}

/// Plot file format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlotFormat {
    /// FEBio's binary plot file (`.xplt`), read by FEBio Studio
    Xplt,
    /// legacy ASCII VTK, one `stem.N.vtk` per state plus `stem.vtk.series`
    Vtk,
    /// as `Vtk`, gzip-compressed (`stem.N.vtk.gz`; text after `zcat`)
    VtkGz,
}

impl PlotFormat {
    /// `xplt` / `febio` or `vtk`
    pub fn parse(s: &str) -> Result<PlotFormat, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "xplt" | "febio" => Ok(PlotFormat::Xplt),
            "vtk" => Ok(PlotFormat::Vtk),
            "vtk.gz" | "vtkgz" => Ok(PlotFormat::VtkGz),
            o => Err(format!(
                "plot format '{o}' not supported (xplt, vtk, vtk.gz)"
            )),
        }
    }
    /// the model's `<plotfile type>` (default: xplt)
    pub fn of_model(m: &Model) -> Result<PlotFormat, String> {
        match m
            .section("Output")
            .and_then(|o| o.child("plotfile"))
            .and_then(|p| p.attr("type"))
        {
            Some(t) => PlotFormat::parse(t),
            None => Ok(PlotFormat::Xplt),
        }
    }
}

enum PlotWriter {
    Xplt(Plot),
    Vtk(Vtk),
}

/// Plot and log output of one run.
pub struct Output {
    record: Option<QoiRecord>,
    plot: Option<PlotWriter>,
    log: Option<Log>,
    plot_level: Level,
    log_level: Level,
    plot_stride: usize,
    log_stride: usize,
    last: bool,
    must: bool,
}

impl Output {
    /// Output for model `m`: the plot file (`<plotfile>` variables) at `plot`, the log file
    /// (`<logfile>` data records) at `log`.
    pub fn new(m: &Model, plot: Option<&Path>, log: Option<&Path>) -> Result<Output, String> {
        Output::with_format(m, plot, PlotFormat::of_model(m)?, log)
    }

    /// Output as [`Output::new`], with the plot written in `format`. For VTK, `plot` names
    /// the stem: `dir/run.vtk` writes `dir/run.0.vtk`, `dir/run.1.vtk`, ...
    pub fn with_format(
        m: &Model,
        plot: Option<&Path>,
        format: PlotFormat,
        log: Option<&Path>,
    ) -> Result<Output, String> {
        let ctrl = m.section("Control");
        let stride = |name: &str| -> Result<usize, String> {
            match ctrl.and_then(|c| c.child(name)) {
                Some(n) => n
                    .text
                    .trim()
                    .parse::<usize>()
                    .ok()
                    .filter(|&k| k >= 1)
                    .ok_or_else(|| format!("<{name}> must be a positive integer")),
                None => Ok(1),
            }
        };
        let plot_stride = stride("plot_stride")?;
        let log_stride = stride("output_stride")?;
        let level = |name: &str| -> Result<Level, String> {
            match ctrl.and_then(|c| c.child(name)) {
                Some(n) => Level::parse(&n.text),
                None => Ok(Level::MajorIterations),
            }
        };
        let plot_level = level("plot_level")?;
        let log_level = level("output_level")?;
        let plot = match (plot, format) {
            (Some(p), PlotFormat::Xplt) => Some(PlotWriter::Xplt(Plot::new(m, p)?)),
            (Some(p), PlotFormat::Vtk) => Some(PlotWriter::Vtk(Vtk::new(m, p, false)?)),
            (Some(p), PlotFormat::VtkGz) => Some(PlotWriter::Vtk(Vtk::new(m, p, true)?)),
            (None, _) => None,
        };
        let log = match log {
            Some(p) => Some(Log::new(m, p)?),
            None => None,
        };
        Ok(Output {
            record: None,
            plot,
            log,
            plot_level,
            log_level,
            plot_stride,
            log_stride,
            last: false,
            must: false,
        })
    }

    /// whether the solver must record reaction forces for this output
    pub fn needs_reactions(&self) -> bool {
        self.plot.as_ref().is_some_and(|p| match p {
            PlotWriter::Xplt(p) => p.needs_reactions(),
            PlotWriter::Vtk(v) => v.needs_reactions(),
        }) || self.log.as_ref().is_some_and(|l| l.needs_reactions())
    }

    /// whether the next state is the last one / at a must point
    pub fn set_flags(&mut self, last: bool, must: bool) {
        self.last = last;
        self.must = must;
    }

    /// also write the per-step QoI record ([`QoiRecord`]) to `path`; `meta` are
    /// `(key, value)` lines for its header (e.g. version, input file and its SHA-256)
    pub fn with_record(mut self, path: &Path, meta: &[(String, String)]) -> Result<Output, String> {
        self.record = Some(QoiRecord::new(path, meta)?);
        Ok(self)
    }

    /// end the QoI record with the run's status and wall time
    /// wait until every plot file written in the background is on disk
    pub fn flush_plot(&mut self) -> Result<(), String> {
        if let Some(PlotWriter::Vtk(v)) = self.plot.as_mut() {
            // dropping the sink joins its thread; errors are reported here
            let old = std::mem::replace(&mut v.sink, VtkSink::new());
            let err = old.err.clone();
            drop(old);
            let e = err.lock().unwrap().take();
            if let Some(e) = e {
                return Err(e);
            }
        }
        Ok(())
    }

    pub fn finish_record(&mut self, status: &str, wall_s: f64) -> Result<(), String> {
        match self.record.as_mut() {
            Some(r) => r
                .finish(status, wall_s)
                .map_err(|e| format!("QoI record: {e}")),
            None => Ok(()),
        }
    }

    /// write the current state of `s` (`step` converged steps so far)
    pub fn write_state(&mut self, s: &StaticSolver, step: usize) -> Result<(), String> {
        if let Some(r) = self.record.as_mut() {
            r.write_row(s, step)
                .map_err(|e| format!("QoI record: {e}"))?;
        }
        let (last, must) = (self.last, self.must);
        if let Some(p) = self.plot.as_mut() {
            if self.plot_level.writes(step, last, must, self.plot_stride) {
                match p {
                    PlotWriter::Xplt(p) => p.write_state(s),
                    PlotWriter::Vtk(v) => v.write_state(s),
                }
                .map_err(|e| format!("plot file: {e}"))?;
            }
        }
        if let Some(l) = self.log.as_mut() {
            if self.log_level.writes(step, last, must, self.log_stride) {
                l.write_state(s, step)
                    .map_err(|e| format!("log file: {e}"))?;
            }
        }
        Ok(())
    }

    /// true when a log file is written
    pub fn has_log(&self) -> bool {
        self.log.is_some()
    }

    /// append a line to the log file (no-op without a log file)
    pub fn log_line(&mut self, line: &str) -> Result<(), String> {
        if let Some(l) = self.log.as_mut() {
            writeln!(l.f, "{line}").map_err(|e| e.to_string())?;
            l.f.flush().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------
// plot file

mod tag {
    pub const ROOT: u32 = 0x0100_0000;
    pub const HEADER: u32 = 0x0101_0000;
    pub const HDR_VERSION: u32 = 0x0101_0001;
    pub const HDR_COMPRESSION: u32 = 0x0101_0004;
    pub const HDR_SOFTWARE: u32 = 0x0101_0006;
    pub const DICTIONARY: u32 = 0x0102_0000;
    pub const DIC_ITEM: u32 = 0x0102_0001;
    pub const DIC_ITEM_TYPE: u32 = 0x0102_0002;
    pub const DIC_ITEM_FMT: u32 = 0x0102_0003;
    pub const DIC_ITEM_NAME: u32 = 0x0102_0004;
    pub const DIC_ITEM_ARRAYSIZE: u32 = 0x0102_0005;
    pub const DIC_NODAL: u32 = 0x0102_3000;
    pub const DIC_DOMAIN: u32 = 0x0102_4000;
    pub const DIC_SURFACE: u32 = 0x0102_5000;
    pub const MESH: u32 = 0x0104_0000;
    pub const NODE_SECTION: u32 = 0x0104_1000;
    pub const NODE_HEADER: u32 = 0x0104_1100;
    pub const NODE_SIZE: u32 = 0x0104_1101;
    pub const NODE_DIM: u32 = 0x0104_1102;
    pub const NODE_COORDS: u32 = 0x0104_1200;
    pub const DOMAIN_SECTION: u32 = 0x0104_2000;
    pub const DOMAIN: u32 = 0x0104_2100;
    pub const DOMAIN_HDR: u32 = 0x0104_2101;
    pub const DOM_ELEM_TYPE: u32 = 0x0104_2102;
    pub const DOM_PART_ID: u32 = 0x0104_2103;
    pub const DOM_ELEMS: u32 = 0x0103_2104;
    pub const DOM_NAME: u32 = 0x0103_2105;
    pub const DOM_ELEM_LIST: u32 = 0x0104_2200;
    pub const ELEMENT: u32 = 0x0104_2201;
    pub const SURFACE_SECTION: u32 = 0x0104_3000;
    pub const SURFACE: u32 = 0x0104_3100;
    pub const SURFACE_HDR: u32 = 0x0104_3101;
    pub const SURFACE_ID: u32 = 0x0104_3102;
    pub const SURFACE_FACES: u32 = 0x0104_3103;
    pub const SURFACE_NAME: u32 = 0x0104_3104;
    pub const SURFACE_MAX_FACET_NODES: u32 = 0x0104_3105;
    pub const FACE_LIST: u32 = 0x0104_3200;
    pub const FACE: u32 = 0x0104_3201;
    pub const NODESET_SECTION: u32 = 0x0104_4000;
    pub const NODESET: u32 = 0x0104_4100;
    pub const NODESET_HDR: u32 = 0x0104_4101;
    pub const NODESET_ID: u32 = 0x0104_4102;
    pub const NODESET_NAME: u32 = 0x0104_4103;
    pub const NODESET_SIZE: u32 = 0x0104_4104;
    pub const NODESET_LIST: u32 = 0x0104_4200;
    pub const PARTS_SECTION: u32 = 0x0104_5000;
    pub const PART: u32 = 0x0104_5100;
    pub const PART_ID: u32 = 0x0104_5101;
    pub const PART_NAME: u32 = 0x0104_5102;
    pub const ELEMENTSET_SECTION: u32 = 0x0104_6000;
    pub const ELEMENTSET: u32 = 0x0104_6100;
    pub const ELEMENTSET_HDR: u32 = 0x0104_6101;
    pub const ELEMENTSET_ID: u32 = 0x0104_6102;
    pub const ELEMENTSET_NAME: u32 = 0x0104_6103;
    pub const ELEMENTSET_SIZE: u32 = 0x0104_6104;
    pub const ELEMENTSET_LIST: u32 = 0x0104_6200;
    pub const FACETSET_SECTION: u32 = 0x0104_7000;
    pub const FACETSET: u32 = 0x0104_7100;
    pub const FACETSET_HDR: u32 = 0x0104_7101;
    pub const FACETSET_ID: u32 = 0x0104_7102;
    pub const FACETSET_NAME: u32 = 0x0104_7103;
    pub const FACETSET_SIZE: u32 = 0x0104_7104;
    pub const FACETSET_MAXNODES: u32 = 0x0104_7105;
    pub const FACETSET_LIST: u32 = 0x0104_7200;
    pub const FACET: u32 = 0x0104_7201;
    pub const OBJECTS_SECTION: u32 = 0x0105_0000;
    pub const OBJECT_ID: u32 = 0x0105_0001;
    pub const OBJECT_NAME: u32 = 0x0105_0002;
    pub const OBJECT_TAG: u32 = 0x0105_0003;
    pub const OBJECT_POS: u32 = 0x0105_0004;
    pub const OBJECT_ROT: u32 = 0x0105_0005;
    pub const OBJECT_DATA: u32 = 0x0105_0006;
    pub const POINT_OBJECT: u32 = 0x0105_1000;
    pub const POINT_COORD: u32 = 0x0105_1001;
    pub const STATE: u32 = 0x0200_0000;
    pub const STATE_HEADER: u32 = 0x0201_0000;
    pub const STATE_HDR_TIME: u32 = 0x0201_0002;
    pub const STATE_STATUS: u32 = 0x0201_0003;
    pub const STATE_DATA: u32 = 0x0202_0000;
    pub const STATE_VARIABLE: u32 = 0x0202_0001;
    pub const STATE_VAR_ID: u32 = 0x0202_0002;
    pub const STATE_VAR_DATA: u32 = 0x0202_0003;
    pub const NODE_DATA: u32 = 0x0202_0300;
    pub const ELEMENT_DATA: u32 = 0x0202_0400;
    pub const FACE_DATA: u32 = 0x0202_0500;
    pub const MESH_STATE: u32 = 0x0203_0000;
    pub const ELEMENT_STATE: u32 = 0x0203_0001;
    pub const OBJECTS_STATE: u32 = 0x0204_0000;
}

const PLT_VERSION: u32 = 0x0035;
const STR_SIZE: usize = 64;
/// FEFacetSet::FACET::MAX_NODES
const FACET_MAX_NODES: usize = 10;
/// FEBioPlotFile's OBJ_RIGID_BODY tag
const OBJ_RIGID_BODY: u32 = 1;

// variable types and storage formats
const PLT_FLOAT: u32 = 0;
const PLT_VEC3F: u32 = 1;
const PLT_MAT3FS: u32 = 2;
const FMT_NODE: u32 = 0;
const FMT_ITEM: u32 = 1;
const FMT_REGION: u32 = 3;

/// A chunked binary buffer (FEBio's archive): `[id][size][payload]`, nested.
#[derive(Default)]
struct Buf {
    b: Vec<u8>,
    open: Vec<usize>,
}

impl Buf {
    fn u32(&mut self, v: u32) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn begin(&mut self, id: u32) {
        self.u32(id);
        self.open.push(self.b.len());
        self.u32(0);
    }
    fn end(&mut self) {
        let p = self.open.pop().expect("unbalanced chunk");
        let n = (self.b.len() - p - 4) as u32;
        self.b[p..p + 4].copy_from_slice(&n.to_le_bytes());
    }
    fn chunk_u32(&mut self, id: u32, v: u32) {
        self.u32(id);
        self.u32(4);
        self.u32(v);
    }
    fn chunk_f32(&mut self, id: u32, v: &[f32]) {
        self.u32(id);
        self.u32(4 * v.len() as u32);
        for x in v {
            self.b.extend_from_slice(&x.to_le_bytes());
        }
    }
    fn chunk_i32(&mut self, id: u32, v: &[i32]) {
        self.u32(id);
        self.u32(4 * v.len() as u32);
        for x in v {
            self.b.extend_from_slice(&x.to_le_bytes());
        }
    }
    /// a string chunk: length, then the characters (no terminator)
    fn chunk_str(&mut self, id: u32, s: &str) {
        self.u32(id);
        self.u32(4 + s.len() as u32);
        self.u32(s.len() as u32);
        self.b.extend_from_slice(s.as_bytes());
    }
    /// a fixed-size (STR_SIZE) zero-padded string chunk
    fn chunk_name(&mut self, id: u32, s: &str) {
        let mut v = [0u8; STR_SIZE];
        let n = s.len().min(STR_SIZE - 1);
        v[..n].copy_from_slice(&s.as_bytes()[..n]);
        self.u32(id);
        self.u32(STR_SIZE as u32);
        self.b.extend_from_slice(&v);
    }
    /// FEBio's WriteData: region id, byte count, floats
    fn data(&mut self, region: u32, v: &[f32]) {
        self.chunk_f32(region, v);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Var {
    Displacement,
    Reaction,
    Stress,
    RelativeVolume,
    Euler,
    RigidForce,
    RigidTorque,
    ContactForce,
    ContactGap,
    ContactPressure,
    ContactTraction,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Class {
    Nodal,
    Domain,
    Surface,
}

impl Var {
    fn parse(s: &str) -> Option<Var> {
        Some(match s {
            "displacement" => Var::Displacement,
            "reaction forces" => Var::Reaction,
            "stress" => Var::Stress,
            "relative volume" => Var::RelativeVolume,
            "Euler angle" => Var::Euler,
            "rigid force" => Var::RigidForce,
            "rigid torque" => Var::RigidTorque,
            "contact force" => Var::ContactForce,
            "contact gap" => Var::ContactGap,
            "contact pressure" => Var::ContactPressure,
            "contact traction" => Var::ContactTraction,
            _ => return None,
        })
    }
    /// class, type and storage format
    fn info(self) -> (Class, u32, u32) {
        match self {
            Var::Displacement | Var::Reaction => (Class::Nodal, PLT_VEC3F, FMT_NODE),
            Var::Stress => (Class::Domain, PLT_MAT3FS, FMT_ITEM),
            Var::RelativeVolume => (Class::Domain, PLT_FLOAT, FMT_ITEM),
            Var::Euler | Var::RigidForce | Var::RigidTorque => {
                (Class::Domain, PLT_VEC3F, FMT_REGION)
            }
            Var::ContactForce => (Class::Surface, PLT_VEC3F, FMT_REGION),
            Var::ContactGap | Var::ContactPressure => (Class::Surface, PLT_FLOAT, FMT_ITEM),
            Var::ContactTraction => (Class::Surface, PLT_VEC3F, FMT_ITEM),
        }
    }
}

/// One plot domain: a model element block (with its rigid body, if rigid) or a discrete
/// (spring) set.
enum Domain {
    Solid { block: usize, body: Option<usize> },
    Discrete,
}

struct Plot {
    f: BufWriter<File>,
    /// (variable, dictionary name) per class, in `<plotfile>` order
    vars: Vec<(Var, String)>,
    domains: Vec<Domain>,
    /// facet sets (surfaces, file order): name and number of facets
    surfaces: Vec<(String, usize)>,
    nelems: usize,
}

/// rigid body of each material (index into the solver's rigid bodies)
fn rigid_bodies_of_materials(m: &Model) -> Vec<Option<usize>> {
    let mut nb = 0;
    m.materials
        .iter()
        .map(|mat| {
            if mat.kind == "rigid body" {
                nb += 1;
                Some(nb - 1)
            } else {
                None
            }
        })
        .collect()
}

/// `<discrete dmat discrete_set>` entries: (dmat index, springs)
fn discrete_domains(m: &Model) -> Result<Vec<(usize, Vec<[usize; 2]>)>, String> {
    let mut out = Vec::new();
    if let Some(sec) = m.section("Discrete") {
        for d in sec.children_named("discrete") {
            let k: usize = d
                .attr("dmat")
                .and_then(|s| s.trim().parse().ok())
                .filter(|&k| k >= 1 && k <= m.discrete_materials.len())
                .ok_or("discrete: bad dmat")?;
            let name = d
                .attr("discrete_set")
                .ok_or("discrete without discrete_set")?;
            let set = m
                .discrete_set(name)
                .ok_or_else(|| format!("unknown discrete set {name}"))?;
            out.push((k - 1, set.to_vec()));
        }
    }
    Ok(out)
}

/// `<discrete>` entries with their discrete set names
fn discrete_domains_named(m: &Model) -> Result<Vec<(String, Vec<[usize; 2]>)>, String> {
    let names = m
        .section("Discrete")
        .map(|sec| {
            sec.children_named("discrete")
                .map(|d| d.attr("discrete_set").unwrap_or("").to_string())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    Ok(names
        .into_iter()
        .zip(discrete_domains(m)?)
        .map(|(n, (_, set))| (n, set))
        .collect())
}

fn plot_vars(m: &Model) -> Vec<(Var, String)> {
    let mut out = Vec::new();
    let pf = m.section("Output").and_then(|o| o.child("plotfile"));
    if let Some(pf) = pf {
        for v in pf.children_named("var") {
            let ty = v.attr("type").unwrap_or("");
            match Var::parse(ty) {
                Some(var) if !out.iter().any(|(o, _)| *o == var) => out.push((var, ty.to_string())),
                Some(_) => {}
                None => eprintln!("warning: plot variable '{ty}' is not supported; skipped"),
            }
        }
    }
    if out.is_empty() {
        out.push((Var::Displacement, "displacement".into()));
        out.push((Var::Stress, "stress".into()));
    }
    out
}

fn plot_elem_type(k: &ElemType) -> Result<u32, String> {
    Ok(match k {
        ElemType::Hex8 => 0,
        ElemType::Penta6 => 1,
        ElemType::Tet4 => 2,
        ElemType::Hex20 => 6,
        ElemType::Tet10 => 7,
        ElemType::Tet15 => 8,
        ElemType::Hex27 => 9,
        ElemType::Penta15 => 13,
        ElemType::Pyra5 => 16,
        o => return Err(format!("elements {o:?} cannot be plotted")),
    })
}

/// FEBio's quat2euler (rotation matrix to x-y-z Euler angles, radians)
fn quat2euler(q: &Quat) -> [f64; 3] {
    let (x, y, z, w) = (q.x, q.y, q.z, q.w);
    let m20 = 2.0 * (x * z - w * y);
    let m21 = 2.0 * (y * z + w * x);
    let m22 = w * w - x * x - y * y + z * z;
    let m10 = 2.0 * (x * y + w * z);
    let m00 = w * w + x * x - y * y - z * z;
    let m01 = 2.0 * (x * y - w * z);
    let m02 = 2.0 * (x * z + w * y);
    let pi = std::f64::consts::PI;
    if (m20 - 1.0).abs() < 1e-12 {
        if m20 < 0.0 {
            [m01.atan2(m02), pi / 2.0, 0.0]
        } else {
            [(-m01).atan2(-m02), -pi / 2.0, 0.0]
        }
    } else {
        let l1 = -m20.asin();
        let c1 = l1.cos();
        [(m21 / c1).atan2(m22 / c1), l1, (m10 / c1).atan2(m00 / c1)]
    }
}

/// FEBio's quatd::GetEuler (roll, pitch, yaw; radians)
fn quat_get_euler(q: &Quat) -> [f64; 3] {
    let (x, y, z, w) = (q.x, q.y, q.z, q.w);
    let ex = (2.0 * (w * x + y * z)).atan2(1.0 - 2.0 * (x * x + y * y));
    let ey = (2.0 * (w * y - z * x)).clamp(-1.0, 1.0).asin();
    let ez = (2.0 * (w * z + x * y)).atan2(1.0 - 2.0 * (y * y + z * z));
    [ex, ey, ez]
}

fn f3(v: [f64; 3]) -> [f32; 3] {
    [v[0] as f32, v[1] as f32, v[2] as f32]
}

/// per-facet contact data of a surface: (force, gap, pressure, traction)
type SurfaceData = ([f64; 3], Vec<f64>, Vec<f64>, Vec<[f64; 3]>);

/// contact data of the surface named `name` (None: not a contact surface)
fn contact_surface(s: &StaticSolver, name: &str, x: &[[f64; 3]]) -> Option<SurfaceData> {
    use crate::contact::SlidingKind;
    for c in &s.sliding {
        for surf in [&c.primary, &c.secondary] {
            if surf.name != name {
                continue;
            }
            let force = s
                .surface_forces
                .iter()
                .find(|(n, _)| n == name)
                .map(|(_, f)| *f)
                .unwrap_or([0.0; 3]);
            let (mut gap, mut p, mut tr) = (Vec::new(), Vec::new(), Vec::new());
            for pts in &surf.pts {
                let n = pts.len() as f64;
                gap.push(pts.iter().map(|q| q.gap).sum::<f64>() / n);
                p.push(pts.iter().map(|q| q.ln).sum::<f64>() / n);
                let mut t = [0.0; 3];
                for q in pts {
                    for i in 0..3 {
                        t[i] += match c.kind {
                            SlidingKind::Elastic => q.tr[i],
                            SlidingKind::Sliding2 => -q.nu[i] * q.ln,
                        };
                    }
                }
                tr.push([t[0] / n, t[1] / n, t[2] / n]);
            }
            return Some((force, gap, p, tr));
        }
    }
    for c in &s.node_facet {
        for (k, surf) in [&c.primary, &c.secondary].into_iter().enumerate() {
            if surf.name != name {
                continue;
            }
            let force = c.surface_forces(&s.m.nodes, x)[k];
            let (mut gap, mut p, mut tr) = (Vec::new(), Vec::new(), Vec::new());
            for f in 0..surf.facets.len() {
                let ln = surf.local_nodes(f);
                let n = ln.len() as f64;
                gap.push(ln.iter().map(|&j| surf.data[j].gap).sum::<f64>() / n);
                p.push(ln.iter().map(|&j| surf.data[j].ln).sum::<f64>() / n);
                let mut t = [0.0; 3];
                for &j in ln {
                    let d = &surf.data[j];
                    if d.gap > 0.0 {
                        for i in 0..3 {
                            t[i] += d.nu[i] * d.ln;
                        }
                    }
                }
                tr.push([t[0] / n, t[1] / n, t[2] / n]);
            }
            return Some((force, gap, p, tr));
        }
    }
    None
}

impl Plot {
    fn new(m: &Model, path: &Path) -> Result<Plot, String> {
        let f = File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let vars = plot_vars(m);
        let rb = rigid_bodies_of_materials(m);
        let mut domains = Vec::new();
        let mut nelems = 0;
        for bi in m.domain_order() {
            let b = &m.blocks[bi];
            plot_elem_type(&b.kind)?;
            let mk = b
                .material
                .as_deref()
                .and_then(|k| m.material_index(k))
                .ok_or("element block without material")?;
            domains.push(Domain::Solid {
                block: bi,
                body: rb[mk],
            });
            nelems += b.len();
        }
        for (_, set) in discrete_domains(m)? {
            domains.push(Domain::Discrete);
            nelems += set.len();
        }
        let surfaces = m
            .surface_order
            .iter()
            .map(|n| (n.clone(), m.surfaces[n].len()))
            .collect();
        let mut p = Plot {
            f: BufWriter::new(f),
            vars,
            domains,
            surfaces,
            nelems,
        };
        let mut b = Buf::default();
        b.u32(0x0046_4542); // "FEB"
        p.root(&mut b);
        p.mesh(m, &mut b)?;
        p.f.write_all(&b.b).map_err(|e| e.to_string())?;
        p.f.flush().map_err(|e| e.to_string())?;
        Ok(p)
    }

    fn needs_reactions(&self) -> bool {
        self.vars
            .iter()
            .any(|(v, _)| matches!(v, Var::Reaction | Var::RigidForce | Var::RigidTorque))
    }

    fn class_vars(&self, c: Class) -> impl Iterator<Item = &(Var, String)> {
        self.vars.iter().filter(move |(v, _)| v.info().0 == c)
    }

    fn root(&self, b: &mut Buf) {
        b.begin(tag::ROOT);
        b.begin(tag::HEADER);
        b.chunk_u32(tag::HDR_VERSION, PLT_VERSION);
        b.chunk_u32(tag::HDR_COMPRESSION, 0);
        b.chunk_str(
            tag::HDR_SOFTWARE,
            &format!("FEBio-Rust {}", include_str!("../../../VERSION").trim()),
        );
        b.end();
        b.begin(tag::DICTIONARY);
        for (c, id) in [
            (Class::Nodal, tag::DIC_NODAL),
            (Class::Domain, tag::DIC_DOMAIN),
            (Class::Surface, tag::DIC_SURFACE),
        ] {
            if self.class_vars(c).next().is_none() {
                continue;
            }
            b.begin(id);
            for (v, name) in self.class_vars(c) {
                let (_, ty, fmt) = v.info();
                b.begin(tag::DIC_ITEM);
                b.chunk_u32(tag::DIC_ITEM_TYPE, ty);
                b.chunk_u32(tag::DIC_ITEM_FMT, fmt);
                b.chunk_u32(tag::DIC_ITEM_ARRAYSIZE, 0);
                b.chunk_name(tag::DIC_ITEM_NAME, name);
                b.end();
            }
            b.end();
        }
        b.end();
        b.end();
    }

    fn mesh(&self, m: &Model, b: &mut Buf) -> Result<(), String> {
        b.begin(tag::MESH);
        // nodes: id and reference position
        b.begin(tag::NODE_SECTION);
        b.begin(tag::NODE_HEADER);
        b.chunk_u32(tag::NODE_SIZE, m.nodes.len() as u32);
        b.chunk_u32(tag::NODE_DIM, 3);
        b.end();
        let mut xs = Vec::with_capacity(4 * m.nodes.len());
        for (x, &id) in m.nodes.iter().zip(&m.node_ids) {
            xs.push(f32::from_bits(id as i32 as u32));
            xs.extend(f3(*x));
        }
        b.chunk_f32(tag::NODE_COORDS, &xs);
        b.end();
        // domains
        let nmat = m.materials.len();
        let max_id = m
            .blocks
            .iter()
            .flat_map(|bl| bl.ids.iter().copied())
            .max()
            .unwrap_or(0);
        let mut next_id = max_id + 1;
        b.begin(tag::DOMAIN_SECTION);
        for bl in m.domain_order().into_iter().map(|i| &m.blocks[i]) {
            let mk = bl
                .material
                .as_deref()
                .and_then(|k| m.material_index(k))
                .ok_or("element block without material")?;
            b.begin(tag::DOMAIN);
            b.begin(tag::DOMAIN_HDR);
            b.chunk_u32(tag::DOM_ELEM_TYPE, plot_elem_type(&bl.kind)?);
            b.chunk_u32(tag::DOM_PART_ID, mk as u32 + 1);
            b.chunk_u32(tag::DOM_ELEMS, bl.len() as u32);
            b.chunk_str(tag::DOM_NAME, bl.name.as_deref().unwrap_or(""));
            b.end();
            b.begin(tag::DOM_ELEM_LIST);
            let mut n = Vec::with_capacity(1 + bl.nodes_per_element());
            for e in 0..bl.len() {
                n.clear();
                n.push(bl.ids[e] as i32);
                n.extend(bl.element(e).iter().map(|&a| a as i32));
                b.chunk_i32(tag::ELEMENT, &n);
            }
            b.end();
            b.end();
        }
        for (k, set) in discrete_domains(m)? {
            b.begin(tag::DOMAIN);
            b.begin(tag::DOMAIN_HDR);
            b.chunk_u32(tag::DOM_ELEM_TYPE, 5); // PLT_ELEM_LINE2
            b.chunk_u32(tag::DOM_PART_ID, (nmat + k + 1) as u32);
            b.chunk_u32(tag::DOM_ELEMS, set.len() as u32);
            b.end();
            b.begin(tag::DOM_ELEM_LIST);
            for p in &set {
                b.chunk_i32(tag::ELEMENT, &[next_id as i32, p[0] as i32, p[1] as i32]);
                next_id += 1;
            }
            b.end();
            b.end();
        }
        b.end();
        // surfaces
        if !self.surfaces.is_empty() {
            b.begin(tag::SURFACE_SECTION);
            for (i, (name, _)) in self.surfaces.iter().enumerate() {
                let fs = &m.surfaces[name];
                let maxn = fs.iter().map(|(_, v)| v.len()).max().unwrap_or(0);
                b.begin(tag::SURFACE);
                b.begin(tag::SURFACE_HDR);
                b.chunk_u32(tag::SURFACE_ID, i as u32 + 1);
                b.chunk_u32(tag::SURFACE_FACES, fs.len() as u32);
                b.chunk_str(tag::SURFACE_NAME, name);
                b.chunk_u32(tag::SURFACE_MAX_FACET_NODES, maxn as u32);
                b.end();
                b.begin(tag::FACE_LIST);
                for (j, (_, v)) in fs.iter().enumerate() {
                    let mut n = vec![0i32; maxn + 2];
                    n[0] = j as i32 + 1;
                    n[1] = v.len() as i32;
                    for (k, &a) in v.iter().enumerate() {
                        n[k + 2] = a as i32;
                    }
                    b.chunk_i32(tag::FACE, &n);
                }
                b.end();
                b.end();
            }
            b.end();
        }
        // node sets
        if !m.node_set_order.is_empty() {
            b.begin(tag::NODESET_SECTION);
            for (i, name) in m.node_set_order.iter().enumerate() {
                let set = &m.node_sets[name];
                b.begin(tag::NODESET);
                b.begin(tag::NODESET_HDR);
                b.chunk_u32(tag::NODESET_ID, i as u32 + 1);
                b.chunk_u32(tag::NODESET_SIZE, set.len() as u32);
                b.chunk_str(tag::NODESET_NAME, name);
                b.end();
                let v: Vec<i32> = set.iter().map(|&a| a as i32).collect();
                b.chunk_i32(tag::NODESET_LIST, &v);
                b.end();
            }
            b.end();
        }
        // element sets: one per element block
        let discrete: Vec<(String, Vec<[usize; 2]>)> = discrete_domains_named(m)?;
        if !m.blocks.is_empty() || !discrete.is_empty() {
            b.begin(tag::ELEMENTSET_SECTION);
            for (i, bl) in m.blocks.iter().enumerate() {
                b.begin(tag::ELEMENTSET);
                b.begin(tag::ELEMENTSET_HDR);
                b.chunk_u32(tag::ELEMENTSET_ID, i as u32 + 1);
                b.chunk_u32(tag::ELEMENTSET_SIZE, bl.len() as u32);
                b.chunk_str(tag::ELEMENTSET_NAME, bl.name.as_deref().unwrap_or(""));
                b.end();
                let v: Vec<i32> = bl.ids.iter().map(|&e| e as i32).collect();
                b.chunk_i32(tag::ELEMENTSET_LIST, &v);
                b.end();
            }
            // and one per discrete domain, named after its discrete set
            let mut id = max_id + 1;
            for (k, (name, set)) in discrete.iter().enumerate() {
                b.begin(tag::ELEMENTSET);
                b.begin(tag::ELEMENTSET_HDR);
                b.chunk_u32(tag::ELEMENTSET_ID, (m.blocks.len() + k) as u32 + 1);
                b.chunk_u32(tag::ELEMENTSET_SIZE, set.len() as u32);
                b.chunk_str(tag::ELEMENTSET_NAME, name);
                b.end();
                let v: Vec<i32> = (0..set.len()).map(|j| (id + j as i64) as i32).collect();
                id += set.len() as i64;
                b.chunk_i32(tag::ELEMENTSET_LIST, &v);
                b.end();
            }
            b.end();
        }
        // facet sets
        if !self.surfaces.is_empty() {
            b.begin(tag::FACETSET_SECTION);
            for (i, (name, _)) in self.surfaces.iter().enumerate() {
                let fs = &m.surfaces[name];
                b.begin(tag::FACETSET);
                b.begin(tag::FACETSET_HDR);
                b.chunk_u32(tag::FACETSET_ID, i as u32 + 1);
                b.chunk_u32(tag::FACETSET_SIZE, fs.len() as u32);
                b.chunk_str(tag::FACETSET_NAME, name);
                b.chunk_u32(tag::FACETSET_MAXNODES, FACET_MAX_NODES as u32);
                b.end();
                b.begin(tag::FACETSET_LIST);
                for (j, (_, v)) in fs.iter().enumerate() {
                    let mut n = vec![0i32; FACET_MAX_NODES + 2];
                    n[0] = j as i32 + 1;
                    n[1] = v.len() as i32;
                    for (k, &a) in v.iter().enumerate() {
                        n[k + 2] = a as i32;
                    }
                    b.chunk_i32(tag::FACET, &n);
                }
                b.end();
                b.end();
            }
            b.end();
        }
        // parts: the materials, then the discrete materials
        let names = m
            .materials
            .iter()
            .chain(&m.discrete_materials)
            .map(|mat| mat.name.clone().unwrap_or_default());
        b.begin(tag::PARTS_SECTION);
        for (i, name) in names.enumerate() {
            b.begin(tag::PART);
            b.chunk_u32(tag::PART_ID, i as u32 + 1);
            b.chunk_name(tag::PART_NAME, &name);
            b.end();
        }
        b.end();
        // rigid bodies as point objects
        let bodies: Vec<usize> = m
            .materials
            .iter()
            .enumerate()
            .filter(|(_, mat)| mat.kind == "rigid body")
            .map(|(k, _)| k)
            .collect();
        if !bodies.is_empty() {
            let r0 = crate::rigid::RigidSystem::from_model(m)?;
            b.begin(tag::OBJECTS_SECTION);
            for (i, &k) in bodies.iter().enumerate() {
                let name = match m.materials[k].name.as_deref() {
                    Some(n) if !n.is_empty() => n.to_string(),
                    _ => format!("Object{}", i + 1),
                };
                b.begin(tag::POINT_OBJECT);
                b.chunk_u32(tag::OBJECT_ID, i as u32 + 1);
                b.chunk_str(tag::OBJECT_NAME, &name);
                b.chunk_u32(tag::OBJECT_TAG, OBJ_RIGID_BODY);
                b.chunk_f32(tag::OBJECT_POS, &f3(r0.bodies[i].r0));
                b.chunk_f32(tag::OBJECT_ROT, &[0.0, 0.0, 0.0, 1.0]);
                for name in OBJECT_DATA {
                    b.begin(tag::OBJECT_DATA);
                    b.chunk_u32(tag::DIC_ITEM_TYPE, PLT_VEC3F);
                    b.chunk_u32(tag::DIC_ITEM_FMT, FMT_ITEM);
                    b.chunk_u32(tag::DIC_ITEM_ARRAYSIZE, 0);
                    b.chunk_name(tag::DIC_ITEM_NAME, name);
                    b.end();
                }
                b.end();
            }
            b.end();
        }
        b.end();
        Ok(())
    }

    fn write_state(&mut self, s: &StaticSolver) -> std::io::Result<()> {
        let m = s.m;
        let x = s.positions();
        let zero = Reactions::default();
        let react = s.react.as_ref().unwrap_or(&zero);
        let rf = |b: usize| react.rigid_force.get(b).copied().unwrap_or([0.0; 3]);
        let rm = |b: usize| react.rigid_moment.get(b).copied().unwrap_or([0.0; 3]);
        let mut b = Buf::default();
        b.begin(tag::STATE);
        b.begin(tag::STATE_HEADER);
        b.chunk_f32(tag::STATE_HDR_TIME, &[s.time as f32]);
        b.chunk_u32(tag::STATE_STATUS, 0);
        b.end();
        b.begin(tag::MESH_STATE);
        b.chunk_i32(tag::ELEMENT_STATE, &vec![1; self.nelems]);
        b.end();
        b.begin(tag::STATE_DATA);
        // nodal data
        if self.class_vars(Class::Nodal).next().is_some() {
            b.begin(tag::NODE_DATA);
            for (i, (v, _)) in self.class_vars(Class::Nodal).enumerate() {
                let vals: Vec<f32> = match v {
                    Var::Displacement => s.u.iter().flat_map(|u| f3(*u)).collect(),
                    _ => (0..m.nodes.len())
                        .flat_map(|a| f3(react.node.get(a).copied().unwrap_or([0.0; 3])))
                        .collect(),
                };
                b.begin(tag::STATE_VARIABLE);
                b.chunk_u32(tag::STATE_VAR_ID, i as u32 + 1);
                b.begin(tag::STATE_VAR_DATA);
                b.data(0, &vals);
                b.end();
                b.end();
            }
            b.end();
        }
        // domain data
        if self.class_vars(Class::Domain).next().is_some() {
            let need_avg = self
                .class_vars(Class::Domain)
                .any(|(v, _)| matches!(v, Var::Stress | Var::RelativeVolume));
            let avgs: Vec<Option<Vec<([f64; 6], f64)>>> = self
                .domains
                .iter()
                .map(|d| match d {
                    // FEBio's initial state holds the initialized material points
                    // (sigma = 0, J = 1)
                    Domain::Solid { block, body: None } if need_avg && s.steps.is_empty() => {
                        Some(vec![([0.0; 6], 1.0); s.m.blocks[*block].len()])
                    }
                    Domain::Solid { block, body: None } if need_avg => s.element_averages(*block),
                    _ => None,
                })
                .collect();
            b.begin(tag::ELEMENT_DATA);
            for (i, (v, _)) in self.class_vars(Class::Domain).enumerate() {
                b.begin(tag::STATE_VARIABLE);
                b.chunk_u32(tag::STATE_VAR_ID, i as u32 + 1);
                b.begin(tag::STATE_VAR_DATA);
                for (k, d) in self.domains.iter().enumerate() {
                    let region = k as u32 + 1;
                    match (v, d) {
                        (Var::Stress, _) => {
                            if let Some(a) = &avgs[k] {
                                let vals: Vec<f32> = a
                                    .iter()
                                    .flat_map(|(sg, _)| sg.iter().map(|&c| c as f32))
                                    .collect();
                                b.data(region, &vals);
                            }
                        }
                        // rigid elements: rigid motion, J = 1
                        (
                            Var::RelativeVolume,
                            Domain::Solid {
                                block,
                                body: Some(_),
                            },
                        ) => {
                            b.data(region, &vec![1.0f32; s.m.blocks[*block].len()]);
                        }
                        (Var::RelativeVolume, _) => {
                            if let Some(a) = &avgs[k] {
                                let vals: Vec<f32> = a.iter().map(|(_, j)| *j as f32).collect();
                                b.data(region, &vals);
                            }
                        }
                        (Var::Euler, Domain::Solid { body: Some(r), .. }) => {
                            b.data(region, &f3(quat2euler(&s.rigid.bodies[*r].q)));
                        }
                        (Var::RigidForce, Domain::Solid { body: Some(r), .. }) => {
                            b.data(region, &f3(rf(*r)));
                        }
                        (Var::RigidTorque, Domain::Solid { body: Some(r), .. }) => {
                            b.data(region, &f3(rm(*r)));
                        }
                        _ => {}
                    }
                }
                b.end();
                b.end();
            }
            b.end();
        }
        // surface data
        if self.class_vars(Class::Surface).next().is_some() {
            let data: Vec<Option<SurfaceData>> = self
                .surfaces
                .iter()
                .map(|(name, _)| contact_surface(s, name, &x))
                .collect();
            b.begin(tag::FACE_DATA);
            for (i, (v, _)) in self.class_vars(Class::Surface).enumerate() {
                b.begin(tag::STATE_VARIABLE);
                b.chunk_u32(tag::STATE_VAR_ID, i as u32 + 1);
                b.begin(tag::STATE_VAR_DATA);
                for (k, d) in data.iter().enumerate() {
                    let Some((force, gap, p, tr)) = d else {
                        continue;
                    };
                    let vals: Vec<f32> = match v {
                        Var::ContactForce => f3(*force).to_vec(),
                        Var::ContactGap => gap.iter().map(|&g| g as f32).collect(),
                        Var::ContactPressure => p.iter().map(|&g| g as f32).collect(),
                        _ => tr.iter().flat_map(|t| f3(*t)).collect(),
                    };
                    b.data(k as u32 + 1, &vals);
                }
                b.end();
                b.end();
            }
            b.end();
        }
        b.end();
        // rigid bodies
        if !s.rigid.bodies.is_empty() {
            b.begin(tag::OBJECTS_STATE);
            for (i, rb) in s.rigid.bodies.iter().enumerate() {
                b.begin(tag::POINT_OBJECT);
                b.chunk_u32(tag::OBJECT_ID, i as u32 + 1);
                b.chunk_f32(tag::OBJECT_POS, &f3(rb.rt));
                let q = &rb.q;
                b.chunk_f32(
                    tag::OBJECT_ROT,
                    &[q.x as f32, q.y as f32, q.z as f32, q.w as f32],
                );
                b.chunk_f32(tag::POINT_COORD, &[0.0; 3]);
                b.begin(tag::OBJECT_DATA);
                let e = quat_get_euler(q).map(f64::to_degrees);
                let k = s.rkin.get(i).copied().unwrap_or_default();
                let vals = [rb.rt, k.v, k.a, e, k.w, k.al, rf(i), rm(i)];
                for (j, v) in vals.iter().enumerate() {
                    b.data(j as u32, &f3(*v));
                }
                b.end();
                b.end();
            }
            b.end();
        }
        b.end();
        self.f.write_all(&b.b)?;
        self.f.flush()
    }
}

/// the data items of a rigid body point object
const OBJECT_DATA: [&str; 8] = [
    "Position",
    "Velocity",
    "Acceleration",
    "Euler angles (deg)",
    "Angular velocity",
    "Angular acceleration",
    "Force",
    "Moment",
];

// ---------------------------------------------------------------------------------------
// log file

/// C's `%.<p>g`
/// C's `%e`: 6 decimals and an exponent of at least two digits (1.335280e+02)
pub fn fmt_e(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v}");
    }
    let r = format!("{v:.6e}");
    let (m, e) = r.split_once('e').unwrap_or((&r, "0"));
    let (sign, d) = match e.strip_prefix('-') {
        Some(d) => ('-', d),
        None => ('+', e),
    };
    format!("{m}e{sign}{d:0>2}")
}

pub fn fmt_g(v: f64, p: usize) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0" } else { "0" }.into();
    }
    if !v.is_finite() {
        return if v.is_nan() {
            "nan"
        } else if v > 0.0 {
            "inf"
        } else {
            "-inf"
        }
        .into();
    }
    let p = p.max(1);
    let e = format!("{:.*e}", p - 1, v);
    let (mant, exp) = e.split_once('e').expect("exponent");
    let x: i32 = exp.parse().expect("exponent");
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if x < -4 || x >= p as i32 {
        format!(
            "{}e{}{:02}",
            strip(mant),
            if x < 0 { '-' } else { '+' },
            x.abs()
        )
    } else {
        strip(&format!("{:.*}", (p as i32 - 1 - x) as usize, v))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum RecordKind {
    Node,
    Element,
    Rigid,
    Face,
}

struct Record {
    kind: RecordKind,
    /// face_data: the surface
    surface: String,
    /// the `data` expression and its fields
    name: String,
    fields: Vec<String>,
    items: Vec<i64>,
    delim: String,
    file: Option<(String, BufWriter<File>)>,
}

struct Log {
    f: BufWriter<File>,
    records: Vec<Record>,
    /// node id -> index; element id -> (block, element)
    node_index: HashMap<i64, usize>,
    elem_index: HashMap<i64, (usize, usize)>,
}

/// FEBio's string_to_int_vector: comma / space separated values and `a:b[:step]` ranges
fn item_list(s: &str) -> Result<Vec<i64>, String> {
    let mut out = Vec::new();
    for t in s
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|t| !t.is_empty())
    {
        let v: Vec<i64> = t
            .split(':')
            .map(|x| x.trim().parse().map_err(|_| format!("bad item list '{s}'")))
            .collect::<Result<_, _>>()?;
        match v.as_slice() {
            [a] => out.push(*a),
            [a, b] => out.extend(*a..=*b),
            [a, b, c] if *c > 0 => out.extend((*a..=*b).step_by(*c as usize)),
            _ => return Err(format!("bad item list '{s}'")),
        }
    }
    Ok(out)
}

const NODE_FIELDS: [&str; 9] = ["x", "y", "z", "ux", "uy", "uz", "Rx", "Ry", "Rz"];
const ELEM_FIELDS: [&str; 7] = ["sx", "sy", "sz", "sxy", "syz", "sxz", "J"];
const RIGID_FIELDS: [&str; 37] = [
    "x", "y", "z", "vx", "vy", "vz", "ax", "ay", "az", "thx", "thy", "thz", "omx", "omy", "omz",
    "alx", "aly", "alz", "qx", "qy", "qz", "qw", "R11", "R12", "R13", "R21", "R22", "R23", "R31",
    "R32", "R33", "EulerX", "EulerY", "EulerZ", "Fx", "Fy", "Fz",
];
const FACE_FIELDS: [&str; 2] = ["contact gap", "contact pressure"];
const RIGID_FIELDS2: [&str; 3] = ["Mx", "My", "Mz"];

impl Log {
    fn new(m: &Model, path: &Path) -> Result<Log, String> {
        let f = File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut records = Vec::new();
        let lf: Option<&Node> = m.section("Output").and_then(|o| o.child("logfile"));
        let node_index: HashMap<i64, usize> = m
            .node_ids
            .iter()
            .enumerate()
            .map(|(i, &id)| (id, i))
            .collect();
        let mut elem_index = HashMap::new();
        for (bi, bl) in m.blocks.iter().enumerate() {
            for (e, &id) in bl.ids.iter().enumerate() {
                elem_index.insert(id, (bi, e));
            }
        }
        if let Some(lf) = lf {
            for r in &lf.children {
                let (kind, allowed): (RecordKind, Vec<&str>) = match r.name.as_str() {
                    "node_data" => (RecordKind::Node, NODE_FIELDS.to_vec()),
                    "element_data" => (RecordKind::Element, ELEM_FIELDS.to_vec()),
                    "face_data" => (RecordKind::Face, FACE_FIELDS.to_vec()),
                    "rigid_body_data" => (
                        RecordKind::Rigid,
                        RIGID_FIELDS.iter().chain(&RIGID_FIELDS2).copied().collect(),
                    ),
                    o => {
                        eprintln!("warning: log record <{o}> is not supported; skipped");
                        continue;
                    }
                };
                let name = r.attr("data").unwrap_or("").to_string();
                let fields: Vec<String> = name
                    .split(';')
                    .map(|t| t.trim().to_string())
                    .filter(|t| !t.is_empty())
                    .collect();
                for fl in &fields {
                    if !allowed.contains(&fl.as_str()) {
                        return Err(format!("<{}>: variable '{fl}' not supported", r.name));
                    }
                }
                let surface = r.attr("surface").unwrap_or("").to_string();
                if kind == RecordKind::Face && !m.surfaces.contains_key(&surface) {
                    return Err(format!("<face_data>: unknown surface '{surface}'"));
                }
                let mut items = item_list(&r.text)?;
                if items.is_empty() {
                    items = match kind {
                        RecordKind::Node => m.node_ids.clone(),
                        RecordKind::Element => m
                            .blocks
                            .iter()
                            .flat_map(|b| b.ids.iter().copied())
                            .collect(),
                        RecordKind::Rigid => m
                            .materials
                            .iter()
                            .enumerate()
                            .filter(|(_, mat)| mat.kind == "rigid body")
                            .map(|(k, _)| k as i64 + 1)
                            .collect(),
                        RecordKind::Face => (1..=m.surfaces[&surface].len() as i64).collect(),
                    };
                }
                let file = match r.attr("file") {
                    Some(fname) => {
                        let p = path.parent().unwrap_or(Path::new("")).join(fname);
                        let fh = File::create(&p).map_err(|e| format!("{}: {e}", p.display()))?;
                        Some((fname.to_string(), BufWriter::new(fh)))
                    }
                    None => None,
                };
                records.push(Record {
                    kind,
                    surface,
                    name: r.attr("name").unwrap_or(&name).to_string(),
                    fields,
                    items,
                    delim: r.attr("delim").unwrap_or(" ").to_string(),
                    file,
                });
            }
        }
        let mut l = Log {
            f: BufWriter::new(f),
            records,
            node_index,
            elem_index,
        };
        writeln!(
            l.f,
            "FEBio-Rust {}\n",
            include_str!("../../../VERSION").trim()
        )
        .map_err(|e| e.to_string())?;
        Ok(l)
    }

    fn needs_reactions(&self) -> bool {
        self.records.iter().any(|r| {
            r.fields.iter().any(|f| {
                matches!(
                    f.as_str(),
                    "Rx" | "Ry" | "Rz" | "Fx" | "Fy" | "Fz" | "Mx" | "My" | "Mz"
                )
            })
        })
    }

    fn write_state(&mut self, s: &StaticSolver, step: usize) -> std::io::Result<()> {
        let m = s.m;
        let x = s.positions();
        let zero = Reactions::default();
        let react = s.react.as_ref().unwrap_or(&zero);
        let body_of = rigid_bodies_of_materials(m);
        let mut avgs: HashMap<usize, Vec<([f64; 6], f64)>> = HashMap::new();
        for r in &self.records {
            if r.kind != RecordKind::Element {
                continue;
            }
            for id in &r.items {
                if let Some(&(bi, _)) = self.elem_index.get(id) {
                    if let std::collections::hash_map::Entry::Vacant(v) = avgs.entry(bi) {
                        // FEBio's initial state: sigma = 0, J = 1
                        let a = if s.steps.is_empty() {
                            Some(vec![([0.0; 6], 1.0); m.blocks[bi].len()])
                        } else {
                            s.element_averages(bi)
                        };
                        if let Some(a) = a {
                            v.insert(a);
                        }
                    }
                }
            }
        }
        let mut faces: HashMap<String, Option<SurfaceData>> = HashMap::new();
        for r in &self.records {
            if r.kind == RecordKind::Face && !faces.contains_key(r.surface.as_str()) {
                faces.insert(r.surface.clone(), contact_surface(s, &r.surface, &x));
            }
        }
        for (nid, r) in self.records.iter_mut().enumerate() {
            write!(
                self.f,
                "\nData Record #{}\n===========================================================================\nStep = {}\nTime = {}\nData = {}\n",
                nid + 1,
                step,
                fmt_g(s.time, 9),
                r.name
            )?;
            if let Some((fname, fh)) = r.file.as_mut() {
                writeln!(self.f, "File = {fname}")?;
                write!(
                    fh,
                    "*Step  = {}\n*Time  = {}\n*Data  = {}\n",
                    step,
                    fmt_g(s.time, 9),
                    r.name
                )?;
            }
            let mut out = String::new();
            for &item in &r.items {
                out.push_str(&item.to_string());
                out.push_str(&r.delim);
                for (j, fl) in r.fields.iter().enumerate() {
                    let v = match r.kind {
                        RecordKind::Node => match self.node_index.get(&item) {
                            Some(&a) => {
                                let rn = react.node.get(a).copied().unwrap_or([0.0; 3]);
                                match fl.as_str() {
                                    "x" => x[a][0],
                                    "y" => x[a][1],
                                    "z" => x[a][2],
                                    "ux" => s.u[a][0],
                                    "uy" => s.u[a][1],
                                    "uz" => s.u[a][2],
                                    "Rx" => rn[0],
                                    "Ry" => rn[1],
                                    _ => rn[2],
                                }
                            }
                            None => 0.0,
                        },
                        RecordKind::Element => match self
                            .elem_index
                            .get(&item)
                            .and_then(|&(bi, e)| avgs.get(&bi).map(|a| a[e]))
                        {
                            Some((sg, j)) => match fl.as_str() {
                                "sx" => sg[0],
                                "sy" => sg[1],
                                "sz" => sg[2],
                                "sxy" => sg[3],
                                "syz" => sg[4],
                                "sxz" => sg[5],
                                _ => j,
                            },
                            None => 0.0,
                        },
                        RecordKind::Face => {
                            let k = item - 1;
                            match faces.get(r.surface.as_str()) {
                                Some(Some((_, gap, p, _)))
                                    if k >= 0 && (k as usize) < gap.len() =>
                                {
                                    if fl == "contact gap" {
                                        gap[k as usize]
                                    } else {
                                        p[k as usize]
                                    }
                                }
                                _ => 0.0,
                            }
                        }
                        RecordKind::Rigid => {
                            let k = item - 1;
                            match (k >= 0)
                                .then(|| body_of.get(k as usize).copied().flatten())
                                .flatten()
                            {
                                Some(b) => rigid_value(s, react, b, fl),
                                None => 0.0,
                            }
                        }
                    };
                    out.push_str(&fmt_g(v, 12));
                    out.push_str(if j + 1 < r.fields.len() {
                        &r.delim
                    } else {
                        "\n"
                    });
                }
                if r.fields.is_empty() {
                    out.push('\n');
                }
            }
            match r.file.as_mut() {
                Some((_, fh)) => {
                    fh.write_all(out.as_bytes())?;
                    fh.flush()?;
                }
                None => self.f.write_all(out.as_bytes())?,
            }
        }
        self.f.flush()
    }
}

/// a rigid_body_data variable of body b
fn rigid_value(s: &StaticSolver, react: &Reactions, b: usize, f: &str) -> f64 {
    let rb = &s.rigid.bodies[b];
    let q = &rb.q;
    let (x, y, z, w) = (q.x, q.y, q.z, q.w);
    let rmat = [
        [
            w * w + x * x - y * y - z * z,
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            w * w - x * x + y * y - z * z,
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            w * w - x * x - y * y + z * z,
        ],
    ];
    // FEBio's quatd::GetVector * GetAngle
    let rot_vec = |i: usize| {
        let v = [x, y, z];
        let n = (x * x + y * y + z * z).sqrt();
        let angle = 2.0 * n.atan2(w);
        if n == 0.0 {
            0.0
        } else {
            v[i] / n * angle
        }
    };
    let fr = react.rigid_force.get(b).copied().unwrap_or([0.0; 3]);
    let mr = react.rigid_moment.get(b).copied().unwrap_or([0.0; 3]);
    let e = quat_get_euler(q);
    match f {
        "x" => rb.rt[0],
        "y" => rb.rt[1],
        "z" => rb.rt[2],
        "thx" => rot_vec(0),
        "thy" => rot_vec(1),
        "thz" => rot_vec(2),
        "qx" => x,
        "qy" => y,
        "qz" => z,
        "qw" => w,
        "R11" => rmat[0][0],
        "R12" => rmat[0][1],
        "R13" => rmat[0][2],
        "R21" => rmat[1][0],
        "R22" => rmat[1][1],
        "R23" => rmat[1][2],
        "R31" => rmat[2][0],
        "R32" => rmat[2][1],
        "R33" => rmat[2][2],
        "EulerX" => e[0],
        "EulerY" => e[1],
        "EulerZ" => e[2],
        "Fx" => fr[0],
        "Fy" => fr[1],
        "Fz" => fr[2],
        "Mx" => mr[0],
        "My" => mr[1],
        "Mz" => mr[2],
        _ => {
            let k = s.rkin.get(b).copied().unwrap_or_default();
            let (v, i) = match f {
                "vx" => (k.v, 0),
                "vy" => (k.v, 1),
                "vz" => (k.v, 2),
                "ax" => (k.a, 0),
                "ay" => (k.a, 1),
                "az" => (k.a, 2),
                "omx" => (k.w, 0),
                "omy" => (k.w, 1),
                "omz" => (k.w, 2),
                "alx" => (k.al, 0),
                "aly" => (k.al, 1),
                _ => (k.al, 2),
            };
            v[i]
        }
    }
}

// ---------------------------------------------------------------------------------------
// ASCII VTK plot output (FEBio's VTKPlotFile layout)

/// VTK cell type of an element block
fn vtk_cell_type(k: &ElemType) -> Result<u8, String> {
    Ok(match k {
        ElemType::Hex8 => 12,
        ElemType::Tet4 => 10,
        ElemType::Penta6 => 13,
        ElemType::Pyra5 => 14,
        ElemType::Hex20 => 25,
        ElemType::Tet10 => 24,
        ElemType::Penta15 => 26,
        ElemType::Hex27 => 29,
        o => return Err(format!("elements {o:?} cannot be written to VTK")),
    })
}

/// A VTK state file, built in memory and handed to the [`VtkSink`] when finished.
struct VtkFile {
    buf: Vec<u8>,
    path: String,
    gz: bool,
}

impl VtkFile {
    /// `path` plus `.gz` when compressed; returns the file and the name the series lists:
    /// always the plain `.vtk` name, which is what ParaView opens (after `gunzip`)
    fn create(path: &str, gz: bool) -> std::io::Result<(VtkFile, String)> {
        let name = Path::new(path)
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let path = if gz {
            format!("{path}.gz")
        } else {
            path.to_string()
        };
        Ok((
            VtkFile {
                buf: Vec::with_capacity(1 << 20),
                path,
                gz,
            },
            name,
        ))
    }

    fn finish(self, sink: &VtkSink) -> std::io::Result<()> {
        sink.send(self)
    }
}

impl Write for VtkFile {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.buf.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Writes (and compresses) finished VTK files on a background thread, so the solver does
/// not wait for the disk or for gzip. At most two files wait in the queue; dropping the
/// sink writes everything still queued.
struct VtkSink {
    tx: Option<std::sync::mpsc::SyncSender<VtkFile>>,
    thread: Option<std::thread::JoinHandle<()>>,
    err: std::sync::Arc<std::sync::Mutex<Option<String>>>,
}

impl VtkSink {
    fn new() -> VtkSink {
        let (tx, rx) = std::sync::mpsc::sync_channel::<VtkFile>(2);
        let err = std::sync::Arc::new(std::sync::Mutex::new(None));
        let e = err.clone();
        let thread = std::thread::spawn(move || {
            for f in rx {
                let r = (|| -> std::io::Result<()> {
                    let out = BufWriter::new(File::create(&f.path)?);
                    if f.gz {
                        let mut g = flate2::write::GzEncoder::new(out, flate2::Compression::fast());
                        g.write_all(&f.buf)?;
                        g.finish()?.flush()
                    } else {
                        let mut out = out;
                        out.write_all(&f.buf)?;
                        out.flush()
                    }
                })();
                if let Err(x) = r {
                    e.lock().unwrap().get_or_insert(format!("{}: {x}", f.path));
                }
            }
        });
        VtkSink {
            tx: Some(tx),
            thread: Some(thread),
            err,
        }
    }

    fn send(&self, f: VtkFile) -> std::io::Result<()> {
        if let Some(e) = self.err.lock().unwrap().clone() {
            return Err(std::io::Error::other(e));
        }
        self.tx
            .as_ref()
            .expect("open sink")
            .send(f)
            .map_err(|_| std::io::Error::other("VTK writer thread stopped"))
    }
}

impl Drop for VtkSink {
    fn drop(&mut self) {
        self.tx = None;
        if let Some(t) = self.thread.take() {
            let _ = t.join();
        }
    }
}

/// VTK cell type of a surface facet
fn vtk_facet_type(k: &ElemType) -> Option<u8> {
    Some(match k {
        ElemType::Tri3 => 5,
        ElemType::Quad4 => 9,
        ElemType::Tri6 => 22,
        ElemType::Quad8 => 23,
        ElemType::Quad9 => 28,
        _ => return None,
    })
}

/// Contact surfaces as their own VTK grid (ROADMAP 6.5): one cell per facet, points
/// limited to the surfaces' nodes, built at the first state (the contact interfaces are
/// known from the solver).
struct VtkSurfaces {
    /// contact surface names, in the model's surface order
    names: Vec<String>,
    /// facets per surface
    counts: Vec<usize>,
    /// model node index of every surface point
    nodes: Vec<usize>,
    /// POINTS (reference), CELLS, CELL_TYPES
    mesh: String,
    series: Vec<(String, f64)>,
}

impl VtkSurfaces {
    fn new(s: &StaticSolver) -> Option<VtkSurfaces> {
        let m = s.m;
        let x = s.positions();
        let names: Vec<String> = m
            .surface_order
            .iter()
            .filter(|n| contact_surface(s, n, &x).is_some())
            .cloned()
            .collect();
        if names.is_empty() {
            return None;
        }
        let mut local = std::collections::HashMap::new();
        let mut nodes = Vec::new();
        let mut cells: Vec<(u8, Vec<usize>)> = Vec::new();
        let mut counts = Vec::new();
        for n in &names {
            let fs = &m.surfaces[n];
            counts.push(fs.len());
            for (k, f) in fs {
                let ct = vtk_facet_type(k)?;
                let c = f
                    .iter()
                    .map(|&a| {
                        *local.entry(a).or_insert_with(|| {
                            nodes.push(a);
                            nodes.len() - 1
                        })
                    })
                    .collect();
                cells.push((ct, c));
            }
        }
        use std::fmt::Write as _;
        let mut t = String::new();
        let _ = writeln!(t, "POINTS {} float", nodes.len());
        for &a in &nodes {
            let p = m.nodes[a];
            let _ = writeln!(t, "{} {} {}", p[0], p[1], p[2]);
        }
        let size: usize = cells.iter().map(|(_, c)| c.len() + 1).sum();
        let _ = writeln!(t, "\nCELLS {} {size}", cells.len());
        for (_, c) in &cells {
            let _ = write!(t, "{}", c.len());
            for a in c {
                let _ = write!(t, " {a}");
            }
            t.push('\n');
        }
        let _ = writeln!(t, "\nCELL_TYPES {}", cells.len());
        for (ct, _) in &cells {
            let _ = writeln!(t, "{ct}");
        }
        Some(VtkSurfaces {
            names,
            counts,
            nodes,
            mesh: t,
            series: Vec::new(),
        })
    }

    fn write_state(
        &mut self,
        s: &StaticSolver,
        stem: &Path,
        vars: &[(Var, String)],
        gz: bool,
        sink: &VtkSink,
    ) -> std::io::Result<()> {
        let x = s.positions();
        let data: Vec<SurfaceData> = self
            .names
            .iter()
            .map(|n| contact_surface(s, n, &x).expect("contact surface"))
            .collect();
        let n = self.series.len();
        let (mut f, name) = VtkFile::create(&format!("{}.surface.{n}.vtk", stem.display()), gz)?;
        writeln!(f, "# vtk DataFile Version 3.0")?;
        writeln!(f, "time {}", s.time)?;
        writeln!(f, "ASCII")?;
        writeln!(f, "DATASET UNSTRUCTURED_GRID")?;
        f.write_all(self.mesh.as_bytes())?;
        writeln!(f, "\nPOINT_DATA {}", self.nodes.len())?;
        writeln!(f, "VECTORS displacement float")?;
        for &a in &self.nodes {
            let u = f3(s.u[a]);
            writeln!(f, "{} {} {}", u[0], u[1], u[2])?;
        }
        let ncell: usize = self.counts.iter().sum();
        writeln!(f, "\nCELL_DATA {ncell}")?;
        writeln!(f, "SCALARS surface_id int\nLOOKUP_TABLE default")?;
        for (k, &c) in self.counts.iter().enumerate() {
            for _ in 0..c {
                writeln!(f, "{k}")?;
            }
        }
        for (v, name) in vars {
            match v {
                Var::ContactGap | Var::ContactPressure => {
                    writeln!(f, "SCALARS {} float\nLOOKUP_TABLE default", vtk_name(name))?
                }
                _ => writeln!(f, "VECTORS {} float", vtk_name(name))?,
            }
            for (force, gap, p, tr) in &data {
                for i in 0..gap.len() {
                    match v {
                        Var::ContactGap => writeln!(f, "{}", gap[i] as f32)?,
                        Var::ContactPressure => writeln!(f, "{}", p[i] as f32)?,
                        Var::ContactTraction => {
                            let t = f3(tr[i]);
                            writeln!(f, "{} {} {}", t[0], t[1], t[2])?
                        }
                        // the surface's total force, on each of its facets
                        _ => {
                            let t = f3(*force);
                            writeln!(f, "{} {} {}", t[0], t[1], t[2])?
                        }
                    }
                }
            }
        }
        f.finish(sink)?;
        self.series.push((name, s.time));
        write_series(
            &format!("{}.surface.vtk.series", stem.display()),
            &self.series,
        )
    }
}

/// ParaView's file series (JSON), rewritten after every state
fn write_series(path: &str, series: &[(String, f64)]) -> std::io::Result<()> {
    let mut j = String::from("{\n  \"file-series-version\": \"1.0\",\n  \"files\": [\n");
    for (i, (n, t)) in series.iter().enumerate() {
        let sep = if i + 1 < series.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{ \"name\": \"{n}\", \"time\": {t} }}{sep}\n"
        ));
    }
    j.push_str("  ]\n}\n");
    std::fs::write(path, j)
}

/// VTK array name: FEBio's variable name with whitespace replaced by '_'
fn vtk_name(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect()
}

struct Vtk {
    /// file stem: states go to `stem.N.vtk`
    stem: std::path::PathBuf,
    /// variables written (nodal, then per-element), in `<plotfile>` order
    vars: Vec<(Var, String)>,
    domains: Vec<Domain>,
    /// the time-independent part of every file: POINTS, CELLS, CELL_TYPES
    mesh: String,
    nelems: usize,
    /// (file name, time) of the states written so far
    series: Vec<(String, f64)>,
    /// contact surface variables, written to `stem.surface.N.vtk`
    svars: Vec<(Var, String)>,
    /// None until the first state; Some(None): no contact surfaces
    surfaces: Option<Option<VtkSurfaces>>,
    /// gzip every file
    gz: bool,
    /// background file writer (declared last: dropped after everything else)
    sink: VtkSink,
}

impl Vtk {
    fn new(m: &Model, path: &Path, gz: bool) -> Result<Vtk, String> {
        let stem = path.with_extension("");
        let svars: Vec<(Var, String)> = plot_vars(m)
            .into_iter()
            .filter(|(v, _)| v.info().0 == Class::Surface)
            .collect();
        let vars: Vec<(Var, String)> = plot_vars(m)
            .into_iter()
            .filter(|(v, _)| {
                matches!(
                    v,
                    Var::Displacement | Var::Reaction | Var::Stress | Var::RelativeVolume
                )
            })
            .collect();
        let rb = rigid_bodies_of_materials(m);
        let mut domains = Vec::new();
        let mut cells: Vec<(u8, Vec<usize>)> = Vec::new();
        for bi in m.domain_order() {
            let b = &m.blocks[bi];
            let ct = vtk_cell_type(&b.kind)?;
            let mk = b
                .material
                .as_deref()
                .and_then(|k| m.material_index(k))
                .ok_or("element block without material")?;
            domains.push(Domain::Solid {
                block: bi,
                body: rb[mk],
            });
            for e in 0..b.len() {
                cells.push((ct, b.element(e).to_vec()));
            }
        }
        for (_, set) in discrete_domains(m)? {
            domains.push(Domain::Discrete);
            for p in &set {
                cells.push((3, p.to_vec())); // VTK_LINE
            }
        }
        use std::fmt::Write as _;
        let mut t = String::new();
        let _ = writeln!(t, "POINTS {} float", m.nodes.len());
        for x in &m.nodes {
            let _ = writeln!(t, "{} {} {}", x[0], x[1], x[2]);
        }
        let size: usize = cells.iter().map(|(_, c)| c.len() + 1).sum();
        let _ = writeln!(t, "\nCELLS {} {size}", cells.len());
        for (_, c) in &cells {
            let _ = write!(t, "{}", c.len());
            for a in c {
                let _ = write!(t, " {a}");
            }
            t.push('\n');
        }
        let _ = writeln!(t, "\nCELL_TYPES {}", cells.len());
        for (ct, _) in &cells {
            let _ = writeln!(t, "{ct}");
        }
        Ok(Vtk {
            stem,
            vars,
            domains,
            mesh: t,
            nelems: cells.len(),
            series: Vec::new(),
            svars,
            surfaces: None,
            gz,
            sink: VtkSink::new(),
        })
    }

    fn needs_reactions(&self) -> bool {
        self.vars.iter().any(|(v, _)| *v == Var::Reaction)
    }

    fn write_state(&mut self, s: &StaticSolver) -> std::io::Result<()> {
        let m = s.m;
        let n = self.series.len();
        let (mut f, name) = VtkFile::create(&format!("{}.{n}.vtk", self.stem.display()), self.gz)?;
        writeln!(f, "# vtk DataFile Version 3.0")?;
        writeln!(f, "time {}", s.time)?;
        writeln!(f, "ASCII")?;
        writeln!(f, "DATASET UNSTRUCTURED_GRID")?;
        f.write_all(self.mesh.as_bytes())?;
        let zero = Reactions::default();
        let react = s.react.as_ref().unwrap_or(&zero);
        // nodal variables
        let nodal: Vec<&(Var, String)> = self
            .vars
            .iter()
            .filter(|(v, _)| v.info().0 == Class::Nodal)
            .collect();
        if !nodal.is_empty() {
            writeln!(f, "\nPOINT_DATA {}", m.nodes.len())?;
            for (v, name) in nodal {
                writeln!(f, "VECTORS {} float", vtk_name(name))?;
                for a in 0..m.nodes.len() {
                    let u = match v {
                        Var::Displacement => s.u[a],
                        _ => react.node.get(a).copied().unwrap_or([0.0; 3]),
                    };
                    let u = f3(u);
                    writeln!(f, "{} {} {}", u[0], u[1], u[2])?;
                }
            }
        }
        // per-element variables
        let elem: Vec<&(Var, String)> = self
            .vars
            .iter()
            .filter(|(v, _)| v.info().0 == Class::Domain)
            .collect();
        if !elem.is_empty() {
            writeln!(f, "\nCELL_DATA {}", self.nelems)?;
            writeln!(f, "SCALARS part_id int\nLOOKUP_TABLE default")?;
            let mut sizes = Vec::with_capacity(self.domains.len());
            for (k, d) in self.domains.iter().enumerate() {
                let ne = match d {
                    Domain::Solid { block, .. } => m.blocks[*block].len(),
                    Domain::Discrete => 0,
                };
                sizes.push(ne);
                for _ in 0..ne {
                    writeln!(f, "{k}")?;
                }
            }
            // spring cells: their sizes come from the mesh, after the solid domains
            let nsolid: usize = sizes.iter().sum();
            let nspring = self.nelems - nsolid;
            let ndisc = self
                .domains
                .iter()
                .filter(|d| matches!(d, Domain::Discrete))
                .count();
            if ndisc > 0 {
                // every spring cell carries the index of its discrete domain
                let sets = discrete_domains(m).map_err(std::io::Error::other)?;
                let first = self.domains.len() - ndisc;
                for (j, (_, set)) in sets.iter().enumerate() {
                    for _ in 0..set.len() {
                        writeln!(f, "{}", first + j)?;
                    }
                }
            }
            let avgs: Vec<Option<Vec<([f64; 6], f64)>>> = self
                .domains
                .iter()
                .map(|d| match d {
                    Domain::Solid { block, body: None } if s.steps.is_empty() => {
                        Some(vec![([0.0; 6], 1.0); m.blocks[*block].len()])
                    }
                    Domain::Solid { block, body: None } => s.element_averages(*block),
                    _ => None,
                })
                .collect();
            for (v, name) in elem {
                match v {
                    // symmetric: 6 components xx yy zz xy yz xz (VTK's symmetric-tensor order)
                    Var::Stress => writeln!(
                        f,
                        "FIELD FieldData 1\n{} 6 {} float",
                        vtk_name(name),
                        self.nelems
                    )?,
                    _ => writeln!(f, "SCALARS {} float\nLOOKUP_TABLE default", vtk_name(name))?,
                }
                for (k, d) in self.domains.iter().enumerate() {
                    if let Domain::Discrete = d {
                        continue;
                    }
                    for e in 0..sizes[k] {
                        let (sg, j) = match (&avgs[k], d) {
                            (Some(a), _) => (a[e].0, a[e].1),
                            // rigid elements: no stress, J = 1
                            _ => ([0.0; 6], 1.0),
                        };
                        let c = sg.map(|x| x as f32);
                        match v {
                            // FEBio's MAT3FS order xx yy zz xy yz xz
                            Var::Stress => writeln!(
                                f,
                                "{} {} {} {} {} {}",
                                c[0], c[1], c[2], c[3], c[4], c[5]
                            )?,
                            _ => writeln!(f, "{}", j as f32)?,
                        }
                    }
                }
                // springs: zero, as FEBio pads domains without the variable
                for _ in 0..nspring {
                    match v {
                        Var::Stress => writeln!(f, "0 0 0 0 0 0")?,
                        _ => writeln!(f, "0")?,
                    }
                }
            }
        }
        f.finish(&self.sink)?;
        self.series.push((name, s.time));
        write_series(&format!("{}.vtk.series", self.stem.display()), &self.series)?;
        if !self.svars.is_empty() {
            let surf = self.surfaces.get_or_insert_with(|| VtkSurfaces::new(s));
            if let Some(surf) = surf {
                surf.write_state(s, &self.stem, &self.svars, self.gz, &self.sink)?;
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------
// per-step QoI record (ROADMAP 6.4)

/// Spine QoIs after every converged step, as CSV text: `#` lines with the run's metadata
/// (version, input and its SHA-256, equations, ...), one header row, then one row per state
/// (step 0 is the initial state): step, time, iterations, reformations, retries, then
/// `rom_deg:<rigid material id>` (rotation of each rigid body, degrees),
/// `idp:<nucleus material>` (mean pressure -tr(sigma)/3 over its elements) and
/// `facet_force:<contact surface>` (magnitude of the total contact force). Values are
/// written as the shortest decimal that reads back to the same double. The rows do not
/// depend on the thread count; the closing `#` lines give the status and wall time.
pub struct QoiRecord {
    f: BufWriter<File>,
    header: bool,
}

impl QoiRecord {
    fn new(path: &Path, meta: &[(String, String)]) -> Result<QoiRecord, String> {
        let f = File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut r = QoiRecord {
            f: BufWriter::new(f),
            header: false,
        };
        let mut head = String::from("# FEBio-Rust QoI record\n");
        for (k, v) in meta {
            head.push_str(&format!("# {k}: {v}\n"));
        }
        r.f.write_all(head.as_bytes()).map_err(|e| e.to_string())?;
        Ok(r)
    }

    fn write_row(&mut self, s: &StaticSolver, step: usize) -> std::io::Result<()> {
        let q = s.qoi();
        if !self.header {
            let mut h = String::from("step,time,iterations,reformations,retries");
            for (id, _) in &q.rom_deg {
                h.push_str(&format!(",rom_deg:{id}"));
            }
            for (name, _, _) in &q.idp {
                h.push_str(&format!(",idp:{}", csv_name(name)));
            }
            for (name, _) in &q.facet_force {
                h.push_str(&format!(",facet_force:{}", csv_name(name)));
            }
            writeln!(self.f, "{h}")?;
            self.header = true;
        }
        let (it, rf, rt) = match step.checked_sub(1).and_then(|k| s.steps.get(k)) {
            Some(st) => (st.iterations, st.reformations, st.retries),
            None => (0, 0, 0),
        };
        let mut row = format!("{step},{},{it},{rf},{rt}", s.time);
        for (_, v) in &q.rom_deg {
            row.push_str(&format!(",{v}"));
        }
        for (_, sum, n) in &q.idp {
            row.push_str(&format!(",{}", if *n > 0 { sum / *n as f64 } else { 0.0 }));
        }
        for (_, f) in &q.facet_force {
            row.push_str(&format!(
                ",{}",
                (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt()
            ));
        }
        writeln!(self.f, "{row}")?;
        self.f.flush()
    }

    fn finish(&mut self, status: &str, wall_s: f64) -> std::io::Result<()> {
        writeln!(self.f, "# status: {status}\n# wall_s: {wall_s:.3}")?;
        self.f.flush()
    }
}

/// FEBio-Rust release (the repository's VERSION file)
pub const VERSION: &str = include_str!("../../../VERSION");

/// the QoI record's metadata for a run of `input` (its name and text): release, input
/// and its SHA-256, equations, threads and engine
pub fn record_meta(input: &str, text: &[u8], neq: usize, threads: usize) -> Vec<(String, String)> {
    vec![
        ("version".into(), VERSION.trim().into()),
        ("engine".into(), "febio-rs core".into()),
        ("input".into(), input.into()),
        ("input_sha256".into(), sha256_hex(text)),
        ("equations".into(), neq.to_string()),
        ("threads".into(), threads.to_string()),
    ]
}

/// a name usable as a CSV column (no separators or quotes)
fn csv_name(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c == ',' || c == '"' || c.is_whitespace() {
                '_'
            } else {
                c
            }
        })
        .collect()
}

/// SHA-256 of a byte string, as lowercase hex (FIPS 180-4; for input traceability)
pub fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let mut msg = data.to_vec();
    let bits = (data.len() as u64).wrapping_mul(8);
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bits.to_be_bytes());
    let mut w = [0u32; 64];
    for chunk in msg.chunks_exact(64) {
        for (i, c) in chunk.chunks_exact(4).enumerate() {
            w[i] = u32::from_be_bytes([c[0], c[1], c[2], c[3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7]
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v = [
                t1.wrapping_add(t2),
                v[0],
                v[1],
                v[2],
                v[3].wrapping_add(t1),
                v[4],
                v[5],
                v[6],
            ];
        }
        for (a, b) in h.iter_mut().zip(v) {
            *a = a.wrapping_add(b);
        }
    }
    h.iter().map(|x| format!("{x:08x}")).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn e_format() {
        assert_eq!(fmt_e(133.528), "1.335280e+02");
        assert_eq!(fmt_e(0.0), "0.000000e+00");
        assert_eq!(fmt_e(-4.095984e-2), "-4.095984e-02");
        assert_eq!(fmt_e(1.5e-120), "1.500000e-120");
    }

    #[test]
    fn g_format() {
        assert_eq!(fmt_g(0.0, 12), "0");
        assert_eq!(fmt_g(1.0, 12), "1");
        assert_eq!(fmt_g(0.1, 9), "0.1");
        assert_eq!(fmt_g(-2.67004402577e-05, 12), "-2.67004402577e-05");
        assert_eq!(fmt_g(0.999999999436, 12), "0.999999999436");
        assert_eq!(fmt_g(123456789012345.0, 12), "1.23456789012e+14");
        assert_eq!(fmt_g(0.0001, 12), "0.0001");
        assert_eq!(fmt_g(99.99999999999999, 12), "100");
    }

    #[test]
    fn items() {
        assert_eq!(item_list("1, 3:5 8").unwrap(), vec![1, 3, 4, 5, 8]);
        assert_eq!(item_list("").unwrap(), Vec::<i64>::new());
    }
}
