//! Static nonlinear solver (ROADMAP 4.1a): a port of FEBio's solid-mechanics solution loop.
//!
//! * Time stepping (FECore/FEAnalysis.cpp `Solve`): fixed steps, or FEBio's automatic time
//!   stepper (FETimeStepController: `opt_iter`, `dtmin`, `dtmax` with must points from its
//!   load curve, retries with `aggressiveness`/`cutback`), restarting a failed step from the
//!   last converged state.
//! * Each step (FEBioMech/FESolidSolver2.cpp `Quasin`): quasi-Newton iterations with
//!   FEBio's BFGS or Broyden update (FECore/BFGSSolver.cpp, FEBroydenStrategy.cpp; `max_ups`,
//!   `max_buffer_size`, `cycle_buffer`, `cmax`), line
//!   search (FECore/FELineSearch.cpp: `lstol`, `lsmin`, `lsiter`), convergence on
//!   displacement (`dtol`), energy (`etol`) and residual (`rtol`) norms, reformations on
//!   divergence or a failed line search, `max_refs`, `min_residual`, `max_residual`.
//! * Equations (FECore/FESolver.cpp `InitEquations`): node by node, x, y, z; fixed dofs get
//!   no equation; prescribed dofs get an equation with a unit diagonal, their stiffness
//!   columns move to the right-hand side at the first reformation of a step
//!   (FELinearSystem::Assemble), and the nodes are set to the prescribed value at every update.
//! * Stiffness: FEElasticSolidDomain's material + geometric element stiffness, springs, and
//!   pressure loads (FEPressureLoad), assembled into a symmetric (lower CSC) or general
//!   (CSR) sparse matrix, factorized by the Rust sparse direct solver (febio_rs_solver).
//! * Three-field domains (FE3FieldElasticSolidDomain, static): uncoupled materials on hex8,
//!   penta6 and pyra5 (`use_three_field_hex`, default on), tet10 (`use_three_field_tet`) or
//!   a `three-field-solid` domain use the element pressure U'(J̄), J̄ = v / V, with the
//!   dilatational stiffness U''(J̄) / V gradN ⊗ gradN.
//!
//! * Rigid bodies (FEBioMech/FERigidSolver.cpp): six equations per body after the nodal
//!   ones (fixed dofs have none, prescribed ones a unit diagonal); rigid nodes have no
//!   equations of their own. Forces at rigid nodes reduce to the body's force and moment
//!   about its center of mass, element
//!   stiffnesses are transformed with the rigid kinematics (`RigidStiffnessSolid`), and
//!   rotations are updated with FEBio's Cayley-transform increments.
//!
//! * Contact (sliding-elastic, sliding2, node-on-facet): the interfaces are updated
//!   (projected) with every kinematic update, add their forces to every residual and their
//!   stiffness to every reformation; the matrix pattern grows with the contact couplings.
//!   Augmented Lagrangian interfaces are augmented after convergence, as in FEBio's
//!   `DoAugmentations` (the residual is recomputed and the iterations continue).
#![allow(clippy::needless_range_loop)]
use crate::connectors::Connector;
use crate::constraints::Constraints;
use crate::contact::{ContactMatrix, SlidingInterface};
use crate::element::{det3, inv3, ElementTraits, Mat3};
use crate::loadcurve::{LoadCurve, LoadCurves};
use crate::material::{from_model, pressure_tangent, to_voigt, ElasticMaterial, Point};
use crate::model::{Model, Node};
use crate::node_facet::NodeOnFacet;
use crate::output::{fmt_e, fmt_g};
use crate::rigid::{Quat, RigidSystem};
use crate::spring::Springs;
use crate::surface::{pressure_stiffness, FacetTraits, PressureLoad};
use febio_rs_solver::Solver as LinSolver;
use rayon::prelude::*;
use std::time::Instant;

/// Solver controls (FEBio names; defaults are FEBio's solid-solver defaults).
#[derive(Clone, Debug)]
pub struct Control {
    pub time_steps: usize,
    pub step_size: f64,
    pub max_refs: usize,
    pub max_ups: usize,
    /// quasi-Newton method: FEBio's `qn_method` type; None takes the solver's default
    /// (Broyden for biphasic analyses, BFGS otherwise)
    pub qn: Option<QnMethod>,
    /// quasi-Newton update buffer size (`max_buffer_size`; 0 means `max_ups`)
    pub max_buffer_size: usize,
    /// reuse the oldest buffer slots once the buffer is full (`cycle_buffer`)
    pub cycle_buffer: bool,
    pub cmax: f64,
    pub dtol: f64,
    pub etol: f64,
    pub rtol: f64,
    pub lstol: f64,
    pub lsmin: f64,
    pub lsiter: usize,
    pub min_residual: f64,
    pub max_residual: f64,
    pub diverge_reform: bool,
    /// `reform_augment`: reform the stiffness after each augmentation (FEBio also does
    /// with full Newton, `max_ups` = 0)
    pub reform_augment: bool,
    pub reform_each_time_step: bool,
    /// `logSolve`: FESolidSolver2's logarithmic residual transform (Aggarwal) after the
    /// first time step
    pub log_solve: bool,
    pub symmetric: bool,
    /// `symmetric_stiffness` = "preferred": symmetric unless a load or contact interface
    /// sets its own `symmetric_stiffness` to 0 (FEBio's `FESolver::PreferredMatrixType`)
    pub symmetric_preferred: bool,
    pub stepper: Option<TimeStepper>,
    /// `use_three_field_hex` / `use_three_field_tet`: uncoupled materials on hex8/penta6
    /// (default on) and tets (default off) use the three-field formulation
    pub three_field_hex: bool,
    pub three_field_tet: bool,
}

impl Default for Control {
    fn default() -> Self {
        Control {
            time_steps: 10,
            step_size: 0.1,
            max_refs: 15,
            max_ups: 10,
            qn: None,
            max_buffer_size: 0,
            cycle_buffer: true,
            cmax: 1e5,
            dtol: 0.001,
            etol: 0.01,
            rtol: 0.0,
            lstol: 0.9,
            lsmin: 0.01,
            lsiter: 5,
            min_residual: 1e-20,
            max_residual: 0.0,
            diverge_reform: true,
            reform_each_time_step: true,
            symmetric: true,
            symmetric_preferred: false,
            stepper: None,
            reform_augment: false,
            log_solve: false,
            three_field_hex: true,
            three_field_tet: false,
        }
    }
}

/// Quasi-Newton method (FEBio's `qn_method` type).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QnMethod {
    /// FECore/BFGSSolver.cpp
    Bfgs,
    /// FECore/FEBroydenStrategy.cpp (FEBio's choice for unsymmetric problems)
    Broyden,
    /// FECore/FEFullNewtonStrategy.cpp: no updates, a reformation every iteration
    FullNewton,
}

impl QnMethod {
    fn parse(v: &str) -> Result<Self, String> {
        match v.trim().to_ascii_lowercase().as_str() {
            "0" | "bfgs" => Ok(QnMethod::Bfgs),
            "1" | "broyden" => Ok(QnMethod::Broyden),
            "full newton" => Ok(QnMethod::FullNewton),
            o => Err(format!(
                "quasi-Newton method '{o}' not supported (BFGS, Broyden, full Newton)"
            )),
        }
    }
}

impl Control {
    /// the update buffer size (FEBio: `max_buffer_size`, or `max_ups` when 0)
    fn bufsize(&self) -> usize {
        if self.max_buffer_size > 0 {
            self.max_buffer_size
        } else {
            self.max_ups.max(1)
        }
    }
}

/// FEBio's automatic time stepper parameters.
#[derive(Clone, Debug)]
pub struct TimeStepper {
    pub max_retries: usize,
    pub opt_iter: usize,
    pub dtmin: f64,
    pub dtmax: f64,
    /// load curve of `dtmax` (its points are must points)
    pub dtmax_lc: Option<i64>,
    pub aggressiveness: i64,
    pub cutback: f64,
    /// `dtforce`: every step takes `dtmax` (FETimeStepController::m_dtforce)
    pub dtforce: bool,
}

impl Default for TimeStepper {
    fn default() -> Self {
        TimeStepper {
            max_retries: 5,
            opt_iter: 11,
            dtmin: 0.0,
            dtmax: 0.1,
            dtmax_lc: None,
            aggressiveness: 0,
            cutback: 0.5,
            dtforce: false,
        }
    }
}

fn flag(v: &str) -> Result<bool, String> {
    match v.trim().to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "symmetric" => Ok(true),
        "0" | "false" | "no" | "non-symmetric" | "unsymmetric" => Ok(false),
        o => Err(format!("bad flag '{o}'")),
    }
}

fn num(n: &Node) -> Result<f64, String> {
    n.value()
        .ok_or_else(|| format!("<{}>: not a number", n.name))
}

impl Control {
    /// from `<Control>` (2.5: flat; 4.0: `<solver>` and `<time_stepper>` blocks)
    pub fn from_model(m: &Model) -> Result<Control, String> {
        let mut c = Control::default();
        let Some(sec) = m.section("Control") else {
            return Ok(c);
        };
        c.read(sec)?;
        Ok(c)
    }

    fn read(&mut self, sec: &Node) -> Result<(), String> {
        for k in &sec.children {
            let v = k.text.trim();
            match k.name.as_str() {
                "time_steps" => self.time_steps = num(k)? as usize,
                "step_size" => self.step_size = num(k)?,
                "max_refs" => self.max_refs = num(k)? as usize,
                "max_ups" => self.max_ups = num(k)? as usize,
                "cmax" => self.cmax = num(k)?,
                "dtol" => self.dtol = num(k)?,
                "etol" => self.etol = num(k)?,
                "rtol" => self.rtol = num(k)?,
                "lstol" => self.lstol = num(k)?,
                "lsmin" => self.lsmin = num(k)?,
                "lsiter" => self.lsiter = num(k)? as usize,
                "min_residual" => self.min_residual = num(k)?,
                "max_residual" => self.max_residual = num(k)?,
                "diverge_reform" => self.diverge_reform = flag(v)?,
                "reform_each_time_step" => self.reform_each_time_step = flag(v)?,
                "symmetric_stiffness" => {
                    self.symmetric_preferred = v.trim().eq_ignore_ascii_case("preferred");
                    if !self.symmetric_preferred {
                        self.symmetric = flag(v)?;
                    }
                }
                "analysis" => {
                    let a = k.attr("type").unwrap_or(v).to_ascii_lowercase();
                    if a != "static" && a != "steady-state" {
                        return Err(format!("analysis '{a}' not supported (static only)"));
                    }
                }
                "qnmethod" => self.qn = Some(QnMethod::parse(v)?),
                "qn_method" => {
                    if let Some(t) = k.attr("type") {
                        self.qn = Some(QnMethod::parse(t)?);
                        // FEFullNewtonStrategy's constructor
                        if self.qn == Some(QnMethod::FullNewton) {
                            self.max_ups = 0;
                        }
                    }
                    for q in &k.children {
                        match q.name.as_str() {
                            "max_ups" => self.max_ups = num(q)? as usize,
                            "cmax" => self.cmax = num(q)?,
                            "max_buffer_size" => self.max_buffer_size = num(q)? as usize,
                            "cycle_buffer" => self.cycle_buffer = flag(q.text.trim())?,
                            o => return Err(format!("qn_method <{o}> not supported")),
                        }
                    }
                }
                "solver" => self.read(k)?,
                "reform_augment" => self.reform_augment = flag(v)?,
                "logSolve" => self.log_solve = flag(v)?,
                // arc-length continuation is not implemented
                "arc_length" => {
                    if num(k)? > 0.0 {
                        return Err("Control <arc_length> > 0 not supported".into());
                    }
                }
                "use_three_field_hex" => self.three_field_hex = flag(v)?,
                "use_three_field_tet" => self.three_field_tet = flag(v)?,
                "time_stepper" => {
                    let mut ts = TimeStepper::default();
                    for q in &k.children {
                        match q.name.as_str() {
                            "max_retries" => ts.max_retries = num(q)? as usize,
                            "opt_iter" => ts.opt_iter = num(q)? as usize,
                            "dtmin" => ts.dtmin = num(q)?,
                            "dtmax" => {
                                ts.dtmax = num(q)?;
                                ts.dtmax_lc = match q.attr("lc") {
                                    Some(s) => Some(s.trim().parse().map_err(|_| "bad lc")?),
                                    None => None,
                                };
                            }
                            "aggressiveness" => ts.aggressiveness = num(q)? as i64,
                            "cutback" => ts.cutback = num(q)?,
                            "dtforce" => ts.dtforce = flag(q.text.trim())?,
                            o => return Err(format!("time_stepper <{o}> not supported")),
                        }
                    }
                    self.stepper = Some(ts);
                }
                // read by output::Output
                "plot_level" | "plot_stride" | "output_level" | "output_stride" => {}
                // no effect on a static solid analysis with direct solves
                "print_level"
                | "linear_solver"
                | "optimize_bw"
                | "equation_scheme"
                | "equation_order"
                | "check_zero_diagonal"
                | "zero_diagonal_tol"
                | "force_partition"
                | "arc_length_scale"
                | "alpha"
                | "beta"
                | "gamma"
                | "plot_range"
                | "plot_zero_state"
                | "adaptor_re_solve"
                | "shell_formulation"
                | "plot_hint"
                | "mtol"
                | "ptol"
                // dynamic (generalized-alpha) parameter, unused by a static analysis
                | "rhoi" => {}
                // line-search Jacobian check: only the default (off) is supported
                "ls_check_jacobians" => {
                    if flag(v)? {
                        return Err("Control <ls_check_jacobians> = 1 not supported".into());
                    }
                }
                o => return Err(format!("Control <{o}> not supported")),
            }
        }
        Ok(())
    }
}

/// A boundary condition on nodal displacement dofs.
#[derive(Clone, Debug)]
enum Bc {
    Fixed {
        nodes: Vec<usize>,
        dofs: Vec<usize>,
    },
    Prescribed {
        nodes: Vec<usize>,
        dof: usize,
        value: f64,
        lc: Option<i64>,
        relative: bool,
        /// value at activation, for relative BCs
        rval: Vec<f64>,
    },
}

fn dof_index(s: &str) -> Result<usize, String> {
    match s.trim() {
        "x" => Ok(0),
        "y" => Ok(1),
        "z" => Ok(2),
        o => Err(format!("dof '{o}' not supported")),
    }
}

pub(crate) fn node_list(m: &Model, n: &Node) -> Result<Vec<usize>, String> {
    if let Some(s) = n.attr("node_set") {
        // 4.0: "@surface:NAME" is the node set of a surface's nodes
        if let Some(sname) = s.strip_prefix("@surface:") {
            let facets = m
                .surfaces
                .get(sname)
                .ok_or_else(|| format!("unknown surface {sname}"))?;
            let mut v: Vec<usize> = facets.iter().flat_map(|(_, f)| f.iter().copied()).collect();
            v.sort_unstable();
            v.dedup();
            return Ok(v);
        }
        // 4.0: "@elem_set:NAME" is the node set of an element block's nodes
        if let Some(ename) = s.strip_prefix("@elem_set:") {
            let blk = m
                .blocks
                .iter()
                .find(|b| b.name.as_deref() == Some(ename))
                .ok_or_else(|| format!("unknown element set {ename}"))?;
            let mut v: Vec<usize> = (0..blk.len())
                .flat_map(|e| blk.element(e).to_vec())
                .collect();
            v.sort_unstable();
            v.dedup();
            return Ok(v);
        }
        return m
            .node_sets
            .get(s)
            .cloned()
            .ok_or_else(|| format!("unknown node set {s}"));
    }
    let mut out = Vec::new();
    for c in n.children_named("node") {
        let id: i64 = c
            .attr("id")
            .and_then(|s| s.trim().parse().ok())
            .ok_or("<node> without id")?;
        let i = m
            .node_ids
            .iter()
            .position(|&k| k == id)
            .ok_or_else(|| format!("unknown node {id}"))?;
        out.push(i);
    }
    Ok(out)
}

fn read_bcs(m: &Model) -> Result<Vec<Bc>, String> {
    let mut out = Vec::new();
    let Some(sec) = m.section("Boundary") else {
        return Ok(out);
    };
    for b in &sec.children {
        match (b.name.as_str(), b.attr("type").unwrap_or("")) {
            // 4.0
            ("bc", "zero displacement") | ("bc", "fix") => {
                let mut dofs = Vec::new();
                for (k, d) in [("x_dof", 0), ("y_dof", 1), ("z_dof", 2)] {
                    if b.child(k).is_some_and(|n| n.text.trim() == "1") {
                        dofs.push(d);
                    }
                }
                out.push(Bc::Fixed {
                    nodes: node_list(m, b)?,
                    dofs,
                });
            }
            ("bc", "prescribed displacement") | ("bc", "prescribe") => {
                let v = b
                    .child("value")
                    .ok_or("prescribed displacement without value")?;
                out.push(Bc::Prescribed {
                    nodes: node_list(m, b)?,
                    dof: dof_index(&b.child("dof").ok_or("prescribed without dof")?.text)?,
                    value: num(v)?,
                    lc: v.attr("lc").and_then(|s| s.trim().parse().ok()),
                    relative: b
                        .child("relative")
                        .is_some_and(|n| flag(&n.text) == Ok(true)),
                    rval: Vec::new(),
                });
            }
            // 2.5
            ("fix", _) => {
                let s = b.attr("bc").ok_or("<fix> without bc")?;
                let mut dofs = Vec::new();
                for ch in s
                    .split(',')
                    .flat_map(|p| p.trim().chars().collect::<Vec<_>>())
                {
                    dofs.push(dof_index(&ch.to_string())?);
                }
                out.push(Bc::Fixed {
                    nodes: node_list(m, b)?,
                    dofs,
                });
            }
            ("prescribe", _) => {
                let dof = dof_index(b.attr("bc").ok_or("<prescribe> without bc")?)?;
                let sc = b.child("scale").ok_or("<prescribe> without scale")?;
                out.push(Bc::Prescribed {
                    nodes: node_list(m, b)?,
                    dof,
                    value: num(sc)?,
                    lc: sc.attr("lc").and_then(|s| s.trim().parse().ok()),
                    relative: b
                        .child("relative")
                        .is_some_and(|n| flag(&n.text) == Ok(true)),
                    rval: Vec::new(),
                });
            }
            // 2.5 rigid body constraints and loads, and rigid node sets (4.0 `bc type="rigid"`,
            // 2.5 `<rigid>`): read by RigidSystem
            ("rigid_body", _) | ("bc", "rigid") | ("rigid", _) => {}
            (n, t) => {
                return Err(format!(
                    "boundary condition <{n} type=\"{t}\"> not supported"
                ))
            }
        }
    }
    Ok(out)
}

/// node indices, local axes and integration point positions of an element
type Elem = (Vec<usize>, Mat3, Vec<[f64; 3]>);

/// Deformable solid elements of one block, with their material.
struct Block {
    tr: ElementTraits,
    mat: Box<dyn ElasticMaterial>,
    /// three-field (mean dilatation) formulation of an uncoupled material
    /// (FE3FieldElasticSolidDomain): reference volume of each element, sum detJ0 w
    v0: Option<Vec<f64>>,
    /// node indices, local axes and integration point positions of each element
    elems: Vec<Elem>,
    /// reference shape-function gradients dH_a/dX of each element, [g * nodes + a]
    g0: Vec<Vec<[f64; 3]>>,
    /// element fiber vectors (`<MeshData><ElementData type="fiber">`)
    fiber: Option<Vec<[f64; 3]>>,
    /// history of each integration point, [e * gauss points + g] (damage: the largest
    /// criterion of the converged steps), for materials that keep one
    hist: Option<Vec<f64>>,
    /// the time of the evaluation (FEBio's current time, for materials with per-point state)
    time: f64,
}

impl Block {
    /// the material point g of element e at reference position r0
    fn point(&self, e: usize, g: usize, q: &Mat3, r0: [f64; 3]) -> Point {
        Point {
            q: *q,
            r0,
            a: self.fiber.as_ref().map_or([0.0; 3], |f| f[e]),
            hist: self
                .hist
                .as_ref()
                .map_or(0.0, |h| h[e * self.tr.gauss_points() + g]),
            id: e * self.tr.gauss_points() + g,
            t: self.time,
        }
    }

    /// FEDamageMaterialPoint::Update at a step's start: fold the criterion at the
    /// converged positions x into each point's history
    fn commit_history(&mut self, x: &[[f64; 3]]) {
        let Some(mut hist) = self.hist.take() else {
            return;
        };
        let ng = self.tr.gauss_points();
        let mut gr = [[0.0; 3]; MAXN];
        for (e, (conn, q, r0)) in self.elems.iter().enumerate() {
            let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
            for g in 0..ng {
                let (f, _) = kinematics(&self.tr, &self.g0[e], &xt, g, &mut gr);
                let pt = self.point(e, g, q, r0[g]);
                let h = &mut hist[e * ng + g];
                *h = h.max(self.mat.criterion(&f, &pt));
            }
        }
        self.hist = Some(hist);
    }
}

/// `<MeshData>`: only `<ElementData type="fiber">` and `type="mat_axis"` are supported
fn check_mesh_data(m: &Model) -> Result<(), String> {
    let Some(sec) = m.section("MeshData") else {
        return Ok(());
    };
    for d in &sec.children {
        let ty = d.attr("type").unwrap_or("");
        if d.name != "ElementData" || !matches!(ty, "fiber" | "mat_axis") {
            return Err(format!(
                "<MeshData><{}{}> is not supported (only <ElementData type=\"fiber\"> and type=\"mat_axis\")",
                d.name,
                d.attr("type")
                    .map(|t| format!(" type=\"{t}\""))
                    .unwrap_or_default()
            ));
        }
        // FEBio looks up the domain of the element set's name
        let set = d.attr("elem_set").unwrap_or("");
        let domain = m
            .section("MeshDomains")
            .is_some_and(|ds| ds.children.iter().any(|x| x.attr("name") == Some(set)));
        if !domain {
            return Err(format!(
                "<ElementData type=\"{ty}\" elem_set=\"{set}\">: no domain of that name"
            ));
        }
    }
    Ok(())
}

/// FEBioMeshDataSection4::ParseMaterialFibers: the unit fiber vector of each element of
/// domain `name` (n elements) from `<ElementData type="fiber" elem_set="name">`; the
/// element set must be the domain
fn element_fibers(
    m: &Model,
    name: Option<&str>,
    n: usize,
) -> Result<Option<Vec<[f64; 3]>>, String> {
    let Some(sec) = m.section("MeshData") else {
        return Ok(None);
    };
    let mut out = None;
    for d in sec.children_named("ElementData") {
        let set = d.attr("elem_set").unwrap_or("");
        if name != Some(set) || d.attr("type") != Some("fiber") {
            continue;
        }
        if out.is_some() {
            return Err(format!(
                "<ElementData type=\"fiber\" elem_set=\"{set}\"> given twice"
            ));
        }
        // elements without a value keep the map's zero vector
        let mut v = vec![[0.0; 3]; n];
        for e in &d.children {
            if e.name != "e" && e.name != "elem" {
                return Err(format!("<ElementData>: unexpected <{}>", e.name));
            }
            let lid: usize = e
                .attr("lid")
                .and_then(|l| l.trim().parse().ok())
                .filter(|&l| l >= 1 && l <= n)
                .ok_or_else(|| format!("<ElementData elem_set=\"{set}\">: bad lid"))?;
            let x: Vec<f64> = e
                .text
                .split(',')
                .map(|t| t.trim().parse::<f64>())
                .collect::<Result<_, _>>()
                .map_err(|_| format!("<ElementData elem_set=\"{set}\">: bad value '{}'", e.text))?;
            if x.len() != 3 {
                return Err(format!(
                    "<ElementData elem_set=\"{set}\">: a fiber needs 3 values"
                ));
            }
            // vec3d::unit
            let l = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            v[lid - 1] = if l != 0.0 {
                [x[0] / l, x[1] / l, x[2] / l]
            } else {
                [x[0], x[1], x[2]]
            };
        }
        out = Some(v);
    }
    Ok(out)
}

/// FEBioMeshDataSection4::ParseMaterialAxes: the axes mat3d(a, d) of each element of
/// domain `name` (n elements) from `<ElementData type="mat_axis" elem_set="name">`
fn element_mat_axes(m: &Model, name: Option<&str>, n: usize) -> Result<Option<Vec<Mat3>>, String> {
    let Some(sec) = m.section("MeshData") else {
        return Ok(None);
    };
    let mut out = None;
    for d in sec.children_named("ElementData") {
        let set = d.attr("elem_set").unwrap_or("");
        if name != Some(set) || d.attr("type") != Some("mat_axis") {
            continue;
        }
        if out.is_some() {
            return Err(format!(
                "<ElementData type=\"mat_axis\" elem_set=\"{set}\"> given twice"
            ));
        }
        let mut v: Vec<Option<Mat3>> = vec![None; n];
        for e in &d.children {
            if e.name != "e" && e.name != "elem" {
                return Err(format!("<ElementData>: unexpected <{}>", e.name));
            }
            let lid: usize = e
                .attr("lid")
                .and_then(|l| l.trim().parse().ok())
                .filter(|&l| l >= 1 && l <= n)
                .ok_or_else(|| format!("<ElementData elem_set=\"{set}\">: bad lid"))?;
            let what = format!("<ElementData type=\"mat_axis\" elem_set=\"{set}\">");
            let (Some(a), Some(dd)) = (e.child("a"), e.child("d")) else {
                return Err(format!("{what}: each element needs <a> and <d>"));
            };
            v[lid - 1] = Some(crate::material::mat3d_ad(
                crate::material::vec3_text(a, &what)?,
                crate::material::vec3_text(dd, &what)?,
            ));
        }
        out = Some(v.into_iter().collect::<Option<Vec<_>>>().ok_or_else(|| {
            format!("<ElementData type=\"mat_axis\" elem_set=\"{set}\">: every element needs axes")
        })?);
    }
    Ok(out)
}

/// largest number of element nodes the kernels handle on the stack
const MAXN: usize = 27;

/// deformation gradient F = sum_a x_a ⊗ G0_a, current shape-function gradients and
/// det(dx/dxi) at integration point g (ElementTraits::deformation_gradient / gradients,
/// same arithmetic)
#[inline(always)]
fn kinematics(
    tr: &ElementTraits,
    g0: &[[f64; 3]],
    xt: &[[f64; 3]],
    g: usize,
    gr: &mut [[f64; 3]; MAXN],
) -> (Mat3, f64) {
    let n = xt.len();
    let mut f = [[0.0; 3]; 3];
    for (a, ga) in g0[g * n..(g + 1) * n].iter().enumerate() {
        for i in 0..3 {
            for k in 0..3 {
                f[i][k] += xt[a][i] * ga[k];
            }
        }
    }
    let dh = &tr.dh[g];
    let mut j = [[0.0; 3]; 3];
    for (a, d) in dh.iter().enumerate() {
        for i in 0..3 {
            for k in 0..3 {
                j[i][k] += xt[a][i] * d[k];
            }
        }
    }
    let det = det3(&j);
    let ji = inv3(&j, det);
    for (a, d) in dh.iter().enumerate() {
        for i in 0..3 {
            gr[a][i] = d[0] * ji[0][i] + d[1] * ji[1][i] + d[2] * ji[2][i];
        }
    }
    (f, det)
}

/// reference gradients of all elements of a block
fn reference_gradients(tr: &ElementTraits, elems: &[Elem], x0n: &[[f64; 3]]) -> Vec<Vec<[f64; 3]>> {
    elems
        .par_iter()
        .map(|(conn, _, _)| {
            let x0: Vec<[f64; 3]> = conn.iter().map(|&a| x0n[a]).collect();
            let mut out = Vec::with_capacity(tr.gauss_points() * conn.len());
            for g in 0..tr.gauss_points() {
                out.extend(tr.gradients(&x0, g).0);
            }
            out
        })
        .collect()
}

/// Spine quantities of interest (see [`StaticSolver::qoi`]).
#[derive(Clone, Debug, Default)]
pub struct Qoi {
    /// (rigid material id, rotation in degrees)
    pub rom_deg: Vec<(i64, f64)>,
    /// (nucleus material name, sum of element pressures, number of elements)
    pub idp: Vec<(String, f64, usize)>,
    /// (contact surface name, total contact force)
    pub facet_force: Vec<(String, [f64; 3])>,
}

/// Result of one converged time step.
#[derive(Clone, Debug)]
pub struct StepInfo {
    pub time: f64,
    pub iterations: usize,
    pub reformations: usize,
    pub rhs_evaluations: usize,
    pub augmentations: usize,
    pub retries: usize,
}

/// squared residual-norm ratio above which a converged test is rejected (1e10 in norm)
const DIVERGED_RESIDUAL: f64 = 1e20;

/// Why a step failed (FEBio's exceptions).
#[derive(Debug)]
#[allow(dead_code)]
enum StepError {
    NegativeJacobian,
    MaxReformations,
    NaN,
    MaxResidual,
    /// a converged test passed at a residual far above the step's initial one
    Diverged,
    Linear(String),
}

/// The static solver for a model.
pub struct StaticSolver<'a> {
    pub m: &'a Model,
    pub ctrl: Control,
    lcs: LoadCurves,
    blocks: Vec<Block>,
    /// solver block of each model element block (None: not a deformable solid block)
    block_of: Vec<Option<usize>>,
    springs: Springs,
    loads: Vec<(PressureLoad, Vec<FacetTraits>)>,
    bcs: Vec<Bc>,
    /// equation of each node dof: >= 0 free, -1 none (or rigid node), <= -2 prescribed
    /// (-eq - 2)
    pub id: Vec<[i64; 3]>,
    pub neq: usize,
    /// rigid bodies and their equations (x, y, z, Rx, Ry, Rz; -1 fixed)
    pub rigid: RigidSystem,
    pub rlm: Vec<[i64; 6]>,
    /// rigid body positions and rotations at the start of the step
    rprev: Vec<([f64; 3], Quat)>,
    /// contact interfaces
    pub sliding: Vec<SlidingInterface>,
    pub node_facet: Vec<NodeOnFacet>,
    /// `<Constraints>`: rigid walls and linear constraint sets
    pub cons: Constraints,
    /// rigid connectors (joints, springs)
    pub connectors: Vec<Connector>,
    /// any augmented Lagrangian interface (FEBio's m_baugment)
    augment: bool,
    /// `<Module type="biphasic">`: FEBio runs FEBiphasicSolver, whose iterations add the
    /// increments directly (no rotation composition) and whose displacement norm runs
    /// over the nodal displacement dofs only, rigid nodes counting their body's translation
    pub biphasic: bool,
    /// equation lists added to the matrix pattern by contact
    extra: Vec<Vec<i64>>,
    /// total contact force of every sliding-interface surface at the last residual
    pub(crate) surface_forces: Vec<(String, [f64; 3])>,
    /// nodal displacements (all nodes)
    pub u: Vec<[f64; 3]>,
    /// total displacement of the converged state, and the step increment (by equation)
    ut: Vec<f64>,
    ui_step: Vec<f64>,
    /// sparse pattern: symmetric lower CSC (colptr, rowidx) or CSR (rowptr, colidx)
    ptr: Vec<usize>,
    idx: Vec<usize>,
    lin: LinSolver,
    /// threads for the element loops
    pool: rayon::ThreadPool,
    nthreads: usize,
    /// per block and element: matrix positions of the element matrix entries
    ecache: Vec<Vec<Vec<u32>>>,
    // quasi-Newton state: BFGS vectors v, w; Broyden vectors r (in v) and delta (in w)
    v: Vec<Vec<f64>>,
    w: Vec<Vec<f64>>,
    nups: usize,
    /// Broyden: 1 / (delta . r) per buffer slot
    rho: Vec<f64>,
    /// Broyden: the partly updated solve carried from the update to the next solve
    q: Vec<f64>,
    /// Broyden: the next solve starts from its right-hand side (FEBio's m_bnewStep)
    qn_new: bool,
    fd: Vec<f64>,
    force_reform: bool,
    nref: usize,
    nrhs: usize,
    naug: usize,
    ntotref: usize,
    pub time: f64,
    pub steps: Vec<StepInfo>,
    pub log: bool,
    /// wall time spent in the solver's phases
    pub prof: Profile,
    /// record reaction forces at every residual evaluation (plot / log output needs them)
    pub track_reactions: bool,
    /// reaction forces of the last residual evaluation
    pub react: Option<Reactions>,
    /// rigid body velocities and accelerations of the last converged step
    pub rkin: Vec<RigidKinematics>,
    /// plot and log file output, written at t = 0 and after every converged step
    pub output: Option<Box<crate::output::Output>>,
}

/// Rigid body velocity, acceleration, angular velocity and angular acceleration from
/// FEBio's Newmark update (FERigidSolverNew::UpdateRigidBodies, beta = 1/4, gamma = 1/2),
/// which FEBio evaluates (and plots) in static analyses too.
#[derive(Clone, Copy, Debug, Default)]
pub struct RigidKinematics {
    pub v: [f64; 3],
    pub a: [f64; 3],
    pub w: [f64; 3],
    pub al: [f64; 3],
}

/// FEBio's reaction forces of the last residual evaluation.
#[derive(Clone, Debug, Default)]
pub struct Reactions {
    /// nodal reaction forces (FENode::get_load3: internal forces of every constrained or
    /// free node; rigid nodes carry their body's internal force on its free translations)
    pub node: Vec<[f64; 3]>,
    /// rigid body reaction force and moment about the center of mass (FERigidBody::m_Fr,
    /// m_Mr: minus every force assembled on the body's nodes)
    pub rigid_force: Vec<[f64; 3]>,
    pub rigid_moment: Vec<[f64; 3]>,
}

/// Write access to the part of the stiffness matrix whose major index (CSC column /
/// CSR row) lies in `lo..hi`, and to the right-hand side rows `lo..hi`. Threads that own
/// disjoint parts assemble the same elements in the same order, so every entry is summed
/// in exactly the serial order (bit-identical results for any thread count).
struct Part<'a> {
    lo: usize,
    hi: usize,
    off: usize,
    vals: &'a mut [f64],
    fd: &'a mut [f64],
}

/// marks an element-matrix entry that is not assembled
const NO_POS: u32 = u32::MAX;
/// symmetric position cache: the entry comes from ke[j][i] (see `build_position_cache`)
const FROM_LOWER: u32 = 1 << 31;

/// Wall time (seconds) per solver phase.
#[derive(Clone, Debug, Default)]
pub struct Profile {
    /// residual: element internal forces
    pub res_elems: f64,
    /// of res_elems: adding element forces into R
    pub res_scatter: f64,
    /// residual: contact forces
    pub res_contact: f64,
    /// residual: everything else (springs, loads, rigid bodies, assembly into R)
    pub res_other: f64,
    /// contact projection at each kinematic update
    pub update_contact: f64,
    /// reformation: contact stiffness
    pub ref_contact: f64,
    /// reformation: element stiffness, computed and assembled
    pub ref_elems: f64,
    /// of ref_elems: element matrices (parallel)
    pub ref_elem_compute: f64,
    /// of ref_elems: assembly into the matrix (parallel over column ranges)
    pub ref_elem_scatter: f64,
    /// reformation: springs, loads, contact assembly
    pub ref_other: f64,
    /// factorization
    pub factor: f64,
    /// BFGS solves (back substitution + updates)
    pub solve: f64,
}

/// quaternion of a Cayley rotation vector v: angle 2 atan(|v| / 2) about v
fn cayley(v: [f64; 3]) -> Quat {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    Quat::from_angle_axis(2.0 * (n / 2.0).atan(), v)
}

/// Cayley rotation vector of q: axis * 2 tan(angle / 2), with FEBio's quatd::GetVector and
/// GetAngle
fn cayley_vector(q: &Quat) -> [f64; 3] {
    let mut r = [q.x, q.y, q.z];
    let sha = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    if sha != 0.0 {
        for c in r.iter_mut() {
            *c /= sha;
        }
    }
    let angle = sha.atan2(q.w) * 2.0;
    let s = 2.0 * (angle / 2.0).tan();
    [r[0] * s, r[1] * s, r[2] * s]
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// internal force integral (sum of B^T sigma w) of element e of block b at positions x
/// three-field element: the element volume ratio J̄ = v / V (v = sum detJt w) and
/// the element pressure U'(J̄) (FE3FieldElasticSolidDomain::UpdateElementStress)
fn three_field_pressure(b: &Block, e: usize, xt: &[[f64; 3]]) -> Option<(f64, f64)> {
    let (v0, um) = (b.v0.as_ref()?, b.mat.uncoupled()?);
    let mut gr = [[0.0; 3]; MAXN];
    let mut v = 0.0;
    for g in 0..b.tr.gauss_points() {
        v += kinematics(&b.tr, &b.g0[e], xt, g, &mut gr).1 * b.tr.weights[g];
    }
    let jbar = v / v0[e];
    Some((jbar, um.uj(jbar)))
}

/// Cauchy stress at a point: the material's, or for a three-field element the
/// deviatoric stress plus the element pressure
fn point_stress(b: &Block, f: &Mat3, pt: &Point, tf: Option<(f64, f64)>) -> Mat3 {
    match (tf, b.mat.uncoupled()) {
        (Some((_, ep)), Some(um)) => {
            let mut s = um.dev_stress(f, pt);
            for (i, row) in s.iter_mut().enumerate() {
                row[i] += ep;
            }
            s
        }
        _ => b.mat.stress(f, pt),
    }
}

fn element_forces(b: &Block, e: usize, x: &[[f64; 3]]) -> Result<Vec<[f64; 3]>, StepError> {
    let (conn, q, r0) = &b.elems[e];
    let n = conn.len();
    let mut xt = [[0.0; 3]; MAXN];
    for (k, &a) in conn.iter().enumerate() {
        xt[k] = x[a];
    }
    let xt = &xt[..n];
    let mut fe = vec![[0.0; 3]; n];
    let mut gr = [[0.0; 3]; MAXN];
    let tf = three_field_pressure(b, e, xt);
    for g in 0..b.tr.gauss_points() {
        let (f, detj) = kinematics(&b.tr, &b.g0[e], xt, g, &mut gr);
        if det3(&f) <= 0.0 {
            return Err(StepError::NegativeJacobian);
        }
        let pt = b.point(e, g, q, r0[g]);
        // FEBio's UpdateSpecializedMaterialPoints, before the stress
        if b.mat.has_state() {
            b.mat.update_state(&f, &pt);
        }
        let s = point_stress(b, &f, &pt, tf);
        if detj <= 0.0 {
            return Err(StepError::NegativeJacobian);
        }
        let w = detj * b.tr.weights[g];
        for (a, gx) in gr[..n].iter().enumerate() {
            for i in 0..3 {
                fe[a][i] += (gx[0] * s[i][0] + gx[1] * s[i][1] + gx[2] * s[i][2]) * w;
            }
        }
    }
    Ok(fe)
}

/// element stiffness (material + geometric) of element e of block b at positions x,
/// row-major (3n x 3n)
fn element_stiffness(b: &Block, e: usize, x: &[[f64; 3]]) -> Vec<f64> {
    let (conn, q, r0) = &b.elems[e];
    let ne = conn.len();
    let m = 3 * ne;
    let mut xt = [[0.0; 3]; MAXN];
    for (k, &a) in conn.iter().enumerate() {
        xt[k] = x[a];
    }
    let xt = &xt[..ne];
    let mut ke = vec![0.0; m * m];
    let mut gr = [[0.0; 3]; MAXN];
    let tf = three_field_pressure(b, e, xt);
    // three-field dilatational stiffness U''(J̄)/V gradN ⊗ gradN, gradN = sum grad N detJt w
    let mut grad_n = vec![0.0; if tf.is_some() { m } else { 0 }];
    for g in 0..b.tr.gauss_points() {
        let (f, detj) = kinematics(&b.tr, &b.g0[e], xt, g, &mut gr);
        let pt = b.point(e, g, q, r0[g]);
        let (s, dm) = match (tf, b.mat.uncoupled()) {
            (Some((_, ep)), Some(um)) => {
                let mut c = um.dev_tangent(&f, &pt);
                pressure_tangent(ep, &mut c);
                (point_stress(b, &f, &pt, tf), to_voigt(&c))
            }
            _ => b.mat.stress_tangent(&f, &pt),
        };
        let w = detj * b.tr.weights[g];
        if !grad_n.is_empty() {
            for (a, gx) in gr[..ne].iter().enumerate() {
                for d in 0..3 {
                    grad_n[3 * a + d] += gx[d] * w;
                }
            }
        }
        // geometric stiffness
        for i in 0..ne {
            for j in 0..ne {
                let mut sg = 0.0;
                for k in 0..3 {
                    for l in 0..3 {
                        sg += gr[i][k] * s[k][l] * gr[j][l];
                    }
                }
                let kab = sg * w;
                for d in 0..3 {
                    ke[(3 * i + d) * m + 3 * j + d] += kab;
                }
            }
        }
        // material stiffness: B_i^T D B_j with FEBio's Voigt order
        for i in 0..ne {
            let (gxi, gyi, gzi) = (gr[i][0], gr[i][1], gr[i][2]);
            for j in 0..ne {
                let (gxj, gyj, gzj) = (gr[j][0], gr[j][1], gr[j][2]);
                let mut dbl = [[0.0; 3]; 6];
                for a in 0..6 {
                    dbl[a][0] = dm[a][0] * gxj + dm[a][3] * gyj + dm[a][5] * gzj;
                    dbl[a][1] = dm[a][1] * gyj + dm[a][3] * gxj + dm[a][4] * gzj;
                    dbl[a][2] = dm[a][2] * gzj + dm[a][4] * gyj + dm[a][5] * gxj;
                }
                for col in 0..3 {
                    ke[3 * i * m + 3 * j + col] +=
                        (gxi * dbl[0][col] + gyi * dbl[3][col] + gzi * dbl[5][col]) * w;
                    ke[(3 * i + 1) * m + 3 * j + col] +=
                        (gyi * dbl[1][col] + gxi * dbl[3][col] + gzi * dbl[4][col]) * w;
                    ke[(3 * i + 2) * m + 3 * j + col] +=
                        (gzi * dbl[2][col] + gyi * dbl[4][col] + gxi * dbl[5][col]) * w;
                }
            }
        }
    }
    if let (Some((jbar, _)), Some(um), Some(v0)) = (tf, b.mat.uncoupled(), b.v0.as_ref()) {
        let k = um.ujj(jbar) / v0[e];
        for i in 0..m {
            for j in 0..m {
                ke[i * m + j] += k * grad_n[i] * grad_n[j];
            }
        }
    }
    ke
}

impl<'a> StaticSolver<'a> {
    pub fn new(m: &'a Model, nthreads: usize) -> Result<StaticSolver<'a>, String> {
        if let Some(sec) = m.section("Contact") {
            for c in &sec.children {
                let ty = c.attr("type").unwrap_or("");
                let ok = c.name == "contact"
                    && matches!(
                        ty,
                        "sliding-elastic"
                            | "sliding-tension-compression"
                            | "sliding2"
                            | "sliding_with_gaps"
                            | "sliding-node-on-facet"
                            | "sliding-facet-on-facet"
                            | "facet-to-facet sliding"
                    );
                if !ok {
                    return Err(format!("<{} type=\"{ty}\"> not supported", c.name));
                }
            }
        }
        check_mesh_data(m)?;
        for sec in ["Initial", "Step", "MeshAdaptor"] {
            if m.section(sec).is_some_and(|s| !s.children.is_empty()) {
                return Err(format!("<{sec}> is not supported by the solver yet"));
            }
        }
        // domain formulations: only the default displacement-based solid
        if let Some(sec) = m.section("MeshDomains") {
            for d in &sec.children {
                let ty = d.attr("type").unwrap_or("");
                // three-field domain parameters: the augmented Lagrangian is not supported
                let params_ok = d.children.iter().all(|c| {
                    matches!(c.name.as_str(), "laugon" | "atol" | "minaug" | "maxaug")
                        && (c.name != "laugon" || matches!(c.text.trim(), "0" | "false"))
                });
                let ok = d.name == "SolidDomain"
                    && matches!(ty, "" | "elastic-solid" | "three-field-solid")
                    && d.attr("elem_type").is_none_or(|e| e == "default")
                    && params_ok;
                if !ok && d.name == "SolidDomain" {
                    return Err(format!(
                        "<SolidDomain type=\"{ty}\"> (domain {}) is not supported yet",
                        d.attr("name").unwrap_or("?")
                    ));
                }
            }
        }
        // every element block, deformable or rigid, must be of a type the core integrates
        // (shells, beams and higher-order solids are refused rather than skipped)
        for b in &m.blocks {
            if !crate::element::supported(&b.kind) {
                return Err(format!(
                    "element type {:?} (block {}) is not supported yet",
                    b.kind,
                    b.name.as_deref().unwrap_or("?")
                ));
            }
        }
        let mut ctrl = Control::from_model(m)?;
        let lcs = LoadCurves::from_model(m)?;
        let rigid = RigidSystem::from_model(m)?;
        let mut blocks = Vec::new();
        let mut block_of = vec![None; m.blocks.len()];
        for (bi, b) in m.blocks.iter().enumerate() {
            if !b.kind.is_solid() {
                continue;
            }
            let key = b
                .material
                .as_deref()
                .ok_or("element block without material")?;
            let mk = m
                .material_index(key)
                .ok_or_else(|| format!("unknown material {key}"))?;
            if m.materials[mk].kind == "rigid body" {
                continue;
            }
            let mat = from_model(&m.materials[mk])?;
            let tr = ElementTraits::new(&b.kind);
            if mat.local_nodes() > tr.nodes {
                return Err(format!(
                    "material {key}: local fiber or axes node {} exceeds the {} nodes of {:?} elements",
                    mat.local_nodes(),
                    tr.nodes,
                    b.kind
                ));
            }
            // FESolidDomainFactory: the domain type given in <MeshDomains>, else three-field
            // for uncoupled materials on hex8/penta6 (use_three_field_hex) or tets
            // (use_three_field_tet)
            let dom_type = m
                .section("MeshDomains")
                .and_then(|sec| {
                    sec.children
                        .iter()
                        .find(|d| d.name == "SolidDomain" && d.attr("name") == b.name.as_deref())
                })
                .and_then(|d| d.attr("type"))
                .unwrap_or("");
            let three_field = mat.uncoupled().is_some()
                && match dom_type {
                    "three-field-solid" => true,
                    "elastic-solid" => false,
                    _ => match b.kind {
                        crate::model::ElemType::Hex8
                        | crate::model::ElemType::Penta6
                        | crate::model::ElemType::Pyra5 => ctrl.three_field_hex,
                        // FESolidDomainFactory: tet4 is never three-field by default
                        crate::model::ElemType::Tet10 => ctrl.three_field_tet,
                        _ => false,
                    },
                };
            if dom_type == "three-field-solid" && mat.uncoupled().is_none() {
                return Err(format!(
                    "three-field domain {} needs an uncoupled material",
                    b.name.as_deref().unwrap_or("?")
                ));
            }
            let axes = element_mat_axes(m, b.name.as_deref(), b.len())?;
            if axes.is_some() && mat.own_mat_axis() {
                return Err(format!(
                    "domain {}: <ElementData type=\"mat_axis\"> with the material's own mat_axis is not supported",
                    b.name.as_deref().unwrap_or("?")
                ));
            }
            let elems: Vec<Elem> = (0..b.len())
                .map(|e| {
                    let conn = b.element(e).to_vec();
                    let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
                    let q = match &axes {
                        None => mat.local_cs(&x0),
                        // the material's mat_axis property takes the map
                        Some(ax) if mat.mat_axis_property() => ax[e],
                        // otherwise the axes rotate the material point (m_Q)
                        Some(ax) => crate::material::mul(
                            &crate::material::quat_round_trip(&ax[e]),
                            &mat.local_cs(&x0),
                        ),
                    };
                    let r0 = (0..tr.gauss_points())
                        .map(|g| {
                            let mut r = [0.0; 3];
                            for (a, h) in tr.h[g].iter().enumerate() {
                                for k in 0..3 {
                                    r[k] += h * x0[a][k];
                                }
                            }
                            r
                        })
                        .collect();
                    (conn, q, r0)
                })
                .collect();
            if tr.nodes > MAXN {
                return Err(format!(
                    "elements with {} nodes are not supported",
                    tr.nodes
                ));
            }
            let g0 = reference_gradients(&tr, &elems, &m.nodes);
            let v0 = three_field.then(|| {
                elems
                    .iter()
                    .map(|(conn, _, _)| {
                        let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
                        let mut v = 0.0;
                        for g in 0..tr.gauss_points() {
                            v += det3(&tr.jacobian(&x0, g)) * tr.weights[g];
                        }
                        v
                    })
                    .collect()
            });
            block_of[bi] = Some(blocks.len());
            let mut fiber = element_fibers(m, b.name.as_deref(), b.len())?;
            if mat.element_fibers() != fiber.is_some() {
                return Err(format!(
                    "domain {}: a \"user\" fiber needs <ElementData type=\"fiber\"> for the domain, and only such a material takes one",
                    b.name.as_deref().unwrap_or("?")
                ));
            }
            // "local" fibers: the element's vector from its nodes
            if fiber.is_none() && mat.point_vector() {
                fiber = Some(
                    elems
                        .iter()
                        .map(|(conn, _, _)| {
                            let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
                            mat.local_fiber(&x0).expect("local fiber")
                        })
                        .collect(),
                );
            }
            let mat_hist = mat
                .history()
                .then(|| vec![0.0; b.len() * tr.gauss_points()]);
            if mat.has_state() {
                mat.init_state(b.len() * tr.gauss_points());
            }
            blocks.push(Block {
                tr,
                mat,
                v0,
                elems,
                g0,
                hist: mat_hist,
                fiber,
                time: 0.0,
            });
        }
        let springs = Springs::from_model(m, &lcs)?;
        let mut loads = Vec::new();
        for l in PressureLoad::from_model(m)? {
            let trs = l
                .facets
                .iter()
                .map(|(k, _)| FacetTraits::new(k))
                .collect::<Result<Vec<_>, _>>()?;
            loads.push((l, trs));
        }
        if let Some(sec) = m.section("Loads") {
            for c in &sec.children {
                if !(c.name == "surface_load" && c.attr("type") == Some("pressure")) {
                    return Err(format!(
                        "load <{} type=\"{}\"> not supported",
                        c.name,
                        c.attr("type").unwrap_or("")
                    ));
                }
            }
        }
        let mut bcs = read_bcs(m)?;
        // active dofs: nodes of solid elements and springs (FEBio's domain activation),
        // except rigid nodes
        let n = m.node_count();
        let mut active = vec![false; n];
        for b in &blocks {
            for (conn, _, _) in &b.elems {
                for &a in conn {
                    active[a] = true;
                }
            }
        }
        for &(a, b, _) in &springs.springs {
            active[a] = true;
            active[b] = true;
        }
        for (a, nb) in rigid.node_body.iter().enumerate() {
            if nb.is_some() {
                active[a] = false;
            }
        }
        // prescribed BCs do not act on rigid nodes
        for b in &mut bcs {
            if let Bc::Prescribed { nodes, .. } = b {
                nodes.retain(|&a| rigid.node_body[a].is_none());
            }
        }
        // 0 open, 1 fixed, 2 prescribed
        let mut bc = vec![[0u8; 3]; n];
        for b in &mut bcs {
            match b {
                Bc::Fixed { nodes, dofs } => {
                    for &a in nodes.iter() {
                        for &d in dofs.iter() {
                            bc[a][d] = 1;
                        }
                    }
                }
                Bc::Prescribed {
                    nodes, dof, rval, ..
                } => {
                    for &a in nodes.iter() {
                        bc[a][*dof] = 2;
                    }
                    *rval = vec![0.0; nodes.len()];
                }
            }
        }
        let mut id = vec![[-1i64; 3]; n];
        let mut neq = 0usize;
        for a in 0..n {
            if !active[a] {
                continue;
            }
            for d in 0..3 {
                match bc[a][d] {
                    0 => {
                        id[a][d] = neq as i64;
                        neq += 1;
                    }
                    2 => {
                        id[a][d] = -(neq as i64) - 2;
                        neq += 1;
                    }
                    _ => {}
                }
            }
        }
        // rigid body equations (FERigidSolver::InitEquations): open dofs, and prescribed
        // dofs as -eq - 2
        let mut rlm = Vec::new();
        for b in &rigid.bodies {
            let mut lm = [-1i64; 6];
            for j in 0..6 {
                if b.presc[j].is_some() {
                    lm[j] = -(neq as i64) - 2;
                    neq += 1;
                } else if !b.fixed[j] {
                    lm[j] = neq as i64;
                    neq += 1;
                }
            }
            rlm.push(lm);
        }
        if neq == 0 {
            return Err("the model has no equations (no free degrees of freedom)".into());
        }
        let rprev = rigid.bodies.iter().map(|b| (b.rt, b.q)).collect();
        // contact: auto penalties and the initial projection (Activate)
        let mut sliding = SlidingInterface::from_model(m)?;
        let mut node_facet = NodeOnFacet::from_model(m)?;
        if ctrl.symmetric_preferred {
            ctrl.symmetric = loads.iter().all(|(l, _)| l.symmetric)
                && sliding.iter().all(|c| c.params.symmetric_stiffness);
        }
        for c in &mut sliding {
            c.init_penalty(m)?;
            c.update(&m.nodes);
        }
        for c in &mut node_facet {
            c.init_penalty(m)?;
            c.update(&m.nodes);
        }
        let mut cons = Constraints::from_model(m)?;
        for w in &mut cons.walls {
            w.set_time(&lcs, 0.0)?;
            w.update(&m.nodes);
        }
        for l in &cons.linear {
            if l.sets
                .iter()
                .flat_map(|(t, _)| t)
                .any(|&(a, _, _)| rigid.node_body[a].is_some())
            {
                return Err("linear constraint on a rigid node is not supported".into());
            }
        }
        let mut connectors = crate::connectors::from_model(m, &rigid)?;
        for c in &mut connectors {
            c.set_time(&lcs, 0.0)?;
        }
        // FESolidSolver2: any nonlinear constraint turns augmentations on
        let augment = sliding.iter().any(|c| c.params.laugon)
            || node_facet.iter().any(|c| c.params.laugon)
            || !cons.is_empty()
            || !connectors.is_empty();
        // FERigidConnector::BuildMatrixProfile: the two bodies' equations
        let extra: Vec<Vec<i64>> = connectors
            .iter()
            .map(|c| [rlm[c.a].as_slice(), rlm[c.b].as_slice()].concat())
            .collect();
        let mut s = StaticSolver {
            m,
            ctrl,
            lcs,
            blocks,
            block_of,
            springs,
            loads,
            bcs,
            id,
            neq,
            rigid,
            rlm,
            rprev,
            sliding,
            node_facet,
            cons,
            connectors,
            augment,
            biphasic: m
                .module
                .as_deref()
                .is_some_and(|s| s.eq_ignore_ascii_case("biphasic")),
            extra,
            surface_forces: Vec::new(),
            u: vec![[0.0; 3]; n],
            ut: vec![0.0; neq],
            ui_step: vec![0.0; neq],
            ptr: Vec::new(),
            idx: Vec::new(),
            lin: LinSolver::new(nthreads.max(1)),
            pool: rayon::ThreadPoolBuilder::new()
                .num_threads(nthreads.max(1))
                .build()
                .map_err(|e| e.to_string())?,
            nthreads: nthreads.max(1),
            ecache: Vec::new(),
            v: Vec::new(),
            w: Vec::new(),
            nups: 0,
            rho: Vec::new(),
            q: Vec::new(),
            qn_new: true,
            fd: vec![0.0; neq],
            force_reform: true,
            nref: 0,
            nrhs: 0,
            naug: 0,
            ntotref: 0,
            time: 0.0,
            steps: Vec::new(),
            log: false,
            prof: Profile::default(),
            track_reactions: false,
            react: None,
            rkin: Vec::new(),
            output: None,
        };
        s.build_pattern()?;
        // load-curve driven parameters: only those the core evaluates at t
        for (sec, parent, tag) in &m.lc_params {
            let ok = matches!(
                (sec.as_str(), tag.as_str()),
                ("Boundary" | "Rigid" | "Loads", "value" | "scale" | "force")
                    | ("Loads", "pressure")
                    | ("Control", "dtmax")
                    | ("Discrete", "force")
                    | ("Constraints", "offset" | "penalty")
            ) || (sec == "Boundary" && parent == "rigid_body" && tag == "prescribed")
                || (matches!(sec.as_str(), "Rigid" | "Constraints")
                    && matches!(parent.as_str(), "rigid_connector" | "constraint")
                    && matches!(tag.as_str(), "translation" | "rotation" | "moment"));
            if !ok {
                return Err(format!(
                    "<{sec}>: <{parent}><{tag} lc> (load-curve driven parameter) is not supported"
                ));
            }
        }
        Ok(s)
    }

    /// equation numbers of a list of nodes, 3 per node (-1 for no free equation)
    fn eqs(&self, nodes: &[usize]) -> Vec<i64> {
        nodes.iter().flat_map(|&a| self.id[a]).collect()
    }

    /// equations a node list couples: nodal equations, and the six of the body of a
    /// rigid node
    fn coupled_eqs(&self, nodes: &[usize]) -> Vec<i64> {
        let mut out = Vec::new();
        for &a in nodes {
            match self.rigid.node_body[a] {
                Some(b) => out.extend_from_slice(&self.rlm[b]),
                None => out.extend_from_slice(&self.id[a]),
            }
        }
        out
    }

    fn element_eq_lists(&self) -> Vec<Vec<i64>> {
        let mut out = Vec::new();
        for b in &self.blocks {
            for (conn, _, _) in &b.elems {
                out.push(self.coupled_eqs(conn));
            }
        }
        for &(a, b, _) in &self.springs.springs {
            out.push(self.coupled_eqs(&[a, b]));
        }
        for (l, _) in &self.loads {
            if !l.linear {
                for (_, f) in &l.facets {
                    out.push(self.coupled_eqs(f));
                }
            }
        }
        // FERigidSystem::BuildMatrixProfile
        for lm in &self.rlm {
            out.push(lm.to_vec());
        }
        out.extend(self.extra.iter().cloned());
        out
    }

    /// sparsity of the stiffness matrix (free equations only; unit diagonals of
    /// prescribed equations)
    fn build_pattern(&mut self) -> Result<(), String> {
        let n = self.neq;
        let mut cols: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
        for lm in self.element_eq_lists() {
            for &i in &lm {
                if i < 0 {
                    continue;
                }
                for &j in &lm {
                    if j < 0 {
                        continue;
                    }
                    let (i, j) = (i as usize, j as usize);
                    if self.ctrl.symmetric {
                        // lower triangle, by column
                        if i >= j {
                            cols[j].push(i);
                        }
                    } else {
                        // CSR rows
                        cols[i].push(j);
                    }
                }
            }
        }
        let mut ptr = vec![0usize; n + 1];
        let mut idx = Vec::new();
        for (c, list) in cols.iter_mut().enumerate() {
            list.sort_unstable();
            list.dedup();
            idx.extend_from_slice(list);
            ptr[c + 1] = idx.len();
        }
        let p32: Vec<i32> = ptr.iter().map(|&v| v as i32).collect();
        let i32s: Vec<i32> = idx.iter().map(|&v| v as i32).collect();
        if self.ctrl.symmetric {
            self.lin.analyze_symmetric(n, &p32, &i32s, 0)?;
        } else {
            self.lin.analyze_unsymmetric(n, &p32, &i32s, 0)?;
        }
        self.ptr = ptr;
        self.idx = idx;
        self.build_position_cache();
        drop((cols, p32, i32s));
        febio_rs_solver::release_free_heap();
        Ok(())
    }

    /// matrix positions of the stiffness entries of every element with only free dofs
    /// and no rigid nodes, row-major over the element matrix (NO_POS: not stored);
    /// other elements are assembled through `assemble_nodes`
    fn build_position_cache(&mut self) {
        let sym = self.ctrl.symmetric;
        let mut cache = Vec::with_capacity(self.blocks.len());
        for b in &self.blocks {
            let bc: Vec<Vec<u32>> = b
                .elems
                .par_iter()
                .map(|(conn, _, _)| {
                    if conn.iter().any(|&a| self.rigid.node_body[a].is_some()) {
                        return Vec::new();
                    }
                    let lm = self.eqs(conn);
                    if lm.iter().any(|&e| e < -1) {
                        return Vec::new();
                    }
                    let n = lm.len();
                    if sym {
                        // packed upper triangle of the element matrix (i <= j): position
                        // of the entry, FROM_LOWER set when ke[j][i] is the one FEBio
                        // assembles (equation of i below that of j)
                        let mut out = Vec::with_capacity(n * (n + 1) / 2);
                        for i in 0..n {
                            for j in i..n {
                                if lm[i] < 0 || lm[j] < 0 {
                                    out.push(NO_POS);
                                    continue;
                                }
                                let (a, b) = (lm[i] as usize, lm[j] as usize);
                                let (row, col, flip) = if a >= b {
                                    (a, b, 0)
                                } else {
                                    (b, a, FROM_LOWER)
                                };
                                let q = self.pos_mm(col, row) as u32;
                                assert!(q < FROM_LOWER, "matrix too large for the position cache");
                                out.push(q | flip);
                            }
                        }
                        return out;
                    }
                    let mut out = vec![NO_POS; n * n];
                    for i in 0..n {
                        if lm[i] < 0 {
                            continue;
                        }
                        for j in 0..n {
                            if lm[j] < 0 {
                                continue;
                            }
                            out[i * n + j] = self.pos_mm(lm[i] as usize, lm[j] as usize) as u32;
                        }
                    }
                    out
                })
                .collect();
            cache.push(bc);
        }
        self.ecache = cache;
    }

    /// whether the pattern couples all equations of lm
    fn has_entries(&self, lm: &[i64]) -> bool {
        for &i in lm {
            for &j in lm {
                if i < 0 || j < 0 || (self.ctrl.symmetric && i < j) {
                    continue;
                }
                let (row, col) = (i as usize, j as usize);
                let (major, minor) = if self.ctrl.symmetric {
                    (col, row)
                } else {
                    (row, col)
                };
                if self.idx[self.ptr[major]..self.ptr[major + 1]]
                    .binary_search(&minor)
                    .is_err()
                {
                    return false;
                }
            }
        }
        true
    }

    /// split vals / fd into `n` parts of about equal numbers of matrix entries
    fn parts<'v>(&self, vals: &'v mut [f64], fd: &'v mut [f64], n: usize) -> Vec<Part<'v>> {
        let nmaj = self.ptr.len() - 1;
        let nnz = self.idx.len();
        let mut bounds = vec![0usize];
        for k in 1..n {
            let target = nnz * k / n;
            let m = self.ptr.partition_point(|&p| p < target).min(nmaj);
            if m > *bounds.last().unwrap() {
                bounds.push(m);
            }
        }
        bounds.push(nmaj);
        let mut out = Vec::new();
        let (mut vals, mut fd) = (vals, fd);
        for w in bounds.windows(2) {
            let (lo, hi) = (w[0], w[1]);
            let (v, vr) = vals.split_at_mut(self.ptr[hi] - self.ptr[lo]);
            let (f, fr) = fd.split_at_mut(hi - lo);
            vals = vr;
            fd = fr;
            out.push(Part {
                lo,
                hi,
                off: self.ptr[lo],
                vals: v,
                fd: f,
            });
        }
        out
    }

    /// the whole matrix as one part
    fn whole<'v>(&self, vals: &'v mut [f64], fd: &'v mut [f64]) -> Part<'v> {
        Part {
            lo: 0,
            hi: self.ptr.len() - 1,
            off: 0,
            vals,
            fd,
        }
    }

    /// vals[pos(row, col)] += v, if the part owns the entry
    #[inline]
    fn add_at(&self, p: &mut Part, row: usize, col: usize, v: f64) {
        let (major, minor) = if self.ctrl.symmetric {
            (col, row)
        } else {
            (row, col)
        };
        if major < p.lo || major >= p.hi {
            return;
        }
        let k = self.pos_mm(major, minor);
        p.vals[k - p.off] += v;
    }

    /// vals[pos(row, col)] = v, if the part owns the entry
    #[inline]
    fn set_at(&self, p: &mut Part, row: usize, col: usize, v: f64) {
        let (major, minor) = if self.ctrl.symmetric {
            (col, row)
        } else {
            (row, col)
        };
        if major < p.lo || major >= p.hi {
            return;
        }
        let k = self.pos_mm(major, minor);
        p.vals[k - p.off] = v;
    }

    /// fd[i] -= v, if the part owns row i
    #[inline]
    fn fd_sub(p: &mut Part, i: usize, v: f64) {
        if i >= p.lo && i < p.hi {
            p.fd[i - p.lo] -= v;
        }
    }

    #[inline]
    fn pos_mm(&self, major: usize, minor: usize) -> usize {
        let s = &self.idx[self.ptr[major]..self.ptr[major + 1]];
        self.ptr[major]
            + s.binary_search(&minor)
                .expect("entry outside the matrix pattern")
    }

    #[allow(dead_code)]
    fn pos(&self, row: usize, col: usize) -> usize {
        let (major, minor) = if self.ctrl.symmetric {
            (col, row)
        } else {
            (row, col)
        };
        let s = &self.idx[self.ptr[major]..self.ptr[major + 1]];
        self.ptr[major]
            + s.binary_search(&minor)
                .expect("entry outside the matrix pattern")
    }

    /// current positions of all nodes
    pub fn positions(&self) -> Vec<[f64; 3]> {
        self.m
            .nodes
            .iter()
            .zip(&self.u)
            .map(|(x, u)| [x[0] + u[0], x[1] + u[1], x[2] + u[2]])
            .collect()
    }

    fn lc_value(&self, lc: Option<i64>, t: f64) -> f64 {
        match lc.and_then(|id| self.lcs.get(id)) {
            Some(c) => c.value(t),
            None => 1.0,
        }
    }

    /// prescribed values at time t: (node, dof, value)
    fn prescribed(&self, t: f64) -> Vec<(usize, usize, f64)> {
        let mut out = Vec::new();
        for b in &self.bcs {
            if let Bc::Prescribed {
                nodes,
                dof,
                value,
                lc,
                relative,
                rval,
            } = b
            {
                let s = self.lc_value(*lc, t);
                for (i, &a) in nodes.iter().enumerate() {
                    let mut v = value * s;
                    if *relative {
                        v += rval[i];
                    }
                    out.push((a, *dof, v));
                }
            }
        }
        out
    }

    /// FESolidSolver2::UpdateKinematics: nodal dofs from U = ut + ui_step + ui, prescribed
    /// dofs set to their values at time t
    fn update_kinematics(&mut self, ui: &[f64], t: f64) {
        self.update_rigid_bodies(ui, t);
        for a in 0..self.id.len() {
            for d in 0..3 {
                let n = self.id[a][d];
                if n >= 0 {
                    let n = n as usize;
                    self.u[a][d] = ui[n] + self.ui_step[n] + self.ut[n];
                }
            }
        }
        for (a, d, v) in self.prescribed(t) {
            self.u[a][d] = v;
        }
        for (a, nb) in self.rigid.node_body.iter().enumerate() {
            if let Some(b) = nb {
                let x0 = self.m.nodes[a];
                let x = self.rigid.bodies[*b].position(&x0);
                self.u[a] = [x[0] - x0[0], x[1] - x0[1], x[2] - x0[2]];
            }
        }
        self.update_contact();
    }

    /// FEBio's UpdateModel for the contact interfaces: project at the current positions
    fn update_contact(&mut self) {
        if self.sliding.is_empty() && self.node_facet.is_empty() && self.cons.walls.is_empty() {
            return;
        }
        let t0 = Instant::now();
        let x = self.positions();
        for c in &mut self.sliding {
            c.update(&x);
        }
        for c in &mut self.node_facet {
            c.update(&x);
        }
        for w in &mut self.cons.walls {
            w.update(&x);
        }
        self.prof.update_contact += t0.elapsed().as_secs_f64();
    }

    /// contact forces at the current positions (releases points out of contact); also
    /// records each contact surface's total contact force, as FEBio's LoadVector does
    /// (the plotted "contact force" is the last residual evaluation's)
    fn contact_forces(&mut self, x: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut fc = vec![[0.0; 3]; x.len()];
        let mut surf = Vec::new();
        let mut fi = vec![[0.0; 3]; x.len()];
        for c in &mut self.sliding {
            fi.iter_mut().for_each(|v| *v = [0.0; 3]);
            c.add_forces(x, &mut fi);
            for s in [&c.primary, &c.secondary] {
                let mut tot = [0.0; 3];
                for &n in &s.nodes {
                    for i in 0..3 {
                        tot[i] += fi[n][i];
                    }
                }
                surf.push((s.name.clone(), tot));
            }
            for (a, v) in fc.iter_mut().zip(&fi) {
                for i in 0..3 {
                    a[i] += v[i];
                }
            }
        }
        for c in &self.node_facet {
            c.add_forces(&self.m.nodes, x, &mut fc);
        }
        // nonlinear constraints (FESolidSolver2::NonLinearConstraintForces)
        for w in &self.cons.walls {
            w.add_forces(&mut fc);
        }
        for l in &self.cons.linear {
            l.add_forces(&self.m.nodes, x, &mut fc);
        }
        self.surface_forces = surf;
        fc
    }

    /// FESolver::Augment: every interface (all are called); true when all converged
    fn do_augment(&mut self, naug: usize) -> bool {
        let x = self.positions();
        let mut conv = true;
        for c in &mut self.sliding {
            conv = c.augment(naug, &x) && conv;
        }
        for c in &mut self.node_facet {
            conv = c.augment(naug) && conv;
        }
        for w in &mut self.cons.walls {
            conv = w.augment() && conv;
        }
        for l in &mut self.cons.linear {
            conv = l.augment(naug, &self.m.nodes, &x) && conv;
        }
        for c in &mut self.connectors {
            conv = c.augment(naug, &self.rigid) && conv;
        }
        conv
    }

    /// FERigidSolverNew::UpdateRigidBodies: r_t = r_p + Ui + ui, Q = (q(ui) q(Ui)) Q_p with
    /// Cayley-transform rotation increments; prescribed translations du = value - U_p,
    /// prescribed rotations Q = q(rotation vector of the values)
    fn update_rigid_bodies(&mut self, ui: &[f64], t: f64) {
        for (b, lm) in self.rlm.iter().enumerate() {
            let (rp, qp) = self.rprev[b];
            let mut du = [0.0; 3];
            for j in 0..3 {
                let body = &self.rigid.bodies[b];
                if body.presc[j].is_some() {
                    du[j] = body.prescribed(j, &self.lcs, t) - body.up[j];
                } else if lm[j] >= 0 {
                    let n = lm[j] as usize;
                    du[j] = self.ui_step[n] + ui[n];
                }
            }
            if self.rigid.bodies[b].prescribed_rotation() {
                let body = &mut self.rigid.bodies[b];
                body.rt = [rp[0] + du[0], rp[1] + du[1], rp[2] + du[2]];
                let mut v = [0.0; 3];
                for j in 0..3 {
                    v[j] = body.prescribed(3 + j, &self.lcs, t);
                }
                body.set_rotation(Quat::from_rotation_vector(v));
                for j in 0..3 {
                    body.ut[j] = body.up[j] + du[j];
                    body.ut[3 + j] = v[j];
                }
                continue;
            }
            let (mut v_ui, mut v_i) = ([0.0; 3], [0.0; 3]);
            for j in 0..3 {
                if lm[3 + j] >= 0 {
                    let n = lm[3 + j] as usize;
                    v_ui[j] = self.ui_step[n];
                    v_i[j] = ui[n];
                }
            }
            let qdu = cayley(v_i).mul(&cayley(v_ui)).unit();
            let body = &mut self.rigid.bodies[b];
            body.rt = [rp[0] + du[0], rp[1] + du[1], rp[2] + du[2]];
            for j in 0..3 {
                body.ut[j] = body.up[j] + du[j];
            }
            body.set_rotation(qdu.mul(&qp).unit());
        }
    }

    /// FEBiphasicSolver::GetDisplacementData followed by a dot product: the nodal
    /// displacement dofs of every node (rigid nodes: their body's translation equations)
    fn disp_norm(&self, v: &[f64]) -> f64 {
        let mut s = 0.0;
        for (a, id) in self.id.iter().enumerate() {
            for d in 0..3 {
                let n = match self.rigid.node_body[a] {
                    Some(b) if self.rlm[b][d] < -1 => -self.rlm[b][d] - 2,
                    Some(b) => self.rlm[b][d],
                    None if id[d] < -1 => -id[d] - 2,
                    None => id[d],
                };
                if n >= 0 {
                    let x = v[n as usize];
                    s += x * x;
                }
            }
        }
        s
    }

    /// converged step: Ut += Ui (FESolidSolver2::UpdateIncrements with emap true). Rigid
    /// rotations compose the Cayley step increment with the exponential-map total, so the
    /// total rotation entries hold the rotation vector (as in FEBio's `solution_norm`)
    fn update_total(&mut self) {
        let mut rot = vec![false; self.neq];
        for lm in &self.rlm {
            if lm[3..].iter().all(|&n| n < 0) {
                continue;
            }
            let (mut v_t, mut v_i) = ([0.0; 3], [0.0; 3]);
            for j in 0..3 {
                if lm[3 + j] >= 0 {
                    let n = lm[3 + j] as usize;
                    v_t[j] = self.ut[n];
                    v_i[j] = self.ui_step[n];
                    rot[n] = true;
                }
            }
            let q = cayley(v_i).mul(&Quat::from_rotation_vector(v_t)).unit();
            // quatd::GetVector() * GetAngle()
            let mut r = [q.x, q.y, q.z];
            let sha = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
            if sha != 0.0 {
                for c in r.iter_mut() {
                    *c /= sha;
                }
            }
            let angle = sha.atan2(q.w) * 2.0;
            for j in 0..3 {
                if lm[3 + j] >= 0 {
                    self.ut[lm[3 + j] as usize] = r[j] * angle;
                }
            }
        }
        for i in 0..self.neq {
            if !rot[i] {
                self.ut[i] += self.ui_step[i];
            }
        }
    }

    /// FERigidSolverNew::UpdateIncrements (emap false): Ui += ui, rotations composed with
    /// Cayley transforms
    fn update_increments(&mut self, ui: &[f64]) {
        let mut rot = vec![false; self.neq];
        for lm in &self.rlm {
            let (mut v_ui, mut v_i) = ([0.0; 3], [0.0; 3]);
            for j in 0..3 {
                if lm[3 + j] >= 0 {
                    let n = lm[3 + j] as usize;
                    v_ui[j] = self.ui_step[n];
                    v_i[j] = ui[n];
                    rot[n] = true;
                }
            }
            if lm[3..].iter().all(|&n| n < 0) {
                continue;
            }
            let q = cayley(v_i).mul(&cayley(v_ui)).unit();
            let v = cayley_vector(&q);
            for j in 0..3 {
                if lm[3 + j] >= 0 {
                    self.ui_step[lm[3 + j] as usize] = v[j];
                }
            }
        }
        for i in 0..self.neq {
            if !rot[i] {
                self.ui_step[i] += ui[i];
            }
        }
    }

    /// add a nodal force to the residual (FEResidualVector::Assemble): rigid nodes load
    /// their body with the force and its moment about the current center of mass
    fn add_nodal_force(&self, r: &mut [f64], a: usize, f: [f64; 3], x: &[f64; 3]) {
        match self.rigid.node_body[a] {
            None => {
                for i in 0..3 {
                    let n = self.id[a][i];
                    if n >= 0 {
                        r[n as usize] += f[i];
                    }
                }
            }
            Some(b) => {
                let rt = self.rigid.bodies[b].rt;
                let arm = [x[0] - rt[0], x[1] - rt[1], x[2] - rt[2]];
                let m = [
                    arm[1] * f[2] - arm[2] * f[1],
                    arm[2] * f[0] - arm[0] * f[2],
                    arm[0] * f[1] - arm[1] * f[0],
                ];
                let lm = &self.rlm[b];
                for i in 0..3 {
                    if lm[i] >= 0 {
                        r[lm[i] as usize] += f[i];
                    }
                    if lm[3 + i] >= 0 {
                        r[lm[3 + i] as usize] += m[i];
                    }
                }
            }
        }
    }

    /// FESolidSolver2::Residual's reaction forces from the assembled internal forces gint
    /// (elements and springs), contact forces fc and surface loads fp at positions x
    fn reactions(
        &self,
        x: &[[f64; 3]],
        gint: &[[f64; 3]],
        fc: &[[f64; 3]],
        fp: &[[f64; 3]],
    ) -> Reactions {
        let nb = self.rigid.bodies.len();
        let mut body_int = vec![[0.0; 3]; nb];
        let mut rf = vec![[0.0; 3]; nb];
        let mut rm = vec![[0.0; 3]; nb];
        for a in 0..x.len() {
            if let Some(b) = self.rigid.node_body[a] {
                let g = [
                    gint[a][0] + fc[a][0] + fp[a][0],
                    gint[a][1] + fc[a][1] + fp[a][1],
                    gint[a][2] + fc[a][2] + fp[a][2],
                ];
                let rt = self.rigid.bodies[b].rt;
                let arm = [x[a][0] - rt[0], x[a][1] - rt[1], x[a][2] - rt[2]];
                let m = [
                    arm[1] * g[2] - arm[2] * g[1],
                    arm[2] * g[0] - arm[0] * g[2],
                    arm[0] * g[1] - arm[1] * g[0],
                ];
                for i in 0..3 {
                    rf[b][i] -= g[i];
                    rm[b][i] -= m[i];
                    body_int[b][i] += gint[a][i];
                }
            }
        }
        let node = (0..x.len())
            .map(|a| {
                let mut v = [0.0; 3];
                for d in 0..3 {
                    v[d] = match self.rigid.node_body[a] {
                        // FEBio: free dofs hold the internal force only, prescribed dofs
                        // every assembled force (internal and external)
                        None if self.id[a][d] >= 0 => gint[a][d],
                        None if self.id[a][d] < -1 => gint[a][d] + fc[a][d] + fp[a][d],
                        None => 0.0,
                        Some(b) if self.rlm[b][d] >= 0 => body_int[b][d],
                        Some(_) => 0.0,
                    };
                }
                v
            })
            .collect();
        Reactions {
            node,
            rigid_force: rf,
            rigid_moment: rm,
        }
    }

    /// element averages over the integration points of the Cauchy stress (xx, yy, zz, xy,
    /// yz, xz) and of J = det F, for the elements of model element block `mb`; None for a
    /// block that is not deformable solid (rigid, discrete)
    pub fn element_averages(&self, mb: usize) -> Option<Vec<([f64; 6], f64)>> {
        let b = &self.blocks[self.block_of.get(mb).copied().flatten()?];
        let x = self.positions();
        let ng = b.tr.gauss_points();
        let out = self.pool.install(|| {
            b.elems
                .par_iter()
                .zip(&b.g0)
                .enumerate()
                .map(|(e, ((conn, q, r0), g0))| {
                    let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
                    let tf = three_field_pressure(b, e, &xt);
                    let mut gr = [[0.0; 3]; MAXN];
                    let mut s = [0.0; 6];
                    let mut j = 0.0;
                    for g in 0..ng {
                        let (f, _) = kinematics(&b.tr, g0, &xt, g, &mut gr);
                        let sg = point_stress(b, &f, &b.point(e, g, q, r0[g]), tf);
                        s[0] += sg[0][0];
                        s[1] += sg[1][1];
                        s[2] += sg[2][2];
                        s[3] += sg[0][1];
                        s[4] += sg[1][2];
                        s[5] += sg[0][2];
                        j += det3(&f);
                    }
                    for v in &mut s {
                        *v /= ng as f64;
                    }
                    (s, j / ng as f64)
                })
                .collect()
        });
        Some(out)
    }

    /// Newmark kinematics of the rigid bodies after a converged step of size dt
    fn rigid_newmark(&mut self, dt: f64) {
        let (beta, gamma) = (0.25, 0.5);
        let a = 1.0 / (beta * dt);
        let b = a / dt;
        let c = 1.0 - 0.5 / beta;
        self.rkin
            .resize(self.rigid.bodies.len(), RigidKinematics::default());
        for (k, rb) in self.rigid.bodies.iter().enumerate() {
            let p = self.rkin[k];
            let (rp, qp) = self.rprev[k];
            let mut n = RigidKinematics::default();
            for i in 0..3 {
                n.a[i] = (rb.rt[i] - rp[i]) * b - p.v[i] * a + p.a[i] * c;
                n.v[i] = p.v[i] + (p.a[i] * (1.0 - gamma) + n.a[i] * gamma) * dt;
            }
            let nq = qp.x * qp.x + qp.y * qp.y + qp.z * qp.z + qp.w * qp.w;
            let qpi = Quat {
                x: -qp.x / nq,
                y: -qp.y / nq,
                z: -qp.z / nq,
                w: qp.w / nq,
            };
            let q = rb.q.mul(&qpi).unit();
            let vq = cayley_vector(&q);
            for i in 0..3 {
                n.w[i] = vq[i] * (a * gamma) - p.w[i]
                    + (p.w[i] + p.al[i] * dt / 2.0) * (2.0 - gamma / beta);
                n.al[i] = vq[i] * b - p.w[i] * a + p.al[i] * c;
            }
            // quatd::RotateVector (no-op for the identity)
            if q.w != 0.0 && (q.x, q.y, q.z) != (0.0, 0.0, 0.0) {
                n.w = q.rotate(&n.w);
                n.al = q.rotate(&n.al);
            }
            self.rkin[k] = n;
        }
    }

    /// write the plot / log state of the current solution (step: converged steps so far)
    fn write_output(&mut self, step: usize) -> Result<(), String> {
        if let Some(mut o) = self.output.take() {
            let r = o.write_state(self, step);
            self.output = Some(o);
            r?;
        }
        Ok(())
    }

    /// residual R = f_ext - f_int at the current state (free equations), checking for
    /// inverted elements
    fn residual(&mut self, t: f64) -> Result<Vec<f64>, StepError> {
        self.nrhs += 1;
        for b in &mut self.blocks {
            b.time = t;
        }
        let t0 = Instant::now();
        let x = self.positions();
        let mut r = vec![0.0; self.neq];
        // internal forces per node as assembled (-f_int), for the reaction forces
        let track = self.track_reactions;
        let mut gint = if track {
            vec![[0.0; 3]; x.len()]
        } else {
            Vec::new()
        };
        for b in &self.blocks {
            let xr = &x;
            let fes: Vec<Vec<[f64; 3]>> = self.pool.install(|| {
                (0..b.elems.len())
                    .into_par_iter()
                    .map(|e| element_forces(b, e, xr))
                    .collect::<Result<_, _>>()
            })?;
            let tsc = Instant::now();
            for ((conn, _, _), fe) in b.elems.iter().zip(&fes) {
                for (a, &na) in conn.iter().enumerate() {
                    self.add_nodal_force(&mut r, na, [-fe[a][0], -fe[a][1], -fe[a][2]], &x[na]);
                }
            }
            if track {
                for ((conn, _, _), fe) in b.elems.iter().zip(&fes) {
                    for (a, &na) in conn.iter().enumerate() {
                        for i in 0..3 {
                            gint[na][i] -= fe[a][i];
                        }
                    }
                }
            }
            self.prof.res_scatter += tsc.elapsed().as_secs_f64();
        }
        let t1 = Instant::now();
        self.prof.res_elems += (t1 - t0).as_secs_f64();
        // FESolidSolver2::Residual: the internal forces, kept for logSolve once a time
        // step has completed
        let fint = (self.ctrl.log_solve && !self.steps.is_empty()).then(|| r.clone());
        let mut fs = vec![[0.0; 3]; x.len()];
        self.springs.internal_forces(&self.m.nodes, &x, &mut fs);
        let fc = self.contact_forces(&x);
        let t2 = Instant::now();
        self.prof.res_contact += (t2 - t1).as_secs_f64();
        for a in 0..x.len() {
            if fc[a] != [0.0; 3] {
                self.add_nodal_force(&mut r, a, fc[a], &x[a]);
            }
        }
        let mut fp = vec![[0.0; 3]; x.len()];
        for (l, _) in &self.loads {
            l.add_forces(&self.lcs, t, &self.m.nodes, &x, &mut fp)
                .map_err(StepError::Linear)?;
        }
        for a in 0..x.len() {
            let f = [
                fp[a][0] - fs[a][0],
                fp[a][1] - fs[a][1],
                fp[a][2] - fs[a][2],
            ];
            if f != [0.0; 3] {
                self.add_nodal_force(&mut r, a, f, &x[a]);
            }
        }
        // rigid connectors (FERigidConnector::LoadVector)
        for c in &self.connectors {
            let fe = c.forces(&self.rigid);
            for (j, &l) in self.rlm[c.a].iter().chain(&self.rlm[c.b]).enumerate() {
                if l >= 0 {
                    r[l as usize] += fe[j];
                }
            }
        }
        // rigid body forces and moments (FERigidBodyForce/Moment, load type LOAD)
        for (b, body) in self.rigid.bodies.iter().enumerate() {
            let fa = body.applied(&self.lcs, t).map_err(StepError::Linear)?;
            for j in 0..6 {
                if self.rlm[b][j] >= 0 {
                    r[self.rlm[b][j] as usize] += fa[j];
                }
            }
        }
        if track {
            for a in 0..x.len() {
                for i in 0..3 {
                    gint[a][i] -= fs[a][i];
                }
            }
            let mut react = self.reactions(&x, &gint, &fc, &fp);
            // the connectors' forces on their bodies (FERigidConnector::LoadVector)
            for c in &self.connectors {
                let fe = c.reaction(&self.rigid);
                for (k, b) in [c.a, c.b].into_iter().enumerate() {
                    for i in 0..3 {
                        react.rigid_force[b][i] -= fe[6 * k + i];
                        react.rigid_moment[b][i] -= fe[6 * k + 3 + i];
                    }
                }
            }
            self.react = Some(react);
        }
        if let Some(fi) = fint {
            // R_i <- -Fint_i ln((Fint_i - R_i) / Fint_i) where that is defined
            const TOL: f64 = 1e-8;
            let mut used = false;
            for (ri, &f) in r.iter_mut().zip(&fi) {
                if (*ri - f).abs() > TOL && f.abs() > TOL && (f - *ri) / f > 0.0 {
                    *ri = -f * ((f - *ri) / f).ln();
                    used = true;
                }
            }
            if used && self.logging() {
                self.note("Log method used\n");
            }
        }
        self.prof.res_other += t2.elapsed().as_secs_f64();
        if r.iter().any(|v| v.is_nan()) {
            return Err(StepError::NaN);
        }
        Ok(r)
    }

    /// assemble an element matrix with equations lm (FELinearSystem::Assemble); prescribed
    /// columns go to fd with the prescribed increments ui
    fn assemble(&self, p: &mut Part, lm: &[i64], ke: &[Vec<f64>], ui: &[f64]) {
        let n = lm.len();
        for i in 0..n {
            let ii = lm[i];
            if ii < 0 {
                continue;
            }
            for j in 0..n {
                let jj = lm[j];
                if jj >= 0 {
                    if self.ctrl.symmetric && ii < jj {
                        continue;
                    }
                    self.add_at(p, ii as usize, jj as usize, ke[i][j]);
                }
            }
        }
        for j in 0..n {
            let jj = -lm[j] - 2;
            if jj >= 0 {
                for i in 0..n {
                    if lm[i] >= 0 {
                        Self::fd_sub(p, lm[i] as usize, ke[i][j] * ui[jj as usize]);
                    }
                }
                self.set_at(p, jj as usize, jj as usize, 1.0);
            }
        }
    }

    /// assemble the stiffness ke of an element with nodes `nodes` (FESolidLinearSystem::
    /// Assemble): deformable dofs directly, rigid nodes through their body
    /// (FERigidSolver::RigidStiffnessSolid)
    fn assemble_nodes(
        &self,
        p: &mut Part,
        nodes: &[usize],
        ke: &[Vec<f64>],
        ui: &[f64],
        x: &[[f64; 3]],
    ) {
        let lm = self.eqs(nodes);
        self.assemble(p, &lm, ke, ui);
        if nodes.iter().all(|&a| self.rigid.node_body[a].is_none()) {
            return;
        }
        let sym = self.ctrl.symmetric;
        // FEBio's symmetric add keeps the entry with i <= j (stored transposed)
        // prescribed rigid columns go to the right-hand side (RigidStiffnessSolid)
        let add = |p: &mut Part, i: i64, j: i64, v: f64| {
            if i >= 0 && j < -1 {
                Self::fd_sub(p, i as usize, v * ui[(-j - 2) as usize]);
            }
            if i >= 0 && j >= 0 {
                if sym {
                    if i > j {
                        return;
                    }
                    self.add_at(p, j as usize, i as usize, v);
                } else {
                    self.add_at(p, i as usize, j as usize, v);
                }
            }
        };
        let skew = |z: [f64; 3]| -> [[f64; 3]; 3] {
            [[0.0, -z[2], z[1]], [z[2], 0.0, -z[0]], [-z[1], z[0], 0.0]]
        };
        let mm = |a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]| -> [[f64; 3]; 3] {
            let mut c = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        c[i][j] += a[i][k] * b[k][j];
                    }
                }
            }
            c
        };
        let n = nodes.len();
        let arm = |a: usize, b: usize| -> [f64; 3] {
            let rt = self.rigid.bodies[b].rt;
            [x[a][0] - rt[0], x[a][1] - rt[1], x[a][2] - rt[2]]
        };
        for j in 0..n {
            let bj = self.rigid.node_body[nodes[j]];
            for i in 0..n {
                let bi = self.rigid.node_body[nodes[i]];
                if bi.is_none() && bj.is_none() {
                    continue;
                }
                let mut k = [[0.0; 3]; 3];
                for r in 0..3 {
                    for c in 0..3 {
                        k[r][c] = ke[3 * i + r][3 * j + c];
                    }
                }
                match (bi, bj) {
                    (Some(bi), Some(bj)) => {
                        let zj = skew(arm(nodes[j], bj));
                        let zi = skew(arm(nodes[i], bi));
                        let krq = mm(&k, &zj);
                        let kqr = mm(&zi, &k);
                        let kqq = mm(&kqr, &zj);
                        let (lmi, lmj) = (self.rlm[bi], self.rlm[bj]);
                        for r in 0..3 {
                            for c in 0..3 {
                                add(p, lmi[r], lmj[c], k[r][c]);
                                add(p, lmi[r], lmj[3 + c], -krq[r][c]);
                                add(p, lmi[3 + r], lmj[c], kqr[r][c]);
                                add(p, lmi[3 + r], lmj[3 + c], -kqq[r][c]);
                            }
                        }
                    }
                    (None, Some(bj)) => {
                        // deformable row, rigid column: K and K (-Zj)
                        let zj = skew(arm(nodes[j], bj));
                        let krq = mm(&k, &zj);
                        let lmj = self.rlm[bj];
                        for r in 0..3 {
                            let ii = lm[3 * i + r];
                            for c in 0..3 {
                                add(p, ii, lmj[c], k[r][c]);
                                add(p, ii, lmj[3 + c], -krq[r][c]);
                            }
                        }
                    }
                    (Some(bi), None) => {
                        // rigid row, deformable column: K and Zi K; prescribed columns
                        // go to the right-hand side
                        let zi = skew(arm(nodes[i], bi));
                        let kqr = mm(&zi, &k);
                        let lmi = self.rlm[bi];
                        for c in 0..3 {
                            let jj = lm[3 * j + c];
                            for r in 0..3 {
                                if jj >= 0 {
                                    add(p, lmi[r], jj, k[r][c]);
                                    add(p, lmi[3 + r], jj, kqr[r][c]);
                                } else if jj < -1 {
                                    let u = ui[(-jj - 2) as usize];
                                    if lmi[r] >= 0 {
                                        Self::fd_sub(p, lmi[r] as usize, k[r][c] * u);
                                    }
                                    if lmi[3 + r] >= 0 {
                                        Self::fd_sub(p, lmi[3 + r] as usize, kqr[r][c] * u);
                                    }
                                }
                            }
                        }
                    }
                    (None, None) => {}
                }
            }
        }
    }

    /// FENewtonSolver::ReformStiffness: assemble and factor the stiffness; fd collects the
    /// prescribed-dof columns times ui
    fn reform(&mut self, ui: &[f64], t: f64) -> Result<(), StepError> {
        if self.nref >= self.ctrl.max_refs {
            return Err(StepError::MaxReformations);
        }
        for b in &mut self.blocks {
            b.time = t;
        }
        let t0 = Instant::now();
        let x = self.positions();
        let mut cms: Vec<ContactMatrix> = Vec::new();
        for c in &mut self.sliding {
            cms.extend(c.stiffness(&x));
        }
        for c in &self.node_facet {
            cms.extend(c.stiffness(&self.m.nodes, &x));
        }
        for w in &self.cons.walls {
            cms.extend(w.stiffness());
        }
        for l in &self.cons.linear {
            cms.extend(l.stiffness());
        }
        let mut grow = false;
        for (nodes, _) in &cms {
            let lm = self.coupled_eqs(nodes);
            if !self.has_entries(&lm) {
                self.extra.push(lm);
                grow = true;
            }
        }
        if grow {
            self.build_pattern().map_err(StepError::Linear)?;
        }
        let t1 = Instant::now();
        self.prof.ref_contact += (t1 - t0).as_secs_f64();
        let mut vals = vec![0.0; self.idx.len()];
        let mut fd = vec![0.0; self.neq];
        {
            // element matrices are computed in parallel, chunk by chunk, and assembled in
            // element order by threads that own disjoint column ranges
            const CHUNK: usize = 1024;
            let sym = self.ctrl.symmetric;
            let xr = &x;
            let mut parts = self.parts(&mut vals, &mut fd, self.nthreads);
            let (mut tcomp, mut tscat) = (0.0, 0.0);
            for (b, bc) in self.blocks.iter().zip(&self.ecache) {
                let ne = b.elems.len();
                for c0 in (0..ne).step_by(CHUNK) {
                    let c1 = (c0 + CHUNK).min(ne);
                    let tc = Instant::now();
                    let kes: Vec<Vec<f64>> = self.pool.install(|| {
                        (c0..c1)
                            .into_par_iter()
                            .map(|e| element_stiffness(b, e, xr))
                            .collect()
                    });
                    let ts = Instant::now();
                    let me = &*self;
                    self.pool.install(|| {
                        parts.par_iter_mut().for_each(|p| {
                            let len = p.vals.len();
                            for (e, ke) in (c0..c1).zip(&kes) {
                                let pc = &bc[e];
                                if pc.is_empty() {
                                    let m = (ke.len() as f64).sqrt() as usize;
                                    let rows: Vec<Vec<f64>> =
                                        ke.chunks(m).map(|r| r.to_vec()).collect();
                                    me.assemble_nodes(p, &b.elems[e].0, &rows, ui, xr);
                                    continue;
                                }
                                if sym {
                                    let n = ke.len().isqrt();
                                    let mut k = 0;
                                    for i in 0..n {
                                        for j in i..n {
                                            let q = pc[k];
                                            k += 1;
                                            if q == NO_POS {
                                                continue;
                                            }
                                            let rel =
                                                ((q & !FROM_LOWER) as usize).wrapping_sub(p.off);
                                            if rel < len {
                                                p.vals[rel] += if q & FROM_LOWER != 0 {
                                                    ke[j * n + i]
                                                } else {
                                                    ke[i * n + j]
                                                };
                                            }
                                        }
                                    }
                                    continue;
                                }
                                for (&q, &v) in pc.iter().zip(ke) {
                                    if q != NO_POS {
                                        let rel = (q as usize).wrapping_sub(p.off);
                                        if rel < len {
                                            p.vals[rel] += v;
                                        }
                                    }
                                }
                            }
                        })
                    });
                    tcomp += (ts - tc).as_secs_f64();
                    tscat += ts.elapsed().as_secs_f64();
                }
            }
            self.prof.ref_elem_compute += tcomp;
            self.prof.ref_elem_scatter += tscat;
        }
        let t2 = Instant::now();
        self.prof.ref_elems += (t2 - t1).as_secs_f64();
        let mut whole = self.whole(&mut vals, &mut fd);
        // springs: [A -A; -A A]
        for &(a, b, k) in &self.springs.springs {
            let dx0 = [
                self.m.nodes[b][0] - self.m.nodes[a][0],
                self.m.nodes[b][1] - self.m.nodes[a][1],
                self.m.nodes[b][2] - self.m.nodes[a][2],
            ];
            let dx = [x[b][0] - x[a][0], x[b][1] - x[a][1], x[b][2] - x[a][2]];
            let am = self.springs.materials[k].stiffness(&dx0, &dx);
            let mut ke = vec![vec![0.0; 6]; 6];
            for i in 0..3 {
                for j in 0..3 {
                    ke[i][j] = am[i][j];
                    ke[i][3 + j] = -am[i][j];
                    ke[3 + i][j] = -am[i][j];
                    ke[3 + i][3 + j] = am[i][j];
                }
            }
            self.assemble_nodes(&mut whole, &[a, b], &ke, ui, &x);
        }
        // pressure loads
        for (l, trs) in &self.loads {
            if l.linear {
                continue;
            }
            let p = l.pressure(&self.lcs, t).map_err(StepError::Linear)?;
            for ((_, f), tr) in l.facets.iter().zip(trs) {
                let xe: Vec<[f64; 3]> = f.iter().map(|&a| x[a]).collect();
                let kb = pressure_stiffness(tr, &xe, p, l.symmetric);
                let n = f.len();
                let mut ke = vec![vec![0.0; 3 * n]; 3 * n];
                for i in 0..n {
                    for j in 0..n {
                        for r in 0..3 {
                            for c in 0..3 {
                                ke[3 * i + r][3 * j + c] = kb[i][j][r][c];
                            }
                        }
                    }
                }
                self.assemble_nodes(&mut whole, f, &ke, ui, &x);
            }
        }
        // unit diagonals of prescribed rigid dofs (FERigidSolver::StiffnessMatrix)
        for lm in &self.rlm {
            for &l in lm {
                if l < -1 {
                    let i = (-l - 2) as usize;
                    self.set_at(&mut whole, i, i, 1.0);
                }
            }
        }
        for (nodes, ke) in &cms {
            self.assemble_nodes(&mut whole, nodes, ke, ui, &x);
        }
        for c in &self.connectors {
            let lm = [self.rlm[c.a].as_slice(), self.rlm[c.b].as_slice()].concat();
            self.assemble(&mut whole, &lm, &c.stiffness(&self.rigid), ui);
        }
        let t3 = Instant::now();
        self.prof.ref_other += (t3 - t2).as_secs_f64();
        self.lin.factor_vec(vals).map_err(StepError::Linear)?;
        self.prof.factor += t3.elapsed().as_secs_f64();
        self.fd = fd;
        self.nref += 1;
        self.ntotref += 1;
        self.nups = 0;
        Ok(())
    }

    /// BFGSSolver::SolveEquations
    fn bfgs_solve(&mut self, b: &[f64]) -> Result<Vec<f64>, StepError> {
        let t0 = Instant::now();
        let r = self.bfgs_solve_inner(b);
        self.prof.solve += t0.elapsed().as_secs_f64();
        r
    }

    fn bfgs_solve_inner(&mut self, b: &[f64]) -> Result<Vec<f64>, StepError> {
        if self.qn() == QnMethod::Broyden {
            return self.broyden_solve(b);
        }
        let mut tmp = b.to_vec();
        let bufsize = self.ctrl.bufsize();
        let nups = self.nups.min(bufsize);
        let n0 = if self.nups > bufsize && self.ctrl.cycle_buffer {
            self.nups % bufsize
        } else {
            0
        };
        for i in (0..nups).rev() {
            let n = (n0 + i) % bufsize;
            let wr = dot(&self.w[n], &tmp);
            for j in 0..tmp.len() {
                tmp[j] += self.v[n][j] * wr;
            }
        }
        let mut x = vec![0.0; tmp.len()];
        self.lin.solve(&mut x, &tmp).map_err(StepError::Linear)?;
        for i in 0..nups {
            let n = (n0 + i) % bufsize;
            let vr = dot(&self.v[n], &x);
            for j in 0..x.len() {
                x[j] += self.w[n][j] * vr;
            }
        }
        if x.iter().any(|v| v.is_nan()) {
            return Err(StepError::NaN);
        }
        Ok(x)
    }

    /// the quasi-Newton method in use (FEBiphasicSolver defaults to Broyden)
    fn qn(&self) -> QnMethod {
        self.ctrl.qn.unwrap_or(if self.biphasic {
            QnMethod::Broyden
        } else {
            QnMethod::Bfgs
        })
    }

    /// BFGSSolver::Update; false when the stiffness must be reformed
    fn bfgs_update(
        &mut self,
        s: f64,
        ui: &[f64],
        r0: &[f64],
        r1: &[f64],
    ) -> Result<bool, StepError> {
        let maxups = self.ctrl.max_ups;
        if self.qn() == QnMethod::FullNewton || maxups == 0 || self.nups >= maxups - 1 {
            return Ok(false);
        }
        if self.qn() == QnMethod::Broyden {
            return self.broyden_update(s, ui, r1).map(|()| true);
        }
        let n = ui.len();
        let d: Vec<f64> = ui.iter().map(|v| s * v).collect();
        let g: Vec<f64> = (0..n).map(|i| r0[i] - r1[i]).collect();
        let h: Vec<f64> = r0.iter().map(|v| v * s).collect();
        let dg = dot(&d, &g);
        let dh = dot(&d, &h);
        let dgi = 1.0 / dg;
        let r = dg / dh;
        let c = r.abs().sqrt();
        if c > self.ctrl.cmax {
            return Ok(false);
        }
        let bufsize = self.ctrl.bufsize();
        if self.v.len() != bufsize {
            self.v = vec![vec![0.0; n]; bufsize];
            self.w = vec![vec![0.0; n]; bufsize];
        }
        if self.nups < bufsize || self.ctrl.cycle_buffer {
            let k = self.nups % bufsize;
            for i in 0..n {
                self.v[k][i] = -h[i] * c - g[i];
                self.w[k][i] = d[i] * dgi;
            }
        }
        self.nups += 1;
        Ok(true)
    }

    /// q += rho_n (delta_n . q) (delta_n - r_n) for buffer slots n0, n0+1, ... (count of them)
    fn broyden_apply(&mut self, n0: usize, count: usize) {
        let bufsize = self.ctrl.bufsize();
        for j in 0..count {
            let n = (n0 + j) % bufsize;
            let g = self.rho[n] * dot(&self.w[n], &self.q);
            let (d, r) = (&self.w[n], &self.v[n]);
            for (i, qi) in self.q.iter_mut().enumerate() {
                *qi += g * (d[i] - r[i]);
            }
        }
    }

    /// FEBroydenStrategy::SolveEquations. After an update the solve continues from the
    /// vector the update formed (from the new residual, which is b); after a reformation, a
    /// new time step or an augmentation it starts from b.
    fn broyden_solve(&mut self, b: &[f64]) -> Result<Vec<f64>, StepError> {
        let n = b.len();
        if self.nups == 0 {
            let mut x = vec![0.0; n];
            self.lin.solve(&mut x, b).map_err(StepError::Linear)?;
            self.qn_new = false;
            return Ok(x);
        }
        let bufsize = self.ctrl.bufsize();
        let nups = self.nups.min(bufsize);
        let (n0, n1) = if self.nups > bufsize && self.ctrl.cycle_buffer {
            (self.nups % bufsize, (self.nups - 1) % bufsize)
        } else {
            (0, nups - 1)
        };
        if self.qn_new {
            self.q = vec![0.0; n];
            self.lin.solve(&mut self.q, b).map_err(StepError::Linear)?;
            self.broyden_apply(n0, nups - 1);
            self.qn_new = false;
        }
        let rho = self.rho[n1] * dot(&self.w[n1], &self.q);
        let (d, r) = (&self.w[n1], &self.v[n1]);
        let x: Vec<f64> = (0..n).map(|i| self.q[i] + rho * (d[i] - r[i])).collect();
        if x.iter().any(|v| v.is_nan()) {
            return Err(StepError::NaN);
        }
        Ok(x)
    }

    /// FEBroydenStrategy::Update (after the max_ups check)
    fn broyden_update(&mut self, s: f64, ui: &[f64], r1: &[f64]) -> Result<(), StepError> {
        let n = ui.len();
        let bufsize = self.ctrl.bufsize();
        if self.v.len() != bufsize || self.rho.len() != bufsize {
            self.v = vec![vec![0.0; n]; bufsize];
            self.w = vec![vec![0.0; n]; bufsize];
            self.rho = vec![0.0; bufsize];
        }
        let t0 = Instant::now();
        self.q = vec![0.0; n];
        let solved = self.lin.solve(&mut self.q, r1).map_err(StepError::Linear);
        self.prof.solve += t0.elapsed().as_secs_f64();
        solved?;
        if self.nups < bufsize || self.ctrl.cycle_buffer {
            let full = self.nups >= bufsize;
            let nups = if full { bufsize - 1 } else { self.nups };
            let n0 = if full { (self.nups + 1) % bufsize } else { 0 };
            let n1 = if full { self.nups % bufsize } else { self.nups };
            self.broyden_apply(n0, nups);
            let mut rhoi = 0.0;
            for i in 0..n {
                let ri = self.q[i] - ui[i];
                let di = -s * ui[i];
                self.v[n1][i] = ri;
                self.w[n1][i] = di;
                rhoi += di * ri;
            }
            self.rho[n1] = 1.0 / rhoi;
        }
        self.nups += 1;
        Ok(())
    }

    /// FELineSearch::DoLineSearch; updates the state to ui * s and returns (s, R1)
    fn line_search(
        &mut self,
        ui: &[f64],
        r0: &[f64],
        t: f64,
    ) -> Result<(f64, Vec<f64>), StepError> {
        let c = self.ctrl.clone();
        let scaled = |s: f64| -> Vec<f64> { ui.iter().map(|v| v * s).collect() };
        if c.lstol <= 0.0 {
            self.update_kinematics(ui, t);
            let r1 = self.residual(t)?;
            return Ok((1.0, r1));
        }
        let mut s = 1.0f64;
        let mut smin = s;
        let r0d = dot(ui, r0);
        let mut rmin = r0d.abs();
        let mut n = 0;
        let mut r1;
        let mut ratio;
        loop {
            self.update_kinematics(&scaled(s), t);
            r1 = self.residual(t)?;
            if s < c.lsmin {
                s = 0.5;
                self.update_kinematics(&scaled(s), t);
                r1 = self.residual(t)?;
                break;
            }
            let r1d = dot(ui, &r1);
            if n == 0 || r1d.abs() < rmin {
                smin = s;
                rmin = r1d.abs();
            }
            ratio = if r1d.abs() < 1e-17 {
                0.0
            } else {
                (r1d / r0d).abs()
            };
            if ratio > c.lstol {
                let a = r0d / r1d;
                let aa = 1.0 + a * (s - 1.0);
                let bb = a * (s * s);
                let dd = bb * bb - 4.0 * aa * bb;
                if dd >= 0.0 {
                    s = (bb + dd.sqrt()) / (2.0 * aa);
                    if s < 0.0 {
                        s = (bb - dd.sqrt()) / (2.0 * aa);
                    }
                    if s < 0.0 {
                        s = 0.0;
                    }
                } else {
                    s = 0.5 * bb / aa;
                }
                n += 1;
            }
            if !(ratio > c.lstol && n < c.lsiter) {
                break;
            }
        }
        if n >= c.lsiter {
            s = smin;
            self.update_kinematics(&scaled(s), t);
            r1 = self.residual(t)?;
        }
        Ok((s, r1))
    }

    /// FESolidSolver2::Quasin for the step ending at time t
    fn quasin(&mut self, t: f64) -> Result<(usize, usize, usize), StepError> {
        let c = self.ctrl.clone();
        self.nref = 0;
        self.ntotref = 0;
        self.nrhs = 0;
        self.nups = 0;
        // per-point material state (reactive viscoelastic generations) as converged at the
        // end of the last step (undoes a failed attempt)
        for b in &self.blocks {
            b.mat.rollback_state();
        }
        // PreSolveUpdate of the damage points: Emax = max(Emax, Etrial) at the converged
        // state the step starts from
        if self.blocks.iter().any(|b| b.hist.is_some()) {
            let x = self.positions();
            for b in &mut self.blocks {
                b.commit_history(&x);
            }
        }
        // PrepStep: prescribed increments; rigid bodies start from their current state
        self.ui_step = vec![0.0; self.neq];
        self.rprev = self.rigid.bodies.iter().map(|b| (b.rt, b.q)).collect();
        let mut ui = vec![0.0; self.neq];
        for (a, d, v) in self.prescribed(t) {
            let n = -self.id[a][d] - 2;
            if n >= 0 {
                ui[n as usize] = v - self.u[a][d];
            }
        }
        // prescribed rigid dofs: U_p = U_t, ui = value - U_t (FERigidPrescribedBC::
        // InitTimeStep)
        for (b, lm) in self.rlm.iter().enumerate() {
            let body = &mut self.rigid.bodies[b];
            body.up = body.ut;
            for j in 0..6 {
                if lm[j] < -1 {
                    ui[(-lm[j] - 2) as usize] = body.prescribed(j, &self.lcs, t) - body.ut[j];
                }
            }
        }
        // load-curve driven constraint parameters at the step's time, then PrepStep's
        // UpdateModel and the contact interfaces' PrepStep (friction anchors)
        for w in &mut self.cons.walls {
            w.set_time(&self.lcs, t).map_err(StepError::Linear)?;
        }
        for c in &mut self.connectors {
            c.set_time(&self.lcs, t).map_err(StepError::Linear)?;
        }
        self.update_contact();
        if self.sliding.iter().any(|c| c.friction()) {
            let x = self.positions();
            for c in &mut self.sliding {
                c.prep_step(&x);
            }
        }
        // QNInit
        let mut breform = c.reform_each_time_step || c.max_ups == 0;
        if self.force_reform {
            breform = true;
            self.force_reform = false;
        }
        // PreSolveUpdate
        self.qn_new = true;
        if breform {
            self.reform(&ui, t)?;
        }
        let mut r0 = self.residual(t)?;
        for i in 0..self.neq {
            r0[i] += self.fd[i];
        }
        let (mut norm_ri, mut norm_ei, mut norm_em) = (0.0f64, 0.0f64, 0.0f64);
        // first displacement increment norm: the log's INITIAL displacement norm
        let mut norm_u0 = 0.0f64;
        // the step's first residual norm, raised to the residual of each iterate that does not
        // diverge in energy; kept when divergence resets the reference norms
        let mut norm_r00 = 0.0f64;
        let mut niter = 0;
        let mut naug = 0;
        loop {
            let mut conv = true;
            let uv = self.bfgs_solve(&r0)?;
            let (s, r1) = self.line_search(&uv, &r0, t)?;
            if niter == 0 {
                norm_ri = dot(&r0, &r0).abs();
                norm_ei = dot(&uv, &r0).abs();
                norm_em = norm_ei;
            }
            let us: Vec<f64> = uv.iter().map(|v| v * s).collect();
            let norm_r1 = dot(&r1, &r1);
            let (normu, norm_u, norm_e1) = if self.biphasic {
                for i in 0..self.neq {
                    self.ui_step[i] += us[i];
                }
                (
                    self.disp_norm(&uv) * (s * s),
                    self.disp_norm(&self.ui_step),
                    s * dot(&uv, &r1).abs(),
                )
            } else {
                self.update_increments(&us);
                (
                    dot(&us, &us),
                    dot(&self.ui_step, &self.ui_step),
                    dot(&us, &r1).abs(),
                )
            };
            if norm_r1.is_nan() || normu.is_nan() {
                return Err(StepError::NaN);
            }
            if niter == 0 {
                norm_u0 = normu;
                norm_r00 = norm_ri;
            }
            if c.rtol > 0.0 && norm_r1 > c.rtol * norm_ri {
                conv = false;
            }
            if c.dtol > 0.0 && normu > (c.dtol * c.dtol) * norm_u {
                conv = false;
            }
            if c.etol > 0.0 && norm_e1 > c.etol * norm_ei {
                conv = false;
            }
            if c.lstol > 0.0 && s < c.lsmin {
                conv = false;
            }
            if c.diverge_reform && norm_e1 > norm_em {
                conv = false;
            }
            if !conv && norm_r1 < c.min_residual {
                conv = true;
            }
            if !conv && c.max_residual > 0.0 && norm_r1 >= c.max_residual {
                return Err(StepError::MaxResidual);
            }
            // Divergence resets the reference norms to the diverged state (as FEBio does), so
            // with rtol = 0 a diverged iterate can pass the energy and displacement tests.
            // Never accept a state whose residual is 1e10 times (in norm) the step's first
            // one: fail the step and let the time stepper retry (FEBio usually gets there
            // by a negative Jacobian, depending on round-off).
            if conv && norm_r00 > 0.0 && norm_r1 > DIVERGED_RESIDUAL * norm_r00 {
                return Err(StepError::Diverged);
            }
            // a step can start from a round-off-zero residual (e.g. 1e-68 before contact
            // engages); the reference is the largest residual of an iterate that did not
            // diverge in energy
            if norm_e1 <= norm_em {
                norm_r00 = norm_r00.max(norm_r1);
            }
            if self.logging() {
                let e = |v: f64| fmt_e(v);
                let txt = format!(
                    " {}\n Nonlinear solution status: time= {}\n\tstiffness updates             = {}\n\tright hand side evaluations   = {}\n\tstiffness matrix reformations = {}\n\tstep from line search         = {s:.6}\n\tconvergence norms :     INITIAL         CURRENT         REQUIRED\n\t   residual            {}    {}    {} \n\t   energy              {}    {}    {} \n\t   displacement        {}    {}    {} \n",
                    niter + 1,
                    fmt_g(t, 6),
                    self.nups,
                    self.nrhs,
                    self.nref,
                    e(norm_ri),
                    e(norm_r1),
                    e(c.rtol * norm_ri),
                    e(norm_ei),
                    e(norm_e1),
                    e(c.etol * norm_ei),
                    e(norm_u0),
                    e(normu),
                    e(c.dtol * c.dtol * norm_u),
                );
                self.note(&txt);
            }
            if self.log {
                eprintln!(
                    "  iter {}: s {s:.6} R {norm_r1:.6e}/{norm_ri:.6e} E {norm_e1:.6e}/{norm_ei:.6e} U {normu:.6e}/{norm_u:.6e}",
                    niter + 1
                );
            }
            if conv {
                if self.augment {
                    // FENewtonSolver::DoAugmentations
                    conv = self.do_augment(naug);
                    naug += 1;
                    self.nref = 0;
                    if !conv {
                        self.update_contact();
                        r0 = self.residual(t)?;
                        // PreSolveUpdate
                        self.qn_new = true;
                        // full Newton, or reform_augment: reform after the augmentation
                        if c.max_ups == 0 || c.reform_augment {
                            let zero = vec![0.0; self.neq];
                            self.reform(&zero, t)?;
                        }
                    }
                }
                niter += 1;
                if conv {
                    break;
                }
                continue;
            }
            niter += 1;
            let mut reform = false;
            if s < c.lsmin {
                reform = true;
            } else if norm_e1 > norm_em && c.diverge_reform {
                norm_em = norm_e1;
                norm_ei = norm_e1;
                norm_ri = norm_r1;
                reform = true;
            }
            // QNUpdate
            if !reform && !self.bfgs_update(s, &uv, &r0, &r1)? {
                reform = true;
            }
            if reform {
                let zero = vec![0.0; self.neq];
                self.reform(&zero, t)?;
            }
            r0 = r1;
        }
        self.update_total();
        self.ui_step = vec![0.0; self.neq];
        self.naug = naug;
        Ok((niter, self.ntotref, self.nrhs))
    }
    /// heap bytes held by the solver's large buffers, by part (ROADMAP 6.7): the matrix
    /// pattern, the element-matrix position cache, element data (connectivity, axes,
    /// integration points, reference gradients), quasi-Newton vectors, and the linear
    /// solver's own parts ("lin: matrix", "lin: symbolic", "lin: factor"). The values
    /// array of the stiffness matrix exists only while a reformation runs.
    pub fn memory(&self) -> Vec<(String, usize)> {
        use febio_rs_solver::vec_bytes as vb;
        let ecache = self
            .ecache
            .iter()
            .map(|b| vb(b) + b.iter().map(vb).sum::<usize>())
            .sum();
        let elems = self
            .blocks
            .iter()
            .map(|b| {
                vb(&b.elems)
                    + b.elems.iter().map(|(c, _, x)| vb(c) + vb(x)).sum::<usize>()
                    + vb(&b.g0)
                    + b.g0.iter().map(vb).sum::<usize>()
            })
            .sum();
        let qn = vb(&self.v) + vb(&self.w) + self.v.iter().chain(&self.w).map(vb).sum::<usize>();
        let mut out = vec![
            ("pattern".to_string(), vb(&self.ptr) + vb(&self.idx)),
            ("element positions".to_string(), ecache),
            ("elements".to_string(), elems),
            ("quasi-Newton".to_string(), qn),
        ];
        out.extend(
            self.lin
                .memory()
                .into_iter()
                .map(|(k, v)| (format!("lin: {k}"), v)),
        );
        out
    }

    /// Spine quantities of interest at the current state, as rust/bench/qoi.py defines
    /// them: rotation of every rigid body (degrees, by material id), mean hydrostatic
    /// pressure -tr(sigma)/3 of the elements of every material whose name contains
    /// "nucleus" (element stress = mean over its integration points), and the magnitude
    /// of the total contact force on every contact surface.
    pub fn qoi(&self) -> Qoi {
        let mut q = Qoi::default();
        for b in &self.rigid.bodies {
            let v = (b.q.x * b.q.x + b.q.y * b.q.y + b.q.z * b.q.z).sqrt();
            let id = self.m.materials[b.material].id.unwrap_or(-1);
            q.rom_deg.push((id, 2.0 * v.atan2(b.q.w).to_degrees()));
        }
        let x = self.positions();
        for blk in self.m.blocks.iter().filter(|b| b.kind.is_solid()) {
            let Some(mk) = blk
                .material
                .as_deref()
                .and_then(|s| self.m.material_index(s))
            else {
                continue;
            };
            let name = self.m.materials[mk].name.clone().unwrap_or_default();
            if !name.to_lowercase().contains("nucleus") || self.m.materials[mk].kind == "rigid body"
            {
                continue;
            }
            let mat = from_model(&self.m.materials[mk]).expect("material");
            let tr = ElementTraits::new(&blk.kind);
            let (mut sum, mut n) = (0.0, 0usize);
            for e in 0..blk.len() {
                let conn = blk.element(e);
                let x0: Vec<[f64; 3]> = conn.iter().map(|&a| self.m.nodes[a]).collect();
                let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
                let qcs = mat.local_cs(&x0);
                let mut s = [[0.0; 3]; 3];
                let ng = tr.gauss_points();
                for g in 0..ng {
                    let mut r0 = [0.0; 3];
                    for (a, h) in tr.h[g].iter().enumerate() {
                        for k in 0..3 {
                            r0[k] += h * x0[a][k];
                        }
                    }
                    let f = tr.deformation_gradient(&x0, &xt, g);
                    let sg = mat.stress(
                        &f,
                        &Point {
                            q: qcs,
                            r0,
                            a: [0.0; 3],
                            hist: 0.0,
                            id: 0,
                            t: 0.0,
                        },
                    );
                    for i in 0..3 {
                        for j in 0..3 {
                            s[i][j] += sg[i][j] / ng as f64;
                        }
                    }
                }
                sum += -(s[0][0] + s[1][1] + s[2][2]) / 3.0;
                n += 1;
            }
            let ent = q.idp.iter_mut().find(|(k, _, _)| *k == name);
            match ent {
                Some(e) => {
                    e.1 += sum;
                    e.2 += n;
                }
                None => q.idp.push((name, sum, n)),
            }
        }
        if self.surface_forces.is_empty() {
            // before the first residual evaluation (t = 0): no contact force yet
            for c in &self.sliding {
                q.facet_force.push((c.primary.name.clone(), [0.0; 3]));
                q.facet_force.push((c.secondary.name.clone(), [0.0; 3]));
            }
        } else {
            q.facet_force.extend(self.surface_forces.iter().cloned());
        }
        for c in &self.node_facet {
            let f = c.surface_forces(&self.m.nodes, &x);
            q.facet_force.push((c.primary.name.clone(), f[0]));
            q.facet_force.push((c.secondary.name.clone(), f[1]));
        }
        q
    }

    /// FEAnalysis::Solve: all time steps; Err when a step fails for good
    /// L2 norm of the total solution vector of the converged state (all equations:
    /// free node dofs and rigid-body dofs): FEBio's `solution_norm` model data, which its
    /// test-suite task logs when a model defines no data records
    pub fn solution_norm(&self) -> f64 {
        self.ut.iter().map(|v| v * v).sum::<f64>().sqrt()
    }

    pub fn solve(&mut self) -> Result<(), String> {
        let t0 = Instant::now();
        if self.logging() {
            self.note(&format!(
                "\tNr of equations ........................... : {}\n",
                self.neq
            ));
        }
        let r = self.solve_steps();
        if self.logging() {
            self.note_summary(r.is_ok(), t0.elapsed().as_secs_f64());
        }
        // plot files written in the background are complete when solve returns
        if let Some(o) = self.output.as_mut() {
            if let Err(e) = o.flush_plot() {
                eprintln!("warning: plot file: {e}");
            }
        }
        r
    }

    /// true when an output log file receives FEBio's iteration and step lines
    fn logging(&self) -> bool {
        self.output.as_ref().is_some_and(|o| o.has_log())
    }

    /// append text to the output log file (no-op without one)
    fn note(&mut self, text: &str) {
        if let Some(o) = self.output.as_mut() {
            if let Err(e) = o.log_line(text) {
                eprintln!("warning: log file: {e}");
            }
        }
    }

    /// FEBio's closing blocks: iteration statistics, timings and the termination banner
    fn note_summary(&mut self, ok: bool, elapsed: f64) {
        let n = self.steps.len();
        let it: usize = self.steps.iter().map(|x| x.iterations).sum();
        let rhs: usize = self.steps.iter().map(|x| x.rhs_evaluations).sum();
        let rf: usize = self.steps.iter().map(|x| x.reformations).sum();
        let p = &self.prof;
        let hms = |t: f64| {
            let s = t as u64;
            format!(
                "{}:{:02}:{:02} ({} sec)",
                s / 3600,
                s / 60 % 60,
                s % 60,
                fmt_g(t, 6)
            )
        };
        let mut t = String::new();
        t.push_str("\n\n N O N L I N E A R   I T E R A T I O N   I N F O R M A T I O N\n\n");
        t.push_str(&format!(
            "\tNumber of time steps completed .................... : {n}\n\n"
        ));
        t.push_str(&format!(
            "\tTotal number of equilibrium iterations ............ : {it}\n\n"
        ));
        if n > 0 {
            t.push_str(&format!(
                "\tAverage number of equilibrium iterations .......... : {}\n\n",
                fmt_g(it as f64 / n as f64, 6)
            ));
        }
        t.push_str(&format!(
            "\tTotal number of right hand evaluations ............ : {rhs}\n\n"
        ));
        t.push_str(&format!(
            "\tTotal number of stiffness reformations ............ : {rf}\n\n"
        ));
        t.push_str("\n T I M I N G   I N F O R M A T I O N\n\n");
        let rows = [
            (
                "reforming stiffness ..........",
                p.ref_elems + p.ref_contact + p.ref_other,
            ),
            (
                "evaluating residual ..........",
                p.res_elems + p.res_contact + p.res_other,
            ),
            ("model update .................", p.update_contact),
            ("time in linear solver ........", p.factor + p.solve),
        ];
        for (label, v) in rows {
            t.push_str(&format!("\t   {label} : {}\n\n", hms(v)));
        }
        t.push_str(&format!(
            "\tTotal elapsed time .............. : {}\n\n",
            hms(elapsed)
        ));
        t.push_str(if ok {
            "\n N O R M A L   T E R M I N A T I O N\n"
        } else {
            "\n E R R O R   T E R M I N A T I O N\n"
        });
        self.note(&t);
    }

    fn solve_steps(&mut self) -> Result<(), String> {
        let c = self.ctrl.clone();
        let tend = c.time_steps as f64 * c.step_size;
        let eps = tend * 1e-12;
        let mut dt = c.step_size;
        // relative prescribed BCs: values at activation
        let u0 = self.u.clone();
        for b in &mut self.bcs {
            if let Bc::Prescribed {
                nodes, dof, rval, ..
            } = b
            {
                for (i, &a) in nodes.iter().enumerate() {
                    rval[i] = u0[a][*dof];
                }
            }
        }
        let mut ts = c
            .stepper
            .clone()
            .map(|p| StepperState::new(p, dt, &self.lcs));
        if let Some(st) = ts.as_mut() {
            dt = st.auto_time_step(0, self.time, dt, tend, &self.lcs);
        }
        self.track_reactions |= self.output.as_ref().is_some_and(|o| o.needs_reactions());
        self.write_output(self.steps.len())?;
        let mut retries = 0usize;
        while tend - self.time > eps {
            let saved = (
                self.u.clone(),
                self.ut.clone(),
                self.time,
                self.rigid.bodies.clone(),
                self.sliding.clone(),
                self.node_facet.clone(),
                // FEBio's shallow restart snapshot restores rigid walls but not the
                // multipliers of linear constraint sets (serialized only when deep)
                self.cons.walls.clone(),
                self.connectors.clone(),
            );
            let new_time = self.time + dt;
            self.time = if new_time > tend { tend } else { new_time };
            let t = self.time;
            if self.logging() {
                self.note(&format!(
                    "\n===== beginning time step {} : {} =====\n",
                    self.steps.len() + 1,
                    fmt_g(t, 6)
                ));
            }
            match self.quasin(t) {
                Ok((niter, nref, nrhs)) => {
                    for b in &self.blocks {
                        b.mat.commit_state();
                    }
                    self.rigid_newmark(t - saved.2);
                    self.steps.push(StepInfo {
                        time: t,
                        iterations: niter,
                        reformations: nref,
                        rhs_evaluations: nrhs,
                        augmentations: self.naug,
                        retries,
                    });
                    if self.log {
                        eprintln!(
                            "converged at time {t} ({niter} iterations, {nref} reformations)"
                        );
                    }
                    if self.logging() {
                        self.note(&format!(
                            "\nconvergence summary\n    number of iterations   : {niter}\n    number of reformations : {nref}\n\n------- converged at time : {}\n",
                            fmt_g(t, 6)
                        ));
                    }
                    retries = 0;
                    let last = tend - self.time <= eps;
                    let must = ts.as_ref().is_some_and(|st| st.nmust >= 0);
                    if let Some(o) = self.output.as_mut() {
                        o.set_flags(last, must);
                    }
                    self.write_output(self.steps.len())?;
                    if let Some(st) = ts.as_mut() {
                        st.retries = 0;
                        if self.time + eps < tend {
                            dt = st.auto_time_step(niter, self.time, dt, tend, &self.lcs);
                        }
                    }
                }
                Err(e) => {
                    if self.log {
                        eprintln!("failed to converge at time {t}: {e:?}");
                    }
                    if self.logging() {
                        self.note(&format!(
                            "\n\n------- failed to converge at time : {}\n",
                            fmt_g(t, 6)
                        ));
                    }
                    match ts.as_mut() {
                        Some(st) if st.retries < st.p.max_retries => {
                            (
                                self.u,
                                self.ut,
                                self.time,
                                self.rigid.bodies,
                                self.sliding,
                                self.node_facet,
                                self.cons.walls,
                                self.connectors,
                            ) = saved;
                            dt = st.retry(dt);
                            retries += 1;
                            if self.logging() {
                                let k = st.retries;
                                let mx = st.p.max_retries;
                                self.note(&format!(
                                    "\nRetrying time step. Retry attempt {k} of max {mx}\n\n\nAUTO STEPPER: retry step, dt = {}\n",
                                    fmt_g(dt, 6)
                                ));
                            }
                            self.force_reform = true;
                            self.v.clear();
                            self.w.clear();
                            self.rho.clear();
                        }
                        _ => return Err(format!("failed to converge at time {t}: {e:?}")),
                    }
                }
            }
        }
        Ok(())
    }
}

/// FETimeStepController state.
struct StepperState {
    p: TimeStepper,
    retries: usize,
    ddt: f64,
    dtp: f64,
    must: Vec<f64>,
    nmust: i64,
    next_must: i64,
}

impl StepperState {
    fn new(p: TimeStepper, dt0: f64, lcs: &LoadCurves) -> StepperState {
        let must = p
            .dtmax_lc
            .and_then(|id| lcs.get(id))
            .map(|c: &LoadCurve| c.points.iter().map(|q| q[0]).collect())
            .unwrap_or_default();
        StepperState {
            p,
            retries: 0,
            ddt: 0.0,
            dtp: dt0,
            must,
            nmust: -1,
            next_must: -1,
        }
    }

    fn retry(&mut self, dt: f64) -> f64 {
        if self.retries == 0 {
            self.ddt = dt / (self.p.max_retries as f64 + 1.0);
        }
        let dtn = if self.p.aggressiveness == 0 {
            dt - self.ddt
        } else {
            dt * self.p.cutback
        };
        self.retries += 1;
        if self.nmust != -1 {
            self.next_must -= 1;
            self.nmust = -1;
        }
        self.dtp = dtn;
        dtn
    }

    fn auto_time_step(
        &mut self,
        niter: usize,
        told: f64,
        _dt: f64,
        tend: f64,
        lcs: &LoadCurves,
    ) -> f64 {
        let p = &self.p;
        let mut dtn = self.dtp;
        if dtn < p.dtmin {
            dtn = p.dtmin;
        }
        let dtmax = match p.dtmax_lc.and_then(|id| lcs.get(id)) {
            Some(c) => c.value(told),
            None => p.dtmax,
        };
        if p.dtforce {
            dtn = dtmax;
        } else if niter > 0 {
            let scale = (p.opt_iter as f64 / niter as f64).sqrt();
            if scale >= 1.0 {
                dtn += (dtmax - dtn) * (scale - 1.0).min(0.20);
                dtn = dtn.min(5.0 * self.dtp);
                if dtmax > 0.0 {
                    dtn = dtn.min(dtmax);
                }
            } else {
                dtn -= (dtn - p.dtmin) * (1.0 - scale);
                if p.dtmin > 0.0 {
                    dtn = dtn.max(p.dtmin);
                }
                if dtmax > 0.0 {
                    dtn = dtn.min(dtmax);
                }
            }
        } else {
            if p.dtmin > 0.0 {
                dtn = dtn.max(p.dtmin);
            }
            if dtmax > 0.0 {
                dtn = dtn.min(dtmax);
            }
        }
        self.dtp = dtn;
        if !self.must.is_empty() {
            dtn = self.check_must_points(told, dtn, tend);
        }
        if told + dtn > tend {
            dtn = tend - told;
        }
        dtn
    }

    fn check_must_points(&mut self, t: f64, dt: f64, tend: f64) -> f64 {
        let eps = tend * 1e-12;
        self.nmust = -1;
        let points = self.must.len() as i64;
        if self.next_must >= points {
            return dt;
        }
        if self.next_must < 0 {
            self.next_must = 0;
            while self.next_must < points && self.must[self.next_must as usize] < t + eps {
                self.next_must += 1;
                if self.next_must >= points {
                    return dt;
                }
            }
        }
        let tmust = self.must[self.next_must as usize];
        let mut dtnew = dt;
        if tmust < t + dt + eps {
            dtnew = tmust - t;
            self.nmust = self.next_must;
            self.next_must += 1;
        }
        dtnew
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// one distorted hex8 (non-uniform J) with Mooney-Rivlin: the three-field element
    /// stiffness must be the derivative of the three-field internal force
    #[test]
    fn three_field_stiffness_is_consistent() {
        let feb = r#"<?xml version="1.0"?><febio_spec version="4.0">
<Module type="solid"/><Control><analysis>STATIC</analysis><time_steps>1</time_steps><step_size>1</step_size></Control>
<Material><material id="1" name="m" type="Mooney-Rivlin"><c1>0.3</c1><c2>0.05</c2><k>20</k></material></Material>
<Mesh><Nodes name="all">
<node id="1">0,0,0</node><node id="2">1,0,0</node><node id="3">1,1,0</node><node id="4">0,1,0</node>
<node id="5">0,0,1</node><node id="6">1,0,1</node><node id="7">1,1,1</node><node id="8">0,1,1</node>
</Nodes><Elements type="hex8" name="b"><elem id="1">1,2,3,4,5,6,7,8</elem></Elements></Mesh>
<MeshDomains><SolidDomain name="b" mat="m"/></MeshDomains>
</febio_spec>"#;
        let m = crate::feb::read_str(feb).unwrap();
        let s = StaticSolver::new(&m, 1).unwrap();
        let b = &s.blocks[0];
        assert!(
            b.v0.is_some(),
            "hex8 + uncoupled material defaults to three-field"
        );
        // a distorted current configuration with a non-uniform volume ratio
        let mut x: Vec<[f64; 3]> = m.nodes.clone();
        let warp = [0.13, -0.07, 0.21, 0.05, -0.11, 0.17, -0.04, 0.09];
        for (a, xa) in x.iter_mut().enumerate() {
            xa[0] = 1.1 * xa[0] + 0.1 * xa[2] + warp[a] * 0.5;
            xa[1] = 0.9 * xa[1] + warp[(a + 3) % 8] * 0.4;
            xa[2] = 1.05 * xa[2] + warp[(a + 5) % 8] * 0.3 + 0.08 * xa[0] * xa[1];
        }
        let ke = element_stiffness(b, 0, &x);
        let h = 1e-6;
        let mut worst: f64 = 0.0;
        let scale = ke.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        for j in 0..8 {
            for c in 0..3 {
                let mut xp = x.clone();
                let mut xm = x.clone();
                xp[j][c] += h;
                xm[j][c] -= h;
                let fp = element_forces(b, 0, &xp).unwrap();
                let fm = element_forces(b, 0, &xm).unwrap();
                for i in 0..8 {
                    for d in 0..3 {
                        let fd = (fp[i][d] - fm[i][d]) / (2.0 * h);
                        worst = worst.max((fd - ke[(3 * i + d) * 24 + 3 * j + c]).abs());
                    }
                }
            }
        }
        assert!(
            worst < 1e-6 * scale,
            "stiffness mismatch {worst:e} (scale {scale:e})"
        );
    }
}
