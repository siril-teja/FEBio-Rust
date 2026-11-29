//! Static nonlinear solver (ROADMAP 4.1a): a port of FEBio's solid-mechanics solution loop.
//!
//! * Time stepping (FECore/FEAnalysis.cpp `Solve`): fixed steps, or FEBio's automatic time
//!   stepper (FETimeStepController: `opt_iter`, `dtmin`, `dtmax` with must points from its
//!   load curve, retries with `aggressiveness`/`cutback`), restarting a failed step from the
//!   last converged state.
//! * Each step (FEBioMech/FESolidSolver2.cpp `Quasin`): quasi-Newton iterations with
//!   FEBio's BFGS update (FECore/BFGSSolver.cpp, cycling buffer, `max_ups`, `cmax`), line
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
//!
//! Not yet: rigid bodies (4.1b) and contact (4.1c); models with them are refused.
#![allow(clippy::needless_range_loop)]
use crate::element::{det3, ElementTraits, Mat3};
use crate::loadcurve::{LoadCurve, LoadCurves};
use crate::material::{from_model, ElasticMaterial, Point};
use crate::model::{Model, Node};
use crate::spring::Springs;
use crate::surface::{pressure_stiffness, FacetTraits, PressureLoad};
use febio_rs_solver::Solver as LinSolver;

/// Solver controls (FEBio names; defaults are FEBio's solid-solver defaults).
#[derive(Clone, Debug)]
pub struct Control {
    pub time_steps: usize,
    pub step_size: f64,
    pub max_refs: usize,
    pub max_ups: usize,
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
    pub reform_each_time_step: bool,
    pub symmetric: bool,
    pub stepper: Option<TimeStepper>,
}

impl Default for Control {
    fn default() -> Self {
        Control {
            time_steps: 10,
            step_size: 0.1,
            max_refs: 15,
            max_ups: 10,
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
            stepper: None,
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
                "symmetric_stiffness" => self.symmetric = flag(v)?,
                "analysis" => {
                    let a = k.attr("type").unwrap_or(v).to_ascii_lowercase();
                    if a != "static" && a != "steady-state" {
                        return Err(format!("analysis '{a}' not supported (static only)"));
                    }
                }
                "qnmethod" => {
                    if !matches!(v.to_ascii_lowercase().as_str(), "0" | "bfgs") {
                        return Err(format!("qnmethod '{v}' not supported (BFGS only)"));
                    }
                }
                "qn_method" => {
                    if k.attr("type")
                        .is_some_and(|t| !t.eq_ignore_ascii_case("BFGS"))
                    {
                        return Err("qn_method: BFGS only".into());
                    }
                    for q in &k.children {
                        match q.name.as_str() {
                            "max_ups" => self.max_ups = num(q)? as usize,
                            "cmax" => self.cmax = num(q)?,
                            "max_buffer_size" | "cycle_buffer" => {}
                            o => return Err(format!("qn_method <{o}> not supported")),
                        }
                    }
                }
                "solver" => self.read(k)?,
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
                            o => return Err(format!("time_stepper <{o}> not supported")),
                        }
                    }
                    self.stepper = Some(ts);
                }
                // no effect on a static solid analysis with direct solves
                "plot_level"
                | "plot_stride"
                | "print_level"
                | "output_level"
                | "linear_solver"
                | "optimize_bw"
                | "equation_scheme"
                | "equation_order"
                | "check_zero_diagonal"
                | "zero_diagonal_tol"
                | "force_partition"
                | "logSolve"
                | "arc_length"
                | "arc_length_scale"
                | "alpha"
                | "beta"
                | "gamma"
                | "reform_augment"
                | "plot_range"
                | "plot_zero_state"
                | "output_stride"
                | "adaptor_re_solve"
                | "shell_formulation"
                | "plot_hint"
                | "mtol"
                | "ptol" => {}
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

fn node_list(m: &Model, n: &Node) -> Result<Vec<usize>, String> {
    if let Some(s) = n.attr("node_set") {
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
            (n, t) => {
                return Err(format!(
                    "boundary condition <{n} type=\"{t}\"> not supported"
                ))
            }
        }
    }
    Ok(out)
}

/// Deformable solid elements of one block, with their material.
struct Block {
    tr: ElementTraits,
    mat: Box<dyn ElasticMaterial>,
    /// node indices, local axes and integration point positions of each element
    elems: Vec<(Vec<usize>, Mat3, Vec<[f64; 3]>)>,
}

/// Result of one converged time step.
#[derive(Clone, Debug)]
pub struct StepInfo {
    pub time: f64,
    pub iterations: usize,
    pub reformations: usize,
    pub rhs_evaluations: usize,
    pub retries: usize,
}

/// Why a step failed (FEBio's exceptions).
#[derive(Debug)]
#[allow(dead_code)]
enum StepError {
    NegativeJacobian,
    MaxReformations,
    NaN,
    MaxResidual,
    Linear(String),
}

/// The static solver for a model.
pub struct StaticSolver<'a> {
    pub m: &'a Model,
    pub ctrl: Control,
    lcs: LoadCurves,
    blocks: Vec<Block>,
    springs: Springs,
    loads: Vec<(PressureLoad, Vec<FacetTraits>)>,
    bcs: Vec<Bc>,
    /// equation of each node dof: >= 0 free, -1 none, <= -2 prescribed (-eq - 2)
    pub id: Vec<[i64; 3]>,
    pub neq: usize,
    /// nodal displacements (all nodes)
    pub u: Vec<[f64; 3]>,
    /// total displacement of the converged state, and the step increment (by equation)
    ut: Vec<f64>,
    ui_step: Vec<f64>,
    /// sparse pattern: symmetric lower CSC (colptr, rowidx) or CSR (rowptr, colidx)
    ptr: Vec<usize>,
    idx: Vec<usize>,
    lin: LinSolver,
    // quasi-Newton state
    v: Vec<Vec<f64>>,
    w: Vec<Vec<f64>>,
    nups: usize,
    fd: Vec<f64>,
    force_reform: bool,
    nref: usize,
    nrhs: usize,
    pub time: f64,
    pub steps: Vec<StepInfo>,
    pub log: bool,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl<'a> StaticSolver<'a> {
    pub fn new(m: &'a Model, nthreads: usize) -> Result<StaticSolver<'a>, String> {
        if m.materials.iter().any(|x| x.kind == "rigid body") {
            return Err("rigid bodies are not supported by the solver yet (ROADMAP 4.1b)".into());
        }
        if m.section("Contact")
            .is_some_and(|c| c.children.iter().any(|k| k.name == "contact"))
        {
            return Err("contact is not supported by the solver yet (ROADMAP 4.1c)".into());
        }
        for sec in ["Rigid", "Constraints", "Initial", "Step"] {
            if m.section(sec).is_some_and(|s| !s.children.is_empty()) {
                return Err(format!("<{sec}> is not supported by the solver yet"));
            }
        }
        let ctrl = Control::from_model(m)?;
        let lcs = LoadCurves::from_model(m)?;
        let mut blocks = Vec::new();
        for b in m.blocks.iter().filter(|b| b.kind.is_solid()) {
            let key = b
                .material
                .as_deref()
                .ok_or("element block without material")?;
            let mk = m
                .material_index(key)
                .ok_or_else(|| format!("unknown material {key}"))?;
            let mat = from_model(&m.materials[mk])?;
            let tr = ElementTraits::new(&b.kind);
            let elems = (0..b.len())
                .map(|e| {
                    let conn = b.element(e).to_vec();
                    let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
                    let q = mat.local_cs(&x0);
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
            blocks.push(Block { tr, mat, elems });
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
        // active dofs: nodes of solid elements and springs (FEBio's domain activation)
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
        let mut s = StaticSolver {
            m,
            ctrl,
            lcs,
            blocks,
            springs,
            loads,
            bcs,
            id,
            neq,
            u: vec![[0.0; 3]; n],
            ut: vec![0.0; neq],
            ui_step: vec![0.0; neq],
            ptr: Vec::new(),
            idx: Vec::new(),
            lin: LinSolver::new(nthreads.max(1)),
            v: Vec::new(),
            w: Vec::new(),
            nups: 0,
            fd: vec![0.0; neq],
            force_reform: true,
            nref: 0,
            nrhs: 0,
            time: 0.0,
            steps: Vec::new(),
            log: false,
        };
        s.build_pattern()?;
        Ok(s)
    }

    /// equation numbers of a list of nodes, 3 per node (-1 for no free equation)
    fn eqs(&self, nodes: &[usize]) -> Vec<i64> {
        nodes.iter().flat_map(|&a| self.id[a]).collect()
    }

    fn element_eq_lists(&self) -> Vec<Vec<i64>> {
        let mut out = Vec::new();
        for b in &self.blocks {
            for (conn, _, _) in &b.elems {
                out.push(self.eqs(conn));
            }
        }
        for &(a, b, _) in &self.springs.springs {
            out.push(self.eqs(&[a, b]));
        }
        for (l, _) in &self.loads {
            if !l.linear {
                for (_, f) in &l.facets {
                    out.push(self.eqs(f));
                }
            }
        }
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
        Ok(())
    }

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
    }

    /// residual R = f_ext - f_int at the current state (free equations), checking for
    /// inverted elements
    fn residual(&mut self, t: f64) -> Result<Vec<f64>, StepError> {
        self.nrhs += 1;
        let x = self.positions();
        let mut r = vec![0.0; self.neq];
        let add = |r: &mut Vec<f64>, eq: i64, v: f64| {
            if eq >= 0 {
                r[eq as usize] += v;
            }
        };
        for b in &self.blocks {
            let ng = b.tr.gauss_points();
            for (conn, q, r0) in &b.elems {
                let x0: Vec<[f64; 3]> = conn.iter().map(|&a| self.m.nodes[a]).collect();
                let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
                let mut fe = vec![[0.0; 3]; conn.len()];
                for g in 0..ng {
                    let f = b.tr.deformation_gradient(&x0, &xt, g);
                    if det3(&f) <= 0.0 {
                        return Err(StepError::NegativeJacobian);
                    }
                    let s = b.mat.stress(&f, &Point { q: *q, r0: r0[g] });
                    let (grads, detj) = b.tr.gradients(&xt, g);
                    if detj <= 0.0 {
                        return Err(StepError::NegativeJacobian);
                    }
                    let w = detj * b.tr.weights[g];
                    for (a, gx) in grads.iter().enumerate() {
                        for i in 0..3 {
                            fe[a][i] += (gx[0] * s[i][0] + gx[1] * s[i][1] + gx[2] * s[i][2]) * w;
                        }
                    }
                }
                for (a, &na) in conn.iter().enumerate() {
                    for i in 0..3 {
                        add(&mut r, self.id[na][i], -fe[a][i]);
                    }
                }
            }
        }
        let mut fs = vec![[0.0; 3]; x.len()];
        self.springs.internal_forces(&self.m.nodes, &x, &mut fs);
        let mut fp = vec![[0.0; 3]; x.len()];
        for (l, _) in &self.loads {
            l.add_forces(&self.lcs, t, &self.m.nodes, &x, &mut fp)
                .map_err(StepError::Linear)?;
        }
        for a in 0..x.len() {
            for i in 0..3 {
                add(&mut r, self.id[a][i], fp[a][i] - fs[a][i]);
            }
        }
        if r.iter().any(|v| v.is_nan()) {
            return Err(StepError::NaN);
        }
        Ok(r)
    }

    /// assemble an element matrix with equations lm (FELinearSystem::Assemble); prescribed
    /// columns go to fd with the prescribed increments ui
    fn assemble(&self, vals: &mut [f64], fd: &mut [f64], lm: &[i64], ke: &[Vec<f64>], ui: &[f64]) {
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
                    vals[self.pos(ii as usize, jj as usize)] += ke[i][j];
                }
            }
        }
        for j in 0..n {
            let jj = -lm[j] - 2;
            if jj >= 0 {
                for i in 0..n {
                    if lm[i] >= 0 {
                        fd[lm[i] as usize] -= ke[i][j] * ui[jj as usize];
                    }
                }
                vals[self.pos(jj as usize, jj as usize)] = 1.0;
            }
        }
    }

    /// FENewtonSolver::ReformStiffness: assemble and factor the stiffness; fd collects the
    /// prescribed-dof columns times ui
    fn reform(&mut self, ui: &[f64], t: f64) -> Result<(), StepError> {
        if self.nref >= self.ctrl.max_refs {
            return Err(StepError::MaxReformations);
        }
        let x = self.positions();
        let mut vals = vec![0.0; self.idx.len()];
        let mut fd = vec![0.0; self.neq];
        for b in &self.blocks {
            let ng = b.tr.gauss_points();
            for (conn, q, r0) in &b.elems {
                let x0: Vec<[f64; 3]> = conn.iter().map(|&a| self.m.nodes[a]).collect();
                let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
                let ne = conn.len();
                let mut ke = vec![vec![0.0; 3 * ne]; 3 * ne];
                for g in 0..ng {
                    let f = b.tr.deformation_gradient(&x0, &xt, g);
                    let pt = Point { q: *q, r0: r0[g] };
                    let s = b.mat.stress(&f, &pt);
                    let c = b.mat.tangent(&f, &pt);
                    let (gr, detj) = b.tr.gradients(&xt, g);
                    let w = detj * b.tr.weights[g];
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
                                ke[3 * i + d][3 * j + d] += kab;
                            }
                        }
                    }
                    // material stiffness: B_i^T D B_j with FEBio's Voigt order
                    let vp = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];
                    let mut dm = [[0.0; 6]; 6];
                    for a in 0..6 {
                        for bb in 0..6 {
                            dm[a][bb] = c[vp[a].0][vp[a].1][vp[bb].0][vp[bb].1];
                        }
                    }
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
                                ke[3 * i][3 * j + col] +=
                                    (gxi * dbl[0][col] + gyi * dbl[3][col] + gzi * dbl[5][col]) * w;
                                ke[3 * i + 1][3 * j + col] +=
                                    (gyi * dbl[1][col] + gxi * dbl[3][col] + gzi * dbl[4][col]) * w;
                                ke[3 * i + 2][3 * j + col] +=
                                    (gzi * dbl[2][col] + gyi * dbl[4][col] + gxi * dbl[5][col]) * w;
                            }
                        }
                    }
                }
                let lm = self.eqs(conn);
                self.assemble(&mut vals, &mut fd, &lm, &ke, ui);
            }
        }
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
            let lm = self.eqs(&[a, b]);
            self.assemble(&mut vals, &mut fd, &lm, &ke, ui);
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
                let lm = self.eqs(f);
                self.assemble(&mut vals, &mut fd, &lm, &ke, ui);
            }
        }
        self.lin.factor(&vals).map_err(StepError::Linear)?;
        self.fd = fd;
        self.nref += 1;
        self.nups = 0;
        Ok(())
    }

    /// BFGSSolver::SolveEquations
    fn bfgs_solve(&mut self, b: &[f64]) -> Result<Vec<f64>, StepError> {
        let mut tmp = b.to_vec();
        let bufsize = self.ctrl.max_ups.max(1);
        let nups = self.nups.min(bufsize);
        let n0 = if self.nups > bufsize {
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

    /// BFGSSolver::Update; false when the stiffness must be reformed
    fn bfgs_update(&mut self, s: f64, ui: &[f64], r0: &[f64], r1: &[f64]) -> bool {
        let maxups = self.ctrl.max_ups;
        if maxups == 0 || self.nups >= maxups - 1 {
            return false;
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
            return false;
        }
        let bufsize = maxups;
        if self.v.len() != bufsize {
            self.v = vec![vec![0.0; n]; bufsize];
            self.w = vec![vec![0.0; n]; bufsize];
        }
        let k = self.nups % bufsize;
        for i in 0..n {
            self.v[k][i] = -h[i] * c - g[i];
            self.w[k][i] = d[i] * dgi;
        }
        self.nups += 1;
        true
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
        self.nrhs = 0;
        self.nups = 0;
        // PrepStep: prescribed increments
        self.ui_step = vec![0.0; self.neq];
        let mut ui = vec![0.0; self.neq];
        for (a, d, v) in self.prescribed(t) {
            let n = -self.id[a][d] - 2;
            if n >= 0 {
                ui[n as usize] = v - self.u[a][d];
            }
        }
        // QNInit
        let mut breform = c.reform_each_time_step || c.max_ups == 0;
        if self.force_reform {
            breform = true;
            self.force_reform = false;
        }
        if breform {
            self.reform(&ui, t)?;
        }
        let mut r0 = self.residual(t)?;
        for i in 0..self.neq {
            r0[i] += self.fd[i];
        }
        let (mut norm_ri, mut norm_ei, mut norm_em) = (0.0f64, 0.0f64, 0.0f64);
        let mut niter = 0;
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
            for i in 0..self.neq {
                self.ui_step[i] += us[i];
            }
            let norm_r1 = dot(&r1, &r1);
            let normu = dot(&us, &us);
            let norm_u = dot(&self.ui_step, &self.ui_step);
            let norm_e1 = dot(&us, &r1).abs();
            if norm_r1.is_nan() || normu.is_nan() {
                return Err(StepError::NaN);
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
            if self.log {
                eprintln!(
                    "  iter {}: s {s:.6} R {norm_r1:.6e}/{norm_ri:.6e} E {norm_e1:.6e}/{norm_ei:.6e} U {normu:.6e}/{norm_u:.6e}",
                    niter + 1
                );
            }
            niter += 1;
            if conv {
                break;
            }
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
            if !reform && !self.bfgs_update(s, &uv, &r0, &r1) {
                reform = true;
            }
            if reform {
                let zero = vec![0.0; self.neq];
                self.reform(&zero, t)?;
            }
            r0 = r1;
        }
        for i in 0..self.neq {
            self.ut[i] += self.ui_step[i];
        }
        self.ui_step = vec![0.0; self.neq];
        Ok((niter, self.nref, self.nrhs))
    }

    /// FEAnalysis::Solve: all time steps; Err when a step fails for good
    pub fn solve(&mut self) -> Result<(), String> {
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
        let mut retries = 0usize;
        while tend - self.time > eps {
            let saved = (self.u.clone(), self.ut.clone(), self.time);
            let new_time = self.time + dt;
            self.time = if new_time > tend { tend } else { new_time };
            let t = self.time;
            match self.quasin(t) {
                Ok((niter, nref, nrhs)) => {
                    self.steps.push(StepInfo {
                        time: t,
                        iterations: niter,
                        reformations: nref,
                        rhs_evaluations: nrhs,
                        retries,
                    });
                    if self.log {
                        eprintln!(
                            "converged at time {t} ({niter} iterations, {nref} reformations)"
                        );
                    }
                    retries = 0;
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
                    match ts.as_mut() {
                        Some(st) if st.retries < st.p.max_retries => {
                            (self.u, self.ut, self.time) = saved;
                            dt = st.retry(dt);
                            retries += 1;
                            self.force_reform = true;
                            self.v.clear();
                            self.w.clear();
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
        if niter > 0 {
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
