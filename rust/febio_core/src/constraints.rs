//! `<Constraints>`: FEBio's nonlinear constraints that the core supports.
//!
//! * `rigid_wall` (FEBioMech/FERigidWallInterface.cpp): a penalty or augmented Lagrangian
//!   contact of a surface's nodes with a fixed plane a·x = d, offset along its normal by
//!   `offset`. Each node's gap is g = -n·(x - q) with q the (unnormalized) projection
//!   x - (a·x - d) a moved by `offset` along n = a/|a|; the force (λ + ε g)₊ n is
//!   integrated with FEBio's per-node weights w_n |x,r × x,s|(reference) at the facet
//!   integration point of the same index.
//! * `linear constraint` (FECore/FEAugLagLinearConstraint.cpp, FELinearConstraintSet): sets
//!   of linear equations Σ c_i u_i = rhs on nodal displacements, enforced by a penalty
//!   ε (λ + ε c) with optional augmentations (`laugon` = 1). Lagrange multipliers
//!   (`laugon` = 2) are refused.
//!
//! Both act after the contact interfaces in the residual, stiffness and augmentation
//! loops, as FEBio's nonlinear constraints do.
use std::collections::HashMap;

use crate::contact::ContactMatrix;
use crate::loadcurve::LoadCurves;
use crate::model::{ElemType, Model, Node};
use crate::surface::{cross, FacetTraits};

fn num(n: &Node) -> Result<f64, String> {
    n.value()
        .ok_or_else(|| format!("<{}>: not a number", n.name))
}

/// `laugon`: 0 / PENALTY, 1 / AUGLAG, 2 / LAGMULT
fn laugon(v: &str) -> Result<u8, String> {
    match v.trim() {
        "0" | "false" | "PENALTY" => Ok(0),
        "1" | "true" | "AUGLAG" => Ok(1),
        "2" | "LAGMULT" => Ok(2),
        o => Err(format!("bad laugon '{o}'")),
    }
}

/// a parameter value with an optional load curve: (value, lc)
#[derive(Clone, Debug)]
pub(crate) struct Param {
    pub(crate) value: f64,
    pub(crate) lc: Option<i64>,
}

impl Param {
    pub(crate) fn new(n: &Node) -> Result<Param, String> {
        let lc = match n.attr("lc") {
            None => None,
            Some(s) => Some(s.trim().parse().map_err(|_| format!("bad lc '{s}'"))?),
        };
        Ok(Param { value: num(n)?, lc })
    }

    pub(crate) fn at(&self, lcs: &LoadCurves, t: f64) -> Result<f64, String> {
        Ok(match self.lc {
            None => self.value,
            Some(id) => {
                self.value
                    * lcs
                        .get(id)
                        .ok_or_else(|| format!("unknown load curve {id}"))?
                        .value(t)
            }
        })
    }
}

/// FERigidWallInterface
#[derive(Clone, Debug)]
pub struct RigidWall {
    pub name: String,
    auglag: bool,
    atol: f64,
    penalty: Param,
    offset: Param,
    /// plane a x + b y + c z = d
    plane: [f64; 4],
    /// surface nodes (global indices), in order of first appearance
    pub nodes: Vec<usize>,
    /// per facet: (surface node index, FEBio weight w_n |x,r × x,s| at its point n)
    weights: Vec<Vec<(usize, f64)>>,
    /// current values of the load-curve parameters
    eps: f64,
    d: f64,
    gap: Vec<f64>,
    nu: Vec<[f64; 3]>,
    lm: Vec<f64>,
}

impl RigidWall {
    fn new(m: &Model, c: &Node) -> Result<RigidWall, String> {
        let name = c.attr("name").unwrap_or("").to_string();
        let sname = c.attr("surface").ok_or("rigid_wall without surface")?;
        let facets = m
            .surfaces
            .get(sname)
            .ok_or_else(|| format!("unknown surface {sname}"))?;
        let (mut auglag, mut atol) = (false, 0.0);
        let mut penalty = Param {
            value: 0.0,
            lc: None,
        };
        let mut offset = Param {
            value: 0.0,
            lc: None,
        };
        let mut plane = [0.0; 4];
        for k in &c.children {
            match k.name.as_str() {
                "laugon" => match laugon(&k.text)? {
                    0 => auglag = false,
                    1 => auglag = true,
                    _ => return Err("rigid_wall: laugon must be PENALTY or AUGLAG".into()),
                },
                "tolerance" => atol = num(k)?,
                "penalty" => penalty = Param::new(k)?,
                "offset" => offset = Param::new(k)?,
                "plane" => {
                    let v: Vec<f64> = k
                        .text
                        .split(',')
                        .map(|s| s.trim().parse::<f64>())
                        .collect::<Result<_, _>>()
                        .map_err(|_| format!("rigid_wall: bad plane '{}'", k.text))?;
                    if v.len() != 4 {
                        return Err(format!("rigid_wall: bad plane '{}'", k.text));
                    }
                    plane.copy_from_slice(&v);
                    if k.attr("lc").is_some() {
                        return Err("rigid_wall: a load-curve driven plane is not supported".into());
                    }
                }
                o => return Err(format!("rigid_wall: parameter <{o}> not supported")),
            }
        }
        let mut nodes = Vec::new();
        let mut local: HashMap<usize, usize> = HashMap::new();
        let mut traits: Vec<(ElemType, FacetTraits)> = Vec::new();
        let mut weights = Vec::new();
        for (kind, f) in facets {
            if !matches!(kind, ElemType::Quad4 | ElemType::Tri3) {
                return Err(format!(
                    "rigid_wall surface {sname}: {kind:?} facets not supported"
                ));
            }
            let tr = match traits.iter().find(|(k, _)| k == kind) {
                Some((_, t)) => t.clone(),
                None => {
                    let t = FacetTraits::new(kind)?;
                    traits.push((kind.clone(), t.clone()));
                    t
                }
            };
            let x0: Vec<[f64; 3]> = f.iter().map(|&a| m.nodes[a]).collect();
            let mut w = Vec::new();
            for (n, &a) in f.iter().enumerate() {
                let id = *local.entry(a).or_insert_with(|| {
                    nodes.push(a);
                    nodes.len() - 1
                });
                // FEBio uses the n-th integration point for the n-th node
                let (xr, xs) = tr.tangents(&x0, n);
                let c = cross(&xr, &xs);
                let det = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
                w.push((id, det * tr.weights[n]));
            }
            weights.push(w);
        }
        let nn = nodes.len();
        Ok(RigidWall {
            name,
            auglag,
            atol,
            penalty,
            offset,
            plane,
            nodes,
            weights,
            eps: 0.0,
            d: 0.0,
            gap: vec![0.0; nn],
            nu: vec![[0.0; 3]; nn],
            lm: vec![0.0; nn],
        })
    }

    /// evaluate the load-curve parameters at time t (FEModel::EvaluateLoadParameters)
    pub fn set_time(&mut self, lcs: &LoadCurves, t: f64) -> Result<(), String> {
        self.eps = self.penalty.at(lcs, t)?;
        self.d = self.offset.at(lcs, t)?;
        Ok(())
    }

    /// ProjectSurface: gaps and normals at the current positions
    pub fn update(&mut self, x: &[[f64; 3]]) {
        let a = self.plane;
        let mut n = [a[0], a[1], a[2]];
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if len != 0.0 {
            for v in &mut n {
                *v /= len;
            }
        }
        for (i, &node) in self.nodes.iter().enumerate() {
            let r = x[node];
            let l = a[0] * r[0] + a[1] * r[1] + a[2] * r[2] - a[3];
            let mut q = [r[0] - l * a[0], r[1] - l * a[1], r[2] - l * a[2]];
            for k in 0..3 {
                q[k] += n[k] * self.d;
            }
            self.nu[i] = n;
            self.gap[i] = -(n[0] * (r[0] - q[0]) + n[1] * (r[1] - q[1]) + n[2] * (r[2] - q[2]));
        }
    }

    /// LoadVector: nodal forces (λ + ε g)₊ n w (added to f, by global node)
    pub fn add_forces(&self, f: &mut [[f64; 3]]) {
        for fw in &self.weights {
            for &(m, w) in fw {
                let tn = (self.lm[m] + self.eps * self.gap[m]).max(0.0);
                let nu = self.nu[m];
                for (fk, nk) in f[self.nodes[m]].iter_mut().zip(nu) {
                    *fk += w * tn * nk;
                }
            }
        }
    }

    /// StiffnessMatrix: per facet node w ε H(λ + ε g) n ⊗ n
    pub fn stiffness(&self) -> Vec<ContactMatrix> {
        let mut out = Vec::new();
        for fw in &self.weights {
            for &(m, w) in fw {
                let h = if self.lm[m] + self.eps * self.gap[m] >= 0.0 {
                    1.0
                } else {
                    0.0
                };
                let nu = self.nu[m];
                let ke: Vec<Vec<f64>> = (0..3)
                    .map(|k| (0..3).map(|l| w * self.eps * h * nu[k] * nu[l]).collect())
                    .collect();
                out.push((vec![self.nodes[m]], ke));
            }
        }
        out
    }

    /// Augment: λ ← (λ + ε g)₊ until the multiplier norm changes by less than `tolerance`
    pub fn augment(&mut self) -> bool {
        if !self.auglag {
            return true;
        }
        let norm0 = self.lm.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut norm1 = 0.0;
        for i in 0..self.nodes.len() {
            let l = (self.lm[i] + self.eps * self.gap[i]).max(0.0);
            norm1 += l * l;
        }
        let norm1 = f64::sqrt(norm1);
        let pctn = if norm1.abs() > 1e-10 {
            ((norm1 - norm0) / norm1).abs()
        } else {
            0.0
        };
        if pctn >= self.atol {
            for i in 0..self.nodes.len() {
                self.lm[i] = (self.lm[i] + self.eps * self.gap[i]).max(0.0);
            }
            return false;
        }
        true
    }
}

/// a linear-constraint term: (node, dof, coefficient)
pub type Term = (usize, usize, f64);

/// FELinearConstraintSet (penalty or augmented Lagrangian)
#[derive(Clone, Debug)]
pub struct LinearConstraintSet {
    auglag: bool,
    tol: f64,
    eps: f64,
    rhs: f64,
    minaug: usize,
    maxaug: i64,
    /// each constraint: its terms and multiplier
    pub sets: Vec<(Vec<Term>, f64)>,
}

impl LinearConstraintSet {
    fn new(m: &Model, c: &Node) -> Result<LinearConstraintSet, String> {
        let mut s = LinearConstraintSet {
            auglag: true,
            tol: 0.1,
            eps: 1.0,
            rhs: 0.0,
            minaug: 0,
            maxaug: 50,
            sets: Vec::new(),
        };
        let index: HashMap<i64, usize> = m
            .node_ids
            .iter()
            .enumerate()
            .map(|(i, &id)| (id, i))
            .collect();
        for k in &c.children {
            if k.attr("lc").is_some() {
                return Err(format!(
                    "linear constraint: load-curve driven <{}> not supported",
                    k.name
                ));
            }
            match k.name.as_str() {
                "laugon" => {
                    match laugon(&k.text)? {
                        0 => s.auglag = false,
                        1 => s.auglag = true,
                        _ => return Err(
                            "linear constraint: Lagrange multipliers (laugon = 2) not supported"
                                .into(),
                        ),
                    }
                }
                "tol" => s.tol = num(k)?,
                "penalty" => s.eps = num(k)?,
                "rhs" => s.rhs = num(k)?,
                "minaug" => s.minaug = num(k)? as usize,
                "maxaug" => s.maxaug = num(k)? as i64,
                "linear_constraint" => {
                    let mut terms = Vec::new();
                    for d in &k.children {
                        if d.name != "node" {
                            return Err(format!("linear constraint: <{}> not supported", d.name));
                        }
                        let id: i64 = d
                            .attr("id")
                            .and_then(|v| v.trim().parse().ok())
                            .ok_or("linear constraint: node without id")?;
                        let node = *index
                            .get(&id)
                            .ok_or_else(|| format!("linear constraint: unknown node {id}"))?;
                        let dof = match d.attr("bc").map(str::trim) {
                            Some("x") | Some("0") => 0,
                            Some("y") | Some("1") => 1,
                            Some("z") | Some("2") => 2,
                            o => {
                                return Err(format!(
                                    "linear constraint: dof {o:?} not supported (x, y, z only)"
                                ))
                            }
                        };
                        terms.push((node, dof, num(d)?));
                    }
                    s.sets.push((terms, 0.0));
                }
                o => return Err(format!("linear constraint: parameter <{o}> not supported")),
            }
        }
        Ok(s)
    }

    /// Σ c_i u_i at the current positions x
    fn value(terms: &[Term], x0: &[[f64; 3]], x: &[[f64; 3]]) -> f64 {
        terms
            .iter()
            .map(|&(a, d, c)| c * (x[a][d] - x0[a][d]))
            .sum()
    }

    /// LoadVector: -(λ + ε c) c_i on each term's dof (c without the right-hand side, as
    /// FEBio's penalty force does)
    pub fn add_forces(&self, x0: &[[f64; 3]], x: &[[f64; 3]], f: &mut [[f64; 3]]) {
        for (terms, lam) in &self.sets {
            let c = Self::value(terms, x0, x);
            for &(a, d, v) in terms {
                f[a][d] -= (lam + self.eps * c) * v;
            }
        }
    }

    /// StiffnessMatrix: ε c_i c_j over each constraint's terms (by node, 3 dofs each)
    pub fn stiffness(&self) -> Vec<ContactMatrix> {
        let mut out = Vec::new();
        for (terms, _) in &self.sets {
            let mut nodes: Vec<usize> = Vec::new();
            for &(a, _, _) in terms {
                if !nodes.contains(&a) {
                    nodes.push(a);
                }
            }
            let n = 3 * nodes.len();
            let mut ke = vec![vec![0.0; n]; n];
            let pos = |a: usize, d: usize| 3 * nodes.iter().position(|&b| b == a).unwrap() + d;
            for &(a, da, ca) in terms {
                for &(b, db, cb) in terms {
                    ke[pos(a, da)][pos(b, db)] += self.eps * ca * cb;
                }
            }
            out.push((nodes, ke));
        }
        out
    }

    /// Augment (laugon = 1): λ += ε (c - rhs) until the multiplier norm settles
    pub fn augment(&mut self, naug: usize, x0: &[[f64; 3]], x: &[[f64; 3]]) -> bool {
        if !self.auglag {
            return true;
        }
        let (mut l0, mut l1) = (0.0, 0.0);
        for (terms, lam) in &self.sets {
            let c = Self::value(terms, x0, x) - self.rhs;
            let l = lam + self.eps * c;
            l0 += lam * lam;
            l1 += l * l;
        }
        let (l0, l1) = (f64::sqrt(l0), f64::sqrt(l1));
        let p = if l1 != 0.0 {
            ((l1 - l0) / l1).abs()
        } else {
            (l1 - l0).abs()
        };
        let mut conv = p <= self.tol;
        if self.maxaug >= 0 && naug as i64 >= self.maxaug {
            conv = true;
        }
        if naug < self.minaug {
            conv = false;
        }
        if !conv {
            let eps = self.eps;
            let rhs = self.rhs;
            for (terms, lam) in &mut self.sets {
                *lam += eps * (Self::value(terms, x0, x) - rhs);
            }
        }
        conv
    }
}

/// the supported nonlinear constraints of a model
#[derive(Clone, Debug, Default)]
pub struct Constraints {
    pub walls: Vec<RigidWall>,
    pub linear: Vec<LinearConstraintSet>,
}

impl Constraints {
    pub fn from_model(m: &Model) -> Result<Constraints, String> {
        let mut out = Constraints::default();
        let Some(sec) = m.section("Constraints") else {
            return Ok(out);
        };
        for c in &sec.children {
            let ty = c.attr("type").unwrap_or("");
            match (c.name.as_str(), ty) {
                ("constraint", "rigid_wall") => out.walls.push(RigidWall::new(m, c)?),
                ("constraint", "linear constraint") => {
                    out.linear.push(LinearConstraintSet::new(m, c)?)
                }
                // 2.5 rigid connectors: read by connectors::from_model
                ("constraint", ty) if crate::connectors::is_connector(ty) => {}
                (n, t) => return Err(format!("<Constraints>: <{n} type=\"{t}\"> not supported")),
            }
        }
        Ok(out)
    }

    pub fn is_empty(&self) -> bool {
        self.walls.is_empty() && self.linear.is_empty()
    }
}
