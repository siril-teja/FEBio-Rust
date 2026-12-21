//! Node-on-facet sliding contact: FEBio's `sliding-node-on-facet` interface
//! (FEBioMech/FESlidingInterface.cpp; `sliding_with_gaps` in 2.5 files), with optional
//! Coulomb friction.
//!
//! * Each node of the primary surface (and, with `two_pass`, of the secondary one) is
//!   projected onto the closest point of the opposite surface with FEBio's closest-point
//!   projection (FECore/FEClosestPointProjection.cpp): closest node, then the facets
//!   around it, then FEBio's special cases (a wider patch, the edges at the closest node,
//!   the closest node itself). A node keeps its facet while its projection stays inside
//!   it (within `search_tol`).
//! * The normal nu is the secondary surface's normal at the projection; the gap is
//!   g = -nu·(x - q) (positive when penetrating). Nodes keep their projection when
//!   separated (g < 0, no force).
//! * Nodal integration on the reference surface: every facet contributes, at each of its
//!   nodes, t_n = <lambda + eps g> times (nu on the node, -H nu on the secondary facet)
//!   times its reference area weight (det J0 w at the node, FEBio's nodal rules).
//! * Stiffness: FEBio's ContactNodalStiffness (consistent linearization with
//!   the curvature terms, scaled by `knmult`).
//! * Augmented Lagrangian updates and the reported pressure (UpdateContactPressures).
//! * Friction (`fric_coeff` mu and `fric_penalty` eps_f both > 0): penalty-regularized
//!   Coulomb friction in the secondary facet's parametric coordinates. The trial traction
//!   is T = L_t + eps_f M0 (rs - rs_p) (M0 the reference metric at the projection), with a
//!   return map onto |T| <= mu t_n. L_t is updated, and rs_p reset, by the augmentations
//!   (with the penalty method rs_p is only set when a node comes into contact, as FEBio
//!   does). The tangential stiffness is FEBio's stick term (ktmult = 0 only).
#![allow(clippy::needless_range_loop)]
use crate::contact::ContactMatrix;
use crate::model::{ElemType, Model, Node};
use crate::surface::{cross, facet_shape};
use std::collections::HashMap;

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(&a, &a).sqrt();
    if n != 0.0 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        a
    }
}

fn norm2(a: &[f64; 3]) -> f64 {
    dot(a, a)
}

/// Contact data of one surface node (FESlidingSurface::FESlidingPoint).
#[derive(Clone, Copy, Debug)]
pub struct NodePoint {
    pub gap: f64,
    pub nu: [f64; 3],
    pub rs: [f64; 2],
    pub rsp: [f64; 2],
    /// facet of the opposite surface the node projects on
    pub pme: Option<usize>,
    pub lm: f64,
    /// penalty factor of the node (auto penalty, else 1)
    pub eps: f64,
    /// reported contact pressure
    pub ln: f64,
    /// frictional traction multipliers (covariant components)
    pub lt: [f64; 2],
    /// reference metric of the secondary facet at the projection
    pub m: [[f64; 2]; 2],
}

impl Default for NodePoint {
    fn default() -> Self {
        NodePoint {
            gap: 0.0,
            nu: [0.0; 3],
            rs: [0.0; 2],
            rsp: [0.0; 2],
            pme: None,
            lm: 0.0,
            eps: 1.0,
            ln: 0.0,
            lt: [0.0; 2],
            m: [[0.0; 2]; 2],
        }
    }
}

/// One side of a node-on-facet interface.
#[derive(Clone, Debug)]
pub struct NodeSurface {
    pub name: String,
    pub kind: ElemType,
    /// facets: 0-based global node indices
    pub facets: Vec<Vec<usize>>,
    /// surface nodes in order of first appearance (global indices)
    pub nodes: Vec<usize>,
    /// node data, by surface node
    pub data: Vec<NodePoint>,
    /// facets around each surface node (FENodeElemList), in facet order
    nel: Vec<Vec<usize>>,
    /// local node indices of each facet
    lnode: Vec<Vec<usize>>,
    /// whether facet edge k has a neighbouring facet (FEElemElemList)
    neighbor: Vec<Vec<bool>>,
    /// facet-on-facet: contact data at each facet's integration points (FEBio's default
    /// surface rule); empty for node-on-facet
    pub pts: Vec<Vec<NodePoint>>,
}

/// nodal integration rules (FE_QUAD4NI, FE_TRI3NI): points at the nodes
fn nodal_rule(kind: &ElemType) -> (Vec<[f64; 2]>, Vec<f64>) {
    match kind {
        ElemType::Quad4 => (
            vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]],
            vec![1.0; 4],
        ),
        _ => (vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], vec![1.0 / 6.0; 3]),
    }
}

/// second derivatives (Hrr, Hrs, Hss) of the facet shape functions
fn shape_deriv2(kind: &ElemType) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    match kind {
        ElemType::Quad4 => (vec![0.0; 4], vec![0.25, -0.25, 0.25, -0.25], vec![0.0; 4]),
        _ => (vec![0.0; 3], vec![0.0; 3], vec![0.0; 3]),
    }
}

fn edges(n: usize, k: usize) -> (usize, usize) {
    (k, (k + 1) % n)
}

impl NodeSurface {
    /// local (surface) node indices of facet f
    pub fn local_nodes(&self, f: usize) -> &[usize] {
        &self.lnode[f]
    }

    pub fn new(name: &str, facets: &[(ElemType, Vec<usize>)]) -> Result<NodeSurface, String> {
        let kind = facets
            .first()
            .map(|f| f.0.clone())
            .ok_or_else(|| format!("contact surface {name} is empty"))?;
        if facets.iter().any(|f| f.0 != kind) {
            return Err(format!("contact surface {name}: mixed facet types"));
        }
        if !matches!(kind, ElemType::Quad4 | ElemType::Tri3) {
            return Err(format!(
                "node-on-facet surface {name}: {kind:?} facets not supported"
            ));
        }
        let mut nodes = Vec::new();
        let mut local: HashMap<usize, usize> = HashMap::new();
        let mut lnode = Vec::new();
        for (_, f) in facets {
            let mut l = Vec::new();
            for &a in f {
                let id = *local.entry(a).or_insert_with(|| {
                    nodes.push(a);
                    nodes.len() - 1
                });
                l.push(id);
            }
            lnode.push(l);
        }
        let mut nel = vec![Vec::new(); nodes.len()];
        for (f, l) in lnode.iter().enumerate() {
            for &a in l {
                nel[a].push(f);
            }
        }
        let neighbor = lnode
            .iter()
            .enumerate()
            .map(|(f, l)| {
                (0..l.len())
                    .map(|k| {
                        let (a, b) = edges(l.len(), k);
                        let (na, nb) = (l[a], l[b]);
                        nel[na].iter().any(|&g| g != f && lnode[g].contains(&nb))
                    })
                    .collect()
            })
            .collect();
        Ok(NodeSurface {
            name: name.to_string(),
            kind,
            facets: facets.iter().map(|f| f.1.clone()).collect(),
            data: vec![NodePoint::default(); nodes.len()],
            nodes,
            nel,
            lnode,
            neighbor,
            pts: Vec::new(),
        })
    }

    fn y(&self, f: usize, x: &[[f64; 3]]) -> Vec<[f64; 3]> {
        self.facets[f].iter().map(|&a| x[a]).collect()
    }

    /// point, shape functions and tangents at (r, s) of facet f
    fn eval(
        &self,
        f: usize,
        r: f64,
        s: f64,
        x: &[[f64; 3]],
    ) -> ([f64; 3], Vec<f64>, [f64; 3], [f64; 3]) {
        let (h, hr, hs) = facet_shape(&self.kind, r, s);
        let (mut q, mut t0, mut t1) = ([0.0; 3], [0.0; 3], [0.0; 3]);
        for (a, &n) in self.facets[f].iter().enumerate() {
            for i in 0..3 {
                q[i] += x[n][i] * h[a];
                t0[i] += x[n][i] * hr[a];
                t1[i] += x[n][i] * hs[a];
            }
        }
        (q, h, t0, t1)
    }

    /// FESurface::ProjectToSurface: closest point of facet f to x; (r, s) in/out
    fn project_to_facet(
        &self,
        f: usize,
        x: &[f64; 3],
        rs: &mut [f64; 2],
        xs: &[[f64; 3]],
    ) -> [f64; 3] {
        let y = self.y(f, xs);
        match self.kind {
            ElemType::Tri3 => project2tri(&y, x, rs),
            _ => {
                let (ok, q) = project2quad(&y, x, rs);
                if ok {
                    return q;
                }
                // the direct projection failed: approach x incrementally from the center
                let mut x0 = [0.0; 3];
                for i in 0..3 {
                    x0[i] = (y[0][i] + y[1][i] + y[2][i] + y[3][i]) * 0.25;
                }
                *rs = [0.0, 0.0];
                let _ = project2quad(&y, &x0, rs);
                let mut q;
                let (mut w, mut l, mut n) = (0.5, 1i32, 0);
                loop {
                    let xi = [
                        x0[0] * (1.0 - w) + x[0] * w,
                        x0[1] * (1.0 - w) + x[1] * w,
                        x0[2] * (1.0 - w) + x[2] * w,
                    ];
                    let (b, qq) = project2quad(&y, &xi, rs);
                    q = qq;
                    if b {
                        l -= 1;
                        if l == 0 {
                            x0 = xi;
                            w = 1.0;
                        } else {
                            w *= 2.0;
                        }
                    } else {
                        l += 1;
                        w *= 0.5;
                    }
                    n += 1;
                    if !(l >= 0 && n <= 20 && w > 0.1) {
                        break;
                    }
                }
                q
            }
        }
    }

    fn inside(&self, rs: &[f64; 2], tol: f64) -> bool {
        match self.kind {
            ElemType::Quad4 => {
                rs[0] >= -1.0 - tol
                    && rs[0] <= 1.0 + tol
                    && rs[1] >= -1.0 - tol
                    && rs[1] <= 1.0 + tol
            }
            _ => rs[0] >= -tol && rs[1] >= -tol && rs[0] + rs[1] <= 1.0 + tol,
        }
    }

    /// projectToPatch: the closest inside projection on the facets around surface node mn
    fn project_patch(
        &self,
        mn: usize,
        x: &[f64; 3],
        tol: f64,
        xs: &[[f64; 3]],
    ) -> Option<(usize, [f64; 2], [f64; 3])> {
        let mut best: Option<(usize, [f64; 2], [f64; 3], f64)> = None;
        for &f in &self.nel[mn] {
            let mut rs = [0.0, 0.0];
            let q = self.project_to_facet(f, x, &mut rs, xs);
            let d2 = norm2(&sub(&q, x));
            if self.inside(&rs, tol) && best.is_none_or(|b| d2 < b.3) {
                best = Some((f, rs, q, d2));
            }
        }
        best.map(|b| (b.0, b.1, b.2))
    }

    /// FEClosestPointProjection::Project(nodeIndex, ...) with special cases
    fn project_node(
        &self,
        node: usize,
        x: &[f64; 3],
        tol: f64,
        rad: f64,
        xs: &[[f64; 3]],
    ) -> Option<(usize, [f64; 2], [f64; 3])> {
        // closest surface node within the radius whose star does not hold the node
        let r2 = rad * rad;
        let mut mn: Option<(usize, f64)> = None;
        for (i, &gi) in self.nodes.iter().enumerate() {
            if gi == node {
                continue;
            }
            let d2 = norm2(&sub(&xs[gi], x));
            if (rad == 0.0 || d2 <= r2)
                && !self.nel[i].iter().any(|&f| self.facets[f].contains(&node))
                && mn.is_none_or(|m| d2 < m.1)
            {
                mn = Some((i, d2));
            }
        }
        let (mn, _) = mn?;
        if let Some(p) = self.project_patch(mn, x, tol, xs) {
            return Some(p);
        }
        self.project_special(mn, x, tol, xs)
    }

    /// FEClosestPointProjection::Project(element, integration point, ...): the closest
    /// surface node within the radius, its patch, then the special cases (the projected
    /// facet belongs to the other surface: no self-projection check)
    fn project_point(
        &self,
        x: &[f64; 3],
        tol: f64,
        rad: f64,
        xs: &[[f64; 3]],
    ) -> Option<(usize, [f64; 2], [f64; 3])> {
        let r2 = rad * rad;
        let mut mn: Option<(usize, f64)> = None;
        for (i, &gi) in self.nodes.iter().enumerate() {
            let d2 = norm2(&sub(&xs[gi], x));
            if (r2 == 0.0 || d2 <= r2) && mn.is_none_or(|m| d2 < m.1) {
                mn = Some((i, d2));
            }
        }
        let (mn, _) = mn?;
        if rad > 0.0 && norm2(&sub(x, &xs[self.nodes[mn]])).sqrt() > rad {
            return None;
        }
        if let Some(p) = self.project_patch(mn, x, tol, xs) {
            return Some(p);
        }
        self.project_special(mn, x, tol, xs)
    }

    /// FEClosestPointProjection::ProjectSpecial (boundary projections not allowed)
    fn project_special(
        &self,
        cp: usize,
        x: &[f64; 3],
        tol: f64,
        xs: &[[f64; 3]],
    ) -> Option<(usize, [f64; 2], [f64; 3])> {
        let m = self.nodes[cp];
        let rm = xs[m];
        let mut best: Option<(usize, [f64; 2], [f64; 3])> = None;
        let mut d2min = norm2(&sub(x, &rm));
        // a wider patch: the facets around every node of the closest node's facets
        for &f in &self.nel[cp] {
            for &mj in &self.lnode[f] {
                for &fk in &self.nel[mj] {
                    let mut rs = [0.0, 0.0];
                    let qk = self.project_to_facet(fk, x, &mut rs, xs);
                    if self.inside(&rs, tol) {
                        let d2 = norm2(&sub(x, &qk));
                        if d2 < d2min {
                            best = Some((fk, rs, qk));
                            d2min = d2;
                        }
                    }
                }
            }
        }
        if best.is_some() {
            return best;
        }
        // the edges at the closest node (interior edges only)
        for &f in &self.nel[cp] {
            let l = &self.lnode[f];
            for k in 0..l.len() {
                if !self.neighbor[f][k] {
                    continue;
                }
                let (a, b) = edges(l.len(), k);
                let (nk1, nk2) = (l[a], l[b]);
                if nk1 != cp && nk2 != cp {
                    continue;
                }
                let (p0, p1) = (xs[self.nodes[nk1]], xs[self.nodes[nk2]]);
                let e = sub(&p1, &p0);
                let dd = dot(&e, &e);
                if dd == 0.0 {
                    continue;
                }
                let t = dot(&e, &sub(x, &p0)) / dd;
                let qk = [p0[0] + e[0] * t, p0[1] + e[1] * t, p0[2] + e[2] * t];
                if !(0.0..=1.0).contains(&t) {
                    continue;
                }
                let mut rs = [0.0, 0.0];
                let qp = self.project_to_facet(f, &qk, &mut rs, xs);
                if self.inside(&rs, tol) {
                    let d2 = norm2(&sub(x, &qp));
                    if d2 < d2min {
                        best = Some((f, rs, qp));
                        d2min = d2;
                    }
                }
            }
        }
        if best.is_some() {
            return best;
        }
        // the closest node itself, unless it lies on a boundary edge
        for &f in &self.nel[cp] {
            let n = self.facets[f].len();
            for k in 0..n {
                if !self.neighbor[f][k] {
                    let (n0, n1) = (self.facets[f][k], self.facets[f][(k + 1) % n]);
                    if n0 == m || n1 == m {
                        return None;
                    }
                }
            }
        }
        for &f in &self.nel[cp] {
            if self.facets[f].contains(&m) {
                // FEBio leaves (r, s) at the caller's (0, 0) here
                return Some((f, [0.0, 0.0], rm));
            }
        }
        None
    }
}

fn project2tri(y: &[[f64; 3]], x: &[f64; 3], rs: &mut [f64; 2]) -> [f64; 3] {
    let e1 = sub(&y[1], &y[0]);
    let e2 = sub(&y[2], &y[0]);
    let n = unit(cross(&e1, &e2));
    let d = dot(&sub(x, &y[0]), &n);
    let q = [x[0] - n[0] * d, x[1] - n[1] * d, x[2] - n[2] * d];
    let g = [
        [dot(&e1, &e1), dot(&e1, &e2)],
        [dot(&e1, &e2), dot(&e2, &e2)],
    ];
    let dd = g[0][0] * g[1][1] - g[0][1] * g[1][0];
    let gi = [[g[1][1] / dd, -g[0][1] / dd], [-g[0][1] / dd, g[0][0] / dd]];
    let mut ed1 = [0.0; 3];
    let mut ed2 = [0.0; 3];
    for i in 0..3 {
        ed1[i] = e1[i] * gi[0][0] + e2[i] * gi[0][1];
        ed2[i] = e1[i] * gi[1][0] + e2[i] * gi[1][1];
    }
    let t = sub(&q, &y[0]);
    *rs = [dot(&t, &ed1), dot(&t, &ed2)];
    q
}

/// FEBio's project2quad: Newton iterations on the closest point of a bilinear quad
fn project2quad(y: &[[f64; 3]], x: &[f64; 3], rs: &mut [f64; 2]) -> (bool, [f64; 3]) {
    let gr = [-1.0, 1.0, 1.0, -1.0];
    let gs = [-1.0, -1.0, 1.0, 1.0];
    let xy: Vec<f64> = (0..4).map(|i| dot(x, &y[i])).collect();
    let mut yy = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            yy[i][j] = dot(&y[i], &y[j]);
        }
    }
    let (mut r, mut s) = (rs[0], rs[1]);
    let mut h = [0.0; 4];
    let mut n = 0;
    let bconv;
    loop {
        let mut hr = [0.0; 4];
        let mut hs = [0.0; 4];
        let mut hrs = [0.0; 4];
        for i in 0..4 {
            h[i] = 0.25 * (1.0 + gr[i] * r) * (1.0 + gs[i] * s);
            hr[i] = 0.25 * gr[i] * (1.0 + gs[i] * s);
            hs[i] = 0.25 * gs[i] * (1.0 + gr[i] * r);
            hrs[i] = 0.25 * gr[i] * gs[i];
        }
        let mut rr = [0.0; 2];
        let mut a = [[0.0; 2]; 2];
        for i in 0..4 {
            rr[0] -= xy[i] * hr[i];
            rr[1] -= xy[i] * hs[i];
            a[0][1] += xy[i] * hrs[i];
            a[1][0] += xy[i] * hrs[i];
            for j in 0..4 {
                let yij = yy[i][j];
                rr[0] -= -h[j] * hr[i] * yij;
                rr[1] -= -h[j] * hs[i] * yij;
                a[0][0] -= yij * (hr[i] * hr[j]);
                a[1][1] -= yij * (hs[i] * hs[j]);
                a[0][1] -= yij * (hr[i] * hs[j] + hrs[i] * h[j]);
                a[1][0] -= yij * (hs[i] * hr[j] + hrs[i] * h[j]);
            }
        }
        let d = a[0][0] * a[1][1] - a[0][1] * a[1][0];
        let u = [
            (a[1][1] * rr[0] - a[0][1] * rr[1]) / d,
            (a[0][0] * rr[1] - a[1][0] * rr[0]) / d,
        ];
        let normu = u[0] * u[0] + u[1] * u[1];
        let conv = normu < 1e-10;
        if !conv && n <= 50 {
            r += u[0];
            s += u[1];
            n += 1;
        } else {
            bconv = conv;
            break;
        }
    }
    *rs = [r, s];
    let mut q = [0.0; 3];
    for i in 0..4 {
        for k in 0..3 {
            q[k] += y[i][k] * h[i];
        }
    }
    (bconv, q)
}

/// Parameters of a node-on-facet interface (FEBio names and defaults).
#[derive(Clone, Debug)]
pub struct NodeFacetParams {
    pub laugon: bool,
    pub tolerance: f64,
    pub gaptol: f64,
    pub penalty: f64,
    pub auto_penalty: bool,
    pub two_pass: bool,
    pub search_tol: f64,
    /// 0: no limit
    pub search_radius: f64,
    pub minaug: usize,
    pub maxaug: usize,
    pub knmult: f64,
    /// friction coefficient
    pub mu: f64,
    /// friction penalty
    pub epsf: f64,
}

impl NodeFacetParams {
    /// friction is active when both mu and the friction penalty are positive
    pub fn friction(&self) -> bool {
        self.mu * self.epsf > 0.0
    }
}

impl Default for NodeFacetParams {
    fn default() -> Self {
        NodeFacetParams {
            laugon: false,
            tolerance: 0.1,
            gaptol: 0.0,
            penalty: 1.0,
            auto_penalty: false,
            two_pass: false,
            search_tol: 0.01,
            search_radius: 0.0,
            minaug: 0,
            maxaug: 10,
            knmult: 1.0,
            mu: 0.0,
            epsf: 0.0,
        }
    }
}

/// A node-on-facet sliding interface.
#[derive(Clone, Debug)]
pub struct NodeOnFacet {
    pub name: String,
    pub params: NodeFacetParams,
    pub primary: NodeSurface,
    pub secondary: NodeSurface,
    /// gap norm of the previous augmentation
    normg0: f64,
    /// reference node positions (friction only)
    x0: Vec<[f64; 3]>,
    /// FEFacet2FacetSliding (`sliding-facet-on-facet`): integration-point contact
    pub f2f: bool,
}

fn flag(v: &str) -> Result<bool, String> {
    match v.trim() {
        "1" | "true" | "AUGLAG" => Ok(true),
        "0" | "false" | "PENALTY" => Ok(false),
        o => Err(format!("bad flag '{o}'")),
    }
}

fn num(n: &Node) -> Result<f64, String> {
    n.value()
        .ok_or_else(|| format!("<{}>: not a number", n.name))
}

impl NodeOnFacet {
    pub fn new(
        name: &str,
        params: NodeFacetParams,
        primary: NodeSurface,
        secondary: NodeSurface,
    ) -> NodeOnFacet {
        NodeOnFacet {
            name: name.to_string(),
            params,
            primary,
            secondary,
            normg0: 0.0,
            x0: Vec::new(),
            f2f: false,
        }
    }

    /// a facet-on-facet interface (FEFacet2FacetSliding): contact data at each facet's
    /// integration points; friction is ignored, as FEBio does
    pub fn facet_on_facet(
        name: &str,
        mut params: NodeFacetParams,
        mut primary: NodeSurface,
        mut secondary: NodeSurface,
    ) -> Result<NodeOnFacet, String> {
        params.mu = 0.0;
        params.epsf = 0.0;
        for s in [&mut primary, &mut secondary] {
            let ng = crate::surface::FacetTraits::new(&s.kind)?.weights.len();
            s.pts = vec![vec![NodePoint::default(); ng]; s.facets.len()];
        }
        let mut c = NodeOnFacet::new(name, params, primary, secondary);
        c.f2f = true;
        Ok(c)
    }

    /// set the reference node positions (needed with friction)
    pub fn set_reference(&mut self, x0: &[[f64; 3]]) {
        self.x0 = x0.to_vec();
    }

    /// all `sliding_with_gaps` / `sliding-node-on-facet` interfaces of `<Contact>`
    pub fn from_model(m: &Model) -> Result<Vec<NodeOnFacet>, String> {
        let mut out = Vec::new();
        let Some(sec) = m.section("Contact") else {
            return Ok(out);
        };
        for c in sec.children_named("contact") {
            let ty = c.attr("type").unwrap_or("");
            let f2f = matches!(ty, "sliding-facet-on-facet" | "facet-to-facet sliding");
            if !f2f && ty != "sliding_with_gaps" && ty != "sliding-node-on-facet" {
                continue;
            }
            let name = c.attr("name").unwrap_or("").to_string();
            let pair = c
                .attr("surface_pair")
                .ok_or("contact without surface_pair")?;
            let (pn, sn) = m
                .surface_pairs
                .get(pair)
                .ok_or_else(|| format!("unknown surface pair {pair}"))?;
            let surf = |s: &str| -> Result<NodeSurface, String> {
                let f = m
                    .surfaces
                    .get(s)
                    .ok_or_else(|| format!("unknown surface {s}"))?;
                NodeSurface::new(s, f)
            };
            let mut p = NodeFacetParams::default();
            if f2f {
                // FEFacet2FacetSliding's default augmentation tolerance
                p.tolerance = 0.01;
            }
            for k in &c.children {
                let v = &k.text;
                match k.name.as_str() {
                    "laugon" => p.laugon = flag(v)?,
                    "tolerance" => p.tolerance = num(k)?,
                    "gaptol" => p.gaptol = num(k)?,
                    "penalty" => p.penalty = num(k)?,
                    "auto_penalty" => p.auto_penalty = flag(v)?,
                    "two_pass" => p.two_pass = flag(v)?,
                    "search_tol" => p.search_tol = num(k)?,
                    "search_radius" => p.search_radius = num(k)?,
                    "minaug" => p.minaug = num(k)? as usize,
                    "maxaug" => p.maxaug = num(k)? as usize,
                    "knmult" => p.knmult = num(k)?,
                    "fric_coeff" => p.mu = num(k)?,
                    "fric_penalty" => p.epsf = num(k)?,
                    "ktmult" if !f2f && num(k)? == 0.0 => {}
                    "seg_up" if num(k)? == 0.0 => {}
                    "node_reloc" | "update_penalty" if flag(v) == Ok(false) => {}
                    "smooth_aug" if f2f && flag(v) == Ok(false) => {}
                    "dxtol" if f2f && num(k)? == 0.0 => {}
                    o => {
                        return Err(format!(
                            "{ty} {name}: <{o}>{}</{o}> not supported",
                            v.trim()
                        ))
                    }
                }
            }
            if f2f {
                if p.knmult < 0.0 {
                    return Err(format!("{ty} {name}: knmult < 0 not supported"));
                }
                if pn == sn {
                    return Err(format!("{ty} {name}: self-contact not supported"));
                }
            }
            if f2f {
                out.push(NodeOnFacet::facet_on_facet(&name, p, surf(pn)?, surf(sn)?)?);
                continue;
            }
            let fric = p.friction();
            let mut c = NodeOnFacet::new(&name, p, surf(pn)?, surf(sn)?);
            if fric {
                c.set_reference(&m.nodes);
            }
            out.push(c);
        }
        Ok(out)
    }

    fn passes(&self) -> usize {
        if self.params.two_pass {
            2
        } else {
            1
        }
    }

    /// FESlidingInterface::CalcAutoPenalty for both surfaces (when auto_penalty is on):
    /// a node's penalty is the mean of its facets' auto penalties
    pub fn init_penalty(&mut self, m: &Model) -> Result<(), String> {
        if !self.params.auto_penalty {
            return Ok(());
        }
        if self.f2f {
            // FEFacet2FacetSliding::CalcAutoPenalty: the primary surface, and the
            // secondary one with two_pass; one value per facet
            let n = self.passes();
            for s in [&mut self.primary, &mut self.secondary].into_iter().take(n) {
                let traits = crate::surface::FacetTraits::new(&s.kind)?;
                for f in 0..s.facets.len() {
                    let e = crate::contact::auto_penalty_facet(
                        m,
                        &s.facets[f],
                        &traits,
                        &s.kind,
                        None,
                    )?;
                    for d in s.pts[f].iter_mut() {
                        d.eps = e;
                    }
                }
            }
            return Ok(());
        }
        for s in [&mut self.primary, &mut self.secondary] {
            let traits = crate::surface::FacetTraits::new(&s.kind)?;
            let mut eps = vec![0.0; s.nodes.len()];
            for f in 0..s.facets.len() {
                let (pts, w) = nodal_rule(&s.kind);
                let e = crate::contact::auto_penalty_facet(
                    m,
                    &s.facets[f],
                    &traits,
                    &s.kind,
                    Some((&pts, &w)),
                )?;
                for &a in &s.lnode[f] {
                    eps[a] += e;
                }
            }
            for (i, d) in s.data.iter_mut().enumerate() {
                d.eps = eps[i] / s.nel[i].len() as f64;
            }
        }
        Ok(())
    }

    /// project the surfaces at current positions x and update the reported pressures
    /// (FEBio's `Update`; segment updates every iteration)
    pub fn update(&mut self, x: &[[f64; 3]]) {
        let p = self.params.clone();
        if self.f2f {
            project_f2f(&mut self.primary, &self.secondary, x, &p);
            if p.two_pass {
                project_f2f(&mut self.secondary, &self.primary, x, &p);
            }
            self.update_pressures_f2f();
            return;
        }
        let x0 = &self.x0;
        project(&mut self.primary, &self.secondary, x0, x, &p);
        if p.two_pass {
            project(&mut self.secondary, &self.primary, x0, x, &p);
        }
        self.update_pressures();
    }

    fn update_pressures(&mut self) {
        let p = self.params.clone();
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&mut self.primary, &self.secondary)
            } else {
                (&mut self.secondary, &self.primary)
            };
            for n in 0..ss.data.len() {
                let d = ss.data[n];
                let mut ln = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                if let (true, Some(pme)) = (p.two_pass, d.pme) {
                    // nodal rule: the node values are the point values
                    let (h, _, _) = facet_shape(&ms.kind, d.rs[0], d.rs[1]);
                    let mut lm = 0.0;
                    for (j, &k) in ms.lnode[pme].iter().enumerate() {
                        let md = &ms.data[k];
                        lm += h[j] * (md.lm + p.penalty * md.eps * md.gap).max(0.0);
                    }
                    ln += lm.max(0.0);
                }
                ss.data[n].ln = ln;
            }
        }
    }

    /// Add the contact forces to f (forces acting on the nodes: FEBio's residual
    /// contributions); x0 reference, x current positions
    pub fn add_forces(&self, x0: &[[f64; 3]], x: &[[f64; 3]], f: &mut [[f64; 3]]) {
        if self.f2f {
            for pass in 0..self.passes() {
                self.f2f_point_forces(pass, x0, x, &mut |a, v, _| {
                    for i in 0..3 {
                        f[a][i] += v[i];
                    }
                });
            }
            return;
        }
        let p = &self.params;
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&self.primary, &self.secondary)
            } else {
                (&self.secondary, &self.primary)
            };
            let (pts, w) = nodal_rule(&ss.kind);
            for (fi, facet) in ss.facets.iter().enumerate() {
                for (n, &node) in facet.iter().enumerate() {
                    let m = ss.lnode[fi][n];
                    let d = &ss.data[m];
                    let Some(pme) = d.pme else { continue };
                    let da = ref_area(ss, fi, pts[n], x0) * w[n];
                    let tn = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                    let (_, h, _, _) = ms.eval(pme, d.rs[0], d.rs[1], x);
                    for i in 0..3 {
                        f[node][i] += tn * d.nu[i] * da;
                    }
                    for (b, &mn) in ms.facets[pme].iter().enumerate() {
                        for i in 0..3 {
                            f[mn][i] -= tn * h[b] * d.nu[i] * da;
                        }
                    }
                    if p.friction() {
                        // tangential traction (ContactNodalForce)
                        let g = geometry(ms, pme, d, x);
                        let tt = friction_traction(d, p.epsf, p.mu, tn).0;
                        for (k, &a) in std::iter::once(&node).chain(&ms.facets[pme]).enumerate() {
                            for i in 0..3 {
                                let l = 3 * k + i;
                                f[a][i] -= (tt[0] * g.d1[l] + tt[1] * g.d2[l]) * da;
                            }
                        }
                    }
                }
            }
        }
    }

    /// FESlidingSurface::GetContactForce of the primary and the secondary surface: the
    /// nodal contact pressures times the current normal, over the reference area (nodal
    /// rule)
    pub fn surface_forces(&self, x0: &[[f64; 3]], x: &[[f64; 3]]) -> [[f64; 3]; 2] {
        let mut out = [[0.0; 3]; 2];
        if self.f2f {
            // FEFacetSlidingSurface::GetContactForce: the sum of the nodal forces the
            // last LoadVector put on each surface's nodes
            for pass in 0..self.passes() {
                self.f2f_point_forces(pass, x0, x, &mut |_, v, primary_side| {
                    // pass 0: primary nodes on the primary surface; pass 1: swapped
                    let k = if primary_side == (pass == 0) { 0 } else { 1 };
                    for i in 0..3 {
                        out[k][i] += v[i];
                    }
                });
            }
            return out;
        }
        for (k, s) in [&self.primary, &self.secondary].into_iter().enumerate() {
            let (pts, w) = nodal_rule(&s.kind);
            for fi in 0..s.facets.len() {
                for (n, pt) in pts.iter().enumerate() {
                    let sd = &s.data[s.lnode[fi][n]];
                    let ln = sd.ln;
                    let a = ref_area(s, fi, *pt, x0);
                    let (_, _, gr, gs) = s.eval(fi, pt[0], pt[1], x);
                    let c = [
                        gr[1] * gs[2] - gr[2] * gs[1],
                        gr[2] * gs[0] - gr[0] * gs[2],
                        gr[0] * gs[1] - gr[1] * gs[0],
                    ];
                    let cn = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
                    for i in 0..3 {
                        out[k][i] += c[i] / cn * ln * w[n] * a;
                    }
                    if self.params.friction() {
                        // frictional traction -L_t on the contravariant basis
                        let mi = inv2(&metric(&gr, &gs));
                        let (t1, t2) = (-sd.lt[0], -sd.lt[1]);
                        for i in 0..3 {
                            let e0 = gr[i] * mi[0][0] + gs[i] * mi[0][1];
                            let e1 = gr[i] * mi[1][0] + gs[i] * mi[1][1];
                            out[k][i] += (e0 * t1 + e1 * t2) * w[n] * a;
                        }
                    }
                }
            }
        }
        out
    }

    /// FEBio's node stiffness (with friction: the stick term): one (node + secondary facet) matrix per
    /// facet node with a projection
    pub fn stiffness(&self, x0: &[[f64; 3]], x: &[[f64; 3]]) -> Vec<ContactMatrix> {
        let p = &self.params;
        let mut out = Vec::new();
        if self.f2f {
            for pass in 0..self.passes() {
                self.f2f_stiffness(pass, x0, x, &mut out);
            }
            return out;
        }
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&self.primary, &self.secondary)
            } else {
                (&self.secondary, &self.primary)
            };
            let (pts, w) = nodal_rule(&ss.kind);
            for (fi, facet) in ss.facets.iter().enumerate() {
                for (n, &node) in facet.iter().enumerate() {
                    let m = ss.lnode[fi][n];
                    let d = &ss.data[m];
                    let Some(pme) = d.pme else { continue };
                    let da = ref_area(ss, fi, pts[n], x0) * w[n];
                    let mut ke = node_stiffness(ms, pme, d, p, p.penalty * d.eps, x);
                    for row in ke.iter_mut() {
                        for v in row.iter_mut() {
                            *v *= da;
                        }
                    }
                    let nodes: Vec<usize> = std::iter::once(node)
                        .chain(ms.facets[pme].iter().copied())
                        .collect();
                    out.push((nodes, ke));
                }
            }
        }
        out
    }

    /// augmented Lagrangian update (FESlidingInterface::Augment)
    pub fn augment(&mut self, naug: usize) -> bool {
        let p = self.params.clone();
        if !p.laugon {
            return true;
        }
        if self.f2f {
            return self.augment_f2f(naug);
        }
        let fric = p.friction();
        let both = || [&self.primary, &self.secondary];
        let mut norm_l0 = both()
            .iter()
            .flat_map(|s| s.data.iter())
            .map(|d| d.lm * d.lm)
            .sum::<f64>();
        if fric {
            for s in both() {
                for d in s.data.iter().filter(|d| d.pme.is_some()) {
                    norm_l0 += tmt(&d.lt, &inv2(&d.m));
                }
            }
        }
        let norm_l0 = norm_l0.sqrt();
        let (mut norm_l1, mut normg1, mut ng) = (0.0, 0.0, 0usize);
        for s in both() {
            for d in &s.data {
                let ln = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                norm_l1 += ln * ln;
                if d.gap > 0.0 {
                    normg1 += d.gap * d.gap;
                    ng += 1;
                }
            }
        }
        if fric {
            for s in both() {
                for d in s.data.iter().filter(|d| d.pme.is_some()) {
                    let (lt, _, _) = friction_traction(d, p.epsf, p.mu, d.lm);
                    norm_l1 += tmt(&lt, &inv2(&d.m));
                }
            }
        }
        let ng = ng.max(1);
        let norm_l1 = f64::sqrt(norm_l1);
        let normg1 = (normg1 / ng as f64).sqrt();
        if naug == 0 {
            self.normg0 = 0.0;
        }
        let lnorm = if norm_l1 != 0.0 {
            (norm_l1 - norm_l0).abs() / norm_l1
        } else {
            (norm_l1 - norm_l0).abs()
        };
        let gnorm = (normg1 - self.normg0).abs();
        let mut conv = true;
        if p.tolerance > 0.0 && lnorm > p.tolerance {
            conv = false;
        }
        if p.gaptol > 0.0 && gnorm > p.gaptol {
            conv = false;
        }
        if p.minaug > naug {
            conv = false;
        }
        if p.maxaug <= naug {
            conv = true;
        }
        let x0 = &self.x0;
        if !conv {
            update_multipliers(&mut self.primary, &self.secondary, &p, x0);
            update_multipliers(&mut self.secondary, &self.primary, &p, x0);
        } else {
            for s in [&mut self.primary, &mut self.secondary] {
                for d in s.data.iter_mut() {
                    d.rsp = d.rs;
                }
            }
        }
        self.normg0 = normg1;
        conv
    }
}

/// Augment's multiplier update of one surface: normal, then (with friction) the
/// traction multipliers and the reference metric
fn update_multipliers(s: &mut NodeSurface, ms: &NodeSurface, p: &NodeFacetParams, x0: &[[f64; 3]]) {
    for d in s.data.iter_mut() {
        d.lm = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
        if let (true, Some(pme)) = (p.friction(), d.pme) {
            // traction multipliers: the return-mapped trial traction
            let (lt, _, _) = friction_traction(d, p.epsf, p.mu, d.lm);
            d.m = metric0(ms, pme, &d.rs, x0);
            d.lt = lt;
        }
    }
}

/// inverse of a 2x2 matrix (mat2d::inverse)
fn inv2(m: &[[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let di = 1.0 / (m[0][0] * m[1][1] - m[0][1] * m[1][0]);
    [[m[1][1] * di, -m[0][1] * di], [-m[1][0] * di, m[0][0] * di]]
}

/// metric of the tangents t0, t1
fn metric(t0: &[f64; 3], t1: &[f64; 3]) -> [[f64; 2]; 2] {
    [[dot(t0, t0), dot(t0, t1)], [dot(t1, t0), dot(t1, t1)]]
}

/// T . Mi . T
fn tmt(t: &[f64; 2], mi: &[[f64; 2]; 2]) -> f64 {
    t[0] * (mi[0][0] * t[0] + mi[0][1] * t[1]) + t[1] * (mi[1][0] * t[0] + mi[1][1] * t[1])
}

/// FESurface::Metric0: reference metric of facet f at rs
fn metric0(s: &NodeSurface, f: usize, rs: &[f64; 2], x0: &[[f64; 3]]) -> [[f64; 2]; 2] {
    let (_, _, t0, t1) = s.eval(f, rs[0], rs[1], x0);
    metric(&t0, &t1)
}

/// trial friction traction L_t + scale M (rs - rs_p), return-mapped onto mu tn;
/// also returns the trial value of T.Mi.T and whether the point sticks
fn friction_traction(d: &NodePoint, scale: f64, mu: f64, tn: f64) -> ([f64; 2], f64, bool) {
    let mk = &d.m;
    let (dr, ds) = (d.rs[0] - d.rsp[0], d.rs[1] - d.rsp[1]);
    let mut t = [
        d.lt[0] + scale * (mk[0][0] * dr + mk[0][1] * ds),
        d.lt[1] + scale * (mk[1][0] * dr + mk[1][1] * ds),
    ];
    let tmt = tmt(&t, &inv2(mk));
    let stick = tmt.sqrt() - mu * tn <= 0.0;
    if !stick {
        let sq = tmt.sqrt();
        t = [mu * tn * t[0] / sq, mu * tn * t[1] / sq];
    }
    (t, tmt, stick)
}

/// FECore's MapFrictionData: a node moved from facet eo to facet en of ms; project the
/// previous point onto en and carry the traction multipliers over (reference bases)
fn map_friction(
    d: &mut NodePoint,
    ms: &NodeSurface,
    eo: usize,
    en: usize,
    x0: &[[f64; 3]],
    x: &[[f64; 3]],
) {
    let (ro, so) = (d.rsp[0], d.rsp[1]);
    let (xn, _, _, _) = ms.eval(eo, ro, so, x);
    let mut rsp = d.rsp;
    ms.project_to_facet(en, &xn, &mut rsp, x);
    d.rsp = rsp;
    // contravariant reference basis of eo at the old point, covariant of en at rs
    let (_, _, a0, a1) = ms.eval(eo, ro, so, x0);
    let mi = inv2(&metric(&a0, &a1));
    let (_, _, b0, b1) = ms.eval(en, d.rs[0], d.rs[1], x0);
    let mut t = [0.0; 3];
    for i in 0..3 {
        let to0 = a0[i] * mi[0][0] + a1[i] * mi[0][1];
        let to1 = a0[i] * mi[1][0] + a1[i] * mi[1][1];
        t[i] = to0 * d.lt[0] + to1 * d.lt[1];
    }
    d.lt = [dot(&t, &b0), dot(&t, &b1)];
}

/// reference area weight det J0 at parametric point pt of facet f
fn ref_area(s: &NodeSurface, f: usize, pt: [f64; 2], x0: &[[f64; 3]]) -> f64 {
    let (_, hr, hs) = facet_shape(&s.kind, pt[0], pt[1]);
    let (mut dxr, mut dxs) = ([0.0; 3], [0.0; 3]);
    for (a, &n) in s.facets[f].iter().enumerate() {
        for i in 0..3 {
            dxr[i] += hr[a] * x0[n][i];
            dxs[i] += hs[a] * x0[n][i];
        }
    }
    dot(&cross(&dxr, &dxs), &cross(&dxr, &dxs)).sqrt()
}

/// FESlidingInterface::ProjectSurface (segment updates on, no node relocation)
fn project(
    ss: &mut NodeSurface,
    ms: &NodeSurface,
    x0: &[[f64; 3]],
    x: &[[f64; 3]],
    p: &NodeFacetParams,
) {
    for i in 0..ss.nodes.len() {
        let node = ss.nodes[i];
        let xn = x[node];
        let mut d = ss.data[i];
        let mut pme = d.pme;
        let mut q = [0.0; 3];
        if let Some(e) = pme {
            let mut rs = d.rs;
            q = ms.project_to_facet(e, &xn, &mut rs, x);
            d.rs = rs;
            if !ms.inside(&rs, p.search_tol) {
                d.rs = [0.0, 0.0];
                // FEClosestPointProjection::Project(node, q, rs): a fresh search from the
                // node's position (q is only an output there)
                pme = match ms.project_node(node, &xn, p.search_tol, p.search_radius, x) {
                    Some((f, rs, qq)) => {
                        d.rs = rs;
                        q = qq;
                        if p.friction() {
                            map_friction(&mut d, ms, e, f, x0, x);
                        }
                        Some(f)
                    }
                    None => None,
                };
            }
        } else {
            d.rs = [0.0, 0.0];
            if let Some((f, rs, qq)) = ms.project_node(node, &xn, p.search_tol, p.search_radius, x)
            {
                d.rs = rs;
                d.rsp = rs;
                q = qq;
                pme = Some(f);
            }
        }
        d.pme = pme;
        match pme {
            Some(e) => {
                if p.friction() {
                    d.m = metric0(ms, e, &d.rs, x0);
                }
                let (_, _, t0, t1) = ms.eval(e, d.rs[0], d.rs[1], x);
                d.nu = unit(cross(&t0, &t1));
                d.gap = -dot(&d.nu, &sub(&xn, &q));
            }
            None => {
                d.gap = 0.0;
                d.lm = 0.0;
                d.lt = [0.0; 2];
            }
        }
        ss.data[i] = d;
    }
}

/// contact vectors of a node on secondary facet pme (ContactNodalStiffness)
struct Geometry {
    n: Vec<f64>,
    n1: Vec<f64>,
    n2: Vec<f64>,
    d1: Vec<f64>,
    d2: Vec<f64>,
    mi: [[f64; 2]; 2],
    kc: [[f64; 2]; 2],
}

fn geometry(ms: &NodeSurface, pme: usize, d: &NodePoint, x: &[[f64; 3]]) -> Geometry {
    let nm = ms.facets[pme].len();
    let nd = 3 * (1 + nm);
    let (r, s) = (d.rs[0], d.rs[1]);
    let gap = d.gap;
    let nu = d.nu;
    let (h, hr, hs) = facet_shape(&ms.kind, r, s);
    let (_, _, tau0, tau1) = ms.eval(pme, r, s, x);
    let mut n = vec![0.0; nd];
    let mut t1 = vec![0.0; nd];
    let mut t2 = vec![0.0; nd];
    let mut n1 = vec![0.0; nd];
    let mut n2 = vec![0.0; nd];
    n[..3].copy_from_slice(&nu);
    t1[..3].copy_from_slice(&tau0);
    t2[..3].copy_from_slice(&tau1);
    for k in 0..nm {
        for i in 0..3 {
            n[3 * (k + 1) + i] = -h[k] * nu[i];
            t1[3 * (k + 1) + i] = -h[k] * tau0[i];
            t2[3 * (k + 1) + i] = -h[k] * tau1[i];
            n1[3 * (k + 1) + i] = -hr[k] * nu[i];
            n2[3 * (k + 1) + i] = -hs[k] * nu[i];
        }
    }
    let m = metric(&tau0, &tau1);
    let mi = inv2(&m);
    // curvature (FEBio uses K01 only below)
    let (grr, grs, gss) = shape_deriv2(&ms.kind);
    let mut kc = [[0.0; 2]; 2];
    for (k, &a) in ms.facets[pme].iter().enumerate() {
        let nr = dot(&nu, &x[a]);
        kc[0][0] += nr * grr[k];
        kc[0][1] += nr * grs[k];
        kc[1][0] += nr * grs[k];
        kc[1][1] += nr * gss[k];
    }
    let a = [
        [m[0][0] + gap * kc[0][0], m[0][1] + gap * kc[0][1]],
        [m[1][0] + gap * kc[1][0], m[1][1] + gap * kc[1][1]],
    ];
    let det_a = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    let mut d1 = vec![0.0; nd];
    let mut d2 = vec![0.0; nd];
    for k in 0..nd {
        d1[k] = (1.0 / det_a) * (a[1][1] * (t1[k] + gap * n1[k]) - a[0][1] * (t2[k] + gap * n2[k]));
        d2[k] = (1.0 / det_a) * (a[0][0] * (t2[k] + gap * n2[k]) - a[0][1] * (t1[k] + gap * n1[k]));
    }
    Geometry {
        n,
        n1,
        n2,
        d1,
        d2,
        mi,
        kc,
    }
}

/// The fork's friction stiffness takes the stick/slip decision from a trial traction
/// without the friction penalty factor (upstream FEBio later added it)
const STICK_TRIAL_EPSF: bool = false;

/// FESlidingInterface::ContactNodalStiffness (without the area weight)
fn node_stiffness(
    ms: &NodeSurface,
    pme: usize,
    d: &NodePoint,
    p: &NodeFacetParams,
    eps: f64,
    x: &[[f64; 3]],
) -> Vec<Vec<f64>> {
    let knmult = p.knmult;
    let gap = d.gap;
    let lm = d.lm;
    let tn = (lm + eps * gap).max(0.0);
    let Geometry {
        n,
        n1,
        n2,
        d1,
        d2,
        mi,
        kc,
    } = geometry(ms, pme, d, x);
    let nd = n.len();
    let mut nb1 = vec![0.0; nd];
    let mut nb2 = vec![0.0; nd];
    for k in 0..nd {
        nb1[k] = n1[k] - kc[0][1] * d2[k];
        nb2[k] = n2[k] - kc[0][1] * d1[k];
    }
    let heavy = if lm + eps * gap >= 0.0 { 1.0 } else { 0.0 };
    let mut ke = vec![vec![0.0; nd]; nd];
    for k in 0..nd {
        for l in 0..nd {
            let mut sum = mi[0][0] * nb1[k] * nb1[l]
                + mi[0][1] * (nb1[k] * nb2[l] + nb2[k] * nb1[l])
                + mi[1][1] * nb2[k] * nb2[l];
            sum *= gap;
            sum -= d1[k] * n1[l] + d2[k] * n2[l] + n1[k] * d1[l] + n2[k] * d2[l];
            sum += kc[0][1] * (d1[k] * d2[l] + d2[k] * d1[l]);
            sum *= tn * knmult;
            sum += eps * heavy * n[k] * n[l];
            ke[k][l] = sum;
        }
    }
    // tangential stiffness, only for nodes in contact (gap >= 0); with ktmult = 0 only
    // the stick term remains
    if p.friction() && gap >= 0.0 {
        let scale = if STICK_TRIAL_EPSF { p.epsf } else { 1.0 };
        let (_, _, stick) = friction_traction(d, scale, p.mu, tn);
        if stick {
            let mk = &d.m;
            for i in 0..nd {
                for j in 0..nd {
                    let kij = mk[0][0] * d1[i] * d1[j]
                        + mk[0][1] * d1[i] * d2[j]
                        + mk[1][0] * d2[i] * d1[j]
                        + mk[1][1] * d2[i] * d2[j];
                    ke[i][j] += p.epsf * kij;
                }
            }
        }
    }
    ke
}

// ---------------------------------------------------------------------------------------
// Facet-on-facet sliding (FEBioMech/FEFacet2FacetSliding.cpp)

/// FEFacet2FacetSliding::ProjectSurface (segment updates on, no node relocation): each
/// integration point of ss keeps its secondary facet while its projection stays inside
/// it, else searches again; normal and gap from the secondary facet. Points without a
/// projection have zero gap and keep their multiplier.
fn project_f2f(ss: &mut NodeSurface, ms: &NodeSurface, x: &[[f64; 3]], p: &NodeFacetParams) {
    let tr = crate::surface::FacetTraits::new(&ss.kind).expect("facet traits");
    for f in 0..ss.facets.len() {
        for (j, h) in tr.h.iter().enumerate() {
            let mut xg = [0.0; 3];
            for (k, &a) in ss.facets[f].iter().enumerate() {
                for i in 0..3 {
                    xg[i] += x[a][i] * h[k];
                }
            }
            let mut d = ss.pts[f][j];
            let mut q = [0.0; 3];
            if let Some(e) = d.pme {
                let mut rs = d.rs;
                q = ms.project_to_facet(e, &xg, &mut rs, x);
                d.rs = rs;
                if !ms.inside(&rs, p.search_tol) {
                    d.pme = None;
                }
            }
            if d.pme.is_none() {
                d.rs = [0.0, 0.0];
                if let Some((e, rs, qq)) = ms.project_point(&xg, p.search_tol, p.search_radius, x) {
                    d.pme = Some(e);
                    d.rs = rs;
                    q = qq;
                }
            }
            match d.pme {
                Some(e) => {
                    let (_, _, t0, t1) = ms.eval(e, d.rs[0], d.rs[1], x);
                    d.nu = unit(cross(&t0, &t1));
                    d.gap = -dot(&d.nu, &sub(&xg, &q));
                }
                None => d.gap = 0.0,
            }
            ss.pts[f][j] = d;
        }
    }
}

/// det J of facet f on the reference surface at each integration point
fn ref_det_j(
    s: &NodeSurface,
    tr: &crate::surface::FacetTraits,
    f: usize,
    x0: &[[f64; 3]],
) -> Vec<f64> {
    (0..tr.weights.len())
        .map(|j| {
            let (mut dxr, mut dxs) = ([0.0; 3], [0.0; 3]);
            for (k, &a) in s.facets[f].iter().enumerate() {
                for i in 0..3 {
                    dxr[i] += tr.hr[j][k] * x0[a][i];
                    dxs[i] += tr.hs[j][k] * x0[a][i];
                }
            }
            norm2(&cross(&dxr, &dxs)).sqrt()
        })
        .collect()
}

/// FEElement::project_to_nodes of a facet's integration-point values: the inverse of
/// the shape-function matrix at the points (square for FEBio's default quad4 and tri3
/// rules)
fn project_to_nodes(tr: &crate::surface::FacetTraits, v: &[f64]) -> Vec<f64> {
    let n = tr.h.len();
    // Gauss-Jordan inverse of H[g][a], as FEBio's matrix::inverse
    let mut a: Vec<Vec<f64>> = tr.h.clone();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    for c in 0..n {
        let piv = (c..n)
            .max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))
            .unwrap();
        a.swap(c, piv);
        inv.swap(c, piv);
        let d = a[c][c];
        for j in 0..n {
            a[c][j] /= d;
            inv[c][j] /= d;
        }
        for r in 0..n {
            if r != c {
                let m = a[r][c];
                for j in 0..n {
                    a[r][j] -= m * a[c][j];
                    inv[r][j] -= m * inv[c][j];
                }
            }
        }
    }
    // m_Hi = H^-1 maps point values to nodal values: ao[j] = sum_k Hi[j][k] ai[k]
    (0..n)
        .map(|j| (0..n).map(|k| inv[j][k] * v[k]).sum())
        .collect()
}

impl NodeOnFacet {
    /// FEFacet2FacetSliding::UpdateContactPressures (reported pressures only)
    fn update_pressures_f2f(&mut self) {
        let p = self.params.clone();
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&mut self.primary, &self.secondary)
            } else {
                (&mut self.secondary, &self.primary)
            };
            let mtr = crate::surface::FacetTraits::new(&ms.kind).expect("facet traits");
            for f in 0..ss.pts.len() {
                for j in 0..ss.pts[f].len() {
                    let d = ss.pts[f][j];
                    let mut ln = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                    if let (true, Some(pme)) = (p.two_pass, d.pme) {
                        let ti: Vec<f64> = ms.pts[pme]
                            .iter()
                            .map(|md| (md.lm + p.penalty * md.eps * md.gap).max(0.0))
                            .collect();
                        let tn = project_to_nodes(&mtr, &ti);
                        let (h, _, _) = facet_shape(&ms.kind, d.rs[0], d.rs[1]);
                        let l: f64 = h.iter().zip(&tn).map(|(a, b)| a * b).sum();
                        ln += l.max(0.0);
                    }
                    ss.pts[f][j].ln = ln;
                }
            }
        }
    }

    /// FEFacet2FacetSliding::LoadVector of one pass: calls cb(node, force, primary side)
    /// for every node force in FEBio's order
    fn f2f_point_forces(
        &self,
        pass: usize,
        x0: &[[f64; 3]],
        x: &[[f64; 3]],
        cb: &mut dyn FnMut(usize, [f64; 3], bool),
    ) {
        let p = &self.params;
        let (ss, ms) = if pass == 0 {
            (&self.primary, &self.secondary)
        } else {
            (&self.secondary, &self.primary)
        };
        let _ = x;
        let tr = crate::surface::FacetTraits::new(&ss.kind).expect("facet traits");
        for f in 0..ss.facets.len() {
            let det_j = ref_det_j(ss, &tr, f, x0);
            for j in 0..tr.weights.len() {
                let d = &ss.pts[f][j];
                let Some(pme) = d.pme else { continue };
                let (hm, _, _) = facet_shape(&ms.kind, d.rs[0], d.rs[1]);
                let eps = p.penalty * d.eps;
                let tn = (d.lm + eps * d.gap).max(0.0);
                let sc = tn * det_j[j] * tr.weights[j];
                for (k, &a) in ss.facets[f].iter().enumerate() {
                    let h = tr.h[j][k];
                    cb(
                        a,
                        [h * d.nu[0] * sc, h * d.nu[1] * sc, h * d.nu[2] * sc],
                        true,
                    );
                }
                for (k, &a) in ms.facets[pme].iter().enumerate() {
                    let h = -hm[k];
                    cb(
                        a,
                        [h * d.nu[0] * sc, h * d.nu[1] * sc, h * d.nu[2] * sc],
                        false,
                    );
                }
            }
        }
    }

    /// FEFacet2FacetSliding::StiffnessMatrix of one pass
    fn f2f_stiffness(
        &self,
        pass: usize,
        x0: &[[f64; 3]],
        x: &[[f64; 3]],
        out: &mut Vec<ContactMatrix>,
    ) {
        let p = &self.params;
        let (ss, ms) = if pass == 0 {
            (&self.primary, &self.secondary)
        } else {
            (&self.secondary, &self.primary)
        };
        let knmult = p.knmult;
        let tr = crate::surface::FacetTraits::new(&ss.kind).expect("facet traits");
        let (grr, grs, gss) = shape_deriv2(&ms.kind);
        for f in 0..ss.facets.len() {
            let det_j = ref_det_j(ss, &tr, f, x0);
            let ns = ss.facets[f].len();
            for j in 0..tr.weights.len() {
                let d = &ss.pts[f][j];
                let Some(pme) = d.pme else { continue };
                let nm = ms.facets[pme].len();
                let nd = 3 * (ns + nm);
                let hs = &tr.h[j];
                let (r, s) = (d.rs[0], d.rs[1]);
                let (hm, hmr, hms) = facet_shape(&ms.kind, r, s);
                let nu = d.nu;
                let mut g = d.gap;
                if g.abs() < 1e-20 {
                    g = 0.0;
                }
                let lm = d.lm;
                let eps = p.penalty * d.eps;
                let tn = (lm + eps * g).max(0.0);
                let dtn = eps * if lm + eps * g >= 0.0 { 1.0 } else { 0.0 };
                let mut n = vec![0.0; nd];
                for k in 0..ns {
                    for i in 0..3 {
                        n[3 * k + i] = hs[k] * nu[i];
                    }
                }
                for k in 0..nm {
                    for i in 0..3 {
                        n[3 * (k + ns) + i] = -hm[k] * nu[i];
                    }
                }
                let w = tr.weights[j];
                let mut ke = vec![vec![0.0; nd]; nd];
                for k in 0..nd {
                    for l in 0..nd {
                        ke[k][l] = dtn * n[k] * n[l] * det_j[j] * w;
                    }
                }
                if knmult > 0.0 {
                    let rt: Vec<[f64; 3]> = ms.facets[pme].iter().map(|&a| x[a]).collect();
                    let (mut tau1, mut tau2) = ([0.0; 3], [0.0; 3]);
                    for k in 0..nm {
                        for i in 0..3 {
                            tau1[i] += hmr[k] * rt[k][i];
                            tau2[i] += hms[k] * rt[k][i];
                        }
                    }
                    let mut t1 = vec![0.0; nd];
                    let mut t2 = vec![0.0; nd];
                    let mut n1 = vec![0.0; nd];
                    let mut n2 = vec![0.0; nd];
                    for k in 0..ns {
                        for i in 0..3 {
                            t1[3 * k + i] = hs[k] * tau1[i];
                            t2[3 * k + i] = hs[k] * tau2[i];
                        }
                    }
                    for k in 0..nm {
                        for i in 0..3 {
                            t1[3 * (k + ns) + i] = -hm[k] * tau1[i];
                            t2[3 * (k + ns) + i] = -hm[k] * tau2[i];
                            n1[3 * (k + ns) + i] = -hmr[k] * nu[i];
                            n2[3 * (k + ns) + i] = -hms[k] * nu[i];
                        }
                    }
                    let m = metric(&tau1, &tau2);
                    let mi = inv2(&m);
                    let mut kc = [[0.0; 2]; 2];
                    for k in 0..nm {
                        let nr = dot(&nu, &rt[k]);
                        kc[0][0] += nr * grr[k];
                        kc[0][1] += nr * grs[k];
                        kc[1][0] += nr * grs[k];
                        kc[1][1] += nr * gss[k];
                    }
                    let a = [
                        [m[0][0] + g * kc[0][0], m[0][1] + g * kc[0][1]],
                        [m[1][0] + g * kc[1][0], m[1][1] + g * kc[1][1]],
                    ];
                    let det_a = a[0][0] * a[1][1] - a[0][1] * a[1][0];
                    let mut d1 = vec![0.0; nd];
                    let mut d2 = vec![0.0; nd];
                    for k in 0..nd {
                        d1[k] = (1.0 / det_a)
                            * (a[1][1] * (t1[k] + g * n1[k]) - a[0][1] * (t2[k] + g * n2[k]));
                        d2[k] = (1.0 / det_a)
                            * (a[0][0] * (t2[k] + g * n2[k]) - a[0][1] * (t1[k] + g * n1[k]));
                    }
                    let mut nb1 = vec![0.0; nd];
                    let mut nb2 = vec![0.0; nd];
                    for k in 0..nd {
                        nb1[k] = n1[k] - kc[0][1] * d2[k];
                        nb2[k] = n2[k] - kc[0][1] * d1[k];
                    }
                    for k in 0..nd {
                        for l in 0..nd {
                            let mut sum = mi[0][0] * nb1[k] * nb1[l]
                                + mi[0][1] * (nb1[k] * nb2[l] + nb2[k] * nb1[l])
                                + mi[1][1] * nb2[k] * nb2[l];
                            sum *= g;
                            sum -= d1[k] * n1[l] + d2[k] * n2[l] + n1[k] * d1[l] + n2[k] * d2[l];
                            sum += kc[0][1] * (d1[k] * d2[l] + d2[k] * d1[l]);
                            sum *= tn * knmult;
                            ke[k][l] += sum * det_j[j] * w;
                        }
                    }
                }
                let nodes: Vec<usize> = ss.facets[f]
                    .iter()
                    .chain(&ms.facets[pme])
                    .copied()
                    .collect();
                out.push((nodes, ke));
            }
        }
    }

    /// FEFacet2FacetSliding::Augment (smooth_aug off)
    fn augment_f2f(&mut self, naug: usize) -> bool {
        let p = self.params.clone();
        let both = [&self.primary, &self.secondary];
        let norm_l0 = both
            .iter()
            .flat_map(|s| s.pts.iter().flatten())
            .map(|d| d.lm * d.lm)
            .sum::<f64>()
            .sqrt();
        let (mut norm_l1, mut normg1, mut ng) = (0.0, 0.0, 0usize);
        for s in both {
            for d in s.pts.iter().flatten() {
                let l = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                norm_l1 += l * l;
                if d.gap > 0.0 {
                    normg1 += d.gap * d.gap;
                    ng += 1;
                }
            }
        }
        let ng = ng.max(1);
        let norm_l1 = f64::sqrt(norm_l1);
        let normg1 = (normg1 / ng as f64).sqrt();
        if naug == 0 {
            self.normg0 = 0.0;
        }
        let lnorm = if norm_l1 != 0.0 {
            (norm_l1 - norm_l0).abs() / norm_l1
        } else {
            (norm_l1 - norm_l0).abs()
        };
        let gnorm = normg1;
        let mut conv = true;
        if p.tolerance > 0.0 && lnorm > p.tolerance {
            conv = false;
        }
        if p.gaptol > 0.0 && gnorm > p.gaptol {
            conv = false;
        }
        if p.minaug > naug {
            conv = false;
        }
        if p.maxaug <= naug {
            conv = true;
        }
        if !conv {
            for s in [&mut self.primary, &mut self.secondary] {
                for d in s.pts.iter_mut().flatten() {
                    d.lm = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                }
            }
        }
        self.normg0 = normg1;
        conv
    }
}
