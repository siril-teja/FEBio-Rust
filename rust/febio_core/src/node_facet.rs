//! Node-on-facet sliding contact: FEBio's `sliding-node-on-facet` interface
//! (FEBioMech/FESlidingInterface.cpp; `sliding_with_gaps` in 2.5 files), frictionless.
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
//! * Stiffness: FEBio's frictionless ContactNodalStiffness (consistent linearization with
//!   the curvature terms, scaled by `knmult`).
//! * Augmented Lagrangian updates and the reported pressure (UpdateContactPressures).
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
        }
    }

    /// all `sliding_with_gaps` / `sliding-node-on-facet` interfaces of `<Contact>`
    pub fn from_model(m: &Model) -> Result<Vec<NodeOnFacet>, String> {
        let mut out = Vec::new();
        let Some(sec) = m.section("Contact") else {
            return Ok(out);
        };
        for c in sec.children_named("contact") {
            let ty = c.attr("type").unwrap_or("");
            if ty != "sliding_with_gaps" && ty != "sliding-node-on-facet" {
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
            let mut mu = 0.0;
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
                    "fric_coeff" => mu = num(k)?,
                    // friction stiffness parameters, inactive without friction
                    "fric_penalty" | "ktmult" => {}
                    "seg_up" if num(k)? == 0.0 => {}
                    "node_reloc" | "update_penalty" if flag(v) == Ok(false) => {}
                    o => {
                        return Err(format!(
                            "{ty} {name}: <{o}>{}</{o}> not supported",
                            v.trim()
                        ))
                    }
                }
            }
            if mu != 0.0 {
                return Err(format!("{ty} {name}: friction not supported"));
            }
            out.push(NodeOnFacet::new(&name, p, surf(pn)?, surf(sn)?));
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
        project(&mut self.primary, &self.secondary, x, &p);
        if p.two_pass {
            project(&mut self.secondary, &self.primary, x, &p);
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
                }
            }
        }
    }

    /// FESlidingSurface::GetContactForce of the primary and the secondary surface: the
    /// nodal contact pressures times the current normal, over the reference area (nodal
    /// rule)
    pub fn surface_forces(&self, x0: &[[f64; 3]], x: &[[f64; 3]]) -> [[f64; 3]; 2] {
        let mut out = [[0.0; 3]; 2];
        for (k, s) in [&self.primary, &self.secondary].into_iter().enumerate() {
            let (pts, w) = nodal_rule(&s.kind);
            for fi in 0..s.facets.len() {
                for (n, pt) in pts.iter().enumerate() {
                    let ln = s.data[s.lnode[fi][n]].ln;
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
                }
            }
        }
        out
    }

    /// FEBio's frictionless node stiffness: one (node + secondary facet) matrix per
    /// facet node with a projection
    pub fn stiffness(&self, x0: &[[f64; 3]], x: &[[f64; 3]]) -> Vec<ContactMatrix> {
        let p = &self.params;
        let mut out = Vec::new();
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
                    let mut ke = node_stiffness(ms, pme, d, p.penalty * d.eps, p.knmult, x);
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

    /// augmented Lagrangian update (FESlidingInterface::Augment, frictionless)
    pub fn augment(&mut self, naug: usize) -> bool {
        let p = self.params.clone();
        if !p.laugon {
            return true;
        }
        let both = || [&self.primary, &self.secondary];
        let norm_l0 = both()
            .iter()
            .flat_map(|s| s.data.iter())
            .map(|d| d.lm * d.lm)
            .sum::<f64>()
            .sqrt();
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
        if !conv {
            for s in [&mut self.primary, &mut self.secondary] {
                for d in s.data.iter_mut() {
                    d.lm = (d.lm + p.penalty * d.eps * d.gap).max(0.0);
                }
            }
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
fn project(ss: &mut NodeSurface, ms: &NodeSurface, x: &[[f64; 3]], p: &NodeFacetParams) {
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
                pme = match ms.project_node(node, &q, p.search_tol, p.search_radius, x) {
                    Some((f, rs, qq)) => {
                        d.rs = rs;
                        q = qq;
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
                let (_, _, t0, t1) = ms.eval(e, d.rs[0], d.rs[1], x);
                d.nu = unit(cross(&t0, &t1));
                d.gap = -dot(&d.nu, &sub(&xn, &q));
            }
            None => {
                d.gap = 0.0;
                d.lm = 0.0;
            }
        }
        ss.data[i] = d;
    }
}

/// FESlidingInterface::ContactNodalStiffness, frictionless (without the area weight)
fn node_stiffness(
    ms: &NodeSurface,
    pme: usize,
    d: &NodePoint,
    eps: f64,
    knmult: f64,
    x: &[[f64; 3]],
) -> Vec<Vec<f64>> {
    let nm = ms.facets[pme].len();
    let nd = 3 * (1 + nm);
    let (r, s) = (d.rs[0], d.rs[1]);
    let gap = d.gap;
    let lm = d.lm;
    let tn = (lm + eps * gap).max(0.0);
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
    let m = [
        [dot(&tau0, &tau0), dot(&tau0, &tau1)],
        [dot(&tau1, &tau0), dot(&tau1, &tau1)],
    ];
    let di = 1.0 / (m[0][0] * m[1][1] - m[0][1] * m[1][0]);
    let mi = [[m[1][1] * di, -m[0][1] * di], [-m[1][0] * di, m[0][0] * di]];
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
    let mut nb1 = vec![0.0; nd];
    let mut nb2 = vec![0.0; nd];
    for k in 0..nd {
        d1[k] = (1.0 / det_a) * (a[1][1] * (t1[k] + gap * n1[k]) - a[0][1] * (t2[k] + gap * n2[k]));
        d2[k] = (1.0 / det_a) * (a[0][0] * (t2[k] + gap * n2[k]) - a[0][1] * (t1[k] + gap * n1[k]));
    }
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
    ke
}
