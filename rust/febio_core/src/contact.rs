//! Sliding contact (ROADMAP 4.7, 4.8): FEBio's frictionless `sliding-elastic` interface
//! (FEBioMech/FESlidingElasticInterface.cpp; `sliding-tension-compression` in 2.5 files)
//! and its `sliding2` interface (FEBioMix/FESlidingInterface2.cpp) without biphasic
//! surfaces. Both share the projection, gap, auto penalty, forces and stiffness terms;
//! they differ where noted ([`SlidingKind`]).
//!
//! * Integration points of the primary surface (and, with `two_pass`, of the secondary
//!   one) are projected along their current normal nu onto the opposite surface, with
//!   FEBio's octree search (FECore/FEOctree.cpp, max 5 levels, 32 facets per leaf) and
//!   its ray-facet intersection (FECore/FESurface.cpp IntersectTri / IntersectQuad).
//! * Gap g = nu·(x - q) (positive when penetrating), normal traction
//!   p = <lambda + eps g>, t = -p nu on the primary point; the contact forces
//!   +H_a t dA on primary nodes and -H_b t dA on secondary nodes (FEBio's residual
//!   contributions, i.e. forces acting on the nodes).
//! * Penalty eps = penalty * (auto penalty: the facet's parent element, 1 / (n·C⁻¹·n)
//!   · area / volume at the reference state, FEContactInterface::AutoPenalty).
//! * Augmented Lagrangian updates lambda <- <lambda + eps g> (FEBio's `Augment`).
//! * Stiffness: FEBio's frictionless slip stiffness (knmult = 0).
//! * Reported contact pressure: <lambda + eps g>, plus, with `two_pass`, the opposite
//!   surface's pressure interpolated at the projection (UpdateContactPressures).
#![allow(clippy::needless_range_loop)]
use crate::element::{det3, ElementTraits, Mat3};
use crate::material::{from_model, Point};
use crate::model::{ElemType, Model, Node};
use crate::surface::{cross, facet_shape, skew, FacetTraits};

/// Contact data of one integration point (FESlidingElasticSurface::Data).
#[derive(Clone, Copy, Debug, Default)]
pub struct ContactPoint {
    pub gap: f64,
    pub nu: [f64; 3],
    /// projection: facet of the opposite surface and its parametric coordinates
    pub pme: Option<usize>,
    pub rs: [f64; 2],
    /// normal Lagrange multiplier
    pub lmd: f64,
    /// auto-penalty factor of the facet
    pub epsn: f64,
    /// reported contact pressure and traction
    pub ln: f64,
    pub tr: [f64; 3],
}

impl ContactPoint {
    fn release(&mut self) {
        self.pme = None;
        self.lmd = 0.0;
        self.tr = [0.0; 3];
        self.ln = 0.0;
    }
}

/// position, shape functions H, dH/dr, dH/ds and covariant base vectors at a point of a
/// facet
type FacetPoint = ([f64; 3], Vec<f64>, Vec<f64>, Vec<f64>, [f64; 3], [f64; 3]);

/// One side of a contact interface.
#[derive(Clone, Debug)]
pub struct ContactSurface {
    pub name: String,
    pub kind: ElemType,
    /// facets: 0-based global node indices
    pub facets: Vec<Vec<usize>>,
    pub traits: FacetTraits,
    /// surface nodes in order of first appearance (FESurface::InitSurface)
    pub nodes: Vec<usize>,
    /// integration point data, [facet][point]
    pub pts: Vec<Vec<ContactPoint>>,
    /// node projection of integration-point values (FEElement::project_to_nodes)
    proj: Vec<Vec<f64>>,
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: &[f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(&a);
    if n != 0.0 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        a
    }
}

fn sub(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// inverse of a square matrix (Gauss-Jordan with partial pivoting)
fn inverse(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    for c in 0..n {
        let p = (c..n)
            .max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))
            .unwrap();
        m.swap(c, p);
        inv.swap(c, p);
        let d = m[c][c];
        for j in 0..n {
            m[c][j] /= d;
            inv[c][j] /= d;
        }
        for i in 0..n {
            if i != c {
                let f = m[i][c];
                if f != 0.0 {
                    for j in 0..n {
                        m[i][j] -= f * m[c][j];
                        inv[i][j] -= f * inv[c][j];
                    }
                }
            }
        }
    }
    inv
}

impl ContactSurface {
    pub fn new(name: &str, facets: &[(ElemType, Vec<usize>)]) -> Result<ContactSurface, String> {
        let kind = facets
            .first()
            .map(|f| f.0.clone())
            .ok_or_else(|| format!("contact surface {name} is empty"))?;
        if facets.iter().any(|f| f.0 != kind) {
            return Err(format!("contact surface {name}: mixed facet types"));
        }
        if !matches!(kind, ElemType::Quad4 | ElemType::Tri3 | ElemType::Tri6) {
            return Err(format!(
                "contact surface {name}: {kind:?} facets not supported"
            ));
        }
        let traits = FacetTraits::new(&kind)?;
        let mut nodes = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for (_, f) in facets {
            for &a in f {
                if seen.insert(a) {
                    nodes.push(a);
                }
            }
        }
        let nint = traits.weights.len();
        let nn = facets[0].1.len();
        // projection to the nodes: H^-1 when there are as many points as nodes, else the
        // least-squares (H^T H)^-1 H^T
        let proj = if nint == nn {
            inverse(&traits.h)
        } else {
            let mut hth = vec![vec![0.0; nn]; nn];
            for i in 0..nn {
                for j in 0..nn {
                    for g in 0..nint {
                        hth[i][j] += traits.h[g][i] * traits.h[g][j];
                    }
                }
            }
            let ai = inverse(&hth);
            (0..nn)
                .map(|i| {
                    (0..nint)
                        .map(|g| (0..nn).map(|k| ai[i][k] * traits.h[g][k]).sum())
                        .collect()
                })
                .collect()
        };
        Ok(ContactSurface {
            name: name.to_string(),
            kind,
            facets: facets.iter().map(|f| f.1.clone()).collect(),
            pts: vec![vec![ContactPoint::default(); nint]; facets.len()],
            traits,
            nodes,
            proj,
        })
    }

    fn xe(&self, f: usize, x: &[[f64; 3]]) -> Vec<[f64; 3]> {
        self.facets[f].iter().map(|&a| x[a]).collect()
    }

    /// position and covariant base vectors at integration point g of facet f
    fn point(&self, f: usize, g: usize, x: &[[f64; 3]]) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let xe = self.xe(f, x);
        let mut r = [0.0; 3];
        for (a, xa) in xe.iter().enumerate() {
            for i in 0..3 {
                r[i] += xa[i] * self.traits.h[g][a];
            }
        }
        let (xr, xs) = self.traits.tangents(&xe, g);
        (r, xr, xs)
    }

    /// position, shape functions and covariant base vectors at (r, s) of facet f
    fn at(&self, f: usize, rs: [f64; 2], x: &[[f64; 3]]) -> FacetPoint {
        let (h, hr, hs) = facet_shape(&self.kind, rs[0], rs[1]);
        let (mut q, mut gr, mut gs) = ([0.0; 3], [0.0; 3], [0.0; 3]);
        for (a, &n) in self.facets[f].iter().enumerate() {
            for i in 0..3 {
                q[i] += x[n][i] * h[a];
                gr[i] += x[n][i] * hr[a];
                gs[i] += x[n][i] * hs[a];
            }
        }
        (q, h, hr, hs, gr, gs)
    }

    /// FEBio's ray-facet intersection: ray r + l n; returns (r, s) and l
    fn intersect(
        &self,
        f: usize,
        r: &[f64; 3],
        n: &[f64; 3],
        eps: f64,
        x: &[[f64; 3]],
    ) -> Option<([f64; 2], f64)> {
        let y = self.xe(f, x);
        match self.kind {
            ElemType::Tri3 => intersect_tri(&[y[0], y[1], y[2]], r, n, eps),
            ElemType::Quad4 => intersect_quad(&[y[0], y[1], y[2], y[3]], r, n, eps),
            ElemType::Tri6 => intersect_tri6(&[y[0], y[1], y[2], y[3], y[4], y[5]], r, n, eps),
            _ => None,
        }
    }
}

fn intersect_tri(
    y: &[[f64; 3]; 3],
    r: &[f64; 3],
    n: &[f64; 3],
    eps: f64,
) -> Option<([f64; 2], f64)> {
    let e0 = sub(&y[1], &y[0]);
    let e1 = sub(&y[2], &y[0]);
    let m = unit(cross(&e0, &e1));
    let d = dot(n, &m);
    if d < 0.0 {
        let g = dot(&m, &sub(&y[0], r)) / d;
        let q = [r[0] + n[0] * g, r[1] + n[1] * g, r[2] + n[2] * g];
        let gm = [
            [dot(&e0, &e0), dot(&e0, &e1)],
            [dot(&e1, &e0), dot(&e1, &e1)],
        ];
        let di = 1.0 / (gm[0][0] * gm[1][1] - gm[0][1] * gm[1][0]);
        let gi = [
            [gm[1][1] * di, -gm[0][1] * di],
            [-gm[1][0] * di, gm[0][0] * di],
        ];
        let ed0 = [
            e0[0] * gi[0][0] + e1[0] * gi[0][1],
            e0[1] * gi[0][0] + e1[1] * gi[0][1],
            e0[2] * gi[0][0] + e1[2] * gi[0][1],
        ];
        let ed1 = [
            e0[0] * gi[1][0] + e1[0] * gi[1][1],
            e0[1] * gi[1][0] + e1[1] * gi[1][1],
            e0[2] * gi[1][0] + e1[2] * gi[1][1],
        ];
        let dq = sub(&q, &y[0]);
        let rs = [dot(&ed0, &dq), dot(&ed1, &dq)];
        if rs[0] >= -eps && rs[1] >= -eps && rs[0] + rs[1] <= 1.0 + eps {
            return Some((rs, g));
        }
    }
    None
}

fn intersect_quad(
    y: &[[f64; 3]; 4],
    r: &[f64; 3],
    n: &[f64; 3],
    eps: f64,
) -> Option<([f64; 2], f64)> {
    let (rp, sp, g0) = if let Some((rs, g)) = intersect_tri(&[y[0], y[1], y[3]], r, n, eps) {
        (-1.0 + 2.0 * rs[0], -1.0 + 2.0 * rs[1], g)
    } else if let Some((rs, g)) = intersect_tri(&[y[2], y[3], y[1]], r, n, eps) {
        (1.0 - 2.0 * rs[0], 1.0 - 2.0 * rs[1], g)
    } else {
        return None;
    };
    // Newton iterations on r + n l3 = x(l1, l2)
    let (mut l1, mut l2, mut l3) = (rp, sp, g0);
    let maxn = 5;
    let mut nn = 0;
    let (mut f1, mut f2);
    loop {
        let h = [
            0.25 * (1.0 - l1) * (1.0 - l2),
            0.25 * (1.0 + l1) * (1.0 - l2),
            0.25 * (1.0 + l1) * (1.0 + l2),
            0.25 * (1.0 - l1) * (1.0 + l2),
        ];
        let h1 = [
            -0.25 * (1.0 - l2),
            0.25 * (1.0 - l2),
            0.25 * (1.0 + l2),
            -0.25 * (1.0 + l2),
        ];
        let h2 = [
            -0.25 * (1.0 - l1),
            -0.25 * (1.0 + l1),
            0.25 * (1.0 + l1),
            0.25 * (1.0 - l1),
        ];
        let mut f = [0.0; 3];
        f1 = [0.0; 3];
        f2 = [0.0; 3];
        for i in 0..3 {
            f[i] = r[i] + n[i] * l3
                - y[0][i] * h[0]
                - y[1][i] * h[1]
                - y[2][i] * h[2]
                - y[3][i] * h[3];
            f1[i] = -y[0][i] * h1[0] - y[1][i] * h1[1] - y[2][i] * h1[2] - y[3][i] * h1[3];
            f2[i] = -y[0][i] * h2[0] - y[1][i] * h2[1] - y[2][i] * h2[2] - y[3][i] * h2[3];
        }
        let a: Mat3 = [
            [f1[0], f2[0], n[0]],
            [f1[1], f2[1], n[1]],
            [f1[2], f2[2], n[2]],
        ];
        let ai = crate::element::inv3(&a, det3(&a));
        let dx = [
            -(ai[0][0] * f[0] + ai[0][1] * f[1] + ai[0][2] * f[2]),
            -(ai[1][0] * f[0] + ai[1][1] * f[1] + ai[1][2] * f[2]),
            -(ai[2][0] * f[0] + ai[2][1] * f[1] + ai[2][2] * f[2]),
        ];
        l1 += dx[0];
        l2 += dx[1];
        l3 += dx[2];
        nn += 1;
        if !(norm(&dx) > 1e-7 && nn < maxn) {
            break;
        }
    }
    if nn == maxn {
        return None;
    }
    // the facet must face the ray
    let nu2 = unit(cross(&f1, &f2));
    if dot(n, &nu2) > 0.0 {
        return None;
    }
    if l1 >= -1.0 - eps && l1 <= 1.0 + eps && l2 >= -1.0 - eps && l2 <= 1.0 + eps {
        return Some(([l1, l2], l3));
    }
    None
}

fn intersect_tri6(
    y: &[[f64; 3]; 6],
    r: &[f64; 3],
    n: &[f64; 3],
    eps: f64,
) -> Option<([f64; 2], f64)> {
    // the four sub-triangles of the six nodes
    type SubTri = ([usize; 3], fn([f64; 2]) -> [f64; 2]);
    let subs: [SubTri; 4] = [
        ([0, 3, 5], |q| [q[0] / 2.0, q[1] / 2.0]),
        ([3, 1, 4], |q| [0.5 + q[0] / 2.0, q[1] / 2.0]),
        ([5, 4, 2], |q| [q[0] / 2.0, 0.5 + q[1] / 2.0]),
        ([4, 5, 3], |q| [0.5 - q[0] / 2.0, 0.5 - q[1] / 2.0]),
    ];
    let mut start = None;
    for (ix, map) in subs.iter() {
        if let Some((q, g)) = intersect_tri(&[y[ix[0]], y[ix[1]], y[ix[2]]], r, n, eps) {
            start = Some((map(q), g));
            break;
        }
    }
    let (rs0, g0) = start?;
    let (mut l1, mut l2, mut l3) = (rs0[0], rs0[1], g0);
    let maxn = 10;
    let mut nn = 0;
    let (mut f1, mut f2);
    loop {
        let l0 = 1.0 - l1 - l2;
        let h = [
            l0 * (2.0 * l0 - 1.0),
            l1 * (2.0 * l1 - 1.0),
            l2 * (2.0 * l2 - 1.0),
            4.0 * l0 * l1,
            4.0 * l1 * l2,
            4.0 * l2 * l0,
        ];
        let h1 = [
            -3.0 + 4.0 * l1 + 4.0 * l2,
            4.0 * l1 - 1.0,
            0.0,
            4.0 - 8.0 * l1 - 4.0 * l2,
            4.0 * l2,
            -4.0 * l2,
        ];
        let h2 = [
            -3.0 + 4.0 * l2 + 4.0 * l1,
            0.0,
            4.0 * l2 - 1.0,
            -4.0 * l1,
            4.0 * l1,
            4.0 - 8.0 * l2 - 4.0 * l1,
        ];
        let mut f = [0.0; 3];
        f1 = [0.0; 3];
        f2 = [0.0; 3];
        for i in 0..3 {
            f[i] = r[i] + n[i] * l3;
            for a in 0..6 {
                f[i] -= y[a][i] * h[a];
                f1[i] -= y[a][i] * h1[a];
                f2[i] -= y[a][i] * h2[a];
            }
        }
        let a: Mat3 = [
            [f1[0], f2[0], n[0]],
            [f1[1], f2[1], n[1]],
            [f1[2], f2[2], n[2]],
        ];
        let ai = crate::element::inv3(&a, det3(&a));
        let dx = [
            -(ai[0][0] * f[0] + ai[0][1] * f[1] + ai[0][2] * f[2]),
            -(ai[1][0] * f[0] + ai[1][1] * f[1] + ai[1][2] * f[2]),
            -(ai[2][0] * f[0] + ai[2][1] * f[1] + ai[2][2] * f[2]),
        ];
        l1 += dx[0];
        l2 += dx[1];
        l3 += dx[2];
        nn += 1;
        if !(norm(&dx) > 1e-7 && nn < maxn) {
            break;
        }
    }
    if nn == maxn {
        return None;
    }
    let nu2 = unit(cross(&f1, &f2));
    if dot(n, &nu2) > 0.0 {
        return None;
    }
    if l1 >= -eps && l2 >= -eps && l1 + l2 <= 1.0 + eps {
        return Some(([l1, l2], l3));
    }
    None
}

/// FEBio's octree over the facets of a surface (FECore/FEOctree.cpp).
struct Octree {
    boxes: Vec<([f64; 3], [f64; 3])>,
    root: OtNode,
}

struct OtNode {
    cmin: [f64; 3],
    cmax: [f64; 3],
    level: usize,
    selist: Vec<usize>,
    children: Vec<OtNode>,
}

const MAX_LEVEL: usize = 5;
const MAX_ELEM: usize = 32;

impl OtNode {
    fn create_children(&mut self, boxes: &[([f64; 3], [f64; 3])]) {
        let dc = [
            (self.cmax[0] - self.cmin[0]) / 2.0,
            (self.cmax[1] - self.cmin[1]) / 2.0,
            (self.cmax[2] - self.cmin[2]) / 2.0,
        ];
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let (fi, fj, fk) = (i as f64, j as f64, k as f64);
                    let cmin = [
                        self.cmin[0] + fi * dc[0],
                        self.cmin[1] + fj * dc[1],
                        self.cmin[2] + fk * dc[2],
                    ];
                    let cmax = [
                        self.cmax[0] - (1.0 - fi) * dc[0],
                        self.cmax[1] - (1.0 - fj) * dc[1],
                        self.cmax[2] - (1.0 - fk) * dc[2],
                    ];
                    let selist: Vec<usize> = self
                        .selist
                        .iter()
                        .copied()
                        .filter(|&e| {
                            let (fmin, fmax) = &boxes[e];
                            !((fmax[0] < cmin[0])
                                || (fmin[0] > cmax[0])
                                || (fmax[1] < cmin[1])
                                || (fmin[1] > cmax[1])
                                || (fmax[2] < cmin[2])
                                || (fmin[2] > cmax[2]))
                        })
                        .collect();
                    let mut node = OtNode {
                        cmin,
                        cmax,
                        level: self.level + 1,
                        selist,
                        children: Vec::new(),
                    };
                    if !node.selist.is_empty()
                        && node.level < MAX_LEVEL
                        && node.selist.len() > MAX_ELEM
                    {
                        node.create_children(boxes);
                    }
                    self.children.push(node);
                }
            }
        }
    }

    fn ray_intersects(&self, p: &[f64; 3], n: &[f64; 3]) -> bool {
        let (cmin, cmax) = (&self.cmin, &self.cmax);
        // faces normal to axis a; b, c the other two axes
        for (a, b, c) in [(0, 1, 2), (1, 0, 2), (2, 0, 1)] {
            if n[a] != 0.0 {
                for face in [cmin[a], cmax[a]] {
                    let t = (face - p[a]) / n[a];
                    let u = p[b] + t * n[b];
                    let v = p[c] + t * n[c];
                    if u >= cmin[b] && u <= cmax[b] && v >= cmin[c] && v <= cmax[c] {
                        return true;
                    }
                }
            }
        }
        false
    }
}

impl Octree {
    fn new(s: &ContactSurface, x: &[[f64; 3]], stol: f64) -> Octree {
        let boxes: Vec<([f64; 3], [f64; 3])> = s
            .facets
            .iter()
            .map(|f| {
                let mut fmin = x[f[0]];
                let mut fmax = x[f[0]];
                for &a in &f[1..] {
                    for i in 0..3 {
                        if x[a][i] < fmin[i] {
                            fmin[i] = x[a][i];
                        }
                        if x[a][i] > fmax[i] {
                            fmax[i] = x[a][i];
                        }
                    }
                }
                (fmin, fmax)
            })
            .collect();
        // bounding box of the surface nodes (FEBio's update, with "else if")
        let mut cmin = x[s.nodes[0]];
        let mut cmax = cmin;
        for &a in &s.nodes[1..] {
            for i in 0..3 {
                if x[a][i] < cmin[i] {
                    cmin[i] = x[a][i];
                } else if x[a][i] > cmax[i] {
                    cmax[i] = x[a][i];
                }
            }
        }
        let d = norm(&sub(&cmax, &cmin)) * stol;
        for i in 0..3 {
            cmin[i] -= d;
            cmax[i] += d;
        }
        let mut root = OtNode {
            cmin,
            cmax,
            level: 0,
            selist: (0..s.facets.len()).collect(),
            children: Vec::new(),
        };
        if !root.selist.is_empty() && root.level < MAX_LEVEL && root.selist.len() > MAX_ELEM {
            root.create_children(&boxes);
        }
        Octree { boxes, root }
    }

    /// facets of the leaves the ray (p, n) passes through within srad of p, in FEBio's
    /// visiting order (depth first, last child first; duplicates kept)
    fn visit(&self, p: &[f64; 3], n: &[f64; 3], srad: f64, mut cb: impl FnMut(usize)) {
        let _ = &self.boxes;
        let mut stack = vec![&self.root];
        while let Some(node) = stack.pop() {
            let (cmin, cmax) = (&node.cmin, &node.cmax);
            let within = (0..3).all(|i| cmin[i] - srad <= p[i] && cmax[i] + srad >= p[i]);
            if within && node.ray_intersects(p, n) {
                if node.children.is_empty() {
                    for &e in &node.selist {
                        cb(e);
                    }
                } else {
                    for c in &node.children {
                        stack.push(c);
                    }
                }
            }
        }
    }
}

/// Which FEBio interface: the two differ in when a point is released, in the reported
/// pressures, in the stiffness options and in the augmentation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SlidingKind {
    /// `sliding-elastic`: a point is released when lambda + eps g < 0 (keeping its
    /// gap) or when no projection is found; augmentation re-projects the surfaces.
    Elastic,
    /// `sliding2`: a point is released (gap set to 0) unless lambda + eps g >= 0 and
    /// g <= search radius; higher-order stiffness terms scaled by `knmult`, optionally
    /// symmetrized; FEBio's two-pass pressure adds the primary element's own point
    /// pressures interpolated at the projection.
    Sliding2,
}

/// Parameters of a sliding interface (FEBio names and defaults).
#[derive(Clone, Debug)]
pub struct SlidingElasticParams {
    pub laugon: bool,
    pub tolerance: f64,
    pub gaptol: f64,
    pub penalty: f64,
    pub auto_penalty: bool,
    pub two_pass: bool,
    pub search_tol: f64,
    pub search_radius: f64,
    pub symmetric_stiffness: bool,
    pub tension: bool,
    pub minaug: usize,
    pub maxaug: usize,
    pub offset: f64,
    /// sliding2: multiplier of the higher-order stiffness terms (default 1)
    pub knmult: f64,
}

impl Default for SlidingElasticParams {
    fn default() -> Self {
        SlidingElasticParams {
            laugon: false,
            tolerance: 0.1,
            gaptol: 0.0,
            penalty: 1.0,
            auto_penalty: false,
            two_pass: false,
            search_tol: 0.01,
            search_radius: 1.0,
            symmetric_stiffness: true,
            tension: false,
            minaug: 0,
            maxaug: 10,
            offset: 0.0,
            knmult: 0.0,
        }
    }
}

/// A sliding contact interface (sliding-elastic or sliding2).
#[derive(Clone, Debug)]
pub struct SlidingInterface {
    pub name: String,
    pub kind: SlidingKind,
    pub params: SlidingElasticParams,
    pub primary: ContactSurface,
    pub secondary: ContactSurface,
}

/// The 4.7 name of [`SlidingInterface`].
pub type SlidingElastic = SlidingInterface;

/// One element-level stiffness contribution: nodes (primary facet nodes, then the
/// secondary facet nodes) and its (3n x 3n) matrix, FEBio's sign convention
/// (K = -d(contact forces)/dx).
pub type ContactMatrix = (Vec<usize>, Vec<Vec<f64>>);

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

impl SlidingInterface {
    /// all sliding-elastic and sliding2 interfaces of `<Contact>`
    pub fn from_model(m: &Model) -> Result<Vec<SlidingInterface>, String> {
        let mut out = Vec::new();
        let Some(sec) = m.section("Contact") else {
            return Ok(out);
        };
        for c in sec.children_named("contact") {
            let ty = c.attr("type").unwrap_or("");
            let kind = match ty {
                "sliding-elastic" | "sliding-tension-compression" => SlidingKind::Elastic,
                "sliding2" => SlidingKind::Sliding2,
                _ => continue,
            };
            let s2 = kind == SlidingKind::Sliding2;
            let name = c.attr("name").unwrap_or("").to_string();
            let pair = c
                .attr("surface_pair")
                .ok_or("contact without surface_pair")?;
            let (pn, sn) = m
                .surface_pairs
                .get(pair)
                .ok_or_else(|| format!("unknown surface pair {pair}"))?;
            let surf = |s: &str| -> Result<ContactSurface, String> {
                let f = m
                    .surfaces
                    .get(s)
                    .ok_or_else(|| format!("unknown surface {s}"))?;
                ContactSurface::new(s, f)
            };
            let mut p = SlidingElasticParams {
                knmult: if s2 { 1.0 } else { 0.0 },
                ..Default::default()
            };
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
                    "symmetric_stiffness" => p.symmetric_stiffness = flag(v)?,
                    "tension" if !s2 => p.tension = flag(v)?,
                    "minaug" => p.minaug = num(k)? as usize,
                    "maxaug" => p.maxaug = num(k)? as usize,
                    "offset" if !s2 => p.offset = num(k)?,
                    "knmult" if s2 => p.knmult = num(k)?,
                    // segment updates every iteration (0) is FEBio's default
                    "seg_up" if num(k)? == 0.0 => {}
                    "fric_coeff" if !s2 && num(k)? == 0.0 => {}
                    // biphasic-surface parameters of sliding2 (no effect on elastic surfaces)
                    "ptol" | "pressure_penalty" | "dual_proj" if s2 => {}
                    "knmult"
                    | "update_penalty"
                    | "node_reloc"
                    | "smooth_aug"
                    | "flip_primary"
                    | "flip_secondary"
                    | "shell_bottom_primary"
                    | "shell_bottom_secondary"
                        if flag(v) == Ok(false) => {}
                    o => {
                        return Err(format!(
                            "{ty} {name}: <{o}>{}</{o}> not supported",
                            v.trim()
                        ))
                    }
                }
            }
            out.push(SlidingInterface {
                name,
                kind,
                params: p,
                primary: surf(pn)?,
                secondary: surf(sn)?,
            });
        }
        Ok(out)
    }

    fn surfaces(&self, pass: usize) -> (&ContactSurface, &ContactSurface) {
        if pass == 0 {
            (&self.primary, &self.secondary)
        } else {
            (&self.secondary, &self.primary)
        }
    }

    fn passes(&self) -> usize {
        if self.params.two_pass {
            2
        } else {
            1
        }
    }

    /// FEBio's auto penalty for every facet of both surfaces, from the reference state
    /// (sets epsn = 1 when auto_penalty is off)
    pub fn init_penalty(&mut self, m: &Model) -> Result<(), String> {
        let auto = self.params.auto_penalty;
        for s in [&mut self.primary, &mut self.secondary] {
            for f in 0..s.facets.len() {
                let eps = if auto {
                    auto_penalty_facet(m, &s.facets[f], &s.traits, &s.kind, None)?
                } else {
                    1.0
                };
                for p in s.pts[f].iter_mut() {
                    p.epsn = eps;
                }
            }
        }
        Ok(())
    }

    /// project both surfaces at current positions x and update the contact pressures
    /// (FEBio's `Update`)
    pub fn update(&mut self, x: &[[f64; 3]]) {
        let p = self.params.clone();
        project(&mut self.primary, &self.secondary, x, &p, self.kind);
        if p.two_pass {
            project(&mut self.secondary, &self.primary, x, &p, self.kind);
        }
        self.update_pressures();
    }

    fn update_pressures(&mut self) {
        let p = &self.params;
        let br = |v: f64| if p.tension { v } else { v.max(0.0) };
        for pass in 0..self.passes() {
            let (ss, ms) = self.surfaces(pass);
            let mut new = ss.pts.clone();
            for (f, pts) in ss.pts.iter().enumerate() {
                for (g, sd) in pts.iter().enumerate() {
                    let eps = p.penalty * sd.epsn;
                    let ln = br(sd.lmd + eps * sd.gap);
                    let mut tr = [-sd.nu[0] * ln, -sd.nu[1] * ln, -sd.nu[2] * ln];
                    let mut ln_tot = ln;
                    if let (true, Some(_), SlidingKind::Sliding2) = (p.two_pass, sd.pme, self.kind)
                    {
                        // FEBio reads the primary element's own points here (not the
                        // projected facet's) and interpolates them at the projection
                        let mint = ms.traits.weights.len().min(pts.len());
                        let ti: Vec<f64> = pts[..mint]
                            .iter()
                            .map(|q| (q.lmd + p.penalty * q.epsn * q.gap).max(0.0))
                            .collect();
                        let (h, _, _) = facet_shape(&ms.kind, sd.rs[0], sd.rs[1]);
                        let mut lnm = 0.0;
                        for (a, ha) in h.iter().enumerate() {
                            let tn: f64 = (0..mint).map(|j| ms.proj[a][j] * ti[j]).sum();
                            lnm += ha * tn;
                        }
                        ln_tot += lnm.max(0.0);
                    } else if let (true, Some(pme)) = (p.two_pass, sd.pme) {
                        let mpts = &ms.pts[pme];
                        let pi: Vec<f64> = mpts
                            .iter()
                            .map(|md| br(md.lmd + p.penalty * md.epsn * md.gap))
                            .collect();
                        let (h, _, _) = facet_shape(&ms.kind, sd.rs[0], sd.rs[1]);
                        let (mut lnm, mut trac) = (0.0, [0.0; 3]);
                        for (a, ha) in h.iter().enumerate() {
                            let mut pn = 0.0;
                            let mut tn = [0.0; 3];
                            for (j, md) in mpts.iter().enumerate() {
                                let w = ms.proj[a][j];
                                pn += w * pi[j];
                                for i in 0..3 {
                                    tn[i] += w * (-md.nu[i] * pi[j]);
                                }
                            }
                            lnm += ha * pn;
                            for i in 0..3 {
                                trac[i] += ha * tn[i];
                            }
                        }
                        ln_tot += br(lnm);
                        for i in 0..3 {
                            tr[i] -= trac[i];
                        }
                    }
                    new[f][g].ln = ln_tot;
                    new[f][g].tr = tr;
                }
            }
            if pass == 0 {
                self.primary.pts = new;
            } else {
                self.secondary.pts = new;
            }
        }
    }

    /// normal contact pressure p = <lambda + eps g> of a point, releasing it when it is
    /// not in contact (FEBio's ContactTraction, frictionless)
    fn pressure(p: &SlidingElasticParams, kind: SlidingKind, d: &mut ContactPoint) -> f64 {
        if kind == SlidingKind::Sliding2 {
            // sliding2 releases points only when projecting
            return match d.pme {
                Some(_) => (d.lmd + p.penalty * d.epsn * d.gap).max(0.0),
                None => 0.0,
            };
        }
        if d.pme.is_none() {
            if !p.tension {
                d.release();
            }
            return 0.0;
        }
        let ln = d.lmd + p.penalty * d.epsn * d.gap;
        if !p.tension && ln <= 0.0 {
            d.release();
            return 0.0;
        }
        ln
    }

    /// Add the contact forces at current positions x to f (forces acting on the nodes:
    /// FEBio's residual contributions). Releases points that are not in contact.
    pub fn add_forces(&mut self, x: &[[f64; 3]], f: &mut [[f64; 3]]) {
        let p = self.params.clone();
        let kind = self.kind;
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&mut self.primary, &self.secondary)
            } else {
                (&mut self.secondary, &self.primary)
            };
            for fi in 0..ss.facets.len() {
                for g in 0..ss.traits.weights.len() {
                    let (_, xr, xs) = ss.point(fi, g, x);
                    let da = norm(&cross(&xr, &xs)) * ss.traits.weights[g];
                    let mut d = ss.pts[fi][g];
                    let pn = Self::pressure(&p, kind, &mut d);
                    ss.pts[fi][g] = d;
                    let Some(pme) = d.pme else { continue };
                    if pn == 0.0 {
                        continue;
                    }
                    let t = [-pn * d.nu[0], -pn * d.nu[1], -pn * d.nu[2]];
                    let (h, _, _) = facet_shape(&ms.kind, d.rs[0], d.rs[1]);
                    for (a, &n) in ss.facets[fi].iter().enumerate() {
                        for i in 0..3 {
                            f[n][i] += ss.traits.h[g][a] * t[i] * da;
                        }
                    }
                    for (b, &n) in ms.facets[pme].iter().enumerate() {
                        for i in 0..3 {
                            f[n][i] -= h[b] * t[i] * da;
                        }
                    }
                }
            }
        }
    }

    /// total contact force on the primary and on the secondary surface (FEBio's m_Ft:
    /// the contact forces at each surface's nodes)
    pub fn surface_forces(&mut self, x: &[[f64; 3]]) -> [[f64; 3]; 2] {
        let mut f = vec![[0.0; 3]; x.len()];
        self.add_forces(x, &mut f);
        let mut out = [[0.0; 3]; 2];
        for (k, s) in [&self.primary, &self.secondary].into_iter().enumerate() {
            for &n in &s.nodes {
                for i in 0..3 {
                    out[k][i] += f[n][i];
                }
            }
        }
        out
    }

    /// FEBio's frictionless contact stiffness at current positions x: one matrix per
    /// integration point in contact. Releases points that are not in contact.
    pub fn stiffness(&mut self, x: &[[f64; 3]]) -> Vec<ContactMatrix> {
        let p = self.params.clone();
        let kind = self.kind;
        // sliding-elastic (frictionless) always includes the normal- and projection-
        // variation terms; sliding2 scales them by knmult and may symmetrize
        let (kbc, symm) = match kind {
            SlidingKind::Elastic => (1.0, false),
            SlidingKind::Sliding2 => (p.knmult, p.symmetric_stiffness),
        };
        let mut out = Vec::new();
        for pass in 0..self.passes() {
            let (ss, ms) = if pass == 0 {
                (&mut self.primary, &self.secondary)
            } else {
                (&mut self.secondary, &self.primary)
            };
            for fi in 0..ss.facets.len() {
                for g in 0..ss.traits.weights.len() {
                    let mut d = ss.pts[fi][g];
                    let pn = Self::pressure(&p, kind, &mut d);
                    ss.pts[fi][g] = d;
                    let Some(pme) = d.pme else { continue };
                    if pn == 0.0 {
                        continue;
                    }
                    out.push(point_stiffness(
                        ss,
                        fi,
                        g,
                        ms,
                        pme,
                        &d,
                        p.penalty * d.epsn,
                        pn,
                        x,
                        kbc,
                        symm,
                    ));
                }
            }
        }
        out
    }

    /// augmented Lagrangian update (FEBio's `Augment`); returns whether the
    /// augmentations have converged. Re-projects both surfaces at x.
    pub fn augment(&mut self, naug: usize, x: &[[f64; 3]]) -> bool {
        let p = self.params.clone();
        if self.kind == SlidingKind::Sliding2 {
            return self.augment_sliding2(naug);
        }
        if !p.laugon || (p.tolerance <= 0.0 && p.gaptol <= 0.0) {
            return true;
        }
        let mut norm0 = 0.0;
        for s in [&self.primary, &self.secondary] {
            for d in s.pts.iter().flatten() {
                norm0 += d.lmd * d.lmd;
            }
        }
        let (mut norm1, mut maxgap) = (0.0f64, 0.0f64);
        for s in [&mut self.primary, &mut self.secondary] {
            for d in s.pts.iter_mut().flatten() {
                let ln = d.lmd + p.penalty * d.epsn * d.gap;
                d.lmd = if p.tension { ln } else { ln.max(0.0) };
                if !p.tension && d.lmd <= 0.0 {
                    d.release();
                } else {
                    norm1 += d.lmd * d.lmd;
                    maxgap = maxgap.max(d.gap.abs());
                }
            }
        }
        let lnorm = if norm1 != 0.0 {
            ((norm1 - norm0) / norm1).abs()
        } else {
            (norm1 - norm0).abs()
        };
        let mut conv = true;
        if p.gaptol > 0.0 && maxgap > p.gaptol {
            conv = false;
        }
        if p.tolerance > 0.0 && lnorm > p.tolerance {
            conv = false;
        }
        if naug < p.minaug {
            conv = false;
        }
        if naug >= p.maxaug {
            conv = true;
        }
        project(&mut self.primary, &self.secondary, x, &p, self.kind);
        if p.two_pass {
            project(&mut self.secondary, &self.primary, x, &p, self.kind);
        }
        conv
    }

    /// FESlidingInterface2::Augment (elastic surfaces): lambda <- <lambda + eps g>; no
    /// release and no re-projection; pressures are updated once converged
    fn augment_sliding2(&mut self, naug: usize) -> bool {
        let p = self.params.clone();
        if !p.laugon {
            return true;
        }
        let mut norm0 = 0.0;
        for s in [&self.primary, &self.secondary] {
            for d in s.pts.iter().flatten() {
                norm0 += d.lmd * d.lmd;
            }
        }
        let (mut norm1, mut maxgap) = (0.0f64, 0.0f64);
        for s in [&mut self.primary, &mut self.secondary] {
            for d in s.pts.iter_mut().flatten() {
                let ln = d.lmd + p.penalty * d.epsn * d.gap;
                d.lmd = ln.max(0.0);
                norm1 += d.lmd * d.lmd;
                if ln > 0.0 {
                    maxgap = maxgap.max(d.gap.abs());
                }
            }
        }
        let lnorm = if norm1 != 0.0 {
            ((norm1 - norm0) / norm1).abs()
        } else {
            (norm1 - norm0).abs()
        };
        let mut conv = true;
        if p.gaptol > 0.0 && maxgap > p.gaptol {
            conv = false;
        }
        if p.tolerance > 0.0 && lnorm > p.tolerance {
            conv = false;
        }
        if naug < p.minaug {
            conv = false;
        }
        if naug >= p.maxaug {
            conv = true;
        }
        if conv {
            self.update_pressures();
        }
        conv
    }
}

/// FEBio's ProjectSurface: project the integration points of ss onto ms.
fn project(
    ss: &mut ContactSurface,
    ms: &ContactSurface,
    x: &[[f64; 3]],
    p: &SlidingElasticParams,
    kind: SlidingKind,
) {
    let ot = Octree::new(ms, x, p.search_tol);
    for f in 0..ss.facets.len() {
        for g in 0..ss.traits.weights.len() {
            let (r, xr, xs) = ss.point(f, g, x);
            let nu = unit(cross(&xr, &xs));
            let d = &mut ss.pts[f][g];
            let mut pme = d.pme;
            let mut rs = [0.0; 2];
            if let Some(e) = pme {
                match ms.intersect(e, &r, &nu, p.search_tol, x) {
                    Some((q, _)) => rs = q,
                    None => pme = None,
                }
            }
            if pme.is_none() {
                // closest intersection in the octree leaves near r (FENormalProjection)
                let mut best: Option<(usize, [f64; 2], f64)> = None;
                ot.visit(&r, &nu, p.search_radius, |e| {
                    if let Some((q, gl)) = ms.intersect(e, &r, &nu, p.search_tol, x) {
                        match best {
                            None if gl > -p.search_radius => best = Some((e, q, gl)),
                            Some((_, _, gb)) if gl < gb && gl > -p.search_radius => {
                                best = Some((e, q, gl))
                            }
                            _ => {}
                        }
                    }
                });
                if let Some((e, q, _)) = best {
                    pme = Some(e);
                    rs = q;
                }
            }
            d.pme = pme;
            d.nu = nu;
            if kind == SlidingKind::Sliding2 {
                if pme.is_some() {
                    d.rs = rs;
                }
                match pme {
                    Some(e) => {
                        let (q, ..) = ms.at(e, rs, x);
                        let gap = dot(&nu, &sub(&r, &q));
                        let ln = d.lmd + p.penalty * d.epsn * gap;
                        d.gap = if gap <= p.search_radius { gap } else { 0.0 };
                        if !(ln >= 0.0 && gap <= p.search_radius) {
                            d.lmd = 0.0;
                            d.gap = 0.0;
                            d.pme = None;
                        }
                    }
                    None => {
                        d.lmd = 0.0;
                        d.gap = 0.0;
                    }
                }
                continue;
            }
            match pme {
                Some(e) => {
                    d.rs = rs;
                    let (q, ..) = ms.at(e, rs, x);
                    let gap = dot(&nu, &sub(&r, &q)) + p.offset;
                    let eps = p.penalty * d.epsn;
                    let ln = d.lmd + eps * gap;
                    d.gap = if gap <= p.search_radius { gap } else { 0.0 };
                    if gap > p.search_radius || (!p.tension && ln < 0.0) {
                        d.release();
                    }
                }
                None => {
                    d.release();
                    d.gap = 0.0;
                }
            }
        }
    }
}

/// contravariant base vectors from covariant ones
fn contra(g0: &[f64; 3], g1: &[f64; 3]) -> ([f64; 3], [f64; 3]) {
    let m = [[dot(g0, g0), dot(g0, g1)], [dot(g1, g0), dot(g1, g1)]];
    let di = 1.0 / (m[0][0] * m[1][1] - m[0][1] * m[1][0]);
    let mi = [[m[1][1] * di, -m[0][1] * di], [-m[1][0] * di, m[0][0] * di]];
    let mut c0 = [0.0; 3];
    let mut c1 = [0.0; 3];
    for i in 0..3 {
        c0[i] = g0[i] * mi[0][0] + g1[i] * mi[0][1];
        c1[i] = g0[i] * mi[1][0] + g1[i] * mi[1][1];
    }
    (c0, c1)
}

/// FEBio's frictionless stiffness of one integration point: eps (nu x nu) N N, plus the
/// variations of the primary normal and of the projection, scaled by `kbc` and
/// symmetrized (0.5 (B + B^T)) when `symm` (sliding2's options; sliding-elastic: 1, no)
#[allow(clippy::too_many_arguments)]
fn point_stiffness(
    ss: &ContactSurface,
    f: usize,
    g: usize,
    ms: &ContactSurface,
    pme: usize,
    d: &ContactPoint,
    eps: f64,
    pn: f64,
    x: &[[f64; 3]],
    kbc: f64,
    symm: bool,
) -> ContactMatrix {
    let ns = ss.facets[f].len();
    let nm = ms.facets[pme].len();
    let nd = ns + nm;
    let mut ke = vec![vec![0.0; 3 * nd]; 3 * nd];
    let (_, gs0, gs1) = ss.point(f, g, x);
    let detj = norm(&cross(&gs0, &gs1));
    let w = ss.traits.weights[g];
    let nu = d.nu;
    let tn = -pn;
    let hs = &ss.traits.h[g];
    let (gsr, gss) = (&ss.traits.hr[g], &ss.traits.hs[g]);
    let (_, hm, gmr, gms, gm0, gm1) = ms.at(pme, d.rs, x);
    let (gmc0, gmc1) = contra(&gm0, &gm1);
    let nvec: Vec<f64> = hs.iter().copied().chain(hm.iter().map(|v| -v)).collect();
    // a. N x N term: eps (nu x nu)
    let tmp = detj * w;
    for l in 0..nd {
        for k in 0..nd {
            for i in 0..3 {
                for j in 0..3 {
                    ke[3 * k + i][3 * l + j] += tmp * nvec[k] * nvec[l] * eps * nu[i] * nu[j];
                }
            }
        }
    }
    // b, c accumulate in bm, added as kbc * bm (or its symmetric part)
    let mut bm = vec![vec![0.0; 3 * nd]; 3 * nd];
    // b. variation of the primary normal: As = (skew(g1) Gr - skew(g0) Gs) / J
    let (sk0, sk1) = (skew(&gs0), skew(&gs1));
    let tmpb = tn * detj * w;
    for l in 0..ns {
        let mut a_s = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                a_s[i][j] = (sk1[i][j] * gsr[l] - sk0[i][j] * gss[l]) / detj;
            }
        }
        for k in 0..nd {
            for i in 0..3 {
                for j in 0..3 {
                    bm[3 * k + i][3 * l + j] += tmpb * nvec[k] * a_s[i][j];
                }
            }
        }
    }
    // c. variation of the projection on the secondary surface: Pb = n x mb (in cm: its
    // symmetric form differs from the b-term's)
    let mut cm = vec![vec![0.0; 3 * nd]; 3 * nd];
    let nb = unit(cross(&gmc0, &gmc1));
    for k in 0..nm {
        let mb = [
            gmc0[0] * gmr[k] + gmc1[0] * gms[k],
            gmc0[1] * gmr[k] + gmc1[1] * gms[k],
            gmc0[2] * gmr[k] + gmc1[2] * gms[k],
        ];
        for l in 0..nd {
            for i in 0..3 {
                for j in 0..3 {
                    cm[3 * (k + ns) + i][3 * l + j] -= tmpb * nvec[l] * nb[i] * mb[j];
                }
            }
        }
    }
    // FEBio's symmetric sliding2 stiffness: 0.5 (B + B^T) for the b-term, but for the
    // c-term the mirrored contribution moves each 3x3 node block to the transposed block
    // position without transposing it
    let cmirror = |r: usize, c: usize| cm[3 * (c / 3) + r % 3][3 * (r / 3) + c % 3];
    for r in 0..3 * nd {
        for c in 0..3 * nd {
            ke[r][c] += if symm {
                0.5 * kbc * (bm[r][c] + bm[c][r] + cm[r][c] + cmirror(r, c))
            } else {
                kbc * (bm[r][c] + cm[r][c])
            };
        }
    }
    let nodes: Vec<usize> = ss.facets[f]
        .iter()
        .chain(ms.facets[pme].iter())
        .copied()
        .collect();
    (nodes, ke)
}

/// FEContactInterface::AutoPenalty for one facet (0 when it has no elastic parent element).
/// The facet area is integrated with the surface's rule `tr` (FESurface::FaceArea), or,
/// when given, with the nodal rule of node-on-facet surfaces (its weights).
pub fn auto_penalty_facet(
    m: &Model,
    facet: &[usize],
    tr: &FacetTraits,
    kind: &ElemType,
    nodal: Option<(&[[f64; 2]], &[f64])>,
) -> Result<f64, String> {
    // parent element: the first solid element containing all facet nodes
    let mut parent = None;
    'blocks: for b in m.blocks.iter().filter(|b| b.kind.is_solid()) {
        for e in 0..b.len() {
            let c = b.element(e);
            if facet.iter().all(|a| c.contains(a)) {
                parent = Some((b, e));
                break 'blocks;
            }
        }
    }
    let Some((b, e)) = parent else { return Ok(0.0) };
    let key = b.material.as_deref().unwrap_or("");
    let mk = m
        .material_index(key)
        .ok_or_else(|| format!("unknown material {key}"))?;
    if m.materials[mk].kind == "rigid body" {
        return Ok(0.0);
    }
    let mat = from_model(&m.materials[mk])?;
    let et = ElementTraits::new(&b.kind);
    let x0: Vec<[f64; 3]> = b.element(e).iter().map(|&a| m.nodes[a]).collect();
    let mut r0 = [0.0; 3];
    for (a, h) in et.h[0].iter().enumerate() {
        for i in 0..3 {
            r0[i] += h * x0[a][i];
        }
    }
    let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let c = mat.tangent(
        &id,
        &Point {
            q: mat.local_cs(&x0),
            r0,
        },
    );
    // FEBio's Voigt storage (xx, yy, zz, xy, yz, xz), inverted as a plain 6x6 matrix
    let v = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];
    let dm: Vec<Vec<f64>> = v
        .iter()
        .map(|&(i, j)| v.iter().map(|&(k, l)| c[i][j][k][l]).collect())
        .collect();
    let s = inverse(&dm);
    let vi = |i: usize, j: usize| -> usize {
        match (i.min(j), i.max(j)) {
            (0, 0) => 0,
            (1, 1) => 1,
            (2, 2) => 2,
            (0, 1) => 3,
            (1, 2) => 4,
            _ => 5,
        }
    };
    // normal at the facet's parametric center (0, 0), reference configuration
    let (_, hr, hs) = facet_shape(kind, 0.0, 0.0);
    let (mut t0, mut t1) = ([0.0; 3], [0.0; 3]);
    for (a, &n) in facet.iter().enumerate() {
        for i in 0..3 {
            t0[i] += m.nodes[n][i] * hr[a];
            t1[i] += m.nodes[n][i] * hs[a];
        }
    }
    let n = unit(cross(&t0, &t1));
    let mut nn = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    nn += n[i] * n[j] * n[k] * n[l] * s[vi(i, j)][vi(k, l)];
                }
            }
        }
    }
    let eps = 1.0 / nn;
    let xf: Vec<[f64; 3]> = facet.iter().map(|&a| m.nodes[a]).collect();
    let area = match nodal {
        None => tr.area(&xf),
        Some((pts, w)) => pts
            .iter()
            .zip(w)
            .map(|(p, wi)| {
                let (_, hr, hs) = facet_shape(kind, p[0], p[1]);
                let (mut a, mut b) = ([0.0; 3], [0.0; 3]);
                for (k, x) in xf.iter().enumerate() {
                    for i in 0..3 {
                        a[i] += hr[k] * x[i];
                        b[i] += hs[k] * x[i];
                    }
                }
                norm(&cross(&a, &b)) * wi
            })
            .sum(),
    };
    let vol = et.volume(&x0);
    if vol == 0.0 {
        return Ok(0.0);
    }
    Ok(eps * area / vol)
}
