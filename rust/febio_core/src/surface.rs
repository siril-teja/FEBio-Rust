//! Surface facets and pressure loads (ROADMAP 4.6).
//!
//! Facets use FEBio's default integration rules for surfaces built from the input file
//! (FEBioXML/FEModelBuilder.cpp BuildSurface; shapes in FECore/FESurfaceElementShape.cpp,
//! rules in FEElementTraits.cpp): quad4 2x2 Gauss (FE_QUAD4G4), tri3 3 points
//! (FE_TRI3G3), tri6 7 points (FE_TRI6G7).
//!
//! The pressure load (FEBioMech/FEPressureLoad.cpp) is a follower load: at each
//! integration point it contributes -p H_a (x,r × x,s) w to node a, on the current
//! surface (or on the reference surface when `linear` is set). Its stiffness is
//! K_ab = [v_ab]× (the cross-product matrix of v_ab), with
//! v_ab = p H_a (x,s Hr_b - x,r Hs_b) for the non-symmetric form, and
//! v_ab = -p/2 (x,r (H_b Hs_a - H_a Hs_b) - x,s (H_b Hr_a - H_a Hr_b)) for FEBio's
//! default symmetric form; K is -d(f)/d(x) of the nodal forces f.
use crate::element::Mat3;
use crate::loadcurve::LoadCurves;
use crate::model::{ElemType, Model};

/// Shape functions and their parametric derivatives at the integration points of one
/// surface element type.
#[derive(Clone, Debug)]
pub struct FacetTraits {
    pub kind: ElemType,
    pub weights: Vec<f64>,
    /// H[g][a]
    pub h: Vec<Vec<f64>>,
    /// dH/dr, dH/ds: [g][a]
    pub hr: Vec<Vec<f64>>,
    pub hs: Vec<Vec<f64>>,
}

/// shape functions and their r, s derivatives of a facet at (r, s)
pub fn facet_shape(kind: &ElemType, r: f64, s: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    match kind {
        ElemType::Quad4 => (
            vec![
                0.25 * (1.0 - r) * (1.0 - s),
                0.25 * (1.0 + r) * (1.0 - s),
                0.25 * (1.0 + r) * (1.0 + s),
                0.25 * (1.0 - r) * (1.0 + s),
            ],
            vec![
                -0.25 * (1.0 - s),
                0.25 * (1.0 - s),
                0.25 * (1.0 + s),
                -0.25 * (1.0 + s),
            ],
            vec![
                -0.25 * (1.0 - r),
                -0.25 * (1.0 + r),
                0.25 * (1.0 + r),
                0.25 * (1.0 - r),
            ],
        ),
        ElemType::Tri3 => (
            vec![1.0 - r - s, r, s],
            vec![-1.0, 1.0, 0.0],
            vec![-1.0, 0.0, 1.0],
        ),
        ElemType::Tri6 => {
            let r1 = 1.0 - r - s;
            (
                vec![
                    r1 * (2.0 * r1 - 1.0),
                    r * (2.0 * r - 1.0),
                    s * (2.0 * s - 1.0),
                    4.0 * r1 * r,
                    4.0 * r * s,
                    4.0 * s * r1,
                ],
                vec![
                    -3.0 + 4.0 * r + 4.0 * s,
                    4.0 * r - 1.0,
                    0.0,
                    4.0 - 8.0 * r - 4.0 * s,
                    4.0 * s,
                    -4.0 * s,
                ],
                vec![
                    -3.0 + 4.0 * s + 4.0 * r,
                    0.0,
                    4.0 * s - 1.0,
                    -4.0 * r,
                    4.0 * r,
                    4.0 - 8.0 * s - 4.0 * r,
                ],
            )
        }
        k => panic!("surface shape functions not implemented for {k:?}"),
    }
}

impl FacetTraits {
    pub fn new(kind: &ElemType) -> Result<FacetTraits, String> {
        let (pts, weights): (Vec<[f64; 2]>, Vec<f64>) = match kind {
            ElemType::Quad4 => {
                let a = 1.0 / 3.0f64.sqrt();
                (vec![[-a, -a], [a, -a], [a, a], [-a, a]], vec![1.0; 4])
            }
            ElemType::Tri3 => {
                let (a, b) = (1.0 / 6.0, 2.0 / 3.0);
                (vec![[a, a], [b, a], [a, b]], vec![a; 3])
            }
            ElemType::Tri6 => {
                // FETri6G7: FEBio's 15-digit constants
                let w = 0.5;
                (
                    vec![
                        [0.333333333333333, 0.333333333333333],
                        [0.797426985353087, 0.101286507323456],
                        [0.101286507323456, 0.797426985353087],
                        [0.101286507323456, 0.101286507323456],
                        [0.470142064105115, 0.470142064105115],
                        [0.470142064105115, 0.059715871789770],
                        [0.059715871789770, 0.470142064105115],
                    ],
                    vec![
                        w * 0.225000000000000,
                        w * 0.125939180544827,
                        w * 0.125939180544827,
                        w * 0.125939180544827,
                        w * 0.132394152788506,
                        w * 0.132394152788506,
                        w * 0.132394152788506,
                    ],
                )
            }
            k => return Err(format!("surface element {k:?} not supported")),
        };
        let (mut h, mut hr, mut hs) = (vec![], vec![], vec![]);
        for p in &pts {
            let (a, b, c) = facet_shape(kind, p[0], p[1]);
            h.push(a);
            hr.push(b);
            hs.push(c);
        }
        Ok(FacetTraits {
            kind: kind.clone(),
            weights,
            h,
            hr,
            hs,
        })
    }

    /// tangents x,r and x,s at integration point g
    pub fn tangents(&self, x: &[[f64; 3]], g: usize) -> ([f64; 3], [f64; 3]) {
        let (mut xr, mut xs) = ([0.0; 3], [0.0; 3]);
        for (a, xa) in x.iter().enumerate() {
            for i in 0..3 {
                xr[i] += xa[i] * self.hr[g][a];
                xs[i] += xa[i] * self.hs[g][a];
            }
        }
        (xr, xs)
    }

    /// area: sum_g |x,r × x,s| w_g
    pub fn area(&self, x: &[[f64; 3]]) -> f64 {
        (0..self.weights.len())
            .map(|g| {
                let (xr, xs) = self.tangents(x, g);
                norm(&cross(&xr, &xs)) * self.weights[g]
            })
            .sum()
    }
}

pub fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// cross-product matrix: skew(v) y = v × y (FEBio mat3da)
pub fn skew(v: &[f64; 3]) -> Mat3 {
    [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
}

/// Nodal forces of pressure p on one facet with nodal positions x (current positions, or
/// reference positions for a linear load), as FEBio integrates them.
pub fn pressure_forces(tr: &FacetTraits, x: &[[f64; 3]], p: f64) -> Vec<[f64; 3]> {
    let mut fe = vec![[0.0; 3]; x.len()];
    let pm = -p;
    for g in 0..tr.weights.len() {
        let (xr, xs) = tr.tangents(x, g);
        let nv = cross(&xr, &xs);
        let j = norm(&nv);
        // N = unit normal (vec3d::unit leaves a zero vector unchanged)
        let n = if j != 0.0 {
            [nv[0] / j, nv[1] / j, nv[2] / j]
        } else {
            nv
        };
        let t = [n[0] * pm, n[1] * pm, n[2] * pm];
        for (a, fa) in fe.iter_mut().enumerate() {
            let h = tr.h[g][a];
            for i in 0..3 {
                fa[i] += h * t[i] * j * tr.weights[g];
            }
        }
    }
    fe
}

/// Stiffness of the pressure load on one facet at current positions x: 3x3 blocks
/// K[a][b] = -d f_a / d x_b (or FEBio's symmetric form of it).
pub fn pressure_stiffness(
    tr: &FacetTraits,
    x: &[[f64; 3]],
    p: f64,
    symmetric: bool,
) -> Vec<Vec<Mat3>> {
    let n = x.len();
    let mut k = vec![vec![[[0.0; 3]; 3]; n]; n];
    let pm = -p;
    for g in 0..tr.weights.len() {
        let (xr, xs) = tr.tangents(x, g);
        let w = tr.weights[g];
        let (h, hr, hs) = (&tr.h[g], &tr.hr[g], &tr.hs[g]);
        for i in 0..n {
            for j in 0..n {
                let mut v = [0.0; 3];
                for c in 0..3 {
                    v[c] = if symmetric {
                        (xr[c] * (h[j] * hs[i] - h[i] * hs[j])
                            - xs[c] * (h[j] * hr[i] - h[i] * hr[j]))
                            * 0.5
                            * pm
                    } else {
                        (xs[c] * hr[j] - xr[c] * hs[j]) * (pm * h[i])
                    };
                }
                let s = skew(&v);
                for r in 0..3 {
                    for c in 0..3 {
                        k[i][j][r][c] += s[r][c] * w;
                    }
                }
            }
        }
    }
    k
}

/// A pressure load on a named surface (`<surface_load type="pressure">`).
#[derive(Clone, Debug)]
pub struct PressureLoad {
    pub surface: String,
    /// facets: type and 0-based node indices
    pub facets: Vec<(ElemType, Vec<usize>)>,
    /// pressure p(t) = value * lc(t)
    pub value: f64,
    pub lc: Option<i64>,
    /// integrate on the reference surface (no stiffness)
    pub linear: bool,
    pub symmetric: bool,
}

fn flag(n: Option<&crate::model::Node>, default: bool) -> bool {
    match n.map(|c| c.text.trim()) {
        None => default,
        Some(v) => !(v == "0" || v.eq_ignore_ascii_case("false")),
    }
}

impl PressureLoad {
    /// all pressure loads in `<Loads>`
    pub fn from_model(m: &Model) -> Result<Vec<PressureLoad>, String> {
        let mut out = Vec::new();
        let Some(sec) = m.section("Loads") else {
            return Ok(out);
        };
        for sl in sec.children_named("surface_load") {
            if sl.attr("type") != Some("pressure") {
                continue;
            }
            let surface = sl.attr("surface").ok_or("pressure load without surface")?;
            let facets = m
                .surfaces
                .get(surface)
                .ok_or_else(|| format!("unknown surface {surface}"))?
                .clone();
            let pn = sl
                .child("pressure")
                .ok_or("pressure load without pressure")?;
            let value = pn.value().ok_or("pressure: not a number")?;
            let lc = match pn.attr("lc") {
                Some(s) => Some(s.trim().parse().map_err(|_| format!("bad lc '{s}'"))?),
                None => None,
            };
            out.push(PressureLoad {
                surface: surface.to_string(),
                facets,
                value,
                lc,
                linear: flag(sl.child("linear"), false),
                symmetric: flag(sl.child("symmetric_stiffness"), true),
            });
        }
        Ok(out)
    }

    pub fn pressure(&self, lcs: &LoadCurves, t: f64) -> Result<f64, String> {
        Ok(match self.lc {
            None => self.value,
            Some(id) => {
                let c = lcs
                    .get(id)
                    .ok_or_else(|| format!("unknown load curve {id}"))?;
                self.value * c.value(t)
            }
        })
    }

    /// Add the load's nodal forces at time t to f (by node); x0 reference and x current
    /// nodal positions.
    pub fn add_forces(
        &self,
        lcs: &LoadCurves,
        t: f64,
        x0: &[[f64; 3]],
        x: &[[f64; 3]],
        f: &mut [[f64; 3]],
    ) -> Result<(), String> {
        let p = self.pressure(lcs, t)?;
        let mut traits: Vec<FacetTraits> = Vec::new();
        for (kind, nodes) in &self.facets {
            let k = match traits.iter().position(|tr| &tr.kind == kind) {
                Some(k) => k,
                None => {
                    traits.push(FacetTraits::new(kind)?);
                    traits.len() - 1
                }
            };
            let pos = if self.linear { x0 } else { x };
            let xe: Vec<[f64; 3]> = nodes.iter().map(|&a| pos[a]).collect();
            let fe = pressure_forces(&traits[k], &xe, p);
            for (&a, fa) in nodes.iter().zip(&fe) {
                for i in 0..3 {
                    f[a][i] += fa[i];
                }
            }
        }
        Ok(())
    }
}
