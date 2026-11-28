//! Discrete springs (ROADMAP 4.6): FEBio's `nonlinear spring` (FEBioMech/FENonlinearSpring.cpp)
//! and `linear spring`, and the springs of a model's `<Discrete>` section.
//!
//! A spring between nodes a and b with reference and current vectors dX = X_b - X_a,
//! dx = x_b - x_a carries the force F(s) along e = dx/|dx|, with s the elongation
//! |dx| - |dX| (or strain, or stretch). Its internal nodal forces are -F e at a and +F e
//! at b (FEBio assembles +F e at a and -F e at b into the residual, which is
//! external minus internal forces).
use crate::element::Mat3;
use crate::loadcurve::{LoadCurve, LoadCurves};
use crate::model::{Material, Model};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    Elongation,
    Strain,
    Stretch,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SpringMaterial {
    /// F = E * elongation
    Linear { e: f64 },
    /// F = scale * curve(measure)
    Nonlinear {
        curve: LoadCurve,
        scale: f64,
        measure: Measure,
    },
}

fn norm(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

impl SpringMaterial {
    /// spring force magnitude F, and dF/d|dx|
    fn force_and_slope(&self, l0: f64, lt: f64, slope: bool) -> (f64, f64) {
        match self {
            SpringMaterial::Linear { e } => (e * (lt - l0), *e),
            SpringMaterial::Nonlinear {
                curve,
                scale,
                measure,
            } => {
                let dl = lt - l0;
                let (s, ds) = match measure {
                    Measure::Elongation => (dl, 1.0),
                    Measure::Strain => (dl / l0, 1.0 / l0),
                    Measure::Stretch => (lt / l0, 1.0 / l0),
                };
                let f = scale * curve.value(s);
                let k = if slope {
                    scale * curve.derive(s) * ds
                } else {
                    0.0
                };
                (f, k)
            }
        }
    }

    /// force vector F e for reference vector dX and current vector dx (FEBio `Force`)
    pub fn force(&self, dx0: &[f64; 3], dx: &[f64; 3]) -> [f64; 3] {
        let (l0, lt) = (norm(dx0), norm(dx));
        let (f, _) = self.force_and_slope(l0, lt, false);
        // vec3d::unit leaves a zero vector unchanged
        let e = if lt != 0.0 {
            [dx[0] / lt, dx[1] / lt, dx[2] / lt]
        } else {
            [0.0; 3]
        };
        [e[0] * f, e[1] * f, e[2] * f]
    }

    /// 3x3 stiffness A = d(F e)/d(dx) = (E - F/L) e e^T + F/L I (FEBio `Stiffness`); the
    /// element stiffness is [A -A; -A A]
    pub fn stiffness(&self, dx0: &[f64; 3], dx: &[f64; 3]) -> Mat3 {
        let (l0, mut lt) = (norm(dx0), norm(dx));
        let (mut f, k) = self.force_and_slope(l0, lt, true);
        let mut e = if lt != 0.0 {
            [dx[0] / lt, dx[1] / lt, dx[2] / lt]
        } else {
            [0.0; 3]
        };
        if lt == 0.0 {
            f = 0.0;
            lt = 1.0;
            e = [1.0, 1.0, 1.0];
        }
        let mut a = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] = (k - f / lt) * e[i] * e[j];
            }
            a[i][i] += f / lt;
        }
        a
    }

    /// from a `<discrete_material>`; load curves resolve `lc` attributes
    pub fn from_model(m: &Material, lcs: &LoadCurves) -> Result<SpringMaterial, String> {
        match m.kind.as_str() {
            "linear spring" => Ok(SpringMaterial::Linear {
                e: m.param("E").ok_or("linear spring without E")?,
            }),
            "nonlinear spring" => {
                let scale = m.param("scale").unwrap_or(1.0);
                let measure = match m.tree.child("measure").map(|c| c.text.trim()) {
                    None | Some("elongation") | Some("0") => Measure::Elongation,
                    Some("strain") | Some("1") => Measure::Strain,
                    Some("stretch") | Some("2") => Measure::Stretch,
                    Some(o) => return Err(format!("nonlinear spring measure '{o}'")),
                };
                let f = m
                    .tree
                    .child("force")
                    .ok_or("nonlinear spring without force")?;
                let curve = match f.attr("lc") {
                    // 2.5: <force lc="n">v</force>: load curve n with values scaled by v
                    Some(lc) => {
                        let id: i64 = lc.trim().parse().map_err(|_| format!("bad lc '{lc}'"))?;
                        let c = lcs
                            .get(id)
                            .ok_or_else(|| format!("unknown load curve {id}"))?;
                        c.scaled(f.value().unwrap_or(1.0))
                    }
                    None => return Err("nonlinear spring force without a load curve".to_string()),
                };
                Ok(SpringMaterial::Nonlinear {
                    curve,
                    scale,
                    measure,
                })
            }
            o => Err(format!("discrete material '{o}' not supported")),
        }
    }
}

/// All springs of a model: node pairs and their materials.
#[derive(Clone, Debug, Default)]
pub struct Springs {
    pub materials: Vec<SpringMaterial>,
    /// (node a, node b, index into `materials`)
    pub springs: Vec<(usize, usize, usize)>,
}

impl Springs {
    /// From the `<Discrete>` section: `<discrete dmat discrete_set>` attaches the dmat-th
    /// `<discrete_material>` (1-based, file order) to the first discrete set with that name.
    pub fn from_model(m: &Model, lcs: &LoadCurves) -> Result<Springs, String> {
        let materials = m
            .discrete_materials
            .iter()
            .map(|d| SpringMaterial::from_model(d, lcs))
            .collect::<Result<Vec<_>, _>>()?;
        let mut springs = Vec::new();
        if let Some(sec) = m.section("Discrete") {
            for d in sec.children_named("discrete") {
                let k: usize = d
                    .attr("dmat")
                    .and_then(|s| s.trim().parse().ok())
                    .filter(|&k| k >= 1 && k <= materials.len())
                    .ok_or("discrete: bad dmat")?;
                let name = d
                    .attr("discrete_set")
                    .ok_or("discrete without discrete_set")?;
                let set = m
                    .discrete_set(name)
                    .ok_or_else(|| format!("unknown discrete set {name}"))?;
                springs.extend(set.iter().map(|p| (p[0], p[1], k - 1)));
            }
        }
        Ok(Springs { materials, springs })
    }

    /// Add the internal nodal forces of all springs to f (by node), for reference
    /// positions x0 and current positions x.
    pub fn internal_forces(&self, x0: &[[f64; 3]], x: &[[f64; 3]], f: &mut [[f64; 3]]) {
        for &(a, b, k) in &self.springs {
            let dx0 = [
                x0[b][0] - x0[a][0],
                x0[b][1] - x0[a][1],
                x0[b][2] - x0[a][2],
            ];
            let dx = [x[b][0] - x[a][0], x[b][1] - x[a][1], x[b][2] - x[a][2]];
            let fv = self.materials[k].force(&dx0, &dx);
            for i in 0..3 {
                f[a][i] -= fv[i];
                f[b][i] += fv[i];
            }
        }
    }
}
