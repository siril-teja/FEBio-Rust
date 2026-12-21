//! Elastic materials (ROADMAP 4.4): neo-Hookean and orthotropic elastic, with FEBio's
//! formulations (FEBioMech/FENeoHookean.cpp, FEOrthoElastic.cpp). Each material returns
//! the Cauchy stress and the spatial elasticity tensor for a deformation gradient F.
use crate::element::{det3, inv3, Mat3};
use crate::model::{Material, Node};

/// Fourth-order tensor, full storage: c[i][j][k][l].
pub type Tens4 = [[[[f64; 3]; 3]; 3]; 3];

/// Elasticity tensor in FEBio's Voigt order (xx, yy, zz, xy, yz, xz): d[a][b] =
/// c[VOIGT[a]][VOIGT[b]].
pub type Voigt = [[f64; 6]; 6];

/// FEBio's Voigt index pairs
pub const VOIGT: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];

/// the Voigt matrix of a full tensor
pub fn to_voigt(c: &Tens4) -> Voigt {
    voigt_from(|i, j, k, l| c[i][j][k][l])
}

/// the Voigt matrix with entries e(i, j, k, l) (only the 36 entries it holds are evaluated)
#[inline(always)]
fn voigt_from(e: impl Fn(usize, usize, usize, usize) -> f64) -> Voigt {
    let mut d = [[0.0; 6]; 6];
    for (a, row) in d.iter_mut().enumerate() {
        let (i, j) = VOIGT[a];
        for (b, v) in row.iter_mut().enumerate() {
            let (k, l) = VOIGT[b];
            *v = e(i, j, k, l);
        }
    }
    d
}

/// A material point: local material coordinate system (columns = axes, from
/// [`ElasticMaterial::local_cs`]) and reference position (some fiber generators use it).
#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub q: Mat3,
    pub r0: [f64; 3],
    /// the element's fiber vector from `<MeshData><ElementData type="fiber">` (unit; zero
    /// when the element has none)
    pub a: [f64; 3],
    /// the largest damage criterion of the converged steps (FEDamageMaterialPoint::m_Emax;
    /// zero for materials without history)
    pub hist: f64,
    /// the point's index in its block, [element * gauss points + point] (materials with
    /// per-point state keep it by this index)
    pub id: usize,
    /// the current time
    pub t: f64,
}

impl Point {
    /// global axes, at the origin
    pub fn global() -> Point {
        Point {
            q: I3,
            r0: [0.0; 3],
            a: [0.0; 3],
            hist: 0.0,
            id: 0,
            t: 0.0,
        }
    }
}

pub trait ElasticMaterial: Send + Sync {
    /// Cauchy stress at deformation gradient F at material point `pt`
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3;
    /// spatial elasticity tensor (FEBio's `Tangent`) at deformation gradient F
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4;
    /// stress and the Voigt elasticity matrix together; implementations share the work and
    /// evaluate each entry exactly as `stress` and `tangent` do
    fn stress_tangent(&self, f: &Mat3, pt: &Point) -> (Mat3, Voigt) {
        (self.stress(f, pt), to_voigt(&self.tangent(f, pt)))
    }
    /// local material coordinate system of an element, from its reference nodal positions
    /// (FEBio `mat_axis`; identity when the material has none)
    fn local_cs(&self, _x0: &[[f64; 3]]) -> Mat3 {
        I3
    }
    /// the deviatoric/volumetric split of an uncoupled material (FEUncoupledMaterial)
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        None
    }
    /// whether the material's fiber is given per element (`<fiber type="user"/>` with
    /// `<MeshData><ElementData type="fiber">`)
    fn element_fibers(&self) -> bool {
        false
    }
    /// the element's fiber vector from its reference nodal positions (FELocalVectorGenerator)
    fn local_fiber(&self, _x0: &[[f64; 3]]) -> Option<[f64; 3]> {
        None
    }
    /// whether the material has FEBio's `mat_axis` property, so that `<ElementData
    /// type="mat_axis">` replaces its axes (otherwise the element axes rotate the material
    /// point, FEMaterialPoint::m_Q)
    fn mat_axis_property(&self) -> bool {
        false
    }
    /// whether the material's own `mat_axis` is defined (ElementData then may not replace it)
    fn own_mat_axis(&self) -> bool {
        false
    }
    /// whether the material reads the per-element vector `Point::a` (a "user" or "local"
    /// fiber); a mixture has one such vector per point, so its components may not
    fn point_vector(&self) -> bool {
        false
    }
    /// whether the material's own axes are element-local (`mat_axis type="local"`)
    fn local_axes(&self) -> bool {
        false
    }
    /// largest element-local node number the material's `local` fiber or axes refer to
    /// (0: none); the solver checks it against each element's node count
    fn local_nodes(&self) -> usize {
        0
    }
    /// strain energy density, where implemented (damage criteria)
    fn sed(&self, _f: &Mat3, _pt: &Point) -> Option<f64> {
        None
    }
    /// whether the material keeps a history value per point ([`Point::hist`])
    fn history(&self) -> bool {
        false
    }
    /// the value to fold into the history at a converged state (FEBio's Etrial)
    fn criterion(&self, _f: &Mat3, _pt: &Point) -> f64 {
        0.0
    }
    /// the damage D of a damage material (FEDamageMaterial::Damage; 0 otherwise)
    fn damage_fraction(&self, _f: &Mat3, _pt: &Point) -> f64 {
        0.0
    }
    /// whether the material is a fiber (FEElasticFiberMaterial)
    fn is_fiber(&self) -> bool {
        false
    }
    /// whether the material keeps a state per point that changes within a step (reactive
    /// viscoelastic generations): the solver allocates it with `init_state`, calls
    /// `update_state` at every residual evaluation before the stress (FEBio's
    /// UpdateSpecializedMaterialPoints), `commit_state` when a step converges and
    /// `rollback_state` before a step is (re)started
    fn has_state(&self) -> bool {
        false
    }
    fn init_state(&self, _n: usize) {}
    fn update_state(&self, _f: &Mat3, _pt: &Point) {}
    fn commit_state(&self) {}
    fn rollback_state(&self) {}
}

/// An uncoupled material (FEBio's FEUncoupledMaterial): sigma = dev part + U'(J) I with
/// a volumetric energy U(J) of bulk modulus k. On hex8 (and penta6) FEBio solves these with
/// the three-field element formulation (FE3FieldElasticSolidDomain), which replaces the
/// pointwise U'(J) by U'(J̄) of the element's mean dilatation.
pub trait Uncoupled {
    /// deviatoric Cauchy stress
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3;
    /// deviatoric spatial tangent
    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4;
    /// U'(J) and U''(J)
    fn uj(&self, j: f64) -> f64;
    fn ujj(&self, j: f64) -> f64;
}

/// FEBio's volumetric energies (`pressure_model`): 0 default U = k/2 (ln J)^2,
/// 1 NIKE3D U = k/4 (J^2 - 2 ln J - 1), 2 Abaqus U = k/2 (J - 1)^2,
/// 3 Abaqus (GOH) U = k/2 ((J^2 - 1)/2 - ln J)
#[derive(Clone, Copy, Debug)]
pub struct Volumetric {
    pub k: f64,
    pub model: u8,
}

impl Volumetric {
    pub(crate) fn from_tree(t: &Node, kind: &str) -> Result<Volumetric, String> {
        // FEUncoupledMaterial: k defaults to 0; only a top-level material needs k > 0
        // (checked in `from_model`); a component's k is ignored
        let k = match t.child("k") {
            None => 0.0,
            Some(c) => c
                .value()
                .ok_or_else(|| format!("material '{kind}': bad parameter k"))?,
        };
        if k < 0.0 {
            return Err(format!("material '{kind}': k = {k} must be >= 0"));
        }
        let model = match t.child("pressure_model").map(|c| c.text.trim().to_string()) {
            None => 0,
            Some(v) => match v.as_str() {
                "default" | "0" => 0,
                "NIKE3D" | "1" => 1,
                "Abaqus" | "2" => 2,
                "Abaqus (GOH)" | "3" => 3,
                o => return Err(format!("material '{kind}': unknown pressure_model '{o}'")),
            },
        };
        Ok(Volumetric { k, model })
    }

    pub fn uj(&self, j: f64) -> f64 {
        let k = self.k;
        match self.model {
            0 => k * j.ln() / j,
            1 => 0.5 * k * (j - 1.0 / j),
            2 => k * (j - 1.0),
            _ => 0.5 * k * (j - 1.0 / j),
        }
    }

    pub fn ujj(&self, j: f64) -> f64 {
        let k = self.k;
        match self.model {
            0 => k * (1.0 - j.ln()) / (j * j),
            1 => 0.5 * k * (1.0 + 1.0 / (j * j)),
            2 => k,
            _ => 0.5 * k * (1.0 + 1.0 / (j * j)),
        }
    }
}

/// the coupled stress of an uncoupled material: U'(J) I + dev stress
/// (FEUncoupledMaterial::Stress)
pub(crate) fn uncoupled_stress(m: &dyn Uncoupled, f: &Mat3, pt: &Point) -> Mat3 {
    let p = m.uj(det3(f));
    let mut s = m.dev_stress(f, pt);
    for (i, row) in s.iter_mut().enumerate() {
        row[i] += p;
    }
    s
}

#[allow(clippy::needless_range_loop)]
/// FEUncoupledMaterial::Tangent: dev tangent + (I⊗I - 2 I4) p + I⊗I U''(J) J
pub(crate) fn uncoupled_tangent(m: &dyn Uncoupled, f: &Mat3, pt: &Point) -> Tens4 {
    let j = det3(f);
    let p = m.uj(j);
    let mut c = m.dev_tangent(f, pt);
    pressure_tangent(p, &mut c);
    let kj = m.ujj(j) * j;
    for i in 0..3 {
        for k in 0..3 {
            c[i][i][k][k] += kj;
        }
    }
    c
}

/// c += (I⊗I - 2 I4) p, with I4 = dyad4s(I) = (d_ik d_jl + d_il d_jk) / 2
pub fn pressure_tangent(p: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    let ixi = I3[i][j] * I3[k][l];
                    let i4 = 0.5 * (I3[i][k] * I3[j][l] + I3[i][l] * I3[j][k]);
                    c[i][j][k][l] += (ixi - i4 * 2.0) * p;
                }
            }
        }
    }
}

pub(crate) fn dev(t: &Mat3) -> Mat3 {
    let tr = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
    let mut d = *t;
    for (i, row) in d.iter_mut().enumerate() {
        row[i] -= tr;
    }
    d
}

/// Mooney-Rivlin (FEMooneyRivlin, uncoupled): W = c1 (I1~ - 3) + c2 (I2~ - 3) + U(J)
#[derive(Clone, Debug)]
pub struct MooneyRivlin {
    pub c1: f64,
    pub c2: f64,
    pub vol: Volumetric,
}

impl MooneyRivlin {
    /// FEElasticMaterialPoint::DevLeftCauchyGreen: J^-2/3 F F^T
    fn dev_b(f: &Mat3) -> (Mat3, f64) {
        let j = det3(f);
        let jm23 = j.powf(-2.0 / 3.0);
        let mut b = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                b[i][k] = jm23 * (f[i][0] * f[k][0] + f[i][1] * f[k][1] + f[i][2] * f[k][2]);
            }
        }
        (b, j)
    }
}

impl Uncoupled for MooneyRivlin {
    fn dev_stress(&self, f: &Mat3, _pt: &Point) -> Mat3 {
        let (b, j) = Self::dev_b(f);
        let b2 = mul(&b, &b);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let (w1, w2) = (self.c1, self.c2);
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                t[i][k] = b[i][k] * (w1 + w2 * i1) - b2[i][k] * w2;
            }
        }
        let mut s = dev(&t);
        for row in s.iter_mut() {
            for x in row.iter_mut() {
                *x *= 2.0 / j;
            }
        }
        s
    }

    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let (b, j) = Self::dev_b(f);
        let ji = 1.0 / j;
        let b2 = mul(&b, &b);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let i2 = 0.5 * (i1 * i1 - (b2[0][0] + b2[1][1] + b2[2][2]));
        let (w1, w2) = (self.c1, self.c2);
        let wc = w1 * i1 + 2.0 * w2 * i2;
        let cwwc = 2.0 * i2 * w2;
        let devs = self.dev_stress(f, pt);
        let mut wccxc = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                wccxc[i][k] = b[i][k] * (w2 * i1) - b2[i][k] * w2;
            }
        }
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let ixi = I3[i][jj] * I3[k][l];
                        let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                        let bxb = b[i][jj] * b[k][l];
                        let b4 = 0.5 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
                        let wi = wccxc[i][jj] * I3[k][l] + I3[i][jj] * wccxc[k][l];
                        let si = devs[i][jj] * I3[k][l] + I3[i][jj] * devs[k][l];
                        let cw = (bxb - b4) * (w2 * 4.0 * ji) - wi * (4.0 / 3.0 * ji)
                            + ixi * (4.0 / 9.0 * ji * cwwc);
                        c[i][jj][k][l] =
                            si * (-2.0 / 3.0) + (i4 - ixi / 3.0) * (4.0 / 3.0 * ji * wc) + cw;
                    }
                }
            }
        }
        c
    }

    fn uj(&self, j: f64) -> f64 {
        self.vol.uj(j)
    }

    fn ujj(&self, j: f64) -> f64 {
        self.vol.ujj(j)
    }
}

impl ElasticMaterial for MooneyRivlin {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        uncoupled_stress(self, f, pt)
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        uncoupled_tangent(self, f, pt)
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        Some(self)
    }
}

pub(crate) fn mul(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn transpose(a: &Mat3) -> Mat3 {
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            t[i][j] = a[j][i];
        }
    }
    t
}

pub(crate) const I3: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// left Cauchy-Green tensor b = F F^T
pub fn left_cauchy_green(f: &Mat3) -> Mat3 {
    mul(f, &transpose(f))
}

/// right Cauchy-Green tensor C = F^T F
pub fn right_cauchy_green(f: &Mat3) -> Mat3 {
    mul(&transpose(f), f)
}

/// a ⊗ b + b ⊗ a  (FEBio dyad1s(a, b))
fn dyad1s(a: &Mat3, b: &Mat3, s: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    c[i][j][k][l] += s * (a[i][j] * b[k][l] + b[i][j] * a[k][l]);
                }
            }
        }
    }
}

/// (a_ik b_jl + a_il b_jk + b_ik a_jl + b_il a_jk) / 2  (FEBio dyad4s(a, b))
fn dyad4s(a: &Mat3, b: &Mat3, s: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    c[i][j][k][l] += s
                        * 0.5
                        * (a[i][k] * b[j][l]
                            + a[i][l] * b[j][k]
                            + b[i][k] * a[j][l]
                            + b[i][l] * a[j][k]);
                }
            }
        }
    }
}

/// Compressible neo-Hookean (FEBio "neo-Hookean"):
/// sigma = mu/J (b - I) + lambda ln(J)/J I.
#[derive(Clone, Debug)]
pub struct NeoHookean {
    pub e: f64,
    pub v: f64,
}

impl NeoHookean {
    fn lame(&self) -> (f64, f64) {
        let lam = self.v * self.e / ((1.0 + self.v) * (1.0 - 2.0 * self.v));
        let mu = 0.5 * self.e / (1.0 + self.v);
        (lam, mu)
    }
}

impl ElasticMaterial for NeoHookean {
    fn stress(&self, f: &Mat3, _pt: &Point) -> Mat3 {
        let j = det3(f);
        let (lam, mu) = self.lame();
        let b = left_cauchy_green(f);
        let mut s = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                s[i][k] = (b[i][k] - I3[i][k]) * (mu / j) + I3[i][k] * (lam * j.ln() / j);
            }
        }
        s
    }

    fn tangent(&self, f: &Mat3, _pt: &Point) -> Tens4 {
        let j = det3(f);
        let (lam, mu) = self.lame();
        let lam1 = lam / j;
        let mu1 = (mu - lam * j.ln()) / j;
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        // dyad1s(I) = I ⊗ I (single argument: no factor 2); dyad4s(I) = (I_ik I_jl + I_il I_jk)/2
        for i in 0..3 {
            for j2 in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        c[i][j2][k][l] = lam1 * I3[i][j2] * I3[k][l]
                            + 2.0 * mu1 * 0.5 * (I3[i][k] * I3[j2][l] + I3[i][l] * I3[j2][k]);
                    }
                }
            }
        }
        c
    }

    fn stress_tangent(&self, f: &Mat3, pt: &Point) -> (Mat3, Voigt) {
        let s = self.stress(f, pt);
        let j = det3(f);
        let (lam, mu) = self.lame();
        let lam1 = lam / j;
        let mu1 = (mu - lam * j.ln()) / j;
        let d = voigt_from(|i, j2, k, l| {
            lam1 * I3[i][j2] * I3[k][l]
                + 2.0 * mu1 * 0.5 * (I3[i][k] * I3[j2][l] + I3[i][l] * I3[j2][k])
        });
        (s, d)
    }
}

/// Orthotropic elastic (FEBio "orthotropic elastic", a St. Venant-Kirchhoff-type
/// hyperelastic law in the material axes). `axes` holds the material axes a0_i as columns
/// (identity: global axes, FEBio's default when no mat_axis is given).
#[derive(Clone, Debug)]
pub struct OrthoElastic {
    pub lam: [[f64; 3]; 3],
    pub mu: [f64; 3],
    pub axes: Mat3,
    /// own `mat_axis type="local"` (element axes, through `local_cs`)
    pub local: Option<LocalAxes>,
}

impl OrthoElastic {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        e1: f64,
        e2: f64,
        e3: f64,
        g12: f64,
        g23: f64,
        g31: f64,
        v12: f64,
        v23: f64,
        v31: f64,
    ) -> Result<OrthoElastic, String> {
        // FEOrthoElastic::EvaluateLameCoefficients
        let mu = [g12 + g31 - g23, g12 - g31 + g23, -g12 + g31 + g23];
        let c: Mat3 = [
            [1.0 / e1, -v12 / e1, -v31 / e3],
            [-v12 / e1, 1.0 / e2, -v23 / e2],
            [-v31 / e3, -v23 / e2, 1.0 / e3],
        ];
        // positive definite (leading principal minors, as FEBio's eigenvalue check)
        let d = det3(&c);
        if !(c[0][0] > 0.0 && c[0][0] * c[1][1] - c[0][1] * c[1][0] > 0.0 && d > 0.0) {
            return Err("orthotropic elastic: compliance matrix is not positive definite".into());
        }
        let k = inv3(&c, d);
        let mut lam = k;
        for i in 0..3 {
            lam[i][i] = k[i][i] - 2.0 * mu[i];
        }
        Ok(OrthoElastic {
            lam,
            mu,
            axes: I3,
            local: None,
        })
    }

    /// K_i, A_i (current texture tensors) for deformation gradient F
    fn texture(&self, f: &Mat3, q: &Mat3) -> ([f64; 3], [Mat3; 3]) {
        let c = right_cauchy_green(f);
        let axes = mul(q, &self.axes);
        let mut k = [0.0; 3];
        let mut a = [[[0.0; 3]; 3]; 3];
        for i in 0..3 {
            let a0 = [axes[0][i], axes[1][i], axes[2][i]];
            let mut ca0 = [0.0; 3];
            for r in 0..3 {
                for s in 0..3 {
                    ca0[r] += c[r][s] * a0[s];
                }
            }
            k[i] = a0[0] * ca0[0] + a0[1] * ca0[1] + a0[2] * ca0[2];
            let mut ai = [0.0; 3];
            for r in 0..3 {
                for s in 0..3 {
                    ai[r] += f[r][s] * a0[s];
                }
                ai[r] /= k[i].sqrt();
            }
            for r in 0..3 {
                for s in 0..3 {
                    a[i][r][s] = ai[r] * ai[s];
                }
            }
        }
        (k, a)
    }
}

impl ElasticMaterial for OrthoElastic {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let j = det3(f);
        let b = left_cauchy_green(f);
        let (k, a) = self.texture(f, &pt.q);
        let mut bmi = b;
        for (i, row) in bmi.iter_mut().enumerate() {
            row[i] -= 1.0;
        }
        let mut s = [[0.0; 3]; 3];
        for i in 0..3 {
            // (A_i (b - I)).sym() * 2 mu_i K_i
            let ab = mul(&a[i], &bmi);
            for r in 0..3 {
                for c2 in 0..3 {
                    s[r][c2] += 0.5 * (ab[r][c2] + ab[c2][r]) * 2.0 * self.mu[i] * k[i];
                }
            }
            for jj in 0..3 {
                for r in 0..3 {
                    for c2 in 0..3 {
                        s[r][c2] += self.lam[i][jj]
                            * ((k[i] - 1.0) * k[jj] * a[jj][r][c2]
                                + (k[jj] - 1.0) * k[i] * a[i][r][c2])
                            / 2.0;
                    }
                }
            }
        }
        for row in s.iter_mut() {
            for v in row.iter_mut() {
                *v /= 2.0 * j;
            }
        }
        s
    }

    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let j = det3(f);
        let b = left_cauchy_green(f);
        let (k, a) = self.texture(f, &pt.q);
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for i in 0..3 {
            dyad4s(&a[i], &b, self.mu[i] * k[i], &mut c);
            for jj in 0..3 {
                dyad1s(&a[i], &a[jj], self.lam[i][jj] * k[i] * k[jj] / 2.0, &mut c);
            }
        }
        for x in c.iter_mut().flatten().flatten().flatten() {
            *x /= j;
        }
        c
    }
    fn local_cs(&self, x0: &[[f64; 3]]) -> Mat3 {
        self.local.as_ref().map_or(I3, |a| a.eval(x0))
    }
    fn mat_axis_property(&self) -> bool {
        true
    }
    fn own_mat_axis(&self) -> bool {
        self.local.is_some() || self.axes != I3
    }
    fn local_axes(&self) -> bool {
        self.local.is_some()
    }
    fn local_nodes(&self) -> usize {
        self.local
            .as_ref()
            .map_or(0, |a| a.n.iter().copied().max().unwrap_or(0))
    }
}

/// Compressible Holmes-Mow (FEBio "Holmes-Mow", FEBioMech/FEHolmesMow.cpp).
#[derive(Clone, Debug)]
pub struct HolmesMow {
    pub e: f64,
    pub v: f64,
    pub beta: f64,
}

impl HolmesMow {
    /// (lambda, mu, Ha)
    fn lame(&self) -> (f64, f64, f64) {
        let lam = self.v * self.e / ((1.0 + self.v) * (1.0 - 2.0 * self.v));
        let mu = 0.5 * self.e / (1.0 + self.v);
        (lam, mu, lam + 2.0 * mu)
    }
    /// (b, b^2, eQ, J)
    fn parts(&self, f: &Mat3) -> (Mat3, Mat3, f64, f64) {
        let (lam, mu, ha) = self.lame();
        let j = det3(f);
        let b = left_cauchy_green(f);
        let b2 = mul(&b, &b);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let i2 = (i1 * i1 - (b2[0][0] + b2[1][1] + b2[2][2])) / 2.0;
        let i3 = det3(&b);
        let eq = (self.beta * ((2.0 * mu - lam) * (i1 - 3.0) + lam * (i2 - 3.0)) / ha).exp()
            / i3.powf(self.beta);
        (b, b2, eq, j)
    }
}

impl HolmesMow {
    fn stress_from(&self, b: &Mat3, b2: &Mat3, eq: f64, j: f64) -> Mat3 {
        let (lam, mu, ha) = self.lame();
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let mut s = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] = 0.5 / j
                    * eq
                    * ((2.0 * mu + lam * (i1 - 1.0)) * b[r][c] - lam * b2[r][c] - ha * I3[r][c]);
            }
        }
        s
    }
}

impl ElasticMaterial for HolmesMow {
    fn stress_tangent(&self, f: &Mat3, _pt: &Point) -> (Mat3, Voigt) {
        let (lam, _mu, ha) = self.lame();
        let (b, b2, eq, j) = self.parts(f);
        let s = self.stress_from(&b, &b2, eq, j);
        let k1 = 4.0 * self.beta / ha * j / eq;
        let d = voigt_from(|i, jj, k, l| {
            let b4 = 0.5 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
            let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
            k1 * s[i][jj] * s[k][l] + eq / j * (lam * (b[i][jj] * b[k][l] - b4) + ha * i4)
        });
        (s, d)
    }

    fn stress(&self, f: &Mat3, _pt: &Point) -> Mat3 {
        let (lam, mu, ha) = self.lame();
        let (b, b2, eq, j) = self.parts(f);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let mut s = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] = 0.5 / j
                    * eq
                    * ((2.0 * mu + lam * (i1 - 1.0)) * b[r][c] - lam * b2[r][c] - ha * I3[r][c]);
            }
        }
        s
    }

    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let (lam, _mu, ha) = self.lame();
        let (b, _b2, eq, j) = self.parts(f);
        let s = self.stress(f, pt);
        // 4 beta/Ha J/eQ s⊗s + eQ/J (lam (b⊗b - b⊙b) + Ha I⊙I)
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        let k1 = 4.0 * self.beta / ha * j / eq;
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let b4 = 0.5 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
                        let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                        c[i][jj][k][l] = k1 * s[i][jj] * s[k][l]
                            + eq / j * (lam * (b[i][jj] * b[k][l] - b4) + ha * i4);
                    }
                }
            }
        }
        c
    }
}

/// Fiber direction in the material's local coordinate system (FEBio fiber generators).
#[derive(Clone, Debug)]
pub enum FiberDir {
    /// a fixed vector ("vector", "angles"; normalized where it is used)
    Fixed([f64; 3]),
    /// FECylindricalVectorGenerator: `vector` rotated into the plane through the point
    /// and the axis (depends on the point's reference position)
    Cylindrical {
        center: [f64; 3],
        axis: [f64; 3],
        vector: [f64; 3],
    },
    /// FEMappedValueVec3 ("user" fiber with `<ElementData type="fiber">`): the element's
    /// vector
    Map,
    /// FELocalVectorGenerator: from element node n[0] to n[1] (1-based), the element's
    /// vector computed by [`ElasticMaterial::local_fiber`]
    Local([usize; 2]),
    /// FESphericalVectorGenerator: the unit `vector` rotated by the rotation taking e1 to
    /// the direction from `center` to the point
    Spherical { center: [f64; 3], vector: [f64; 3] },
}

pub(crate) fn unit3(v: [f64; 3]) -> [f64; 3] {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if l != 0.0 {
        [v[0] / l, v[1] / l, v[2] / l]
    } else {
        v
    }
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// FEBio quatd(v1, v2) as (x, y, z, w): rotation taking v1 to v2
fn quat_between(v1: [f64; 3], v2: [f64; 3]) -> [f64; 4] {
    let n = unit3(cross3(v1, v2));
    let d = dot3(v1, v2);
    let sina = ((1.0 - d) * 0.5).sqrt();
    let cosa = ((1.0 + d) * 0.5).sqrt();
    [n[0] * sina, n[1] * sina, n[2] * sina, cosa]
}

/// FEBio quatd::RotateVector
fn quat_rotate(q: [f64; 4], v: [f64; 3]) -> [f64; 3] {
    let [x, y, z, w] = q;
    if w == 0.0 || (x == 0.0 && y == 0.0 && z == 0.0) {
        return v;
    }
    let qw = v[0] * x + v[1] * y + v[2] * z;
    let qx = v[0] * w - v[1] * z + v[2] * y;
    let qy = v[1] * w - v[2] * x + v[0] * z;
    let qz = v[2] * w - v[0] * y + v[1] * x;
    [
        w * qx + x * qw + y * qz - z * qy,
        w * qy + y * qw + z * qx - x * qz,
        w * qz + z * qw + x * qy - y * qx,
    ]
}

impl FiberDir {
    /// largest element-local node number of a `local` fiber (0: not local)
    pub fn local_nodes(&self) -> usize {
        match self {
            FiberDir::Local(n) => n[0].max(n[1]),
            _ => 0,
        }
    }
    /// FELocalVectorGenerator: unit vector from node n0 to node n1
    pub fn local(&self, x0: &[[f64; 3]]) -> Option<[f64; 3]> {
        match self {
            FiberDir::Local([n0, n1]) => {
                let (r0, r1) = (x0[n0 - 1], x0[n1 - 1]);
                Some(unit3([r1[0] - r0[0], r1[1] - r0[1], r1[2] - r0[2]]))
            }
            _ => None,
        }
    }

    /// the (unit) fiber vector at reference position r0, in local coordinates
    pub fn eval(&self, pt: &Point) -> [f64; 3] {
        let r0 = &pt.r0;
        match self {
            FiberDir::Fixed(d) => *d,
            FiberDir::Map | FiberDir::Local(_) => pt.a,
            FiberDir::Spherical { center, vector } => {
                let a = unit3([r0[0] - center[0], r0[1] - center[1], r0[2] - center[2]]);
                quat_rotate(quat_between([1.0, 0.0, 0.0], a), *vector)
            }
            FiberDir::Cylindrical {
                center,
                axis,
                vector,
            } => {
                let p = [r0[0] - center[0], r0[1] - center[1], r0[2] - center[2]];
                let a = unit3(*axis);
                let ap = dot3(a, p);
                let b = unit3([p[0] - a[0] * ap, p[1] - a[1] * ap, p[2] - a[2] * ap]);
                let e1 = quat_rotate(quat_between([0.0, 0.0, 1.0], a), [1.0, 0.0, 0.0]);
                quat_rotate(quat_between(e1, b), unit3(*vector))
            }
        }
    }
}

/// Tension-only exponential-power fiber (FEBio "fiber-exp-pow", FEFiberExpPow).
#[derive(Clone, Debug)]
pub struct FiberExpPow {
    pub alpha: f64,
    pub beta: f64,
    pub ksi: f64,
    pub mu: f64,
    pub lam0: f64,
    pub dir: FiberDir,
}

impl FiberExpPow {
    /// (In - lam0^2, N = (F n0) ⊗ (F n0), J)
    fn parts(&self, f: &Mat3, pt: &Point) -> (f64, Mat3, f64) {
        // FEVec3dValuator::unitVector: the generator's vector times 1/|v|
        let d = unit3(self.dir.eval(pt));
        let q = &pt.q;
        let mut n0 = [0.0; 3];
        for (r, v) in n0.iter_mut().enumerate() {
            *v = q[r][0] * d[0] + q[r][1] * d[1] + q[r][2] * d[2];
        }
        // n0 * (C * n0), in FEBio's operation order: the tension test In - 1 >= eps decides
        // at the reference state on round-off, so it must round as FEBio's does
        let c = right_cauchy_green(f);
        let cn = [
            n0[0] * c[0][0] + n0[1] * c[0][1] + n0[2] * c[0][2],
            n0[0] * c[0][1] + n0[1] * c[1][1] + n0[2] * c[1][2],
            n0[0] * c[0][2] + n0[1] * c[1][2] + n0[2] * c[2][2],
        ];
        let i_n = n0[0] * cn[0] + n0[1] * cn[1] + n0[2] * cn[2];
        let mut nt = [0.0; 3];
        for (r, v) in nt.iter_mut().enumerate() {
            *v = f[r][0] * n0[0] + f[r][1] * n0[1] + f[r][2] * n0[2];
        }
        let mut nn = [[0.0; 3]; 3];
        for r in 0..3 {
            for s in 0..3 {
                nn[r][s] = nt[r] * nt[s];
            }
        }
        (i_n - self.lam0 * self.lam0, nn, det3(f))
    }
}

impl ElasticMaterial for FiberExpPow {
    fn is_fiber(&self) -> bool {
        true
    }
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let (x, nn, j) = self.parts(f, pt);
        let mut s = [[0.0; 3]; 3];
        if x >= f64::EPSILON {
            let wl = self.ksi * x.powf(self.beta - 1.0) * (self.alpha * x.powf(self.beta)).exp();
            for r in 0..3 {
                for c in 0..3 {
                    s[r][c] = nn[r][c] * 2.0 * wl / j;
                }
            }
            if self.mu != 0.0 {
                let mut bmi = left_cauchy_green(f);
                for (i, row) in bmi.iter_mut().enumerate() {
                    row[i] -= 1.0;
                }
                let nb = mul(&nn, &bmi);
                for r in 0..3 {
                    for c in 0..3 {
                        s[r][c] += 0.5 * (nb[r][c] + nb[c][r]) * self.mu / j;
                    }
                }
            }
        }
        s
    }

    fn stress_tangent(&self, f: &Mat3, pt: &Point) -> (Mat3, Voigt) {
        let (x, nn, j) = self.parts(f, pt);
        let mut s = [[0.0; 3]; 3];
        if x < f64::EPSILON {
            return (s, [[0.0; 6]; 6]);
        }
        // shared by the stress (exp argument) and the tangent (tmp)
        let tmp = self.alpha * x.powf(self.beta);
        let etmp = tmp.exp();
        let wl = self.ksi * x.powf(self.beta - 1.0) * etmp;
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] = nn[r][c] * 2.0 * wl / j;
            }
        }
        let b = if self.mu != 0.0 {
            let b = left_cauchy_green(f);
            let mut bmi = b;
            for (i, row) in bmi.iter_mut().enumerate() {
                row[i] -= 1.0;
            }
            let nb = mul(&nn, &bmi);
            for r in 0..3 {
                for c in 0..3 {
                    s[r][c] += 0.5 * (nb[r][c] + nb[c][r]) * self.mu / j;
                }
            }
            b
        } else {
            I3
        };
        let wll = self.ksi * x.powf(self.beta - 2.0) * ((tmp + 1.0) * self.beta - 1.0) * etmp;
        let mu = self.mu;
        let sm = mu / j;
        let d = voigt_from(|i, jj, k, l| {
            let mut v = nn[i][jj] * nn[k][l] * 4.0 * wll / j;
            if mu != 0.0 {
                v += sm
                    * 0.5
                    * (nn[i][k] * b[jj][l]
                        + nn[i][l] * b[jj][k]
                        + b[i][k] * nn[jj][l]
                        + b[i][l] * nn[jj][k]);
            }
            v
        });
        (s, d)
    }

    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let (x, nn, j) = self.parts(f, pt);
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        if x >= f64::EPSILON {
            let tmp = self.alpha * x.powf(self.beta);
            let wll =
                self.ksi * x.powf(self.beta - 2.0) * ((tmp + 1.0) * self.beta - 1.0) * tmp.exp();
            for i in 0..3 {
                for jj in 0..3 {
                    for k in 0..3 {
                        for l in 0..3 {
                            c[i][jj][k][l] = nn[i][jj] * nn[k][l] * 4.0 * wll / j;
                        }
                    }
                }
            }
            if self.mu != 0.0 {
                let b = left_cauchy_green(f);
                dyad4s(&nn, &b, self.mu / j, &mut c);
            }
        }
        c
    }
    fn local_fiber(&self, x0: &[[f64; 3]]) -> Option<[f64; 3]> {
        self.dir.local(x0)
    }
    fn point_vector(&self) -> bool {
        matches!(self.dir, FiberDir::Map | FiberDir::Local(_))
    }
    fn local_nodes(&self) -> usize {
        self.dir.local_nodes()
    }
}

/// The isotropic part of a transversely isotropic uncoupled material.
#[derive(Clone, Copy, Debug)]
pub enum TransIsoMatrix {
    /// FETransIsoMooneyRivlin: W = c1 (I1~ - 3) + c2 (I2~ - 3)
    MooneyRivlin { c1: f64, c2: f64 },
    /// FETransIsoVerondaWestmann: W = c1 (exp(c2 (I1~ - 3)) - 1) - c1 c2 / 2 (I2~ - 3)
    VerondaWestmann { c1: f64, c2: f64 },
    /// no matrix: FEBio "uncoupled fiber-exp-linear" (FEUncoupledFiberExpLinear), the
    /// fiber alone
    None,
}

/// FEBio's transversely isotropic uncoupled materials ("trans iso Mooney-Rivlin", "trans
/// iso Veronda-Westmann"): the isotropic matrix plus FEFiberExpLinearUC, a tension-only
/// fiber along a0 = Q fiber with fiber stress c3 (exp(c4 (λ~ - 1)) - 1) up to `lam_max`
/// and linear (c5) beyond, and the volumetric energy U(J).
#[derive(Clone, Debug)]
pub struct TransIso {
    pub matrix: TransIsoMatrix,
    pub c3: f64,
    pub c4: f64,
    pub c5: f64,
    pub lam1: f64,
    pub dir: FiberDir,
    pub vol: Volumetric,
}

impl TransIso {
    /// the deformed unit fiber direction a, λ~ and J
    fn fiber(&self, f: &Mat3, pt: &Point) -> ([f64; 3], f64, f64) {
        let d = unit3(self.dir.eval(pt));
        let q = &pt.q;
        let mut a0 = [0.0; 3];
        for (r, v) in a0.iter_mut().enumerate() {
            *v = q[r][0] * d[0] + q[r][1] * d[1] + q[r][2] * d[2];
        }
        let j = det3(f);
        let mut a = [0.0; 3];
        for (r, v) in a.iter_mut().enumerate() {
            *v = f[r][0] * a0[0] + f[r][1] * a0[1] + f[r][2] * a0[2];
        }
        let lam = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        if lam != 0.0 {
            a = [a[0] / lam, a[1] / lam, a[2] / lam];
        }
        (a, lam * j.powf(-1.0 / 3.0), j)
    }

    /// FEFiberExpLinearUC: (sn, cn) for λ~ >= 1
    fn fiber_coefs(&self, lamd: f64) -> (f64, f64) {
        let (c4, c5, lam1) = (self.c4, self.c5, self.lam1);
        let mut c3 = self.c3;
        if c3 == 0.0 {
            c3 = c5 / c4 * (-c4 * (lam1 - 1.0)).exp();
        }
        if lamd < lam1 {
            (
                c3 * ((c4 * (lamd - 1.0)).exp() - 1.0),
                c3 * (2.0 + (c4 * (lamd - 1.0)).exp() * (c4 * lamd - 2.0)),
            )
        } else {
            let c6 = c3 * ((c4 * (lam1 - 1.0)).exp() - 1.0) - c5 * lam1;
            (c5 * lamd + c6, -c5 * lamd - 2.0 * c6)
        }
    }

    /// (W1, W2, W11) of the matrix at I1~
    fn w(&self, i1: f64) -> (f64, f64, f64) {
        match self.matrix {
            TransIsoMatrix::MooneyRivlin { c1, c2 } => (c1, c2, 0.0),
            TransIsoMatrix::None => (0.0, 0.0, 0.0),
            TransIsoMatrix::VerondaWestmann { c1, c2 } => {
                let w1 = c1 * c2 * (c2 * (i1 - 3.0)).exp();
                (w1, -0.5 * c1 * c2, c2 * w1)
            }
        }
    }

    fn vw(&self) -> bool {
        matches!(self.matrix, TransIsoMatrix::VerondaWestmann { .. })
    }

    /// the matrix's deviatoric stress
    fn matrix_dev_stress(&self, f: &Mat3) -> Mat3 {
        let (b, j) = MooneyRivlin::dev_b(f);
        let b2 = mul(&b, &b);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let (w1, w2, _) = self.w(i1);
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                t[i][k] = b[i][k] * (w1 + w2 * i1) - b2[i][k] * w2;
            }
        }
        let mut s = dev(&t);
        for row in s.iter_mut() {
            for x in row.iter_mut() {
                *x *= 2.0 / j;
            }
        }
        s
    }

    /// the matrix's deviatoric tangent
    #[allow(clippy::needless_range_loop)]
    fn matrix_dev_tangent(&self, f: &Mat3) -> Tens4 {
        let (b, j) = MooneyRivlin::dev_b(f);
        let ji = 1.0 / j;
        let b2 = mul(&b, &b);
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let i2 = 0.5 * (i1 * i1 - (b2[0][0] + b2[1][1] + b2[2][2]));
        let (w1, w2, w11) = self.w(i1);
        let vw = self.vw();
        let wc = w1 * i1 + 2.0 * w2 * i2;
        let cwwc = if vw {
            w11 * i1 * i1 + 2.0 * i2 * w2
        } else {
            2.0 * i2 * w2
        };
        let devs = self.matrix_dev_stress(f);
        let mut wccxc = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                wccxc[i][k] = if vw {
                    b[i][k] * (i1 * (w11 + w2)) - b2[i][k] * w2
                } else {
                    b[i][k] * (w2 * i1) - b2[i][k] * w2
                };
            }
        }
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let ixi = I3[i][jj] * I3[k][l];
                        let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                        let bxb = b[i][jj] * b[k][l];
                        let b4 = 0.5 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
                        let wi = wccxc[i][jj] * I3[k][l] + I3[i][jj] * wccxc[k][l];
                        let si = devs[i][jj] * I3[k][l] + I3[i][jj] * devs[k][l];
                        let cw = if vw {
                            bxb * ((w11 + w2) * 4.0 * ji)
                                - b4 * (w2 * 4.0 * ji)
                                - wi * (4.0 / 3.0 * ji)
                                + ixi * (4.0 / 9.0 * ji * cwwc)
                        } else {
                            (bxb - b4) * (w2 * 4.0 * ji) - wi * (4.0 / 3.0 * ji)
                                + ixi * (4.0 / 9.0 * ji * cwwc)
                        };
                        c[i][jj][k][l] =
                            si * (-2.0 / 3.0) + (i4 - ixi / 3.0) * (4.0 / 3.0 * ji * wc) + cw;
                    }
                }
            }
        }
        c
    }

    /// FEFiberExpLinearUC::DevFiberStress: dev(sn / J a ⊗ a) for λ~ >= 1
    fn fiber_t(&self, f: &Mat3, pt: &Point) -> Option<([f64; 3], Mat3, f64, f64)> {
        // no fiber (isotropic Veronda-Westmann: c3 = c5 = 0, where FEBio's c3 = 0 rule
        // would divide 0 by 0)
        if self.c3 == 0.0 && self.c5 == 0.0 {
            return None;
        }
        let (a, lamd, j) = self.fiber(f, pt);
        if lamd < 1.0 {
            return None;
        }
        let (sn, cn) = self.fiber_coefs(lamd);
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 {
            for k in 0..3 {
                t[i][k] = a[i] * a[k] * (sn / j);
            }
        }
        Some((a, t, cn, j))
    }
}

#[allow(clippy::needless_range_loop)]
impl Uncoupled for TransIso {
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let mut s = match self.matrix {
            TransIsoMatrix::None => [[0.0; 3]; 3],
            _ => self.matrix_dev_stress(f),
        };
        if let Some((_, t, _, _)) = self.fiber_t(f, pt) {
            let fs = dev(&t);
            for i in 0..3 {
                for k in 0..3 {
                    s[i][k] += fs[i][k];
                }
            }
        }
        s
    }

    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let mut c = match self.matrix {
            TransIsoMatrix::None => [[[[0.0; 3]; 3]; 3]; 3],
            _ => self.matrix_dev_tangent(f),
        };
        // FEFiberExpLinearUC::DevFiberTangent
        if let Some((a, t, cn, j)) = self.fiber_t(f, pt) {
            let trt = t[0][0] + t[1][1] + t[2][2];
            let devt = dev(&t);
            let cf =
                |i: usize, jj: usize, k: usize, l: usize| a[i] * a[jj] * a[k] * a[l] * (cn / j);
            // c : I (contraction of the last pair) and the trace c_iijj
            let mut ci = [[0.0; 3]; 3];
            let mut tr = 0.0;
            for i in 0..3 {
                for jj in 0..3 {
                    ci[i][jj] = cf(i, jj, 0, 0) + cf(i, jj, 1, 1) + cf(i, jj, 2, 2);
                }
                tr += ci[i][i];
            }
            for i in 0..3 {
                for jj in 0..3 {
                    for k in 0..3 {
                        for l in 0..3 {
                            let ixi = I3[i][jj] * I3[k][l];
                            let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                            let dd = ci[i][jj] * I3[k][l] + I3[i][jj] * ci[k][l];
                            let ti = devt[i][jj] * I3[k][l] + I3[i][jj] * devt[k][l];
                            c[i][jj][k][l] += cf(i, jj, k, l) - (dd - ixi * (tr / 3.0)) / 3.0
                                + 2.0 / 3.0 * ((i4 - ixi / 3.0) * trt - ti);
                        }
                    }
                }
            }
        }
        c
    }

    fn uj(&self, j: f64) -> f64 {
        self.vol.uj(j)
    }

    fn ujj(&self, j: f64) -> f64 {
        self.vol.ujj(j)
    }
}

impl ElasticMaterial for TransIso {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        uncoupled_stress(self, f, pt)
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        uncoupled_tangent(self, f, pt)
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        Some(self)
    }
    fn element_fibers(&self) -> bool {
        matches!(self.dir, FiberDir::Map)
    }
    fn local_fiber(&self, x0: &[[f64; 3]]) -> Option<[f64; 3]> {
        self.dir.local(x0)
    }
    fn point_vector(&self) -> bool {
        matches!(self.dir, FiberDir::Map | FiberDir::Local(_))
    }
    fn local_nodes(&self) -> usize {
        self.dir.local_nodes()
    }
}

/// FEBio "local" material axes (FEMat3dLocalElementMap): built from element nodes
/// n0, n1, n2 (1-based, e.g. 1,2,4).
#[derive(Clone, Debug)]
pub struct LocalAxes {
    pub n: [usize; 3],
}

impl LocalAxes {
    pub fn eval(&self, x0: &[[f64; 3]]) -> Mat3 {
        let sub = |p: &[f64; 3], q: &[f64; 3]| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
        let cross = |p: [f64; 3], q: [f64; 3]| {
            [
                p[1] * q[2] - p[2] * q[1],
                p[2] * q[0] - p[0] * q[2],
                p[0] * q[1] - p[1] * q[0],
            ]
        };
        let unit = |p: [f64; 3]| {
            let l = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            [p[0] / l, p[1] / l, p[2] / l]
        };
        let a = unit(sub(&x0[self.n[1] - 1], &x0[self.n[0] - 1]));
        let d = if self.n[2] != self.n[1] {
            sub(&x0[self.n[2] - 1], &x0[self.n[0] - 1])
        } else if (a[1]).abs() > 0.999 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let c = unit(cross(a, d));
        let b = unit(cross(cross(a, d), a));
        [[a[0], b[0], c[0]], [a[1], b[1], c[1]], [a[2], b[2], c[2]]]
    }
}

/// FEBio "solid mixture" (FEElasticMixture): sum of the component stresses and tangents,
/// with the mixture's material axes passed to the components.
pub struct Mixture {
    pub axes: Option<MatAxis>,
    pub parts: Vec<Box<dyn ElasticMaterial>>,
}

impl ElasticMaterial for Mixture {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let mut s = [[0.0; 3]; 3];
        for p in &self.parts {
            let sp = p.stress(f, pt);
            for r in 0..3 {
                for c in 0..3 {
                    s[r][c] += sp[r][c];
                }
            }
        }
        s
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for p in &self.parts {
            let cp = p.tangent(f, pt);
            for (x, y) in c
                .iter_mut()
                .flatten()
                .flatten()
                .flatten()
                .zip(cp.iter().flatten().flatten().flatten())
            {
                *x += y;
            }
        }
        c
    }
    fn stress_tangent(&self, f: &Mat3, pt: &Point) -> (Mat3, Voigt) {
        let mut s = [[0.0; 3]; 3];
        let mut d = [[0.0; 6]; 6];
        for p in &self.parts {
            let (sp, dp) = p.stress_tangent(f, pt);
            for r in 0..3 {
                for c in 0..3 {
                    s[r][c] += sp[r][c];
                }
            }
            for a in 0..6 {
                for b in 0..6 {
                    d[a][b] += dp[a][b];
                }
            }
        }
        (s, d)
    }
    fn local_cs(&self, x0: &[[f64; 3]]) -> Mat3 {
        self.axes.as_ref().map_or(I3, |a| a.eval(x0))
    }
    fn mat_axis_property(&self) -> bool {
        true
    }
    fn own_mat_axis(&self) -> bool {
        self.axes.is_some()
    }
    fn local_axes(&self) -> bool {
        matches!(self.axes, Some(MatAxis::Local(_)))
    }
    fn local_nodes(&self) -> usize {
        match &self.axes {
            Some(MatAxis::Local(a)) => a.n.iter().copied().max().unwrap_or(0),
            _ => 0,
        }
    }
    fn history(&self) -> bool {
        self.parts.iter().any(|p| p.history())
    }
    fn criterion(&self, f: &Mat3, pt: &Point) -> f64 {
        // one component with history at most (checked at input)
        self.parts
            .iter()
            .find(|p| p.history())
            .map_or(0.0, |p| p.criterion(f, pt))
    }
    fn has_state(&self) -> bool {
        self.parts.iter().any(|p| p.has_state())
    }
    fn init_state(&self, n: usize) {
        self.parts.iter().for_each(|p| p.init_state(n));
    }
    fn update_state(&self, f: &Mat3, pt: &Point) {
        self.parts.iter().for_each(|p| p.update_state(f, pt));
    }
    fn commit_state(&self) {
        self.parts.iter().for_each(|p| p.commit_state());
    }
    fn rollback_state(&self) {
        self.parts.iter().for_each(|p| p.rollback_state());
    }
}

/// a material's `mat_axis`
#[derive(Clone, Debug)]
pub enum MatAxis {
    /// FEMat3dLocalElementMap ("local")
    Local(LocalAxes),
    /// FEMat3dVectorMap ("vector")
    Vector(Mat3),
}

impl MatAxis {
    pub fn eval(&self, x0: &[[f64; 3]]) -> Mat3 {
        match self {
            MatAxis::Local(a) => a.eval(x0),
            MatAxis::Vector(q) => *q,
        }
    }
}

/// three comma-separated components
pub fn vec3_text(n: &Node, what: &str) -> Result<[f64; 3], String> {
    let v: Vec<f64> = n
        .text
        .split(',')
        .map(|x| x.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("{what}: bad vector '{}'", n.text.trim()))?;
    if v.len() != 3 {
        return Err(format!("{what}: expected 3 components"));
    }
    Ok([v[0], v[1], v[2]])
}

fn axes_from(e1: [f64; 3], e2: [f64; 3], e3: [f64; 3]) -> Mat3 {
    [
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ]
}

/// FEMat3dVectorMap::Init + operator(): orthonormal axes from a and d
pub fn vector_axes(a: [f64; 3], d: [f64; 3]) -> Mat3 {
    let a = unit3(a);
    let mut d = unit3(d);
    if dot3(a, d).abs() > 0.999 {
        d = [1.0, 0.0, 0.0];
        if dot3(a, d).abs() > 0.999 {
            d = [0.0, 1.0, 0.0];
        }
    }
    let c = cross3(a, d);
    let b = cross3(c, a);
    axes_from(unit3(a), unit3(b), unit3(c))
}

/// FEBio mat3d(vec3d a, vec3d d): e1 = a, e3 = a x d, e2 = e3 x e1, each normalized
pub fn mat3d_ad(a: [f64; 3], d: [f64; 3]) -> Mat3 {
    let e3 = cross3(a, d);
    let e2 = cross3(e3, a);
    axes_from(unit3(a), unit3(e2), unit3(e3))
}

/// FEBio quatd(const mat3d&) then quatd::RotationMatrix: a rotation as it goes through
/// FEMaterialPoint::m_Q
pub fn quat_round_trip(m: &Mat3) -> Mat3 {
    let tr = m[0][0] + m[1][1] + m[2][2];
    let (w, x, y, z);
    if tr >= m[0][0] && tr >= m[1][1] && tr >= m[2][2] {
        w = 0.5 * (1.0 + tr).sqrt();
        x = 0.25 * (m[2][1] - m[1][2]) / w;
        y = 0.25 * (m[0][2] - m[2][0]) / w;
        z = 0.25 * (m[1][0] - m[0][1]) / w;
    } else {
        let mut i = 0;
        if m[1][1] > m[0][0] {
            i = 1;
        }
        if m[2][2] > m[i][i] {
            i = 2;
        }
        let j = (i + 1) % 3;
        let k = (j + 1) % 3;
        let mut q = [0.0; 3];
        q[i] = (0.5 * m[i][i] + 0.25 * (1.0 - tr)).sqrt();
        w = 0.25 * (m[k][j] - m[j][k]) / q[i];
        q[j] = 0.25 * (m[j][i] + m[i][j]) / q[i];
        q[k] = 0.25 * (m[k][i] + m[i][k]) / q[i];
        (x, y, z) = (q[0], q[1], q[2]);
    }
    [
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
    ]
}

/// a `<mat_axis>` definition ("local" or "vector")
fn mat_axis(t: &Node) -> Result<Option<MatAxis>, String> {
    let Some(a) = t.child("mat_axis") else {
        return Ok(None);
    };
    match a.attr("type") {
        Some("local") => {
            let n: Vec<usize> = a
                .text
                .split(',')
                .filter_map(|x| x.trim().parse().ok())
                .collect();
            let mut n3 = [1, 2, 4];
            if n.len() == 3 && n.iter().any(|&x| x > 0) {
                n3 = [n[0], n[1], if n[2] > 0 { n[2] } else { n[1] }];
            }
            Ok(Some(MatAxis::Local(LocalAxes { n: n3 })))
        }
        Some("vector") => {
            let v = |n: &str, d: [f64; 3]| match a.child(n) {
                None => Ok(d),
                Some(c) => vec3_text(c, "mat_axis"),
            };
            Ok(Some(MatAxis::Vector(vector_axes(
                v("a", [1.0, 0.0, 0.0])?,
                v("d", [0.0, 1.0, 0.0])?,
            ))))
        }
        o => Err(format!("mat_axis type {o:?} is not supported yet")),
    }
}

/// a fiber generator (`<fiber type="...">`)
pub(crate) fn fiber_dir(fib: &Node) -> Result<FiberDir, String> {
    Ok(match fib.attr("type") {
        Some("angles") => {
            // FESphericalAnglesVectorGenerator: angle * PI / 180
            let th = fib.child("theta").and_then(|c| c.value()).unwrap_or(0.0)
                * std::f64::consts::PI
                / 180.0;
            let ph = fib.child("phi").and_then(|c| c.value()).unwrap_or(90.0)
                * std::f64::consts::PI
                / 180.0;
            FiberDir::Fixed([th.cos() * ph.sin(), th.sin() * ph.sin(), ph.cos()])
        }
        Some("vector") => {
            // the value as text or as a <vector> parameter
            let v = match fib.child("vector") {
                Some(c) => vec3_text(c, "fiber vector")?,
                None => vec3_text(fib, "fiber vector")?,
            };
            // FEConstValueVec3 keeps the raw value; the material normalizes it once
            FiberDir::Fixed(v)
        }
        Some("local") => {
            let n: Vec<usize> = fib
                .child("local")
                .map_or("0,0", |c| c.text.as_str())
                .split(',')
                .map(|x| x.trim().parse::<usize>())
                .collect::<Result<_, _>>()
                .map_err(|_| "local fiber: bad <local>".to_string())?;
            if n.len() != 2 {
                return Err("local fiber: <local> needs 2 node numbers".into());
            }
            // FELocalVectorGenerator::Init: nodes 1, 2 when both are zero
            if n[0] == 0 && n[1] == 0 {
                FiberDir::Local([1, 2])
            } else if n[0] == 0 || n[1] == 0 {
                return Err("local fiber: invalid node numbers".into());
            } else {
                FiberDir::Local([n[0], n[1]])
            }
        }
        Some("spherical") => {
            let v = |n: &str, d: [f64; 3]| match fib.child(n) {
                None => Ok(d),
                Some(c) => vec3_text(c, "spherical fiber"),
            };
            FiberDir::Spherical {
                center: v("center", [0.0; 3])?,
                vector: unit3(v("vector", [1.0, 0.0, 0.0])?),
            }
        }

        Some("cylindrical") => {
            let v3 = |n: &str, d: [f64; 3]| -> Result<[f64; 3], String> {
                match fib.child(n) {
                    None => Ok(d),
                    Some(c) => {
                        let v: Vec<f64> = c
                            .text
                            .split(',')
                            .filter_map(|x| x.trim().parse().ok())
                            .collect();
                        if v.len() == 3 {
                            Ok([v[0], v[1], v[2]])
                        } else {
                            Err(format!("cylindrical fiber: bad <{n}>"))
                        }
                    }
                }
            };
            FiberDir::Cylindrical {
                center: v3("center", [0.0; 3])?,
                axis: v3("axis", [0.0, 0.0, 1.0])?,
                vector: v3("vector", [1.0, 0.0, 0.0])?,
            }
        }
        Some("user") => FiberDir::Map,
        o => return Err(format!("fiber type {o:?} is not supported yet")),
    })
}

/// Build a material from a `.feb` material definition.
pub fn from_model(m: &Material) -> Result<Box<dyn ElasticMaterial>, String> {
    let mat = from_tree(&m.tree)?;
    if mat.uncoupled().is_some() {
        let k = m.tree.child("k").and_then(|c| c.value()).unwrap_or(0.0);
        if k <= 0.0 {
            return Err(format!(
                "material '{}': K must be a positive number",
                m.tree.attr("type").unwrap_or("")
            ));
        }
    }
    Ok(mat)
}

fn from_tree(t: &Node) -> Result<Box<dyn ElasticMaterial>, String> {
    let kind = t.attr("type").unwrap_or("");
    let p = |n: &str| {
        t.child(n)
            .and_then(|c| c.value())
            .ok_or_else(|| format!("material '{kind}': missing parameter {n}"))
    };
    let opt = |n: &str, d: f64| t.child(n).and_then(|c| c.value()).unwrap_or(d);
    // FEBio's parameter ranges (4.13 develop): E > 0, -1 < v < 0.5 (open at both ends)
    let ev = |n: &str| -> Result<(f64, f64), String> {
        let (e, v) = (p("E")?, p("v")?);
        if e <= 0.0 {
            return Err(format!("material '{n}': E = {e} must be > 0"));
        }
        if v <= -1.0 || v >= 0.5 {
            return Err(format!("material '{n}': v = {v} must be in (-1, 0.5)"));
        }
        Ok((e, v))
    };
    match kind {
        "Mooney-Rivlin" => Ok(Box::new(MooneyRivlin {
            c1: p("c1")?,
            c2: opt("c2", 0.0),
            vol: Volumetric::from_tree(t, kind)?,
        })),
        "neo-Hookean" => {
            let (e, v) = ev(kind)?;
            Ok(Box::new(NeoHookean { e, v }))
        }
        "Holmes-Mow" => {
            let (e, v) = ev(kind)?;
            let beta = p("beta")?;
            if beta < 0.0 {
                return Err(format!("material 'Holmes-Mow': beta = {beta} must be >= 0"));
            }
            Ok(Box::new(HolmesMow { e, v, beta }))
        }
        "orthotropic elastic" => {
            let mut o = OrthoElastic::new(
                p("E1")?,
                p("E2")?,
                p("E3")?,
                p("G12")?,
                p("G23")?,
                p("G31")?,
                p("v12")?,
                p("v23")?,
                p("v31")?,
            )?;
            match mat_axis(t)? {
                None => {}
                Some(MatAxis::Vector(q)) => o.axes = q,
                Some(MatAxis::Local(a)) => o.local = Some(a),
            }
            Ok(Box::new(o))
        }
        "trans iso Mooney-Rivlin" | "trans iso Veronda-Westmann" => {
            if t.child("mat_axis").is_some() {
                // FETransIsoMooneyRivlin has no mat_axis property
                return Err(format!("{kind}: invalid tag <mat_axis>"));
            }
            if t.child("active_contraction").is_some() {
                return Err(format!("{kind}: active_contraction is not supported"));
            }
            let (c1, c2) = (opt("c1", 0.0), opt("c2", 0.0));
            let matrix = if kind == "trans iso Mooney-Rivlin" {
                TransIsoMatrix::MooneyRivlin { c1, c2 }
            } else {
                TransIsoMatrix::VerondaWestmann { c1, c2 }
            };
            let dir = match t.child("fiber") {
                // FEBio's default fiber generator: "vector" (1, 0, 0)
                None => FiberDir::Fixed([1.0, 0.0, 0.0]),
                Some(fib) => fiber_dir(fib)?,
            };
            Ok(Box::new(TransIso {
                matrix,
                c3: opt("c3", 0.0),
                c4: opt("c4", 0.0),
                c5: opt("c5", 0.0),
                lam1: opt("lam_max", 1.0),
                dir,
                vol: Volumetric::from_tree(t, kind)?,
            }))
        }
        "Ogden" => Ok(Box::new(crate::ogden::Ogden {
            terms: crate::ogden::terms_from(|n| t.child(n).and_then(|c| c.value()), kind)?,
            vol: Volumetric::from_tree(t, kind)?,
        })),
        "Ogden unconstrained" => Ok(Box::new(crate::ogden::OgdenUnconstrained {
            terms: crate::ogden::terms_from(|n| t.child(n).and_then(|c| c.value()), kind)?,
            cp: opt("cp", 0.0),
        })),
        "Veronda-Westmann" => {
            // FEVerondaWestmann: the matrix of trans iso Veronda-Westmann with the same
            // operations, and no fiber (c3 = c5 = 0)
            if t.child("fiber").is_some() {
                return Err(format!("{kind}: invalid tag <fiber>"));
            }
            Ok(Box::new(TransIso {
                matrix: TransIsoMatrix::VerondaWestmann {
                    c1: opt("c1", 0.0),
                    c2: opt("c2", 0.0),
                },
                c3: 0.0,
                c4: 0.0,
                c5: 0.0,
                lam1: 1.0,
                dir: FiberDir::Fixed([1.0, 0.0, 0.0]),
                vol: Volumetric::from_tree(t, kind)?,
            }))
        }
        "fiber-exp-pow" => {
            let fib = t.child("fiber").ok_or("fiber-exp-pow: missing <fiber>")?;
            let dir = fiber_dir(fib)?;
            if matches!(dir, FiberDir::Map) {
                return Err("fiber-exp-pow: user fibers are not supported yet".into());
            }
            if t.child("mat_axis").is_some() {
                return Err("fiber-exp-pow: invalid tag <mat_axis>".into());
            }
            Ok(Box::new(FiberExpPow {
                alpha: opt("alpha", 0.0),
                beta: opt("beta", 2.0),
                ksi: opt("ksi", 0.0),
                mu: opt("mu", 0.0),
                lam0: opt("lam0", 1.0),
                dir,
            }))
        }
        "solid mixture" => {
            let axes = mat_axis(t)?;
            let parts = t
                .children_named("solid")
                .map(from_tree)
                .collect::<Result<Vec<_>, _>>()?;
            if parts.iter().any(|p| p.point_vector()) {
                return Err(
                    "solid mixture: \"user\" or \"local\" fibers in a component are not supported yet"
                        .into(),
                );
            }
            if parts.iter().filter(|p| p.history()).count() > 1 {
                return Err(format!(
                    "{kind}: more than one damage component is not supported yet"
                ));
            }
            if parts.iter().any(|p| p.local_axes()) {
                return Err(
                    "solid mixture: a component's local mat_axis is not supported yet".into(),
                );
            }
            Ok(Box::new(Mixture { axes, parts }))
        }
        "uncoupled fiber-exp-linear" => {
            if t.child("mat_axis").is_some() {
                return Err(format!("{kind}: invalid tag <mat_axis>"));
            }
            // the fiber property has no default (FEElasticFiberMaterialUC)
            let dir = fiber_dir(
                t.child("fiber")
                    .ok_or("uncoupled fiber-exp-linear: missing <fiber>")?,
            )?;
            Ok(Box::new(TransIso {
                matrix: TransIsoMatrix::None,
                c3: opt("c3", 0.0),
                c4: opt("c4", 0.0),
                c5: opt("c5", 0.0),
                lam1: opt("lambda", 1.0),
                dir,
                vol: Volumetric::from_tree(t, kind)?,
            }))
        }
        "uncoupled solid mixture" => {
            let axes = mat_axis(t)?;
            let parts = t
                .children_named("solid")
                .map(from_tree)
                .collect::<Result<Vec<_>, _>>()?;
            // FEUncoupledElasticMixture::AddMaterial takes uncoupled components only
            if parts.iter().any(|p| p.uncoupled().is_none()) {
                return Err(
                    "uncoupled solid mixture: every component must be an uncoupled material".into(),
                );
            }
            if parts.iter().any(|p| p.point_vector()) {
                return Err(
                    "uncoupled solid mixture: \"user\" or \"local\" fibers in a component are not supported yet"
                        .into(),
                );
            }
            if parts.iter().filter(|p| p.history()).count() > 1 {
                return Err(format!(
                    "{kind}: more than one damage component is not supported yet"
                ));
            }
            if parts.iter().any(|p| p.local_axes()) {
                return Err(
                    "uncoupled solid mixture: a component's local mat_axis is not supported yet"
                        .into(),
                );
            }
            Ok(Box::new(UncoupledMixture {
                axes,
                parts,
                vol: Volumetric::from_tree(t, kind)?,
            }))
        }
        "reactive viscoelastic" | "uncoupled reactive viscoelastic" => {
            crate::rve::from_tree(t, kind, &from_tree)
        }
        k => crate::damage::from_tree(t, k, &from_tree)
            .unwrap_or_else(|| Err(format!("material type '{k}' is not supported yet"))),
    }
}

/// FEBio "uncoupled solid mixture" (FEUncoupledElasticMixture): the sum of the components'
/// deviatoric stresses and tangents (component weights 1), with the mixture's own
/// volumetric energy (a component's `k` is ignored, as FEBio does after a warning)
pub struct UncoupledMixture {
    pub axes: Option<MatAxis>,
    pub parts: Vec<Box<dyn ElasticMaterial>>,
    pub vol: Volumetric,
}

impl Uncoupled for UncoupledMixture {
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let mut s = [[0.0; 3]; 3];
        for p in &self.parts {
            let sp = p
                .uncoupled()
                .expect("uncoupled component")
                .dev_stress(f, pt);
            for (x, y) in s.iter_mut().flatten().zip(sp.iter().flatten()) {
                *x += y;
            }
        }
        s
    }
    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for p in &self.parts {
            let cp = p
                .uncoupled()
                .expect("uncoupled component")
                .dev_tangent(f, pt);
            for (x, y) in c
                .iter_mut()
                .flatten()
                .flatten()
                .flatten()
                .zip(cp.iter().flatten().flatten().flatten())
            {
                *x += y;
            }
        }
        c
    }
    fn uj(&self, j: f64) -> f64 {
        self.vol.uj(j)
    }
    fn ujj(&self, j: f64) -> f64 {
        self.vol.ujj(j)
    }
}

impl ElasticMaterial for UncoupledMixture {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        uncoupled_stress(self, f, pt)
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        uncoupled_tangent(self, f, pt)
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        Some(self)
    }
    fn local_cs(&self, x0: &[[f64; 3]]) -> Mat3 {
        self.axes.as_ref().map_or(I3, |a| a.eval(x0))
    }
    fn mat_axis_property(&self) -> bool {
        true
    }
    fn own_mat_axis(&self) -> bool {
        self.axes.is_some()
    }
    fn local_axes(&self) -> bool {
        matches!(self.axes, Some(MatAxis::Local(_)))
    }
    fn local_nodes(&self) -> usize {
        match &self.axes {
            Some(MatAxis::Local(a)) => a.n.iter().copied().max().unwrap_or(0),
            _ => 0,
        }
    }
    fn history(&self) -> bool {
        self.parts.iter().any(|p| p.history())
    }
    fn criterion(&self, f: &Mat3, pt: &Point) -> f64 {
        // one component with history at most (checked at input)
        self.parts
            .iter()
            .find(|p| p.history())
            .map_or(0.0, |p| p.criterion(f, pt))
    }
    fn has_state(&self) -> bool {
        self.parts.iter().any(|p| p.has_state())
    }
    fn init_state(&self, n: usize) {
        self.parts.iter().for_each(|p| p.init_state(n));
    }
    fn update_state(&self, f: &Mat3, pt: &Point) {
        self.parts.iter().for_each(|p| p.update_state(f, pt));
    }
    fn commit_state(&self) {
        self.parts.iter().for_each(|p| p.commit_state());
    }
    fn rollback_state(&self) {
        self.parts.iter().for_each(|p| p.rollback_state());
    }
}
