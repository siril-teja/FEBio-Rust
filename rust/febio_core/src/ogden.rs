//! FEBio's Ogden materials: the uncoupled `Ogden` (FEOgdenMaterial) and the coupled
//! `Ogden unconstrained` (FEOgdenUnconstrained), both with up to six terms
//! W = sum_i c_i / m_i^2 (l1^m_i + l2^m_i + l3^m_i - 3), evaluated in the principal
//! directions of b (of the deviatoric b for the uncoupled one).

use crate::element::{det3, Mat3};
use crate::material::{
    dev, left_cauchy_green, uncoupled_stress, uncoupled_tangent, ElasticMaterial, Point, Tens4,
    Uncoupled, Volumetric, I3,
};

/// number of Ogden terms (FEOgdenMaterial::MAX_TERMS)
pub const MAX_TERMS: usize = 6;

/// FEBio's tolerance for equal principal stretches (m_eps)
const EPS: f64 = 1e-12;

/// FEBio's `dense_la::jacobi_rotation`: cosine and sine of the rotation that zeroes the
/// (p,q) entry of [app apq; apq aqq]
fn jacobi_rotation(app: f64, apq: f64, aqq: f64) -> (f64, f64) {
    let tau = (aqq - app) / (2.0 * apq);
    let t = (if tau >= 0.0 { 1.0 } else { -1.0 }) / (tau.abs() + (1.0 + tau * tau).sqrt());
    let c = 1.0 / (1.0 + t * t).sqrt();
    (c, t * c)
}

/// FEBio's `mat3ds::eigen` (cyclic Jacobi sweeps, `dense_la::sym_eigen`): unsorted
/// eigenvalues and the unit eigenvectors as `r[i]`
#[allow(clippy::needless_range_loop)]
pub fn eigen_jacobi(m: &Mat3) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut a = *m;
    let mut v = I3;
    for _ in 0..50 {
        let (mut off, mut diag) = (0.0, 0.0);
        for i in 0..3 {
            diag += a[i][i] * a[i][i];
            for j in i + 1..3 {
                off += a[i][j] * a[i][j];
            }
        }
        if off <= 1e-34 * diag || off == 0.0 {
            break;
        }
        for p in 0..2 {
            for q in p + 1..3 {
                let apq = a[p][q];
                if apq == 0.0 {
                    continue;
                }
                let (c, s) = jacobi_rotation(a[p][p], apq, a[q][q]);
                for k in 0..3 {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..3 {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                for k in 0..3 {
                    let (vkp, vkq) = (v[k][p], v[k][q]);
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let l = [a[0][0], a[1][1], a[2][2]];
    let r = [
        [v[0][0], v[1][0], v[2][0]],
        [v[0][1], v[1][1], v[2][1]],
        [v[0][2], v[1][2], v[2][2]],
    ];
    (l, r)
}

/// FEOgdenMaterial::EigenValues: eigen-decomposition with nearly equal eigenvalues made
/// equal
fn eigen_values(b: &Mat3) -> ([f64; 3], [[f64; 3]; 3]) {
    let (mut l, r) = eigen_jacobi(b);
    let d01 = (l[0] - l[1]).abs();
    let d12 = (l[1] - l[2]).abs();
    let d02 = (l[0] - l[2]).abs();
    if d01 < EPS {
        l[1] = l[0];
    }
    if d02 < EPS {
        l[2] = l[0];
    }
    if d12 < EPS {
        l[2] = l[1];
    }
    (l, r)
}

fn dyad(v: &[f64; 3]) -> Mat3 {
    let mut n = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            n[i][j] = v[i] * v[j];
        }
    }
    n
}

/// the Ogden terms (c_i, m_i)
#[derive(Clone, Debug)]
pub struct Terms {
    pub c: [f64; MAX_TERMS],
    pub m: [f64; MAX_TERMS],
}

/// principal data of b: stretches squared, eigenprojections and the powers l_i^m_j
struct Principal {
    lam2: [f64; 3],
    n: [Mat3; 3],
    lamp: [[f64; MAX_TERMS]; 3],
}

impl Terms {
    #[allow(clippy::needless_range_loop)]
    fn principal(&self, b: &Mat3) -> Principal {
        let (lam2, ev) = eigen_values(b);
        let mut lamp = [[0.0; MAX_TERMS]; 3];
        for i in 0..3 {
            let lam = lam2[i].sqrt();
            for j in 0..MAX_TERMS {
                lamp[i][j] = lam.powf(self.m[j]);
            }
        }
        Principal {
            lam2,
            n: [dyad(&ev[0]), dyad(&ev[1]), dyad(&ev[2])],
            lamp,
        }
    }

    /// principal stresses T_i = t0 + sum_j c_j/m_j (l_i^m_j - 1)/J
    fn t(&self, p: &Principal, t0: f64, j: f64) -> [f64; 3] {
        let mut t = [0.0; 3];
        for (i, ti) in t.iter_mut().enumerate() {
            *ti = t0;
            for k in 0..MAX_TERMS {
                *ti += self.c[k] / self.m[k] * (p.lamp[i][k] - 1.0) / j;
            }
        }
        t
    }

    #[allow(clippy::needless_range_loop)]
    fn stress(&self, p: &Principal, t: &[f64; 3]) -> Mat3 {
        let mut s = [[0.0; 3]; 3];
        for i in 0..3 {
            for a in 0..3 {
                for b in 0..3 {
                    s[a][b] += p.n[i][a][b] * t[i];
                }
            }
        }
        s
    }

    /// sum_k c_k/m_k ((m_k - 2) l_j^m_k + 2)/J
    fn dd(&self, p: &Principal, j: usize, jac: f64) -> f64 {
        let mut d = 0.0;
        for k in 0..MAX_TERMS {
            d += self.c[k] / self.m[k] * ((self.m[k] - 2.0) * p.lamp[j][k] + 2.0) / jac;
        }
        d
    }

    /// the principal-direction tangent, with D_jj = d0 + dd, D_ij = dij and, for equal
    /// stretches, E_ij = e0 + dd(j)
    #[allow(clippy::needless_range_loop)]
    fn tangent(&self, p: &Principal, t: &[f64; 3], jac: f64, d0: f64, dij: f64, e0: f64) -> Tens4 {
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for j in 0..3 {
            let djj = d0 + self.dd(p, j, jac);
            add_dyad1(&p.n[j], &p.n[j], djj, &mut c);
            for i in j + 1..3 {
                let eij = if p.lam2[j] != p.lam2[i] {
                    2.0 * (p.lam2[j] * t[i] - p.lam2[i] * t[j]) / (p.lam2[i] - p.lam2[j])
                } else {
                    e0 + self.dd(p, j, jac)
                };
                if dij != 0.0 {
                    add_dyad1s(&p.n[i], &p.n[j], dij, &mut c);
                }
                add_dyad4s(&p.n[i], &p.n[j], eij, &mut c);
            }
        }
        c
    }

    fn sed(&self, lam2: &[f64; 3], lnj: f64) -> f64 {
        let mut w = 0.0;
        for k in 0..MAX_TERMS {
            let m = self.m[k];
            let s: f64 = lam2.iter().map(|l| l.sqrt().powf(m)).sum();
            w += self.c[k] / (m * m) * (s - 3.0 - m * lnj);
        }
        w
    }
}

/// c += s a ⊗ b
fn add_dyad1(a: &Mat3, b: &Mat3, s: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    c[i][j][k][l] += a[i][j] * b[k][l] * s;
                }
            }
        }
    }
}

/// c += s (a ⊗ b + b ⊗ a)
fn add_dyad1s(a: &Mat3, b: &Mat3, s: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    c[i][j][k][l] += (a[i][j] * b[k][l] + b[i][j] * a[k][l]) * s;
                }
            }
        }
    }
}

/// c += s (a_ik b_jl + a_il b_jk + b_ik a_jl + b_il a_jk) / 2
fn add_dyad4s(a: &Mat3, b: &Mat3, s: f64, c: &mut Tens4) {
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    c[i][j][k][l] += 0.5
                        * (a[i][k] * b[j][l]
                            + a[i][l] * b[j][k]
                            + b[i][k] * a[j][l]
                            + b[i][l] * a[j][k])
                        * s;
                }
            }
        }
    }
}

/// FEElasticMaterialPoint::DevLeftCauchyGreen: J^-2/3 F F^T
fn dev_b(f: &Mat3) -> (Mat3, f64) {
    let j = det3(f);
    let jm23 = j.powf(-2.0 / 3.0);
    let mut b = left_cauchy_green(f);
    for row in b.iter_mut() {
        for x in row.iter_mut() {
            *x *= jm23;
        }
    }
    (b, j)
}

/// uncoupled Ogden (FEOgdenMaterial)
#[derive(Clone, Debug)]
pub struct Ogden {
    pub terms: Terms,
    pub vol: Volumetric,
}

impl Uncoupled for Ogden {
    fn dev_stress(&self, f: &Mat3, _pt: &Point) -> Mat3 {
        let (b, j) = dev_b(f);
        let p = self.terms.principal(&b);
        let t = self.terms.t(&p, 0.0, j);
        dev(&self.terms.stress(&p, &t))
    }

    #[allow(clippy::needless_range_loop)]
    fn dev_tangent(&self, f: &Mat3, _pt: &Point) -> Tens4 {
        let (b, j) = dev_b(f);
        let p = self.terms.principal(&b);
        let t = self.terms.t(&p, 0.0, j);
        let s = self.terms.stress(&p, &t);
        let mut c = self.terms.tangent(&p, &t, j, 0.0, 0.0, 0.0);
        // c += -1/3 (c:(I⊗I) + (I⊗I):c - I⊗I tr(c)/3)
        //      + 2/3 ((I4 - I⊗I/3) tr(s) - (dev(s) ⊗ I + I ⊗ dev(s)))
        let mut cm = [[0.0; 3]; 3];
        for i in 0..3 {
            for jj in 0..3 {
                cm[i][jj] = c[i][jj][0][0] + c[i][jj][1][1] + c[i][jj][2][2];
            }
        }
        let ctr = cm[0][0] + cm[1][1] + cm[2][2];
        let trs = s[0][0] + s[1][1] + s[2][2];
        let sd = dev(&s);
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let ixi = I3[i][jj] * I3[k][l];
                        let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                        let dd = cm[i][jj] * I3[k][l] + I3[i][jj] * cm[k][l];
                        let si = sd[i][jj] * I3[k][l] + I3[i][jj] * sd[k][l];
                        c[i][jj][k][l] += -1.0 / 3.0 * (dd - ixi * (ctr / 3.0))
                            + 2.0 / 3.0 * ((i4 - ixi / 3.0) * trs - si);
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

impl ElasticMaterial for Ogden {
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

/// coupled Ogden (FEOgdenUnconstrained) with the volumetric term cp (J - 1)^2 / 2
#[derive(Clone, Debug)]
pub struct OgdenUnconstrained {
    pub terms: Terms,
    pub cp: f64,
}

impl ElasticMaterial for OgdenUnconstrained {
    fn stress(&self, f: &Mat3, _pt: &Point) -> Mat3 {
        let j = det3(f);
        let p = self.terms.principal(&left_cauchy_green(f));
        let t = self.terms.t(&p, self.cp * (j - 1.0), j);
        self.terms.stress(&p, &t)
    }

    fn tangent(&self, f: &Mat3, _pt: &Point) -> Tens4 {
        let j = det3(f);
        let p = self.terms.principal(&left_cauchy_green(f));
        let cp = self.cp;
        let t = self.terms.t(&p, cp * (j - 1.0), j);
        self.terms
            .tangent(&p, &t, j, cp, cp * (2.0 * j - 1.0), 2.0 * cp * (1.0 - j))
    }

    fn sed(&self, f: &Mat3, _pt: &Point) -> Option<f64> {
        let j = det3(f);
        let (lam2, _) = eigen_values(&left_cauchy_green(f));
        Some(self.cp * (j - 1.0) * (j - 1.0) / 2.0 + self.terms.sed(&lam2, j.ln()))
    }
}

impl Ogden {
    /// deviatoric strain energy density (FEOgdenMaterial::DevStrainEnergyDensity)
    pub fn dev_sed(&self, f: &Mat3) -> f64 {
        let (b, _) = dev_b(f);
        let (lam2, _) = eigen_values(&b);
        self.terms.sed(&lam2, 0.0)
    }
}

/// the Ogden terms of a material element: c1..c6 (default 0) and m1..m6 (default 1, != 0)
pub fn terms_from(c: impl Fn(&str) -> Option<f64>, kind: &str) -> Result<Terms, String> {
    let mut t = Terms {
        c: [0.0; MAX_TERMS],
        m: [1.0; MAX_TERMS],
    };
    for i in 0..MAX_TERMS {
        if let Some(v) = c(&format!("c{}", i + 1)) {
            t.c[i] = v;
        }
        if let Some(v) = c(&format!("m{}", i + 1)) {
            if v == 0.0 {
                return Err(format!("material '{kind}': m{} must be != 0", i + 1));
            }
            t.m[i] = v;
        }
    }
    Ok(t)
}
