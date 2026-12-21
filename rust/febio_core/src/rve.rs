//! FEBio's reactive viscoelasticity (FEReactiveViscoelasticMaterial, "reactive
//! viscoelastic", and FEUncoupledReactiveViscoelasticMaterial, "uncoupled reactive
//! viscoelastic"): strong bonds (the `elastic` material) plus weak bonds (the `bond`
//! material) that break and reform in generations, each generation relaxing by the
//! `relaxation` function from the time it formed.
//!
//! Each integration point keeps its generations (FEReactiveVEMaterialPoint: formation time,
//! right stretch and volume ratio at formation, reforming mass fraction, recruitment weight).
//! FEBio updates them at every residual evaluation (UpdateSpecializedMaterialPoints); the
//! solver calls [`ElasticMaterial::update_state`] there, keeps the state of the last
//! converged step and restores it when a step is retried.
//!
//! One deviation: FEBio's culling threshold `m_nmax` (the largest generation count reached)
//! is shared by all points of the material and updated as the points are visited, so it
//! depends on the visiting order; here it is the largest count of the converged steps.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use crate::damage::eigen_sym_vectors;
use crate::element::{det3, Mat3};
use crate::material::{
    dev, left_cauchy_green, mul, right_cauchy_green, ElasticMaterial, Point, Tens4, Uncoupled,
    Volumetric,
};
use crate::model::Node;

type SubFactory = dyn Fn(&Node) -> Result<Box<dyn ElasticMaterial>, String>;

extern "C" {
    fn lgamma(x: f64) -> f64;
    fn tgamma(x: f64) -> f64;
}

fn c_lgamma(x: f64) -> f64 {
    // SAFETY: pure function of a double in the C math library (std::lgamma in FEBio)
    unsafe { lgamma(x) }
}

fn c_tgamma(x: f64) -> f64 {
    // SAFETY: pure function of a double in the C math library (std::tgamma in FEBio)
    unsafe { tgamma(x) }
}

/// FECore expint_Ei: the exponential integral Ei(x)
pub fn expint_ei(x: f64) -> f64 {
    const MAXITER: i32 = 100;
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    let eps = 10.0 * f64::EPSILON;
    let gamma = 0.577_215_664_901_532_9;
    let mut ei;
    if x.abs() < eps.ln().abs() {
        ei = gamma;
        ei += if x > 0.0 { x.ln() } else { (-x).ln() };
        let mut d = x;
        let mut i = 0;
        loop {
            i += 1;
            ei += d;
            if d.abs() < eps * ei.abs() || i > MAXITER {
                break;
            }
            d *= (i as f64 * x) / ((i + 1) as f64).powi(2);
        }
    } else {
        ei = 1.0;
        let mut d = 1.0 / x;
        let mut i = 0;
        loop {
            i += 1;
            ei += d;
            if d.abs() < eps * ei.abs() || i > MAXITER {
                break;
            }
            d *= (i + 1) as f64 / x;
        }
        ei *= x.exp() / x;
    }
    ei
}

fn gamma_p_series(a: f64, x: f64) -> f64 {
    let (mut term, mut sum) = (1.0, 1.0);
    for k in 1..10000 {
        term *= x / (a + k as f64);
        sum += term;
        if term.abs() <= 1e-17 * sum.abs() {
            break;
        }
    }
    sum * (a * x.ln() - x - c_lgamma(a + 1.0)).exp()
}

fn gamma_q_fraction(a: f64, x: f64) -> f64 {
    let tiny = 1e-300;
    let mut f = x + 1.0 - a;
    if f == 0.0 {
        f = tiny;
    }
    let (mut c, mut d) = (f, 0.0);
    for n in 1..10000 {
        let n = n as f64;
        let an = -n * (n - a);
        let bn = x + 2.0 * n + 1.0 - a;
        d = bn + an * d;
        if d == 0.0 {
            d = tiny;
        }
        c = bn + an / c;
        if c == 0.0 {
            c = tiny;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() <= 1e-16 {
            break;
        }
    }
    (a * x.ln() - x - c_lgamma(a)).exp() / f
}

/// FECore gamma_inc_Q: the upper incomplete gamma function Γ(a, x)
pub fn gamma_inc_q(a: f64, x: f64) -> f64 {
    // FEBio's !(a > 0) || !(x >= 0): also 0 for NaN arguments
    if a.is_nan() || x.is_nan() || a <= 0.0 || x < 0.0 {
        return 0.0;
    }
    if x == 0.0 {
        return c_tgamma(a);
    }
    let q = if x < a + 1.0 {
        1.0 - gamma_p_series(a, x)
    } else {
        gamma_q_fraction(a, x)
    };
    q * c_tgamma(a)
}

fn poly(c: &[f64], y: f64) -> f64 {
    let mut s = c[c.len() - 1];
    for &ci in c[..c.len() - 1].iter().rev() {
        s = s * y + ci;
    }
    s
}

/// FECore i1 (Abramowitz & Stegun 9.8.3, 9.8.4)
fn bessel_i1(x: f64) -> f64 {
    const SMALL: [f64; 7] = [
        0.5, 0.87890594, 0.51498869, 0.15084934, 0.02658733, 0.00301532, 0.00032411,
    ];
    const LARGE: [f64; 9] = [
        0.39894228,
        -0.03988024,
        -0.00362018,
        0.00163801,
        -0.01031555,
        0.02282967,
        -0.02895312,
        0.01787654,
        -0.00420059,
    ];
    let ax = x.abs();
    let r = if ax < 3.75 {
        let t = x / 3.75;
        ax * poly(&SMALL, t * t)
    } else {
        ax.exp() / ax.sqrt() * poly(&LARGE, 3.75 / ax)
    };
    if x < 0.0 {
        -r
    } else {
        r
    }
}

/// FECore k1 (Abramowitz & Stegun 9.8.7, 9.8.8)
pub fn bessel_k1(x: f64) -> f64 {
    const SMALL: [f64; 7] = [
        1.0,
        0.15443144,
        -0.67278579,
        -0.18156897,
        -0.01919402,
        -0.00110404,
        -0.00004686,
    ];
    const LARGE: [f64; 7] = [
        1.25331414,
        0.23498619,
        -0.03655620,
        0.01504268,
        -0.00780353,
        0.00325614,
        -0.00068245,
    ];
    if x <= 2.0 {
        let h = 0.5 * x;
        h.ln() * bessel_i1(x) + poly(&SMALL, h * h) / x
    } else {
        (-x).exp() / x.sqrt() * poly(&LARGE, 2.0 / x)
    }
}

/// a symmetric tensor from eigenpairs: sum_i v_i ⊗ v_i fn(l_i)
fn spectral(l: &[f64; 3], v: &[[f64; 3]; 3], fun: impl Fn(f64) -> f64) -> Mat3 {
    let mut m = [[0.0; 3]; 3];
    for k in 0..3 {
        let s = fun(l[k]);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += v[k][i] * v[k][j] * s;
            }
        }
    }
    m
}

/// mat3ds::norm of a symmetric matrix
fn norm(m: &Mat3) -> f64 {
    let d = m[0][0] * m[0][0]
        + m[1][1] * m[1][1]
        + m[2][2] * m[2][2]
        + 2.0 * (m[0][1] * m[0][1] + m[1][2] * m[1][2] + m[0][2] * m[0][2]);
    d.sqrt()
}

/// |dev h| of the left Hencky strain h = ln(V) of F (FEElasticMaterialPoint::LeftHencky)
fn hencky_distortion(f: &Mat3) -> f64 {
    let (l, v) = eigen_sym_vectors(&left_cauchy_green(f));
    norm(&dev(&spectral(&l, &v, |x| x.ln() / 2.0)))
}

/// FEElasticMaterialPoint::RightStretch: U = sqrt(C)
fn right_stretch(f: &Mat3) -> Mat3 {
    let (l, v) = eigen_sym_vectors(&right_cauchy_green(f));
    spectral(&l, &v, f64::sqrt)
}

/// mat3ds::det of a symmetric matrix
fn det_sym(a: &Mat3) -> f64 {
    let (xx, yy, zz, xy, yz, xz) = (a[0][0], a[1][1], a[2][2], a[0][1], a[1][2], a[0][2]);
    xx * (yy * zz - yz * yz) + xy * (yz * xz - zz * xy) + xz * (xy * yz - yy * xz)
}

/// mat3ds::inverse of a symmetric matrix
fn inverse_sym(a: &Mat3) -> Mat3 {
    let (xx, yy, zz, xy, yz, xz) = (a[0][0], a[1][1], a[2][2], a[0][1], a[1][2], a[0][2]);
    let d = 1.0 / det_sym(a);
    let ixx = d * (yy * zz - yz * yz);
    let iyy = d * (xx * zz - xz * xz);
    let izz = d * (xx * yy - xy * xy);
    let ixy = d * (xz * yz - xy * zz);
    let iyz = d * (xy * xz - xx * yz);
    let ixz = d * (xy * yz - yy * xz);
    [[ixx, ixy, ixz], [ixy, iyy, iyz], [ixz, iyz, izz]]
}

/// FEBio's bond relaxation functions (FEBondRelaxation*), g(t) of a generation whose
/// deformation at formation is F
#[derive(Clone, Debug)]
pub enum Relaxation {
    Exponential {
        tau: f64,
    },
    ExpDistortion {
        tau0: f64,
        tau1: f64,
        alpha: f64,
    },
    Fung {
        tau1: f64,
        tau2: f64,
    },
    Park {
        tau: f64,
        beta: f64,
    },
    ParkDistortion {
        tau0: f64,
        tau1: f64,
        beta0: f64,
        beta1: f64,
        alpha: f64,
    },
    Power {
        tau: f64,
        beta: f64,
    },
    PowerDistortion {
        tau0: f64,
        tau1: f64,
        beta0: f64,
        beta1: f64,
        alpha: f64,
    },
    Prony {
        t: [f64; 6],
        g: [f64; 6],
        sg: f64,
    },
    Malkin {
        tau1: f64,
        tau2: f64,
        beta: f64,
    },
    MalkinDistortion {
        t1c0: f64,
        t1c1: f64,
        t1s0: f64,
        t2c0: f64,
        t2c1: f64,
        t2s0: f64,
        beta: f64,
    },
    CSexp {
        tau: f64,
    },
}

fn malkin(t: f64, tau1: f64, tau2: f64, beta: f64) -> f64 {
    if beta != 1.0 {
        let bm1 = beta - 1.0;
        let q1 = gamma_inc_q(bm1, t / tau1);
        let den = tau1.powf(-bm1) - tau2.powf(-bm1);
        let q2 = gamma_inc_q(bm1, t / tau2);
        bm1 * t.powf(-bm1) * (q2 - q1) / den
    } else {
        (expint_ei(-t / tau2) - expint_ei(-t / tau1)) / (tau1 / tau2).ln()
    }
}

impl Relaxation {
    pub fn g(&self, f: &Mat3, t: f64) -> f64 {
        match *self {
            Relaxation::Exponential { tau } => (-t / tau).exp(),
            Relaxation::ExpDistortion { tau0, tau1, alpha } => {
                let tau = tau0 + tau1 * hencky_distortion(f).powf(alpha);
                (-t / tau).exp()
            }
            Relaxation::Fung { tau1, tau2 } => {
                let g = if t > 0.0 {
                    (tau2 * (-t / tau2).exp() - tau1 * (-t / tau1).exp()
                        + t * (expint_ei(-t / tau2) - expint_ei(-t / tau1)))
                        / (tau2 - tau1)
                } else {
                    1.0
                };
                g.max(0.0)
            }
            Relaxation::Park { tau, beta } => 1.0 / (1.0 + (t / tau).powf(beta)),
            Relaxation::ParkDistortion {
                tau0,
                tau1,
                beta0,
                beta1,
                alpha,
            } => {
                let k2a = hencky_distortion(f).powf(alpha);
                let (tau, beta) = (tau0 + tau1 * k2a, beta0 + beta1 * k2a);
                1.0 / (1.0 + (t / tau).powf(beta))
            }
            Relaxation::Power { tau, beta } => (1.0 + t / tau).powf(-beta),
            Relaxation::PowerDistortion {
                tau0,
                tau1,
                beta0,
                beta1,
                alpha,
            } => {
                let k2a = hencky_distortion(f).powf(alpha);
                let (tau, beta) = (tau0 + tau1 * k2a, beta0 + beta1 * k2a);
                (1.0 + t / tau).powf(-beta)
            }
            Relaxation::Prony { t: ti, g: gi, sg } => {
                let mut g = 0.0;
                for i in 0..6 {
                    g += gi[i] * (-t / ti[i]).exp();
                }
                g / sg
            }
            Relaxation::Malkin { tau1, tau2, beta } => {
                if t == 0.0 {
                    1.0
                } else {
                    malkin(t, tau1, tau2, beta)
                }
            }
            Relaxation::MalkinDistortion {
                t1c0,
                t1c1,
                t1s0,
                t2c0,
                t2c1,
                t2s0,
                beta,
            } => {
                if t == 0.0 {
                    return 1.0;
                }
                let k2 = hencky_distortion(f);
                let tau1 = t1c0 + t1c1 * (-k2 / t1s0).exp();
                let tau2 = t2c0 + t2c1 * (-k2 / t2s0).exp();
                malkin(t, tau1, tau2, beta)
            }
            Relaxation::CSexp { tau } => {
                if t == 0.0 {
                    1.0
                } else {
                    let ts = 2.0 * (t / tau).sqrt();
                    ts * bessel_k1(ts)
                }
            }
        }
    }

    fn from_tree(t: &Node) -> Result<Relaxation, String> {
        let kind = t.attr("type").unwrap_or("");
        let opt = |n: &str, d: f64| t.child(n).and_then(|c| c.value()).unwrap_or(d);
        let req = |n: &str| {
            t.child(n)
                .and_then(|c| c.value())
                .ok_or_else(|| format!("{kind}: missing parameter {n}"))
        };
        let pos = |n: &str, v: f64| {
            if v > 0.0 {
                Ok(v)
            } else {
                Err(format!("{kind}: {n} = {v} must be > 0"))
            }
        };
        let nonneg = |n: &str, v: f64| {
            if v >= 0.0 {
                Ok(v)
            } else {
                Err(format!("{kind}: {n} = {v} must be >= 0"))
            }
        };
        Ok(match kind {
            "relaxation-exponential" => Relaxation::Exponential {
                tau: pos("tau", req("tau")?)?,
            },
            "relaxation-exp-distortion" => Relaxation::ExpDistortion {
                tau0: pos("tau0", opt("tau0", 0.0))?,
                tau1: nonneg("tau1", opt("tau1", 0.0))?,
                alpha: nonneg("alpha", opt("alpha", 1.0))?,
            },
            "relaxation-Fung" => Relaxation::Fung {
                tau1: pos("tau1", req("tau1")?)?,
                tau2: pos("tau2", req("tau2")?)?,
            },
            "relaxation-Park" => Relaxation::Park {
                tau: pos("tau", req("tau")?)?,
                beta: pos("beta", req("beta")?)?,
            },
            "relaxation-Park-distortion" => Relaxation::ParkDistortion {
                tau0: pos("tau0", opt("tau0", 0.0))?,
                tau1: nonneg("tau1", opt("tau1", 0.0))?,
                beta0: pos("beta0", opt("beta0", 0.0))?,
                beta1: nonneg("beta1", opt("beta1", 0.0))?,
                alpha: nonneg("alpha", opt("alpha", 1.0))?,
            },
            "relaxation-power" => Relaxation::Power {
                tau: pos("tau", req("tau")?)?,
                beta: pos("beta", req("beta")?)?,
            },
            "relaxation-power-distortion" => Relaxation::PowerDistortion {
                tau0: pos("tau0", req("tau0")?)?,
                tau1: nonneg("tau1", opt("tau1", 0.0))?,
                beta0: pos("beta0", req("beta0")?)?,
                beta1: nonneg("beta1", req("beta1")?)?,
                alpha: nonneg("alpha", opt("alpha", 1.0))?,
            },
            "relaxation-Prony" => {
                let mut ti = [1.0; 6];
                let mut gi = [0.0; 6];
                for i in 0..6 {
                    ti[i] = nonneg("t", opt(&format!("t{}", i + 1), 1.0))?;
                    gi[i] = opt(&format!("g{}", i + 1), 0.0);
                    if !(0.0..=1.0).contains(&gi[i]) {
                        return Err(format!("{kind}: g{} must be in [0, 1]", i + 1));
                    }
                }
                let sg: f64 = gi.iter().sum();
                if sg <= 0.0 {
                    return Err(format!("{kind}: the coefficients g must not all be zero"));
                }
                Relaxation::Prony { t: ti, g: gi, sg }
            }
            "relaxation-Malkin" => {
                let beta = req("beta")?;
                if beta < 1.0 {
                    return Err(format!("{kind}: beta = {beta} must be >= 1"));
                }
                Relaxation::Malkin {
                    tau1: pos("tau1", req("tau1")?)?,
                    tau2: pos("tau2", req("tau2")?)?,
                    beta,
                }
            }
            "relaxation-Malkin-distortion" => Relaxation::MalkinDistortion {
                t1c0: pos("t1c0", opt("t1c0", 0.0))?,
                t1c1: opt("t1c1", 0.0),
                t1s0: pos("t1s0", opt("t1s0", 1.0))?,
                t2c0: pos("t2c0", opt("t2c0", 0.0))?,
                t2c1: opt("t2c1", 0.0),
                t2s0: pos("t2s0", opt("t2s0", 1.0))?,
                beta: pos("beta", opt("beta", 1.0))?,
            },
            "relaxation-CSexp" => Relaxation::CSexp {
                tau: pos("tau", req("tau")?)?,
            },
            k => return Err(format!("bond relaxation '{k}' is not supported yet")),
        })
    }
}

/// one generation of weak bonds (FEReactiveVEMaterialPoint)
#[derive(Clone, Debug)]
struct Generation {
    /// formation time
    v: f64,
    /// right stretch and volume ratio at formation
    uv: Mat3,
    jv: f64,
    /// mass fraction of the reforming bonds
    f: f64,
    /// recruitment weight (1 without recruitment)
    wv: f64,
}

#[derive(Clone, Debug, Default)]
struct PointState {
    cur: Vec<Generation>,
    old: Vec<Generation>,
}

/// FEReactiveViscoelasticMaterial (coupled) and FEUncoupledReactiveViscoelasticMaterial
/// (uncoupled, with its own volumetric energy)
pub struct ReactiveViscoelastic {
    pub base: Box<dyn ElasticMaterial>,
    pub bond: Box<dyn ElasticMaterial>,
    pub relax: Relaxation,
    /// kinetics: 1 (type I) or 2 (type II)
    pub btype: u8,
    /// trigger: 0 any strain, 1 distortional, 2 dilatational
    pub ttype: u8,
    pub emin: f64,
    pub wmin: f64,
    /// the uncoupled form's volumetric energy (None: coupled)
    pub vol: Option<Volumetric>,
    states: OnceLock<Vec<Mutex<PointState>>>,
    nmax: AtomicUsize,
}

impl ReactiveViscoelastic {
    /// a reactive viscoelastic material; `vol` makes it the uncoupled form
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        base: Box<dyn ElasticMaterial>,
        bond: Box<dyn ElasticMaterial>,
        relax: Relaxation,
        btype: u8,
        ttype: u8,
        emin: f64,
        wmin: f64,
        vol: Option<Volumetric>,
    ) -> ReactiveViscoelastic {
        ReactiveViscoelastic {
            base,
            bond,
            relax,
            btype,
            ttype,
            emin,
            wmin,
            vol,
            states: OnceLock::new(),
            nmax: AtomicUsize::new(0),
        }
    }

    /// the number of generations at a point (FEBio's RVEGenerations)
    pub fn generations(&self, id: usize) -> usize {
        self.states
            .get()
            .and_then(|s| s.get(id))
            .map_or(0, |m| m.lock().unwrap().cur.len())
    }

    /// the point's state (None where the solver allocated none, e.g. a material evaluated
    /// outside the element loops: no generations)
    fn state(&self, pt: &Point) -> Option<std::sync::MutexGuard<'_, PointState>> {
        self.states
            .get()
            .and_then(|s| s.get(pt.id))
            .map(|m| m.lock().unwrap())
    }

    /// BreakingBondMassFraction of generation ig at time t
    fn breaking(&self, g: &[Generation], ig: usize, t: f64) -> f64 {
        let dtv = t - g[ig].v;
        match self.btype {
            1 => {
                if dtv >= 0.0 {
                    g[ig].f * self.relax.g(&g[ig].uv, dtv)
                } else {
                    0.0
                }
            }
            _ => {
                if ig == 0 {
                    self.relax.g(&g[ig].uv, dtv)
                } else {
                    let dtu = t - g[ig - 1].v;
                    self.relax.g(&g[ig].uv, dtv) - self.relax.g(&g[ig].uv, dtu)
                }
            }
        }
    }

    /// ReformingBondMassFraction: 1 - the breaking fractions of all but the last generation
    fn reforming(&self, g: &[Generation], t: f64) -> f64 {
        let mut f = 1.0;
        for ig in 0..g.len().saturating_sub(1) {
            f -= self.breaking(g, ig, t);
        }
        f
    }

    /// NewGeneration: whether the strain since the last generation exceeds emin
    fn new_generation(&self, g: &[Generation], f: &Mat3, t: f64) -> bool {
        let eps = self.emin.max(10.0 * f64::EPSILON);
        if self.reforming(g, t) < self.wmin {
            return false;
        }
        let fu = match g.last() {
            Some(last) => mul(f, &inverse_sym(&last.uv)),
            None => *f,
        };
        let d = match self.ttype {
            0 => {
                let mut e = right_cauchy_green(&fu);
                for (i, row) in e.iter_mut().enumerate() {
                    row[i] -= 1.0;
                    for x in row.iter_mut() {
                        *x /= 2.0;
                    }
                }
                norm(&e)
            }
            1 => hencky_distortion(&fu),
            _ => det3(&fu).ln().abs(),
        };
        d > eps
    }

    /// CullGenerations: merge the oldest generation into the next once it has relaxed
    /// below wmin
    fn cull(&self, g: &mut Vec<Generation>, t: f64) {
        let ng = g.len();
        let nmax = self.nmax.load(Ordering::Relaxed).max(ng);
        if ng < 3 || ng < nmax {
            return;
        }
        let w0 = self.breaking(g, 0, t) * g[0].wv;
        if w0 < self.wmin {
            let w1 = self.breaking(g, 1, t) * g[1].wv;
            let s = w0 + w1;
            let (g0, g1) = (g[0].clone(), &mut g[1]);
            g1.v = (w0 * g0.v + w1 * g1.v) / s;
            for i in 0..3 {
                for j in 0..3 {
                    g1.uv[i][j] = (g0.uv[i][j] * w0 + g1.uv[i][j] * w1) / s;
                }
            }
            g1.jv = det_sym(&g1.uv);
            g1.f = (w0 * g0.f + w1 * g1.f) / s;
            g1.wv = (w0 * g0.wv + w1 * g1.wv) / s;
            g.remove(0);
        }
    }

    /// the weak-bond stress (or deviatoric stress) and tangent of the generations g
    fn weak(&self, g: &[Generation], f: &Mat3, pt: &Point, tangent: bool) -> (Mat3, Tens4) {
        let bond_s = |fr: &Mat3| match (&self.vol, self.bond.uncoupled()) {
            (Some(_), Some(u)) => u.dev_stress(fr, pt),
            _ => self.bond.stress(fr, pt),
        };
        let bond_c = |fr: &Mat3| match (&self.vol, self.bond.uncoupled()) {
            (Some(_), Some(u)) => u.dev_tangent(fr, pt),
            _ => self.bond.tangent(fr, pt),
        };
        let mut s = [[0.0; 3]; 3];
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        if g.is_empty() {
            s = bond_s(f);
            if tangent {
                c = bond_c(f);
            }
            return (s, c);
        }
        for ig in 0..g.len() {
            let mut w = self.breaking(g, ig, pt.t) * g[ig].wv;
            let fr = if ig > 0 {
                w /= g[ig - 1].jv;
                mul(f, &inverse_sym(&g[ig - 1].uv))
            } else {
                *f
            };
            let sb = bond_s(&fr);
            for i in 0..3 {
                for j in 0..3 {
                    s[i][j] += sb[i][j] * w;
                }
            }
            if tangent {
                let cb = bond_c(&fr);
                for (x, y) in c
                    .iter_mut()
                    .flatten()
                    .flatten()
                    .flatten()
                    .zip(cb.iter().flatten().flatten().flatten())
                {
                    *x += y * w;
                }
            }
        }
        (s, c)
    }

    fn strong_s(&self, f: &Mat3, pt: &Point) -> Mat3 {
        match (&self.vol, self.base.uncoupled()) {
            (Some(_), Some(u)) => u.dev_stress(f, pt),
            _ => self.base.stress(f, pt),
        }
    }

    fn strong_c(&self, f: &Mat3, pt: &Point) -> Tens4 {
        match (&self.vol, self.base.uncoupled()) {
            (Some(_), Some(u)) => u.dev_tangent(f, pt),
            _ => self.base.tangent(f, pt),
        }
    }

    /// whether the weak bonds carry no stress: the coupled form at time 0
    fn no_weak(&self, pt: &Point) -> bool {
        self.vol.is_none() && pt.t == 0.0
    }

    fn total(&self, f: &Mat3, pt: &Point, tangent: bool) -> (Mat3, Tens4) {
        let mut s = self.strong_s(f, pt);
        let mut c = if tangent {
            self.strong_c(f, pt)
        } else {
            [[[[0.0; 3]; 3]; 3]; 3]
        };
        if self.no_weak(pt) && !tangent {
            return (s, c);
        }
        let d = 1.0 - self.base.damage_fraction(f, pt);
        let (sw, cw) = match self.state(pt) {
            Some(st) => self.weak(&st.cur, f, pt, tangent),
            None => self.weak(&[], f, pt, tangent),
        };
        if !self.no_weak(pt) {
            for i in 0..3 {
                for j in 0..3 {
                    s[i][j] += sw[i][j] * d;
                }
            }
        }
        if tangent {
            for (x, y) in c
                .iter_mut()
                .flatten()
                .flatten()
                .flatten()
                .zip(cw.iter().flatten().flatten().flatten())
            {
                *x += y * d;
            }
        }
        (s, c)
    }
}

impl Uncoupled for ReactiveViscoelastic {
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        self.total(f, pt, false).0
    }
    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        self.total(f, pt, true).1
    }
    fn uj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.uj(j))
    }
    fn ujj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.ujj(j))
    }
}

impl ElasticMaterial for ReactiveViscoelastic {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        match self.vol {
            Some(_) => crate::material::uncoupled_stress(self, f, pt),
            None => self.total(f, pt, false).0,
        }
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        match self.vol {
            Some(_) => crate::material::uncoupled_tangent(self, f, pt),
            None => self.total(f, pt, true).1,
        }
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        self.vol.map(|_| self as &dyn Uncoupled)
    }
    fn local_cs(&self, x0: &[[f64; 3]]) -> Mat3 {
        self.base.local_cs(x0)
    }
    fn history(&self) -> bool {
        self.base.history()
    }
    fn criterion(&self, f: &Mat3, pt: &Point) -> f64 {
        self.base.criterion(f, pt)
    }
    fn has_state(&self) -> bool {
        true
    }
    fn init_state(&self, n: usize) {
        let _ = self
            .states
            .set((0..n).map(|_| Mutex::new(PointState::default())).collect());
        self.base.init_state(n);
        self.bond.init_state(n);
    }
    /// UpdateSpecializedMaterialPoints
    fn update_state(&self, f: &Mat3, pt: &Point) {
        self.base.update_state(f, pt);
        self.bond.update_state(f, pt);
        let t = pt.t;
        let uv = right_stretch(f);
        let jv = det3(f);
        let Some(mut st) = self.state(pt) else {
            return;
        };
        let g = &mut st.cur;
        match g.last() {
            Some(last) if last.v == t => {
                let last = g.len() - 1;
                g[last].uv = uv;
                g[last].jv = jv;
                g[last].f = self.reforming(g, t);
            }
            Some(last) if last.v > t => {}
            _ => {
                if self.new_generation(g, f, t) {
                    g.push(Generation {
                        v: t,
                        uv,
                        jv,
                        f: 1.0,
                        wv: 1.0,
                    });
                    let n = g.len() - 1;
                    g[n].f = self.reforming(g, t);
                    self.cull(g, t);
                }
            }
        }
    }
    fn commit_state(&self) {
        if let Some(st) = self.states.get() {
            let mut nmax = 0;
            for p in st {
                let mut p = p.lock().unwrap();
                p.old = p.cur.clone();
                nmax = nmax.max(p.cur.len());
            }
            self.nmax.fetch_max(nmax, Ordering::Relaxed);
        }
        self.base.commit_state();
        self.bond.commit_state();
    }
    fn rollback_state(&self) {
        if let Some(st) = self.states.get() {
            for p in st {
                let mut p = p.lock().unwrap();
                p.cur = p.old.clone();
            }
        }
        self.base.rollback_state();
        self.bond.rollback_state();
    }
}

/// "reactive viscoelastic" and "uncoupled reactive viscoelastic"
pub(crate) fn from_tree(
    t: &Node,
    kind: &str,
    sub: &SubFactory,
) -> Result<Box<dyn ElasticMaterial>, String> {
    let uncoupled = kind == "uncoupled reactive viscoelastic";
    let prop = |n: &str| t.child(n).ok_or_else(|| format!("{kind}: missing <{n}>"));
    let base = sub(prop("elastic")?)?;
    let bond = sub(prop("bond")?)?;
    for (n, m) in [("elastic", &base), ("bond", &bond)] {
        if m.uncoupled().is_some() != uncoupled {
            return Err(if uncoupled {
                format!("{kind}: the {n} material must be uncoupled")
            } else {
                format!("{kind}: the {n} material should not be of type uncoupled")
            });
        }
        if m.has_state() || m.point_vector() || m.is_fiber() {
            return Err(format!(
                "{kind}: this {n} material is not supported in reactive viscoelasticity yet"
            ));
        }
    }
    if bond.history() {
        return Err(format!("{kind}: a damage bond material is not supported"));
    }
    if t.child("recruitment").is_some() {
        return Err(format!("{kind}: <recruitment> is not supported yet"));
    }
    let relax = Relaxation::from_tree(prop("relaxation")?)?;
    let opt = |n: &str, d: f64| t.child(n).and_then(|c| c.value()).unwrap_or(d);
    let wmin = opt("wmin", 0.0);
    if !(0.0..=1.0).contains(&wmin) {
        return Err(format!("{kind}: wmin = {wmin} must be in [0, 1]"));
    }
    let btype = opt("kinetics", 1.0);
    if btype != 1.0 && btype != 2.0 {
        return Err(format!("{kind}: kinetics = {btype} must be 1 or 2"));
    }
    let ttype = opt("trigger", 0.0);
    if ttype != 0.0 && ttype != 1.0 && ttype != 2.0 {
        return Err(format!("{kind}: trigger = {ttype} must be 0, 1 or 2"));
    }
    let emin = opt("emin", 0.0);
    if emin < 0.0 {
        return Err(format!("{kind}: emin = {emin} must be >= 0"));
    }
    let vol = if uncoupled {
        Some(Volumetric::from_tree(t, kind)?)
    } else {
        None
    };
    Ok(Box::new(ReactiveViscoelastic::new(
        base,
        bond,
        relax,
        btype as u8,
        ttype as u8,
        emin,
        wmin,
        vol,
    )))
}
