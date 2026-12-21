//! Elastic damage (ROADMAP 4.4d): FEBio's `elastic damage` (FEDamageMaterial) and
//! `uncoupled elastic damage` (FEDamageMaterialUC) with their damage CDFs and criteria,
//! and the `fiber-pow-linear` fibers they are used with in FEBio's test suite.
//!
//! The damage D = Dmax F(Es) scales the base material's stress and tangent by 1 - D, with
//! Es = max(Etrial, Emax): Etrial is the criterion at the current state and Emax the
//! largest value of the criterion at the converged end of the previous steps
//! (FEDamageMaterialPoint::Update at each step's start), kept per integration point by the
//! solver in [`Point::hist`]. Like FEBio, the tangent leaves out the derivative of D.
use crate::element::{det3, Mat3};
use crate::material::{
    dev, fiber_dir, right_cauchy_green, unit3, ElasticMaterial, FiberDir, Point, Tens4, Uncoupled,
    Volumetric, I3,
};
use crate::model::Node;

type SubFactory = dyn Fn(&Node) -> Result<Box<dyn ElasticMaterial>, String>;

extern "C" {
    /// the C library's complementary error function (as FEBio's `erfc`)
    fn erfc(x: f64) -> f64;
}

fn c_erfc(x: f64) -> f64 {
    // SAFETY: erfc is a pure function of a double in the C math library, which the Rust
    // standard library links on every supported platform
    unsafe { erfc(x) }
}

/// FEBio's `eigen_decomposition` (FECore/eig3.cpp: the JAMA symmetric Householder
/// reduction and QL algorithm for 3 x 3 matrices); eigenvalues in ascending order, as
/// mat3ds::eigen2 returns them
pub fn eigen_sym(a: &Mat3) -> [f64; 3] {
    eigen_sym_vectors(a).0
}

/// [`eigen_sym`] with the unit eigenvectors (`v[i]` belongs to `d[i]`), as mat3ds::eigen2
/// returns them
#[allow(clippy::needless_range_loop)]
pub fn eigen_sym_vectors(a: &Mat3) -> ([f64; 3], [[f64; 3]; 3]) {
    const N: usize = 3;
    let mut v = *a;
    let mut d = [0.0; N];
    let mut e = [0.0; N];
    // tred2
    d[..N].copy_from_slice(&v[N - 1][..N]);
    for i in (1..N).rev() {
        let mut scale = 0.0;
        let mut h = 0.0;
        for k in 0..i {
            scale += d[k].abs();
        }
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[i - 1][j];
                v[i][j] = 0.0;
                v[j][i] = 0.0;
            }
        } else {
            for k in 0..i {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            let mut f = d[i - 1];
            let mut g = h.sqrt();
            if f > 0.0 {
                g = -g;
            }
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for j in 0..i {
                e[j] = 0.0;
            }
            for j in 0..i {
                f = d[j];
                v[j][i] = f;
                g = e[j] + v[j][j] * f;
                for k in j + 1..i {
                    g += v[k][j] * d[k];
                    e[k] += v[k][j] * f;
                }
                e[j] = g;
            }
            f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            for j in 0..i {
                f = d[j];
                g = e[j];
                for k in j..i {
                    v[k][j] -= f * e[k] + g * d[k];
                }
                d[j] = v[i - 1][j];
                v[i][j] = 0.0;
            }
        }
        d[i] = h;
    }
    for i in 0..N - 1 {
        v[N - 1][i] = v[i][i];
        v[i][i] = 1.0;
        let h = d[i + 1];
        if h != 0.0 {
            for k in 0..=i {
                d[k] = v[k][i + 1] / h;
            }
            for j in 0..=i {
                let mut g = 0.0;
                for k in 0..=i {
                    g += v[k][i + 1] * v[k][j];
                }
                for k in 0..=i {
                    v[k][j] -= g * d[k];
                }
            }
        }
        for k in 0..=i {
            v[k][i + 1] = 0.0;
        }
    }
    for j in 0..N {
        d[j] = v[N - 1][j];
        v[N - 1][j] = 0.0;
    }
    v[N - 1][N - 1] = 1.0;
    e[0] = 0.0;
    // tql2
    for i in 1..N {
        e[i - 1] = e[i];
    }
    e[N - 1] = 0.0;
    let mut f = 0.0;
    let mut tst1: f64 = 0.0;
    let eps = 2f64.powi(-52);
    for l in 0..N {
        tst1 = tst1.max(d[l].abs() + e[l].abs());
        let mut m = l;
        while m < N {
            if e[m].abs() <= eps * tst1 {
                break;
            }
            m += 1;
        }
        if m > l {
            loop {
                let mut g = d[l];
                let mut p = (d[l + 1] - g) / (2.0 * e[l]);
                let mut r = (p * p + 1.0).sqrt();
                if p < 0.0 {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let mut h = g - d[l];
                for x in d.iter_mut().skip(l + 2) {
                    *x -= h;
                }
                f += h;
                p = d[m];
                let mut c = 1.0;
                let mut c2 = c;
                let mut c3 = c;
                let el1 = e[l + 1];
                let mut s = 0.0;
                let mut s2 = 0.0;
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = (p * p + e[i] * e[i]).sqrt();
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    for row in v.iter_mut() {
                        h = row[i + 1];
                        row[i + 1] = s * row[i] + c * h;
                        row[i] = c * row[i] - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if e[l].abs() <= eps * tst1 {
                    break;
                }
            }
        }
        d[l] += f;
        e[l] = 0.0;
    }
    // sort ascending
    for i in 0..N - 1 {
        let mut k = i;
        let mut p = d[i];
        for (j, &dj) in d.iter().enumerate().skip(i + 1) {
            if dj < p {
                k = j;
                p = dj;
            }
        }
        if k != i {
            d[k] = d[i];
            d[i] = p;
            for row in v.iter_mut() {
                row.swap(i, k);
            }
        }
    }
    let r = [
        [v[0][0], v[1][0], v[2][0]],
        [v[0][1], v[1][1], v[2][1]],
        [v[0][2], v[1][2], v[2][2]],
    ];
    (d, r)
}

/// FEBio "fiber-pow-linear" (FEElasticFiberPowLinear: FEFiberPowLinear on a fiber
/// generator) and "fiber-pow-linear-uncoupled" (FEUncoupledFiberPowLinear:
/// FEFiberPowLinearUC): a toe region of power beta up to the stretch lam0, linear (modulus
/// E) beyond
#[derive(Clone, Debug)]
pub struct FiberPowLinear {
    pub e: f64,
    pub lam0: f64,
    pub beta: f64,
    pub tension_only: bool,
    pub dir: FiberDir,
    /// the volumetric energy of the uncoupled form (None: the coupled form)
    pub vol: Option<Volumetric>,
}

impl FiberPowLinear {
    /// (I0, ksi, b)
    fn coefs(&self) -> (f64, f64, f64) {
        let (e, beta) = (self.e, self.beta);
        let i0 = self.lam0 * self.lam0;
        let ksi = e / 4.0 / (beta - 1.0) * i0.powf(-3.0 / 2.0) * (i0 - 1.0).powf(2.0 - beta);
        let b = ksi * (i0 - 1.0).powf(beta - 1.0) + e / 2.0 / i0.sqrt();
        (i0, ksi, b)
    }

    /// the reference fiber Q a (FEElasticFiberMaterial::FiberVector)
    fn n0(&self, pt: &Point) -> [f64; 3] {
        let d = unit3(self.dir.eval(pt));
        let q = &pt.q;
        let mut n = [0.0; 3];
        for (r, x) in n.iter_mut().enumerate() {
            *x = q[r][0] * d[0] + q[r][1] * d[1] + q[r][2] * d[2];
        }
        n
    }

    /// (F used for the fiber, In, J): F and C, or their isochoric parts
    fn kin(&self, f: &Mat3, n0: &[f64; 3]) -> (Mat3, f64, f64) {
        let j = det3(f);
        let mut c = right_cauchy_green(f);
        let mut fu = *f;
        if self.vol.is_some() {
            let jm13 = j.powf(-1.0 / 3.0);
            let jm23 = j.powf(-2.0 / 3.0);
            for r in 0..3 {
                for s in 0..3 {
                    fu[r][s] = f[r][s] * jm13;
                    c[r][s] *= jm23;
                }
            }
        }
        let mut cn = [0.0; 3];
        for (r, x) in cn.iter_mut().enumerate() {
            *x = c[r][0] * n0[0] + c[r][1] * n0[1] + c[r][2] * n0[2];
        }
        let i_n = n0[0] * cn[0] + n0[1] * cn[1] + n0[2] * cn[2];
        (fu, i_n, j)
    }

    fn active(&self, i_n: f64) -> bool {
        !(self.tension_only || self.vol.is_some()) || i_n - 1.0 >= 0.0
    }

    /// N = nt ⊗ nt with nt = F n0 / sqrt(In)
    fn dyad_n(fu: &Mat3, n0: &[f64; 3], i_n: f64) -> Mat3 {
        let sq = i_n.sqrt();
        let mut nt = [0.0; 3];
        for (r, x) in nt.iter_mut().enumerate() {
            *x = (fu[r][0] * n0[0] + fu[r][1] * n0[1] + fu[r][2] * n0[2]) / sq;
        }
        let mut m = [[0.0; 3]; 3];
        for r in 0..3 {
            for s in 0..3 {
                m[r][s] = nt[r] * nt[s];
            }
        }
        m
    }

    fn sn(&self, i_n: f64) -> f64 {
        let (i0, ksi, b) = self.coefs();
        if i_n < i0 {
            2.0 * i_n * ksi * (i_n - 1.0).powf(self.beta - 1.0)
        } else {
            2.0 * b * i_n - self.e * i_n.sqrt()
        }
    }

    fn cn(&self, i_n: f64) -> f64 {
        let (i0, ksi, _) = self.coefs();
        if i_n < i0 {
            4.0 * i_n * i_n * ksi * (self.beta - 1.0) * (i_n - 1.0).powf(self.beta - 2.0)
        } else {
            self.e * i_n.sqrt()
        }
    }

    /// the fiber stress N sn / J (not deviatoric)
    fn fiber_stress(&self, f: &Mat3, pt: &Point) -> Option<(Mat3, Mat3, f64, f64)> {
        let n0 = self.n0(pt);
        let (fu, i_n, j) = self.kin(f, &n0);
        if !self.active(i_n) {
            return None;
        }
        let n = Self::dyad_n(&fu, &n0, i_n);
        let sj = self.sn(i_n) / j;
        let mut s = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                s[r][c] = n[r][c] * sj;
            }
        }
        Some((s, n, i_n, j))
    }

    /// strain energy density (FiberStrainEnergyDensity / DevFiberStrainEnergyDensity)
    pub fn sed(&self, f: &Mat3, pt: &Point) -> f64 {
        let n0 = self.n0(pt);
        let (_, i_n, _) = self.kin(f, &n0);
        if !self.active(i_n) {
            return 0.0;
        }
        let (i0, ksi, b) = self.coefs();
        let beta = self.beta;
        if i_n < i0 {
            ksi / beta * (i_n - 1.0).powf(beta)
        } else {
            b * (i_n - i0) - self.e * (i_n.sqrt() - i0.sqrt()) + ksi / beta * (i0 - 1.0).powf(beta)
        }
    }

    /// N ⊗ N cn / J
    fn nxn(n: &Mat3, cj: f64) -> Tens4 {
        let mut c = [[[[0.0; 3]; 3]; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        c[i][j][k][l] = n[i][j] * n[k][l] * cj;
                    }
                }
            }
        }
        c
    }
}

impl Uncoupled for FiberPowLinear {
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        self.fiber_stress(f, pt)
            .map_or([[0.0; 3]; 3], |(s, _, _, _)| dev(&s))
    }

    /// FEFiberPowLinearUC::DevFiberTangent
    #[allow(clippy::needless_range_loop)]
    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let Some((s, n, i_n, j)) = self.fiber_stress(f, pt) else {
            return [[[[0.0; 3]; 3]; 3]; 3];
        };
        let mut c = Self::nxn(&n, self.cn(i_n) / j);
        let trs = s[0][0] + s[1][1] + s[2][2];
        let mut ci = [[0.0; 3]; 3];
        let mut tr = 0.0;
        for i in 0..3 {
            for jj in 0..3 {
                ci[i][jj] = c[i][jj][0][0] + c[i][jj][1][1] + c[i][jj][2][2];
            }
            tr += ci[i][i];
        }
        let c0 = c;
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let ixi = I3[i][jj] * I3[k][l];
                        let i4 = 0.5 * (I3[i][k] * I3[jj][l] + I3[i][l] * I3[jj][k]);
                        let is = I3[i][jj] * s[k][l] + s[i][jj] * I3[k][l];
                        let dd = ci[i][jj] * I3[k][l] + I3[i][jj] * ci[k][l];
                        c[i][jj][k][l] = c0[i][jj][k][l]
                            + (((i4 + ixi / 3.0) * trs - is) * (2.0 / 3.0)
                                - (dd - ixi * (tr / 3.0)) / 3.0);
                    }
                }
            }
        }
        c
    }

    fn uj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.uj(j))
    }
    fn ujj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.ujj(j))
    }
}

impl ElasticMaterial for FiberPowLinear {
    fn is_fiber(&self) -> bool {
        true
    }
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        if self.vol.is_some() {
            return crate::material::uncoupled_stress(self, f, pt);
        }
        self.fiber_stress(f, pt)
            .map_or([[0.0; 3]; 3], |(s, _, _, _)| s)
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        if self.vol.is_some() {
            return crate::material::uncoupled_tangent(self, f, pt);
        }
        let n0 = self.n0(pt);
        let (fu, i_n, j) = self.kin(f, &n0);
        if !self.active(i_n) {
            return [[[[0.0; 3]; 3]; 3]; 3];
        }
        let n = Self::dyad_n(&fu, &n0, i_n);
        Self::nxn(&n, self.cn(i_n) / j)
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        self.vol.as_ref().map(|_| self as &dyn Uncoupled)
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
    fn element_fibers(&self) -> bool {
        matches!(self.dir, FiberDir::Map)
    }
    fn sed(&self, f: &Mat3, pt: &Point) -> Option<f64> {
        Some(FiberPowLinear::sed(self, f, pt))
    }
}

/// a damage CDF (FEDamageCDF)
#[derive(Clone, Copy, Debug)]
pub enum Cdf {
    Simo { a: f64, b: f64 },
    LogNormal { mu: f64, sigma: f64 },
    Weibull { alpha: f64, mu: f64, ploc: f64 },
    Step { mu: f64 },
    Quintic { mumin: f64, mumax: f64 },
}

impl Cdf {
    pub fn cdf(&self, x: f64) -> f64 {
        match *self {
            Cdf::Simo { a, b } => {
                if a == 0.0 {
                    return 0.0;
                }
                if x >= 0.0 {
                    if x > 1e-12 {
                        1.0 - b - (1.0 - b) * (1.0 - (-x / a).exp()) * a / x
                    } else {
                        0.5 * (1.0 - b) / a * x
                    }
                } else {
                    0.0
                }
            }
            Cdf::LogNormal { mu, sigma } => {
                if x >= 0.0 {
                    0.5 * c_erfc(-(x / mu).ln() / sigma / 2f64.sqrt())
                } else {
                    0.0
                }
            }
            Cdf::Weibull { alpha, mu, ploc } => {
                if x > ploc {
                    1.0 - (-((x - ploc) / mu).powf(alpha)).exp()
                } else {
                    0.0
                }
            }
            Cdf::Step { mu } => {
                if x > mu {
                    1.0
                } else {
                    0.0
                }
            }
            Cdf::Quintic { mumin, mumax } => {
                if x <= mumin {
                    0.0
                } else if x >= mumax {
                    1.0
                } else {
                    let y = (x - mumin) / (mumax - mumin);
                    y.powi(3) * (10.0 - 15.0 * y + 6.0 * y * y)
                }
            }
        }
    }
}

/// a damage criterion (FEDamageCriterion)
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Criterion {
    /// sqrt(2 W)
    Simo,
    /// W
    StrainEnergy,
    /// W / density
    SpecificStrainEnergy,
    VonMises,
    MaxShearStress,
    MaxNormalStress,
    MaxNormalLagrangeStrain,
    OctahedralShearStrain,
}

/// FEBio "elastic damage" and "uncoupled elastic damage"
pub struct Damage {
    pub base: Box<dyn ElasticMaterial>,
    pub cdf: Cdf,
    pub dmax: f64,
    pub crit: Criterion,
    /// the base material's density (specific strain energy)
    pub density: f64,
    /// the uncoupled form's volumetric energy
    pub vol: Option<Volumetric>,
}

fn sq(x: f64) -> f64 {
    x * x
}

impl Damage {
    /// the criterion at deformation gradient f (Etrial)
    pub fn criterion(&self, f: &Mat3, pt: &Point) -> f64 {
        let stress = || self.base.stress(f, pt);
        let sed = || self.base.sed(f, pt).expect("strain energy");
        match self.crit {
            Criterion::Simo => {
                let w = sed().max(0.0);
                (2.0 * w).sqrt()
            }
            Criterion::StrainEnergy => sed(),
            Criterion::SpecificStrainEnergy => sed() / self.density,
            Criterion::VonMises => {
                let s = stress();
                ((sq(s[0][0] - s[1][1])
                    + sq(s[1][1] - s[2][2])
                    + sq(s[2][2] - s[0][0])
                    + 6.0 * (sq(s[0][1]) + sq(s[1][2]) + sq(s[0][2])))
                    / 2.0)
                    .sqrt()
            }
            Criterion::MaxShearStress => {
                let p = eigen_sym(&stress());
                (p[2] - p[0]) / 2.0
            }
            Criterion::MaxNormalStress => eigen_sym(&stress())[2],
            Criterion::MaxNormalLagrangeStrain => {
                let p = eigen_sym(&lagrange_strain(f));
                p[0].max(p[1]).max(p[2])
            }
            Criterion::OctahedralShearStrain => {
                let de = dev(&lagrange_strain(f));
                let mut dd = 0.0;
                for r in de.iter() {
                    for x in r {
                        dd += x * x;
                    }
                }
                (dd * (2.0 / 3.0)).sqrt()
            }
        }
    }

    /// D = Dmax F(max(Etrial, Emax))
    fn damage(&self, f: &Mat3, pt: &Point) -> f64 {
        let es = self.criterion(f, pt).max(pt.hist);
        self.cdf.cdf(es) * self.dmax
    }
}

/// E = (C - I) / 2 (FEElasticMaterialPoint::Strain)
fn lagrange_strain(f: &Mat3) -> Mat3 {
    let mut e = right_cauchy_green(f);
    for (i, r) in e.iter_mut().enumerate() {
        r[i] -= 1.0;
        for x in r.iter_mut() {
            *x *= 0.5;
        }
    }
    e
}

fn scale2(mut s: Mat3, a: f64) -> Mat3 {
    for x in s.iter_mut().flatten() {
        *x *= a;
    }
    s
}

fn scale4(mut c: Tens4, a: f64) -> Tens4 {
    for x in c.iter_mut().flatten().flatten().flatten() {
        *x *= a;
    }
    c
}

impl Uncoupled for Damage {
    fn dev_stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        let d = self.damage(f, pt);
        let um = self.base.uncoupled().expect("uncoupled base");
        scale2(um.dev_stress(f, pt), 1.0 - d)
    }
    fn dev_tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        let d = self.damage(f, pt);
        let um = self.base.uncoupled().expect("uncoupled base");
        scale4(um.dev_tangent(f, pt), 1.0 - d)
    }
    fn uj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.uj(j))
    }
    fn ujj(&self, j: f64) -> f64 {
        self.vol.map_or(0.0, |v| v.ujj(j))
    }
}

impl ElasticMaterial for Damage {
    fn stress(&self, f: &Mat3, pt: &Point) -> Mat3 {
        if self.vol.is_some() {
            return crate::material::uncoupled_stress(self, f, pt);
        }
        let d = self.damage(f, pt);
        scale2(self.base.stress(f, pt), 1.0 - d)
    }
    fn tangent(&self, f: &Mat3, pt: &Point) -> Tens4 {
        if self.vol.is_some() {
            return crate::material::uncoupled_tangent(self, f, pt);
        }
        let d = self.damage(f, pt);
        scale4(self.base.tangent(f, pt), 1.0 - d)
    }
    fn uncoupled(&self) -> Option<&dyn Uncoupled> {
        self.vol.as_ref().map(|_| self as &dyn Uncoupled)
    }
    fn local_cs(&self, x0: &[[f64; 3]]) -> Mat3 {
        self.base.local_cs(x0)
    }
    fn element_fibers(&self) -> bool {
        self.base.element_fibers()
    }
    fn local_fiber(&self, x0: &[[f64; 3]]) -> Option<[f64; 3]> {
        self.base.local_fiber(x0)
    }
    fn point_vector(&self) -> bool {
        self.base.point_vector()
    }
    fn local_nodes(&self) -> usize {
        self.base.local_nodes()
    }
    fn history(&self) -> bool {
        true
    }
    fn criterion(&self, f: &Mat3, pt: &Point) -> f64 {
        Damage::criterion(self, f, pt)
    }
    fn damage_fraction(&self, f: &Mat3, pt: &Point) -> f64 {
        Damage::damage(self, f, pt)
    }
}

fn param(t: &Node, n: &str, d: f64) -> f64 {
    t.child(n).and_then(|c| c.value()).unwrap_or(d)
}

/// the damage materials and fibers of this module, by `.feb` type
pub(crate) fn from_tree(
    t: &Node,
    kind: &str,
    sub: &SubFactory,
) -> Option<Result<Box<dyn ElasticMaterial>, String>> {
    Some(match kind {
        "fiber-pow-linear" | "fiber-pow-linear-uncoupled" => fiber_pow_linear(t, kind),
        "elastic damage" | "uncoupled elastic damage" => damage(t, kind, sub),
        _ => return None,
    })
}

fn fiber_pow_linear(t: &Node, kind: &str) -> Result<Box<dyn ElasticMaterial>, String> {
    if t.child("mat_axis").is_some() {
        return Err(format!("{kind}: mat_axis is not supported yet"));
    }
    let uc = kind == "fiber-pow-linear-uncoupled";
    let (e, lam0, beta) = (
        param(t, "E", 0.0),
        param(t, "lam0", 1.0),
        param(t, "beta", 2.0),
    );
    if e <= 0.0 || lam0 <= 1.0 || beta < 2.0 {
        return Err(format!("{kind}: needs E > 0, lam0 > 1 and beta >= 2"));
    }
    let tension_only = param(t, "tension_only", 1.0) != 0.0;
    if uc && t.child("tension_only").is_some() {
        return Err(format!("{kind}: invalid tag <tension_only>"));
    }
    let dir = fiber_dir(
        t.child("fiber")
            .ok_or_else(|| format!("{kind}: missing <fiber>"))?,
    )?;
    Ok(Box::new(FiberPowLinear {
        e,
        lam0,
        beta,
        tension_only,
        dir,
        vol: if uc {
            Some(Volumetric::from_tree(t, kind)?)
        } else {
            None
        },
    }))
}

fn damage(t: &Node, kind: &str, sub: &SubFactory) -> Result<Box<dyn ElasticMaterial>, String> {
    let uc = kind == "uncoupled elastic damage";
    let el = t
        .child("elastic")
        .ok_or_else(|| format!("{kind}: missing <elastic>"))?;
    let base = sub(el)?;
    if uc != base.uncoupled().is_some() {
        return Err(format!(
            "{kind}: the elastic material must {}be uncoupled",
            if uc { "" } else { "not " }
        ));
    }
    if base.history() {
        return Err(format!("{kind}: nested damage is not supported"));
    }
    let dm = t
        .child("damage")
        .ok_or_else(|| format!("{kind}: missing <damage>"))?;
    let dmax = param(dm, "Dmax", 1.0);
    if !(0.0..=1.0).contains(&dmax) {
        return Err(format!("{kind}: Dmax = {dmax} must be in [0, 1]"));
    }
    let cdf = match dm.attr("type") {
        Some("CDF Simo") => Cdf::Simo {
            a: param(dm, "a", 0.0),
            b: param(dm, "b", 0.0),
        },
        Some("CDF log-normal") => Cdf::LogNormal {
            mu: param(dm, "mu", 1.0),
            sigma: param(dm, "sigma", 1.0),
        },
        Some("CDF Weibull") => Cdf::Weibull {
            alpha: param(dm, "alpha", 1.0),
            mu: param(dm, "mu", 1.0),
            ploc: param(dm, "ploc", 0.0),
        },
        Some("CDF step") => Cdf::Step {
            mu: param(dm, "mu", 1.0),
        },
        Some("CDF quintic") => Cdf::Quintic {
            mumin: param(dm, "mumin", 0.0),
            mumax: param(dm, "mumax", 1.0),
        },
        o => return Err(format!("{kind}: damage type {o:?} is not supported yet")),
    };
    let crit = match t.child("criterion").and_then(|c| c.attr("type")) {
        Some("DC Simo") => Criterion::Simo,
        Some("DC strain energy density") => Criterion::StrainEnergy,
        Some("DC specific strain energy") => Criterion::SpecificStrainEnergy,
        Some("DC von Mises stress") => Criterion::VonMises,
        Some("DC max shear stress") => Criterion::MaxShearStress,
        Some("DC max normal stress") => Criterion::MaxNormalStress,
        Some("DC max normal Lagrange strain") => Criterion::MaxNormalLagrangeStrain,
        Some("DC octahedral shear strain") => Criterion::OctahedralShearStrain,
        o => return Err(format!("{kind}: criterion type {o:?} is not supported yet")),
    };
    let needs_sed = matches!(
        crit,
        Criterion::Simo | Criterion::StrainEnergy | Criterion::SpecificStrainEnergy
    );
    if needs_sed && base.sed(&I3, &Point::global()).is_none() {
        return Err(format!(
            "{kind}: an energy criterion needs the strain energy of the elastic material, not available for '{}' yet",
            el.attr("type").unwrap_or("")
        ));
    }
    Ok(Box::new(Damage {
        base,
        cdf,
        dmax,
        crit,
        density: param(el, "density", 1.0),
        vol: if uc {
            Some(Volumetric::from_tree(t, kind)?)
        } else {
            None
        },
    }))
}
