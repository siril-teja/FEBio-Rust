//! Material tests (ROADMAP 4.4): stress-free reference state, small-strain limit, and the
//! tangent against a finite-difference Truesdell rate of the Kirchhoff stress.
use febio_core::damage::{eigen_sym, Cdf, Criterion, Damage, FiberPowLinear};
use febio_core::element::{det3, Mat3};
use febio_core::material::{
    mat3d_ad, quat_round_trip, vector_axes, ElasticMaterial, FiberDir, FiberExpPow, HolmesMow,
    LocalAxes, MatAxis, Mixture, MooneyRivlin, NeoHookean, OrthoElastic, Point, TransIso,
    TransIsoMatrix, UncoupledMixture, Volumetric,
};
use febio_core::ogden::{Ogden, OgdenUnconstrained, Terms};

fn ortho() -> OrthoElastic {
    // Finley et al. cortical bone
    OrthoElastic::new(
        8000.0, 8000.0, 12000.0, 2857.0, 3677.0, 4444.0, 0.4, 0.3, 0.35,
    )
    .unwrap()
}

fn fiber(phi_deg: f64) -> FiberExpPow {
    let ph = phi_deg.to_radians();
    FiberExpPow {
        alpha: 65.0,
        beta: 2.0,
        ksi: 0.296,
        mu: 0.0,
        lam0: 1.0,
        dir: FiberDir::Fixed([ph.sin(), 0.0, ph.cos()]),
    }
}

/// Mooney-Rivlin with the given volumetric pressure model
fn mr(model: u8) -> MooneyRivlin {
    MooneyRivlin {
        c1: 0.3,
        c2: 0.05,
        vol: Volumetric { k: 20.0, model },
    }
}

/// a Finley annulus lamella: Holmes-Mow + two +-45 degree fiber-exp-pow families
fn annulus() -> Mixture {
    Mixture {
        axes: Some(MatAxis::Local(LocalAxes { n: [1, 2, 4] })),
        parts: vec![
            Box::new(HolmesMow {
                e: 1.0,
                v: 0.4,
                beta: 3.4,
            }),
            Box::new(fiber(45.0)),
            Box::new(fiber(135.0)),
        ],
    }
}

/// trans-iso Mooney-Rivlin / Veronda-Westmann, fiber stretched by the test deformation;
/// lam1 below that stretch exercises the linear branch
fn ti(vw: bool, lam1: f64, dir: FiberDir) -> TransIso {
    TransIso {
        matrix: if vw {
            TransIsoMatrix::VerondaWestmann { c1: 0.4, c2: 0.6 }
        } else {
            TransIsoMatrix::MooneyRivlin { c1: 0.3, c2: 0.05 }
        },
        c3: 0.2,
        c4: 8.0,
        c5: 3.0,
        lam1,
        dir,
        vol: Volumetric { k: 20.0, model: 0 },
    }
}

/// fiber-pow-linear with toe stretch lam0, coupled or uncoupled (k = 20)
fn fpl(uc: bool, lam0: f64) -> FiberPowLinear {
    FiberPowLinear {
        e: 3.0,
        lam0,
        beta: 2.5,
        tension_only: true,
        dir: FiberDir::Fixed([0.2, 0.1, 1.0]),
        vol: uc.then_some(Volumetric { k: 20.0, model: 0 }),
    }
}

fn mats() -> Vec<(&'static str, Box<dyn ElasticMaterial>)> {
    vec![
        (
            "TI Mooney-Rivlin",
            Box::new(ti(false, 1.5, FiberDir::Fixed([0.0, 0.0, 1.0]))),
        ),
        (
            "TI Mooney-Rivlin linear",
            Box::new(ti(false, 1.02, FiberDir::Fixed([0.0, 0.0, 1.0]))),
        ),
        (
            "TI Veronda-Westmann",
            Box::new(ti(true, 1.5, FiberDir::Fixed([0.0, 0.0, 1.0]))),
        ),
        (
            "Veronda-Westmann (isotropic: no fiber)",
            Box::new(TransIso {
                c3: 0.0,
                c4: 0.0,
                c5: 0.0,
                ..ti(true, 1.0, FiberDir::Fixed([1.0, 0.0, 0.0]))
            }),
        ),
        (
            "TI Veronda-Westmann element fiber",
            Box::new(ti(true, 1.5, FiberDir::Map)),
        ),
        (
            "uncoupled fiber-exp-linear",
            Box::new(TransIso {
                matrix: TransIsoMatrix::None,
                ..ti(false, 1.5, FiberDir::Fixed([0.3, 0.2, 1.0]))
            }),
        ),
        (
            "uncoupled mixture",
            Box::new(UncoupledMixture {
                axes: Some(MatAxis::Vector(vector_axes(
                    [1.0, 0.5, 0.2],
                    [0.0, 1.0, 0.0],
                ))),
                parts: vec![
                    Box::new(mr(0)),
                    Box::new(TransIso {
                        matrix: TransIsoMatrix::None,
                        ..ti(false, 1.02, FiberDir::Fixed([0.0, 0.0, 1.0]))
                    }),
                ],
                vol: Volumetric { k: 20.0, model: 0 },
            }),
        ),
        ("fiber-pow-linear toe", Box::new(fpl(false, 1.5))),
        ("fiber-pow-linear linear", Box::new(fpl(false, 1.01))),
        ("fiber-pow-linear-uncoupled toe", Box::new(fpl(true, 1.5))),
        (
            "fiber-pow-linear-uncoupled linear",
            Box::new(fpl(true, 1.01)),
        ),
        (
            // a step CDF already passed: constant damage 0.4, so the secant tangent is exact
            "elastic damage (saturated)",
            Box::new(Damage {
                base: Box::new(fpl(false, 1.5)),
                cdf: Cdf::Step { mu: 1e-3 },
                dmax: 0.4,
                crit: Criterion::MaxNormalLagrangeStrain,
                density: 1.0,
                vol: None,
            }),
        ),
        (
            "uncoupled elastic damage (saturated)",
            Box::new(Damage {
                base: Box::new(fpl(true, 1.01)),
                cdf: Cdf::Step { mu: 1e-3 },
                dmax: 0.4,
                crit: Criterion::MaxNormalLagrangeStrain,
                density: 1.0,
                vol: Some(Volumetric { k: 20.0, model: 0 }),
            }),
        ),
        ("neo-Hookean", Box::new(NeoHookean { e: 3.4, v: 0.45 })),
        ("orthotropic", Box::new(ortho())),
        (
            "Holmes-Mow",
            Box::new(HolmesMow {
                e: 1.0,
                v: 0.4,
                beta: 3.4,
            }),
        ),
        (
            "fiber-exp-pow (shear mu)",
            Box::new(FiberExpPow {
                mu: 0.2,
                ..fiber(30.0)
            }),
        ),
        ("annulus mixture", Box::new(annulus())),
        ("Ogden", Box::new(ogden())),
        ("Ogden unconstrained", Box::new(ogden_u())),
        ("Mooney-Rivlin", Box::new(mr(0))),
        ("Mooney-Rivlin NIKE3D", Box::new(mr(1))),
        ("Mooney-Rivlin Abaqus", Box::new(mr(2))),
        ("Mooney-Rivlin GOH", Box::new(mr(3))),
        (
            "cylindrical fiber",
            Box::new(FiberExpPow {
                dir: FiberDir::Cylindrical {
                    center: [0.2, 0.1, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    vector: [0.0, 1.0, 1.0],
                },
                ..fiber(0.0)
            }),
        ),
    ]
}

fn ogden_terms() -> Terms {
    Terms {
        c: [0.7, -0.2, 0.05, 0.0, 0.0, 0.0],
        m: [2.5, -1.5, 6.0, 1.0, 1.0, 1.0],
    }
}

fn ogden() -> Ogden {
    Ogden {
        terms: ogden_terms(),
        vol: Volumetric { k: 30.0, model: 0 },
    }
}

fn ogden_u() -> OgdenUnconstrained {
    OgdenUnconstrained {
        terms: ogden_terms(),
        cp: 25.0,
    }
}

/// a material point with a rotated local coordinate system
fn qrot() -> Point {
    let (c, s) = (0.6f64, 0.8f64);
    Point {
        q: [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
        r0: [1.5, -0.5, 2.0],
        a: [0.3, 0.2, 0.9],
        hist: 0.0,
        id: 0,
        t: 0.0,
    }
}

const I3: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn mul(a: &Mat3, b: &Mat3) -> Mat3 {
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

#[test]
fn stress_free_reference() {
    for (n, m) in mats() {
        let s = m.stress(&I3, &qrot());
        assert!(s.iter().flatten().all(|v| v.abs() < 1e-12), "{n}");
    }
}

#[test]
fn small_strain_limit() {
    let eps = 1e-7;
    let h: Mat3 = [[0.3, 0.1, -0.2], [0.1, -0.5, 0.25], [-0.2, 0.25, 0.4]]; // symmetric
    let mut f = I3;
    for i in 0..3 {
        for j in 0..3 {
            f[i][j] += eps * h[i][j];
        }
    }
    // neo-Hookean: sigma = lambda tr(e) I + 2 mu e
    let (e, v) = (3.4, 0.45);
    let lam = v * e / ((1.0 + v) * (1.0 - 2.0 * v));
    let mu = 0.5 * e / (1.0 + v);
    let s = NeoHookean { e, v }.stress(&f, &Point::global());
    let tr = h[0][0] + h[1][1] + h[2][2];
    for i in 0..3 {
        for j in 0..3 {
            let lin = eps * (lam * tr * I3[i][j] + 2.0 * mu * h[i][j]);
            assert!(
                (s[i][j] - lin).abs() < 1e-6 * eps * mu,
                "neo-Hookean {i}{j}"
            );
        }
    }
    // orthotropic in the global axes: e = C^-1 sigma with the engineering constants
    let s = ortho().stress(&f, &Point::global());
    let (e1, e2, e3, g12, g23, g31, v12, v23, v31) = (
        8000.0, 8000.0, 12000.0, 2857.0, 3677.0, 4444.0, 0.4, 0.3, 0.35,
    );
    let ex = s[0][0] / e1 - v12 / e1 * s[1][1] - v31 / e3 * s[2][2];
    let ey = -v12 / e1 * s[0][0] + s[1][1] / e2 - v23 / e2 * s[2][2];
    let ez = -v31 / e3 * s[0][0] - v23 / e2 * s[1][1] + s[2][2] / e3;
    let tol = 1e-6 * eps;
    assert!(
        (ex - eps * h[0][0]).abs() < tol
            && (ey - eps * h[1][1]).abs() < tol
            && (ez - eps * h[2][2]).abs() < tol
    );
    assert!((s[0][1] - 2.0 * g12 * eps * h[0][1]).abs() < 1e-6 * eps * g12);
    assert!((s[1][2] - 2.0 * g23 * eps * h[1][2]).abs() < 1e-6 * eps * g23);
    assert!((s[0][2] - 2.0 * g31 * eps * h[0][2]).abs() < 1e-6 * eps * g31);
    // Mooney-Rivlin: mu = 2 (c1 + c2), bulk modulus k for every pressure model
    for model in 0..4 {
        let m = mr(model);
        let (mu, k) = (2.0 * (m.c1 + m.c2), m.vol.k);
        let s = m.stress(&f, &Point::global());
        for i in 0..3 {
            for j in 0..3 {
                let dev = h[i][j] - tr / 3.0 * I3[i][j];
                let lin = eps * (k * tr * I3[i][j] + 2.0 * mu * dev);
                assert!(
                    (s[i][j] - lin).abs() < 1e-6 * eps * k,
                    "Mooney-Rivlin model {model} {i}{j}"
                );
            }
        }
    }
}

/// J c : d = d(tau)/dt - l tau - tau l^T with l = d (symmetric), tau = J sigma.
#[test]
fn tangent_matches_truesdell_rate() {
    let f0: Mat3 = [[1.08, 0.12, -0.05], [0.03, 0.93, 0.07], [-0.06, 0.04, 1.11]];
    let d: Mat3 = [[0.2, 0.05, -0.1], [0.05, -0.3, 0.15], [-0.1, 0.15, 0.25]];
    let h = 1e-6;
    for (n, m) in mats() {
        let tau = |eps: f64| {
            let mut g = I3;
            for i in 0..3 {
                for j in 0..3 {
                    g[i][j] += eps * d[i][j];
                }
            }
            let f = mul(&g, &f0);
            let s = m.stress(&f, &qrot());
            let jj = det3(&f);
            s.map(|r| r.map(|x| x * jj))
        };
        let (tp, tm, t0) = (tau(h), tau(-h), tau(0.0));
        let c = m.tangent(&f0, &qrot());
        let j0 = det3(&f0);
        let mut worst: f64 = 0.0;
        let scale = t0
            .iter()
            .flatten()
            .fold(0.0f64, |a, b| a.max(b.abs()))
            .max(1.0);
        for i in 0..3 {
            for k in 0..3 {
                let rate = (tp[i][k] - tm[i][k]) / (2.0 * h);
                let mut lt = 0.0;
                for r in 0..3 {
                    lt += d[i][r] * t0[r][k] + t0[i][r] * d[k][r];
                }
                let mut cd = 0.0;
                for p in 0..3 {
                    for q in 0..3 {
                        cd += c[i][k][p][q] * d[p][q];
                    }
                }
                worst = worst.max((rate - lt - j0 * cd).abs() / scale);
            }
        }
        assert!(worst < 1e-6, "{n}: tangent mismatch {worst:e}");
    }
}

#[test]
fn fibers_carry_tension_only() {
    let m = fiber(90.0); // along local x
    let q = Point::global();
    let mut f = I3;
    f[0][0] = 1.05; // stretch along the fiber
    assert!(m.stress(&f, &q)[0][0] > 0.0);
    f[0][0] = 0.95; // compression: no fiber stress
    assert!(m.stress(&f, &q).iter().flatten().all(|v| *v == 0.0));
}

#[test]
fn local_axes_follow_the_element() {
    // FEBio FEMat3dLocalElementMap with nodes 1,2,4 of a unit hex rotated about z
    let (c, s) = (0.6f64, 0.8f64);
    let r = |p: [f64; 3]| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
    let x0: Vec<[f64; 3]> = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]]
        .iter()
        .map(|p| r(*p))
        .collect();
    let q = LocalAxes { n: [1, 2, 4] }.eval(&x0);
    let expect = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    for i in 0..3 {
        for j in 0..3 {
            assert!((q[i][j] - expect[i][j]).abs() < 1e-14);
        }
    }
}

#[test]
fn cylindrical_fiber_is_circumferential_and_tilted() {
    // FECylindricalVectorGenerator: vector (0,1,1) at a point on the +x side of a z axis
    // gives a unit vector in the y-z plane (tangential + axial), at 45 degrees
    let d = FiberDir::Cylindrical {
        center: [0.0; 3],
        axis: [0.0, 0.0, 1.0],
        vector: [0.0, 1.0, 1.0],
    };
    let v = d.eval(&Point {
        r0: [2.0, 0.0, 5.0],
        ..Point::global()
    });
    let s = 0.5f64.sqrt();
    assert!(
        (v[0]).abs() < 1e-12 && (v[1] - s).abs() < 1e-12 && (v[2] - s).abs() < 1e-12,
        "{v:?}"
    );
    // on the +y side the tangential part points along -x
    let v = d.eval(&Point {
        r0: [0.0, 3.0, -1.0],
        ..Point::global()
    });
    assert!(
        (v[0] + s).abs() < 1e-12 && v[1].abs() < 1e-12 && (v[2] - s).abs() < 1e-12,
        "{v:?}"
    );
}

#[allow(clippy::needless_range_loop)]
fn is_rotation(q: &Mat3) {
    let qtq = mul(&transpose(q), q);
    for i in 0..3 {
        for j in 0..3 {
            let e = if i == j { 1.0 } else { 0.0 };
            assert!((qtq[i][j] - e).abs() < 1e-14, "{q:?}");
        }
    }
    assert!((det3(q) - 1.0).abs() < 1e-14);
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

#[test]
fn material_axes_from_vectors() {
    // FEMat3dVectorMap: e1 along a, e2 in the a-d plane, both orthonormalized
    let q = vector_axes([2.0, 0.0, 0.0], [1.0, 3.0, 0.0]);
    is_rotation(&q);
    assert_eq!([q[0][0], q[1][0], q[2][0]], [1.0, 0.0, 0.0]);
    assert_eq!([q[0][1], q[1][1], q[2][1]], [0.0, 1.0, 0.0]);
    // d (anti)parallel to a falls back to (1,0,0), then (0,1,0)
    let q = vector_axes([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    is_rotation(&q);
    assert_eq!([q[0][1], q[1][1], q[2][1]], [0.0, 1.0, 0.0]);
    // mat3d(a, d) of ElementData mat_axis
    let q = mat3d_ad([0.3, 0.4, 0.5], [-0.2, 0.9, 0.1]);
    is_rotation(&q);
}

#[test]
fn quaternion_round_trip_keeps_the_rotation() {
    // both branches of quatd(mat3d): trace >= the diagonal, and a 180-degree-like rotation
    for (a, d) in [
        ([0.3, 0.4, 0.5], [-0.2, 0.9, 0.1]),
        ([-1.0, 0.01, 0.0], [0.0, -1.0, 0.02]),
        ([0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
    ] {
        let q = mat3d_ad(a, d);
        let r = quat_round_trip(&q);
        for i in 0..3 {
            for j in 0..3 {
                assert!((r[i][j] - q[i][j]).abs() < 1e-14, "{q:?} {r:?}");
            }
        }
    }
}

#[test]
fn spherical_and_local_fibers() {
    // FESphericalVectorGenerator with vector e1: the radial direction from the center
    let d = FiberDir::Spherical {
        center: [1.0, 1.0, 1.0],
        vector: [1.0, 0.0, 0.0],
    };
    let v = d.eval(&Point {
        r0: [1.0, 4.0, 5.0],
        ..Point::global()
    });
    assert!((v[0]).abs() < 1e-15 && (v[1] - 0.6).abs() < 1e-15 && (v[2] - 0.8).abs() < 1e-15);
    // FELocalVectorGenerator: from element node 1 to node 3
    let x0 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    assert_eq!(FiberDir::Local([1, 3]).local(&x0), Some([0.6, 0.8, 0.0]));
    assert_eq!(FiberDir::Fixed([1.0, 0.0, 0.0]).local(&x0), None);
}

#[test]
fn damage_eigenvalues_and_cdfs() {
    // FEBio's eigen_decomposition: ascending eigenvalues of a symmetric matrix
    let a = [[2.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 5.0]];
    let l = eigen_sym(&a);
    for (x, y) in l.iter().zip([1.0, 3.0, 5.0]) {
        assert!((x - y).abs() < 1e-14, "{l:?}");
    }
    let l = eigen_sym(&[[0.0; 3]; 3]);
    assert_eq!(l, [0.0; 3]);
    // CDFs: 0 at 0, increasing, bounded by 1
    for c in [
        Cdf::Simo { a: 0.03, b: 0.0 },
        Cdf::LogNormal {
            mu: 0.3,
            sigma: 0.1,
        },
        Cdf::Weibull {
            alpha: 5.0,
            mu: 0.3,
            ploc: 0.0,
        },
        Cdf::Step { mu: 0.3 },
        Cdf::Quintic {
            mumin: 0.1,
            mumax: 0.5,
        },
    ] {
        assert_eq!(c.cdf(0.0), 0.0, "{c:?}");
        let mut prev = 0.0;
        for i in 1..100 {
            let v = c.cdf(i as f64 * 0.01);
            assert!(v >= prev && v <= 1.0, "{c:?}");
            prev = v;
        }
        assert!(prev > 0.95, "{c:?} {prev}");
    }
    // log-normal median at mu
    let c = Cdf::LogNormal {
        mu: 0.3,
        sigma: 0.1,
    };
    assert!((c.cdf(0.3) - 0.5).abs() < 1e-15);
}

#[test]
fn damage_uses_the_history() {
    // D = Dmax F(max(Etrial, Emax)): a larger history gives more damage, never less
    let m = Damage {
        base: Box::new(fpl(false, 1.5)),
        cdf: Cdf::Simo { a: 0.05, b: 0.0 },
        dmax: 1.0,
        crit: Criterion::MaxNormalLagrangeStrain,
        density: 1.0,
        vol: None,
    };
    let f = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.1]];
    let p0 = Point::global();
    let p1 = Point {
        hist: 0.5,
        id: 0,
        t: 0.0,
        ..Point::global()
    };
    let (s0, s1) = (m.stress(&f, &p0), m.stress(&f, &p1));
    let sb = m.base.stress(&f, &p0);
    assert!(sb[2][2] > 0.0);
    assert!(s1[2][2] < s0[2][2] && s0[2][2] < sb[2][2]);
    // E_zz = (1.1^2 - 1) / 2 = 0.105 is the criterion
    assert!((m.criterion(&f, &p0) - 0.105).abs() < 1e-15);
}

/// Ogden with (c, m) = (4 c1, 2) and (4 c2, -2) is Mooney-Rivlin (c1, c2); its tangent and
/// the unconstrained one's match the Truesdell rate where two principal stretches are equal
#[test]
fn ogden_special_cases() {
    let f0: Mat3 = [[1.08, 0.12, -0.05], [0.03, 0.93, 0.07], [-0.06, 0.04, 1.11]];
    let m = mr(0);
    let og = Ogden {
        terms: Terms {
            c: [4.0 * m.c1, 4.0 * m.c2, 0.0, 0.0, 0.0, 0.0],
            m: [2.0, -2.0, 1.0, 1.0, 1.0, 1.0],
        },
        vol: m.vol,
    };
    let (s1, s2) = (
        m.stress(&f0, &Point::global()),
        og.stress(&f0, &Point::global()),
    );
    let (c1, c2) = (
        m.tangent(&f0, &Point::global()),
        og.tangent(&f0, &Point::global()),
    );
    for i in 0..3 {
        for j in 0..3 {
            assert!((s1[i][j] - s2[i][j]).abs() < 1e-12, "stress {i}{j}");
            for k in 0..3 {
                for l in 0..3 {
                    assert!((c1[i][j][k][l] - c2[i][j][k][l]).abs() < 1e-11);
                }
            }
        }
    }
    // uniaxial stretch: two equal principal stretches (FEBio's equal-eigenvalue branch)
    let fu: Mat3 = [[1.2, 0.0, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 0.95]];
    let d: Mat3 = [[0.2, 0.05, -0.1], [0.05, -0.3, 0.15], [-0.1, 0.15, 0.25]];
    let h = 1e-6;
    let mats: Vec<(&str, Box<dyn ElasticMaterial>)> = vec![
        ("Ogden", Box::new(ogden())),
        ("Ogden unconstrained", Box::new(ogden_u())),
    ];
    for (n, m) in mats {
        let tau = |eps: f64| {
            let mut g = I3;
            for i in 0..3 {
                for j in 0..3 {
                    g[i][j] += eps * d[i][j];
                }
            }
            let f = mul(&g, &fu);
            let s = m.stress(&f, &Point::global());
            let jj = det3(&f);
            s.map(|r| r.map(|x| x * jj))
        };
        let (tp, tm, t0) = (tau(h), tau(-h), tau(0.0));
        let c = m.tangent(&fu, &Point::global());
        let j0 = det3(&fu);
        let mut worst: f64 = 0.0;
        for i in 0..3 {
            for k in 0..3 {
                let rate = (tp[i][k] - tm[i][k]) / (2.0 * h);
                let mut lt = 0.0;
                for r in 0..3 {
                    lt += d[i][r] * t0[r][k] + t0[i][r] * d[k][r];
                }
                let mut cd = 0.0;
                for p in 0..3 {
                    for q in 0..3 {
                        cd += c[i][k][p][q] * d[p][q];
                    }
                }
                worst = worst.max((rate - lt - j0 * cd).abs());
            }
        }
        assert!(worst < 1e-6, "{n}: tangent mismatch {worst:e}");
    }
}

/// FEBio's special functions for the bond relaxations (Ei, upper incomplete gamma, K1)
#[test]
fn rve_special_functions() {
    use febio_core::rve::{bessel_k1, expint_ei, gamma_inc_q};
    assert!((expint_ei(-0.5) + 0.5597735947761608).abs() < 1e-14);
    assert!((expint_ei(2.0) - 4.954_234_356_001_89).abs() < 1e-13);
    assert!((gamma_inc_q(0.5, 1.3) - 0.1894110031620849).abs() < 1e-14);
    assert!((gamma_inc_q(2.5, 0.7) - 1.2287269648652963).abs() < 1e-13);
    assert!((gamma_inc_q(2.5, 5.0) - 0.10001325131715741).abs() < 1e-14);
    // Abramowitz & Stegun polynomial approximations (relative error ~1e-7)
    assert!((bessel_k1(0.5) / 1.656441120 - 1.0).abs() < 1e-6);
    assert!((bessel_k1(3.0) / 0.04015643113 - 1.0).abs() < 1e-6);
}

/// relaxation functions are 1 at t = 0 and decay
#[test]
fn rve_relaxations() {
    use febio_core::rve::Relaxation;
    let rs = [
        Relaxation::Exponential { tau: 0.2 },
        Relaxation::ExpDistortion {
            tau0: 0.2,
            tau1: 0.5,
            alpha: 2.0,
        },
        Relaxation::Fung {
            tau1: 0.01,
            tau2: 1.0,
        },
        Relaxation::Power {
            tau: 0.2,
            beta: 0.5,
        },
        Relaxation::Malkin {
            tau1: 0.01,
            tau2: 1.0,
            beta: 1.0,
        },
        Relaxation::Malkin {
            tau1: 0.01,
            tau2: 1.0,
            beta: 2.5,
        },
        Relaxation::CSexp { tau: 0.2 },
        Relaxation::Prony {
            t: [0.1, 1.0, 1.0, 1.0, 1.0, 1.0],
            g: [0.4, 0.6, 0.0, 0.0, 0.0, 0.0],
            sg: 1.0,
        },
    ];
    let f: Mat3 = [[1.2, 0.0, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 0.95]];
    for r in &rs {
        assert!((r.g(&f, 0.0) - 1.0).abs() < 1e-6, "{r:?} at 0");
        let (a, b, c) = (r.g(&f, 0.01), r.g(&f, 0.1), r.g(&f, 2.0));
        assert!(1.0 >= a && a > b && b > c && c >= 0.0, "{r:?}: {a} {b} {c}");
    }
    assert!((rs[0].g(&f, 0.1) - (-0.5f64).exp()).abs() < 1e-15);
}

/// stress relaxation at one point: under a held stretch the weak bonds relax as
/// exp(-(t - t1)/tau) (no new generation forms); a failed step's generation is undone
#[test]
fn rve_stress_relaxation() {
    use febio_core::rve::{ReactiveViscoelastic, Relaxation};
    let tau = 0.2;
    let m = ReactiveViscoelastic::new(
        Box::new(NeoHookean { e: 1.0, v: 0.3 }),
        Box::new(NeoHookean { e: 2.0, v: 0.3 }),
        Relaxation::Exponential { tau },
        1,
        0,
        0.0,
        0.0,
        None,
    );
    m.init_state(1);
    let f: Mat3 = [[1.1, 0.0, 0.0], [0.0, 0.97, 0.0], [0.0, 0.0, 0.97]];
    let sb = NeoHookean { e: 1.0, v: 0.3 }.stress(&f, &Point::global());
    let sw = NeoHookean { e: 2.0, v: 0.3 }.stress(&f, &Point::global());
    let at = |t: f64| Point {
        t,
        ..Point::global()
    };
    // step 1 (t = 0.1): the stretch is applied, one generation forms
    m.update_state(&f, &at(0.1));
    m.commit_state();
    assert_eq!(m.generations(0), 1);
    for t in [0.2, 0.3, 0.5] {
        m.rollback_state();
        m.update_state(&f, &at(t));
        m.commit_state();
        assert_eq!(m.generations(0), 1, "no generation under a held stretch");
        let s = m.stress(&f, &at(t));
        let g = (-(t - 0.1) / tau).exp();
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (s[i][j] - sb[i][j] - g * sw[i][j]).abs() < 1e-12,
                    "t={t} {i}{j}"
                );
            }
        }
    }
    // a changed stretch forms a generation; rolling back the step removes it
    let f2: Mat3 = [[1.2, 0.0, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 0.95]];
    m.rollback_state();
    m.update_state(&f2, &at(0.6));
    assert_eq!(m.generations(0), 2);
    m.rollback_state();
    assert_eq!(m.generations(0), 1);
    // at time 0 the weak bonds carry no stress
    let s0 = m.stress(&f, &Point::global());
    assert!((s0[0][0] - sb[0][0]).abs() < 1e-15);
}
