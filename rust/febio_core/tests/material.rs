//! Material tests (ROADMAP 4.4): stress-free reference state, small-strain limit, and the
//! tangent against a finite-difference Truesdell rate of the Kirchhoff stress.
use febio_core::element::{det3, Mat3};
use febio_core::material::{
    mat3d_ad, quat_round_trip, vector_axes, ElasticMaterial, FiberDir, FiberExpPow, HolmesMow,
    LocalAxes, MatAxis, Mixture, MooneyRivlin, NeoHookean, OrthoElastic, Point, TransIso,
    TransIsoMatrix, UncoupledMixture, Volumetric,
};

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

/// a material point with a rotated local coordinate system
fn qrot() -> Point {
    let (c, s) = (0.6f64, 0.8f64);
    Point {
        q: [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
        r0: [1.5, -0.5, 2.0],
        a: [0.3, 0.2, 0.9],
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
