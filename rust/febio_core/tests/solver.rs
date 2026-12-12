//! Static solver tests (ROADMAP 4.1a); FEBio comparisons: rust/bench/core/scheck.py.
use febio_core::model::ElemType;
use febio_core::read_str;
use febio_core::solver::{Control, StaticSolver};

mod common;
use common::cube;

/// homogeneous uniaxial stress: the lateral stretch solves the neo-Hookean
/// sigma_xx = 0 for a compressible neo-Hookean (FEBio's form)
#[test]
fn uniaxial_stretch_is_homogeneous() {
    let lam = 1.3;
    let m = read_str(&cube(
        lam,
        "<dtol>1e-10</dtol><etol>1e-14</etol><rtol>1e-14</rtol>",
    ))
    .unwrap();
    let mut s = StaticSolver::new(&m, 1).unwrap();
    s.solve().unwrap();
    assert_eq!(s.steps.len(), 4);
    // memory breakdown (ROADMAP 6.7): every large buffer is accounted for
    let mem: std::collections::HashMap<String, usize> = s.memory().into_iter().collect();
    for k in [
        "pattern",
        "element positions",
        "elements",
        "lin: matrix",
        "lin: symbolic",
        "lin: factor",
    ] {
        assert!(mem[k] > 0, "{k}");
    }
    // lateral stretch from sigma_xx = 0: mu (b_xx - 1) + lambda ln J = 0, b_xx = l^2, J = lam l^2
    let (e, v) = (1.0f64, 0.3f64);
    let (mu, la) = (e / (2.0 * (1.0 + v)), e * v / ((1.0 + v) * (1.0 - 2.0 * v)));
    let mut l = 1.0f64;
    for _ in 0..50 {
        let f = mu * (l * l - 1.0) + la * (lam * l * l).ln();
        let df = 2.0 * mu * l + 2.0 * la / l;
        l -= f / df;
    }
    for (k, x) in m.nodes.iter().enumerate() {
        let u = s.u[k];
        assert!((u[0] - (l - 1.0) * x[0]).abs() < 1e-9, "{u:?} at {x:?}");
        assert!((u[1] - (l - 1.0) * x[1]).abs() < 1e-9);
        assert!((u[2] - (lam - 1.0) * x[2]).abs() < 1e-9, "{u:?} at {x:?}");
    }
}

#[test]
fn controls_and_determinism() {
    let txt = cube(
        1.2,
        "<symmetric_stiffness>non-symmetric</symmetric_stiffness>",
    );
    let m = read_str(&txt).unwrap();
    let c = Control::from_model(&m).unwrap();
    assert!(!c.symmetric && c.max_ups == 10 && c.time_steps == 4 && c.stepper.is_none());
    let run = |n| {
        let mut s = StaticSolver::new(&m, n).unwrap();
        s.solve().unwrap();
        (
            s.u.clone(),
            s.steps.iter().map(|x| x.iterations).collect::<Vec<_>>(),
        )
    };
    // bitwise equal for every thread count and run (the LU task graph once ran a
    // supernode twice now and then, at 4 threads about one factorization in 40)
    let a = run(1);
    for n in [2, 3, 4, 8] {
        for _ in 0..10 {
            let b = run(n);
            assert_eq!(a.1, b.1);
            assert!(a
                .0
                .iter()
                .flatten()
                .zip(b.0.iter().flatten())
                .all(|(x, y)| x.to_bits() == y.to_bits()));
        }
    }
    // unsupported controls are refused
    let bad = read_str(&txt.replace(
        "<analysis>STATIC</analysis>",
        "<analysis>DYNAMIC</analysis>",
    ))
    .unwrap();
    assert!(Control::from_model(&bad).is_err());
}

/// element types the core cannot integrate are refused, deformable or rigid,
/// never skipped (the Python "auto" engine then falls back to febio4)
#[test]
fn unsupported_element_types_are_refused() {
    let txt = cube(1.1, "");
    assert!(txt.contains("<Elements type=\"hex8\""));
    let mut m = read_str(&txt).unwrap();
    for kind in [ElemType::Hex20, ElemType::Penta6, ElemType::Quad4] {
        m.blocks[0].kind = kind.clone();
        let e = StaticSolver::new(&m, 1).err().expect("must be refused");
        assert!(e.contains(&format!("element type {kind:?}")), "{e}");
    }
}
