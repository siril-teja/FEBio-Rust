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
    for kind in [ElemType::Hex20, ElemType::Pyra5, ElemType::Quad4] {
        m.blocks[0].kind = kind.clone();
        let e = StaticSolver::new(&m, 1).err().expect("must be refused");
        assert!(e.contains(&format!("element type {kind:?}")), "{e}");
    }
}

/// FEBio inputs the core does not model are refused, never silently ignored (OPEN_ITEMS V5:
/// three test-suite models once ran to normal termination with such inputs dropped)
#[test]
fn ignored_inputs_are_refused() {
    let txt = cube(1.1, "");
    let refused = |t: String, what: &str| {
        let m = read_str(&t).unwrap();
        let e = StaticSolver::new(&m, 1).err().expect("must be refused");
        assert!(e.contains(what), "{e}");
    };
    refused(
        txt.replace(
            "<MeshDomains>",
            "<MeshAdaptor><mesh_adaptor type=\"erosion\"/></MeshAdaptor><MeshDomains>",
        ),
        "<MeshAdaptor>",
    );
    refused(
        txt.replace(
            "<MeshDomains>",
            "<MeshData><ElementData/></MeshData><MeshDomains>",
        ),
        "<MeshData>",
    );
    refused(
        txt.replace(
            "<SolidDomain name=\"b\" mat=\"m\"/>",
            "<SolidDomain name=\"b\" mat=\"m\" type=\"ut4-solid\"/>",
        ),
        "ut4-solid",
    );
    refused(
        txt.replace("<E>1</E>", "<E lc=\"1\">1</E>"),
        "<material><E lc>",
    );
}

#[test]
fn febio4_conveniences() {
    // dtforce and the "preferred" matrix format (symmetric: nothing asks otherwise)
    let txt = cube(1.1, "<symmetric_stiffness>preferred</symmetric_stiffness>")
        .replace(
            "<solver type=\"solid\">",
            "<time_stepper><dtmin>0.01</dtmin><dtmax>0.25</dtmax><dtforce>1</dtforce></time_stepper><solver type=\"solid\">",
        );
    let m = read_str(&txt).unwrap();
    let c = Control::from_model(&m).unwrap();
    assert!(c.symmetric_preferred && c.stepper.as_ref().unwrap().dtforce);
    let mut s = StaticSolver::new(&m, 1).unwrap();
    assert!(s.ctrl.symmetric);
    s.solve().unwrap();
    assert_eq!(s.steps.len(), 4);
    assert!(s.solution_norm() > 0.0);
}

/// FEBio's Broyden quasi-Newton update (FECore/FEBroydenStrategy.cpp): the controls parse in
/// both FEBio forms, and with tight tolerances every quasi-Newton variant (BFGS, Broyden,
/// short or non-cycling buffers) reaches the same equilibrium. Iteration-by-iteration
/// agreement with FEBio is checked on the test-suite models (CHANGELOG 3.9.0).
#[test]
fn broyden_matches_bfgs_equilibrium() {
    use febio_core::solver::QnMethod;
    const QN: &str = "<qn_method type=\"BFGS\"><max_ups>10</max_ups></qn_method>";
    let tight = "<dtol>1e-10</dtol><etol>1e-14</etol><rtol>1e-14</rtol>";
    // the cube with its quasi-Newton element replaced by qn
    let model = |qn: &str| {
        let t = cube(1.3, tight);
        assert!(t.contains(QN));
        read_str(&t.replace(QN, qn)).unwrap()
    };
    let ctrl = |qn: &str| Control::from_model(&model(qn)).unwrap();
    assert_eq!(ctrl("").qn, None);
    assert_eq!(ctrl("<qnmethod>1</qnmethod>").qn, Some(QnMethod::Broyden));
    assert_eq!(
        ctrl("<qnmethod>BROYDEN</qnmethod>").qn,
        Some(QnMethod::Broyden)
    );
    assert_eq!(ctrl("<qnmethod>0</qnmethod>").qn, Some(QnMethod::Bfgs));
    let c = ctrl(
        "<qn_method type=\"Broyden\"><max_ups>5</max_ups><max_buffer_size>3</max_buffer_size>\
         <cycle_buffer>0</cycle_buffer></qn_method>",
    );
    assert!(c.qn == Some(QnMethod::Broyden) && c.max_ups == 5);
    assert!(c.max_buffer_size == 3 && !c.cycle_buffer);
    assert!(Control::from_model(&model("<qnmethod>JFNK</qnmethod>")).is_err());
    assert!(Control::from_model(&model("<qn_method type=\"JFNK\"/>")).is_err());

    let run = |qn: &str| {
        let m = model(qn);
        let mut s = StaticSolver::new(&m, 1).unwrap();
        s.solve().unwrap();
        let its: usize = s.steps.iter().map(|x| x.iterations).sum();
        (s.u.clone(), its)
    };
    let (a, _) = run(QN);
    for qn in [
        "<qnmethod>BROYDEN</qnmethod>",
        "<qnmethod>BROYDEN</qnmethod><symmetric_stiffness>0</symmetric_stiffness>",
        "<qn_method type=\"Broyden\"><max_ups>20</max_ups><max_buffer_size>2</max_buffer_size>\
         </qn_method>",
        "<qn_method type=\"Broyden\"><max_ups>20</max_ups><max_buffer_size>2</max_buffer_size>\
         <cycle_buffer>0</cycle_buffer></qn_method>",
        "<qn_method type=\"BFGS\"><max_ups>20</max_ups><max_buffer_size>2</max_buffer_size>\
         <cycle_buffer>0</cycle_buffer></qn_method>",
    ] {
        let (b, its) = run(qn);
        assert!(its > 0);
        for (x, y) in a.iter().flatten().zip(b.iter().flatten()) {
            assert!((x - y).abs() < 1e-9, "{qn}: {x} vs {y}");
        }
    }
}

/// a `<Step>` with one `<step>` is the whole analysis: the same results as the flat file
/// (its `<Control>` entries replace the model-level ones, its sections follow them)
#[test]
fn single_step_is_flattened() {
    let flat = cube(1.2, "");
    let control =
        flat[flat.find("<Control>").unwrap()..flat.find("</Control>").unwrap() + 10].to_string();
    let bc_start = flat.find("<bc name=\"d\"").unwrap();
    let bc_end = bc_start + flat[bc_start..].find("</bc>").unwrap() + 5;
    let bc = flat[bc_start..bc_end].to_string();
    let stepped = flat
        .replace(&control, "<Control><time_steps>2</time_steps></Control>")
        .replace(&bc, "")
        .replace(
            "<LoadData>",
            &format!(
                "<Step><step id=\"1\">{control}<Boundary>{bc}</Boundary></step></Step><LoadData>"
            ),
        );
    let solve = |txt: &str| {
        let m = read_str(txt).unwrap();
        assert!(m.section("Step").is_none());
        let mut s = StaticSolver::new(&m, 1).unwrap();
        assert_eq!(s.ctrl.time_steps, 4);
        s.solve().unwrap();
        s.u.clone()
    };
    let (a, b) = (solve(&flat), solve(&stepped));
    assert!(a
        .iter()
        .flatten()
        .zip(b.iter().flatten())
        .all(|(x, y)| x.to_bits() == y.to_bits()));
    // several steps stay refused
    let two = stepped.replace("</step></Step>", "</step><step id=\"2\"></step></Step>");
    let m = read_str(&two).unwrap();
    assert!(StaticSolver::new(&m, 1).err().unwrap().contains("<Step>"));
}

/// logSolve is applied, not ignored; arc-length continuation is refused
#[test]
fn log_solve_and_arc_length_controls() {
    let m = read_str(&cube(1.2, "<logSolve>1</logSolve>")).unwrap();
    assert!(Control::from_model(&m).unwrap().log_solve);
    let mut s = StaticSolver::new(&m, 1).unwrap();
    s.solve().unwrap();
    let m = read_str(&cube(1.2, "<arc_length>1</arc_length>")).unwrap();
    assert!(Control::from_model(&m).is_err());
    let m = read_str(&cube(1.2, "<arc_length>0</arc_length>")).unwrap();
    assert!(Control::from_model(&m).is_ok());
}
