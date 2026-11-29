//! Static solver tests (ROADMAP 4.1a); FEBio comparisons: rust/bench/core/scheck.py.
use febio_core::read_str;
use febio_core::solver::{Control, StaticSolver};

/// unit cube of 2x2x2 neo-Hookean hex8, symmetry planes fixed, top face pulled to stretch
/// `lam` along z
fn cube(lam: f64, extra_control: &str) -> String {
    let mut nodes = String::new();
    let id = |i: usize, j: usize, k: usize| 1 + i + 3 * (j + 3 * k);
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                nodes += &format!(
                    "<node id=\"{}\">{},{},{}</node>",
                    id(i, j, k),
                    i as f64 / 2.0,
                    j as f64 / 2.0,
                    k as f64 / 2.0
                );
            }
        }
    }
    let mut el = String::new();
    let mut e = 0;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                e += 1;
                el += &format!(
                    "<elem id=\"{e}\">{},{},{},{},{},{},{},{}</elem>",
                    id(i, j, k),
                    id(i + 1, j, k),
                    id(i + 1, j + 1, k),
                    id(i, j + 1, k),
                    id(i, j, k + 1),
                    id(i + 1, j, k + 1),
                    id(i + 1, j + 1, k + 1),
                    id(i, j + 1, k + 1)
                );
            }
        }
    }
    let set = |f: &dyn Fn(usize, usize, usize) -> bool| {
        let mut v = Vec::new();
        for k in 0..3 {
            for j in 0..3 {
                for i in 0..3 {
                    if f(i, j, k) {
                        v.push(id(i, j, k).to_string());
                    }
                }
            }
        }
        v.join(",")
    };
    format!(
        r#"<?xml version="1.0"?>
<febio_spec version="4.0"><Module type="solid"/>
<Control><analysis>STATIC</analysis><time_steps>4</time_steps><step_size>0.25</step_size>
<solver type="solid">{extra_control}<qn_method type="BFGS"><max_ups>10</max_ups></qn_method></solver></Control>
<Material><material id="1" name="m" type="neo-Hookean"><E>1</E><v>0.3</v></material></Material>
<Mesh><Nodes name="all">{nodes}</Nodes><Elements type="hex8" name="b">{el}</Elements>
<NodeSet name="x0">{}</NodeSet><NodeSet name="y0">{}</NodeSet><NodeSet name="z0">{}</NodeSet>
<NodeSet name="top">{}</NodeSet></Mesh>
<MeshDomains><SolidDomain name="b" mat="m"/></MeshDomains>
<Boundary>
<bc name="a" type="zero displacement" node_set="x0"><x_dof>1</x_dof><y_dof>0</y_dof><z_dof>0</z_dof></bc>
<bc name="b" type="zero displacement" node_set="y0"><x_dof>0</x_dof><y_dof>1</y_dof><z_dof>0</z_dof></bc>
<bc name="c" type="zero displacement" node_set="z0"><x_dof>0</x_dof><y_dof>0</y_dof><z_dof>1</z_dof></bc>
<bc name="d" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">{}</value><relative>0</relative></bc>
</Boundary>
<LoadData><load_controller id="1" type="loadcurve"><points><pt>0,0</pt><pt>1,1</pt></points></load_controller></LoadData>
</febio_spec>"#,
        set(&|i, _, _| i == 0),
        set(&|_, j, _| j == 0),
        set(&|_, _, k| k == 0),
        set(&|_, _, k| k == 2),
        lam - 1.0
    )
}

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
    let (a, b) = (run(1), run(3));
    assert_eq!(a.1, b.1);
    assert!(a
        .0
        .iter()
        .flatten()
        .zip(b.0.iter().flatten())
        .all(|(x, y)| x.to_bits() == y.to_bits()));
    // unsupported controls are refused
    let bad = read_str(&txt.replace(
        "<analysis>STATIC</analysis>",
        "<analysis>DYNAMIC</analysis>",
    ))
    .unwrap();
    assert!(Control::from_model(&bad).is_err());
}
