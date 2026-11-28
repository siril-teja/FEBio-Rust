//! Tests for ROADMAP 4.6: load curves, springs, pressure loads and rigid bodies.
use febio_core::loadcurve::{Extend, Interp, LoadCurve, LoadCurves};
use febio_core::model::ElemType;
use febio_core::read_str;
use febio_core::rigid::{Quat, RigidSystem};
use febio_core::spring::{Measure, SpringMaterial, Springs};
use febio_core::surface::{pressure_forces, pressure_stiffness, FacetTraits, PressureLoad};

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}

#[test]
fn load_curves_interpolate_and_extend_like_febio() {
    let pts = vec![[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 6.0]];
    let lin = LoadCurve::new(Interp::Linear, Extend::Constant, pts.clone());
    assert_eq!(lin.value(0.5), 1.0);
    assert_eq!(lin.value(1.0), 2.0);
    assert_eq!(lin.value(3.5), 4.0);
    assert_eq!(lin.value(-1.0), 0.0);
    assert_eq!(lin.value(9.0), 6.0);
    let ext = LoadCurve::new(Interp::Linear, Extend::Extrapolate, pts.clone());
    assert_eq!(ext.value(-1.0), -2.0);
    assert_eq!(ext.value(5.0), 10.0);
    let step = LoadCurve::new(Interp::Step, Extend::Constant, pts.clone());
    assert_eq!(step.value(0.5), 2.0);
    assert_eq!(step.value(3.5), 6.0);
    let rep = LoadCurve::new(Interp::Linear, Extend::Repeat, pts.clone());
    assert!(close(rep.value(4.5), lin.value(0.5), 1e-15));
    let off = LoadCurve::new(Interp::Linear, Extend::RepeatOffset, pts.clone());
    assert!(close(off.value(4.5), lin.value(0.5) + 6.0, 1e-15));
    // smooth: three points -> the quadratic through them; four or more: blend of the
    // quadratics through neighbouring points, exact at the points
    let q = LoadCurve::new(
        Interp::Smooth,
        Extend::Constant,
        vec![[0.0, 0.0], [1.0, 1.0], [2.0, 4.0]],
    );
    assert!(close(q.value(1.5), 2.25, 1e-15));
    let sm = LoadCurve::new(
        Interp::Smooth,
        Extend::Constant,
        (0..6).map(|i| [i as f64, (i * i) as f64]).collect(),
    );
    for t in [0.3, 1.7, 2.5, 4.9] {
        assert!(close(sm.value(t), t * t, 1e-14), "{t}");
        assert!(close(sm.derive(t), 2.0 * t, 1e-6), "{t}");
    }
    // Finley's moment curve: smooth through (0,0), (1,0), (10,1)
    let m = LoadCurve::new(
        Interp::Smooth,
        Extend::Constant,
        vec![[0.0, 0.0], [1.0, 0.0], [10.0, 1.0]],
    );
    assert!(close(m.value(0.2), (0.2 - 1.0) * 0.2 / 90.0, 1e-15));
    assert_eq!(lin.scaled(0.5).value(3.5), 2.0);
}

#[test]
fn springs_force_and_stiffness() {
    let curve = LoadCurve::new(
        Interp::Smooth,
        Extend::Constant,
        (0..8)
            .map(|i| [0.1 * i as f64, (0.1 * i as f64).powi(2) * 50.0])
            .collect(),
    );
    let mats = [
        SpringMaterial::Linear { e: 3.0 },
        SpringMaterial::Nonlinear {
            curve,
            scale: 2.0,
            measure: Measure::Elongation,
        },
    ];
    let dx0 = [1.0, 0.5, -0.25];
    let dx = [1.1, 0.6, -0.2];
    for mat in &mats {
        // force along the current spring axis
        let f = mat.force(&dx0, &dx);
        let c = [
            f[1] * dx[2] - f[2] * dx[1],
            f[2] * dx[0] - f[0] * dx[2],
            f[0] * dx[1] - f[1] * dx[0],
        ];
        assert!(c.iter().all(|v| v.abs() < 1e-13));
        // stiffness = d(force)/d(dx), central differences
        let a = mat.stiffness(&dx0, &dx);
        let h = 1e-6;
        for j in 0..3 {
            let (mut p, mut m) = (dx, dx);
            p[j] += h;
            m[j] -= h;
            let (fp, fm) = (mat.force(&dx0, &p), mat.force(&dx0, &m));
            for i in 0..3 {
                let fd = (fp[i] - fm[i]) / (2.0 * h);
                assert!(close(a[i][j], fd, 1e-6), "{i}{j}: {} vs {fd}", a[i][j]);
            }
        }
    }
    let lin = &mats[0];
    let l0 = (1.0f64 + 0.25 + 0.0625).sqrt();
    let lt = (1.21f64 + 0.36 + 0.04).sqrt();
    let f = lin.force(&dx0, &dx);
    let fm = (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt();
    assert!(close(fm, 3.0 * (lt - l0), 1e-14));
}

/// a facet of each type in the plane z = 0.3, counterclockwise seen from +z
fn facets() -> Vec<(ElemType, Vec<[f64; 3]>)> {
    let z = 0.3;
    vec![
        (
            ElemType::Quad4,
            vec![[0.0, 0.0, z], [2.0, 0.0, z], [2.0, 1.0, z], [0.0, 1.0, z]],
        ),
        (
            ElemType::Tri3,
            vec![[0.0, 0.0, z], [2.0, 0.0, z], [0.0, 1.0, z]],
        ),
        (
            ElemType::Tri6,
            vec![
                [0.0, 0.0, z],
                [2.0, 0.0, z],
                [0.0, 1.0, z],
                [1.0, 0.0, z],
                [1.0, 0.5, z],
                [0.0, 0.5, z],
            ],
        ),
    ]
}

#[test]
fn pressure_resultant_is_pressure_times_area() {
    for (kind, x) in facets() {
        let tr = FacetTraits::new(&kind).unwrap();
        let area = tr.area(&x);
        let expect = if kind == ElemType::Quad4 { 2.0 } else { 1.0 };
        assert!(close(area, expect, 1e-14), "{kind:?}");
        let f = pressure_forces(&tr, &x, 2.5);
        let total: Vec<f64> = (0..3).map(|i| f.iter().map(|fa| fa[i]).sum()).collect();
        // positive pressure pushes against the facet normal (+z)
        assert!(total[0].abs() < 1e-14 && total[1].abs() < 1e-14);
        assert!(close(total[2], -2.5 * area, 1e-14), "{kind:?}");
    }
}

#[test]
fn pressure_stiffness_matches_finite_differences() {
    for (kind, mut x) in facets() {
        // a warped facet
        for (a, p) in x.iter_mut().enumerate() {
            p[2] += 0.1 * (a as f64 * 0.7).sin();
            p[0] += 0.05 * a as f64;
        }
        let tr = FacetTraits::new(&kind).unwrap();
        let p = 1.7;
        let k = pressure_stiffness(&tr, &x, p, false);
        let ks = pressure_stiffness(&tr, &x, p, true);
        let n = x.len();
        let h = 1e-6;
        for b in 0..n {
            for j in 0..3 {
                let (mut xp, mut xm) = (x.clone(), x.clone());
                xp[b][j] += h;
                xm[b][j] -= h;
                let (fp, fm) = (pressure_forces(&tr, &xp, p), pressure_forces(&tr, &xm, p));
                for a in 0..n {
                    for i in 0..3 {
                        let fd = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                        assert!(close(k[a][b][i][j], fd, 1e-7), "{kind:?} {a}{b}{i}{j}");
                    }
                }
            }
        }
        // FEBio's symmetric form is the symmetric part of K
        for a in 0..n {
            for b in 0..n {
                for i in 0..3 {
                    for j in 0..3 {
                        let sym = 0.5 * (k[a][b][i][j] + k[b][a][j][i]);
                        assert!(close(ks[a][b][i][j], sym, 1e-14));
                    }
                }
            }
        }
    }
}

const MODEL: &str = r#"<?xml version="1.0" encoding="ISO-8859-1"?>
<febio_spec version="2.5">
  <Module type="solid"/>
  <Control><time_steps>10</time_steps><step_size>0.1</step_size></Control>
  <Material>
    <material id="1" name="soft" type="neo-Hookean"><E>1</E><v>0.3</v></material>
    <material id="2" name="plate" type="rigid body"><density>2</density></material>
  </Material>
  <Geometry>
    <Nodes>
      <node id="1">0,0,0</node><node id="2">1,0,0</node><node id="3">1,1,0</node><node id="4">0,1,0</node>
      <node id="5">0,0,1</node><node id="6">1,0,1</node><node id="7">1,1,1</node><node id="8">0,1,1</node>
      <node id="9">0,0,3</node><node id="10">1,0,3</node><node id="11">1,1,3</node><node id="12">0,1,3</node>
    </Nodes>
    <Elements type="hex8" mat="1" name="block">
      <elem id="1">1,2,3,4,5,6,7,8</elem>
    </Elements>
    <Elements type="hex8" mat="2" name="plate">
      <elem id="2">5,6,7,8,9,10,11,12</elem>
    </Elements>
    <Surface name="bottom"><quad4 id="1">1,4,3,2</quad4></Surface>
    <SurfacePair name="pair"><master surface="top"/><slave surface="bottom"/></SurfacePair>
    <Surface name="top"><quad4 id="1">9,10,11,12</quad4></Surface>
    <DiscreteSet name="lig"><delem>1,9</delem></DiscreteSet>
    <DiscreteSet name="lig"><delem>2,10</delem></DiscreteSet>
  </Geometry>
  <Boundary>
    <rigid_body mat="2">
      <fixed bc="x"/><fixed bc="Ry"/>
      <force bc="Rx" lc="2">7500</force>
      <force bc="z" lc="1">-3</force>
    </rigid_body>
  </Boundary>
  <Loads>
    <surface_load type="pressure" surface="bottom"><pressure lc="1">-1</pressure><linear>0</linear></surface_load>
  </Loads>
  <Discrete>
    <discrete_material id="1" name="a" type="nonlinear spring"><force lc="3">0.5</force></discrete_material>
    <discrete_material id="2" name="b" type="linear spring"><E>4</E></discrete_material>
    <discrete dmat="1" discrete_set="lig"/>
    <discrete dmat="2" discrete_set="lig"/>
  </Discrete>
  <LoadData>
    <loadcurve id="1" type="linear"><point>0,0</point><point>1,1</point></loadcurve>
    <loadcurve id="2" type="smooth"><point>0,0</point><point>1,0</point><point>10,1</point></loadcurve>
    <loadcurve id="3" type="linear" extend="extrapolate"><point>0,0</point><point>1,10</point></loadcurve>
  </LoadData>
</febio_spec>"#;

#[test]
fn model_springs_loads_and_rigid_bodies() {
    let m = read_str(MODEL).unwrap();
    assert_eq!(m.surface_pairs["pair"], ("bottom".into(), "top".into()));
    let lcs = LoadCurves::from_model(&m).unwrap();
    assert_eq!(lcs.curves.len(), 3);
    // both <discrete> entries use the first set named "lig" (FEBio's FindDiscreteSet)
    let sp = Springs::from_model(&m, &lcs).unwrap();
    assert_eq!(sp.springs, vec![(0, 8, 0), (0, 8, 1)]);
    match &sp.materials[0] {
        SpringMaterial::Nonlinear { curve, .. } => assert_eq!(curve.value(1.0), 5.0),
        o => panic!("{o:?}"),
    }
    let pl = PressureLoad::from_model(&m).unwrap();
    assert_eq!(pl.len(), 1);
    assert!(!pl[0].linear && pl[0].symmetric);
    assert_eq!(pl[0].pressure(&lcs, 0.5).unwrap(), -0.5);

    let rs = RigidSystem::from_model(&m).unwrap();
    assert_eq!(rs.bodies.len(), 1);
    let b = &rs.bodies[0];
    assert!(close(b.mass, 4.0, 1e-14));
    assert!(b
        .r0
        .iter()
        .zip([0.5, 0.5, 2.0])
        .all(|(a, e)| close(*a, e, 1e-14)));
    assert_eq!(b.fixed, [true, false, false, false, true, false]);
    let app = b.applied(&lcs, 0.2).unwrap();
    assert!(close(app[3], 7500.0 * (0.2 - 1.0) * 0.2 / 90.0, 1e-14));
    assert!(close(app[2], -0.6, 1e-14));
    // nodes 5..12 are rigid, 1..4 deformable
    assert_eq!(rs.nodes(0), (4..12).collect::<Vec<_>>());
    assert!(rs.node_body[..4].iter().all(|n| n.is_none()));
}

#[test]
fn rigid_kinematics() {
    let m = read_str(MODEL).unwrap();
    let mut rs = RigidSystem::from_model(&m).unwrap();
    // quaternion rotation agrees with the rotation matrix of a 90 degree turn about z
    let q = Quat::from_angle_axis(std::f64::consts::FRAC_PI_2, [0.0, 0.0, 2.0]);
    let v = q.rotate(&[1.0, 0.0, 0.5]);
    assert!(close(v[0], 0.0, 1e-15) && close(v[1], 1.0, 1e-15) && close(v[2], 0.5, 1e-15));
    // two increments of 0.3 rad about x compose to 0.6 rad
    let r0 = rs.bodies[0].r0;
    let b = &mut rs.bodies[0];
    b.update(r0, Quat::IDENTITY, [0.1, 0.0, 0.0, 0.3, 0.0, 0.0]);
    let (rp, qp) = (b.rt, b.q);
    b.update(rp, qp, [0.1, 0.0, 0.0, 0.3, 0.0, 0.0]);
    let x0 = m.nodes.clone();
    let mut x = x0.clone();
    rs.place_nodes(&x0, &mut x);
    let b = &rs.bodies[0];
    let (c, s) = (0.6f64.cos(), 0.6f64.sin());
    for a in 4..12 {
        let d = [x0[a][0] - r0[0], x0[a][1] - r0[1], x0[a][2] - r0[2]];
        let e = [
            r0[0] + 0.2 + d[0],
            r0[1] + c * d[1] - s * d[2],
            r0[2] + s * d[1] + c * d[2],
        ];
        for i in 0..3 {
            assert!(close(x[a][i], e[i], 1e-14), "node {a}");
        }
    }
    // deformable nodes stay put; rigid motion preserves distances
    assert_eq!(&x[..4], &x0[..4]);
    let dist = |p: &[f64; 3], q: &[f64; 3]| {
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
    };
    assert!(close(dist(&x[4], &x[11]), dist(&x0[4], &x0[11]), 1e-14));
    // resultant of a pure couple: zero force, moment = arm x force
    let mut f = vec![[0.0; 3]; 12];
    f[4] = [0.0, 0.0, 1.0];
    f[7] = [0.0, 0.0, -1.0];
    let r = b.resultant(&rs.nodes(0), &x, &f);
    assert!(r[..3].iter().all(|v| v.abs() < 1e-15));
    let arm = [x[4][0] - x[7][0], x[4][1] - x[7][1], x[4][2] - x[7][2]];
    let mexp = [arm[1], -arm[0], 0.0];
    for i in 0..3 {
        assert!(close(r[3 + i], mexp[i], 1e-14));
    }
}
