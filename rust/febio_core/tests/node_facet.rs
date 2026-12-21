//! Node-on-facet sliding contact tests (FEBio `sliding_with_gaps`).
#![allow(clippy::needless_range_loop)]
use febio_core::model::ElemType;
use febio_core::node_facet::{NodeFacetParams, NodeOnFacet, NodeSurface};
use febio_core::read_str;

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}

fn rot(p: [f64; 3]) -> [f64; 3] {
    let (a, b) = (0.4f64, -0.7f64);
    let (ca, sa, cb, sb) = (a.cos(), a.sin(), b.cos(), b.sin());
    let q = [p[0], ca * p[1] - sa * p[2], sa * p[1] + ca * p[2]];
    [cb * q[0] + sb * q[2], q[1], -sb * q[0] + cb * q[2]]
}

/// primary: unit quad (nodes 0-3) facing -z at height h; secondary: a larger quad
/// (nodes 4-7) facing +z at z = 0, slightly warped by `warp`
fn pair(h: f64, warp: f64) -> (NodeOnFacet, Vec<[f64; 3]>) {
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, h],
        [0.0, 1.0, h],
        [1.0, 1.0, h],
        [1.0, 0.0, h],
        [-0.3, -0.2, 0.0],
        [1.2, -0.3, warp],
        [1.3, 1.3, 0.0],
        [-0.25, 1.4, -warp],
    ]
    .into_iter()
    .map(rot)
    .collect();
    let p = NodeSurface::new("p", &[(ElemType::Quad4, vec![0, 1, 2, 3])]).unwrap();
    let s = NodeSurface::new("s", &[(ElemType::Quad4, vec![4, 5, 6, 7])]).unwrap();
    let params = NodeFacetParams {
        penalty: 2.0,
        ..Default::default()
    };
    (NodeOnFacet::new("c", params, p, s), x)
}

#[test]
fn projection_gap_and_forces() {
    let (mut c, x) = pair(-0.05, 0.0);
    c.update(&x);
    let n = rot([0.0, 0.0, 1.0]);
    for d in &c.primary.data {
        assert!(d.pme == Some(0));
        assert!(close(d.gap, 0.05, 1e-12), "{}", d.gap);
        for i in 0..3 {
            assert!(close(d.nu[i], n[i], 1e-12));
        }
        assert!(close(d.ln, 2.0 * 0.05, 1e-12));
    }
    // nodal integration over the reference surface: total force = p * area
    let mut f = vec![[0.0; 3]; 8];
    c.add_forces(&x, &x, &mut f);
    for i in 0..3 {
        let fp: f64 = (0..4).map(|a| f[a][i]).sum();
        let fs: f64 = (4..8).map(|a| f[a][i]).sum();
        assert!(close(fp, 0.1 * n[i], 1e-12), "{fp}");
        assert!(close(fs, -0.1 * n[i], 1e-12));
    }
    // separated: the projection is kept, with a negative gap and no force
    let (mut c, x) = pair(0.05, 0.0);
    c.update(&x);
    let mut f = vec![[0.0; 3]; 8];
    c.add_forces(&x, &x, &mut f);
    for d in &c.primary.data {
        assert!(d.pme == Some(0) && close(d.gap, -0.05, 1e-12) && d.ln == 0.0);
    }
    assert!(f.iter().flatten().all(|v| *v == 0.0));
}

/// worst |K - FD| and max |K| of a pair (nodes 0..n of 8 or 6)
fn stiffness_check(c0: &NodeOnFacet, x: &[[f64; 3]]) -> (f64, f64) {
    let nn = x.len();
    let mut c = c0.clone();
    c.update(x);
    assert!(c
        .primary
        .data
        .iter()
        .all(|d| d.pme.is_some() && d.gap > 0.0));
    let mut k = vec![vec![0.0; 3 * nn]; 3 * nn];
    for (nodes, ke) in c.stiffness(x, x) {
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        k[3 * na + i][3 * nb + j] += ke[3 * a + i][3 * b + j];
                    }
                }
            }
        }
    }
    // the reference surface (area weights) stays fixed
    let forces = |xc: &[[f64; 3]]| {
        let mut d = c0.clone();
        d.update(xc);
        let mut f = vec![[0.0; 3]; nn];
        d.add_forces(x, xc, &mut f);
        f
    };
    let h = 1e-6;
    let mut worst = 0.0f64;
    let kmax = k.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    for b in 0..nn {
        for j in 0..3 {
            let (mut xp, mut xm) = (x.to_vec(), x.to_vec());
            xp[b][j] += h;
            xm[b][j] -= h;
            let (fp, fm) = (forces(&xp), forces(&xm));
            for a in 0..nn {
                for i in 0..3 {
                    let fd = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                    worst = worst.max((k[3 * a + i][3 * b + j] - fd).abs());
                }
            }
        }
    }
    (worst, kmax)
}

#[test]
fn stiffness_matches_finite_differences() {
    // triangular facets: closed-form projection; FEBio's node-on-facet stiffness is the
    // consistent linearization
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, -0.03],
        [0.0, 1.0, -0.03],
        [1.0, 0.1, -0.03],
        [-0.3, -0.2, 0.0],
        [1.6, -0.3, 0.02],
        [-0.25, 1.6, -0.01],
    ]
    .into_iter()
    .map(rot)
    .collect();
    let p = NodeSurface::new("p", &[(ElemType::Tri3, vec![0, 1, 2])]).unwrap();
    let s = NodeSurface::new("s", &[(ElemType::Tri3, vec![3, 4, 5])]).unwrap();
    let params = NodeFacetParams {
        penalty: 2.0,
        ..Default::default()
    };
    let c = NodeOnFacet::new("t", params, p, s);
    let (worst, kmax) = stiffness_check(&c, &x);
    assert!(worst < 1e-7 * kmax, "tri3: worst {worst}, max {kmax}");
    // warped quads: FEBio's iterative quad projection stops at a step of 1e-5, which
    // limits the finite-difference check to ~1e-4 here
    let (c, x) = pair(-0.03, 0.04);
    let (worst, kmax) = stiffness_check(&c, &x);
    assert!(worst < 1e-4 * kmax, "quad4: worst {worst}, max {kmax}");
}

#[test]
fn augmentation() {
    let (mut c, x) = pair(-0.05, 0.0);
    c.params.laugon = true;
    c.params.tolerance = 0.1;
    c.update(&x);
    // first: |L1 - L0| / L1 = 1 > 0.1: multipliers <- eps g
    assert!(!c.augment(0));
    assert!(c.primary.data.iter().all(|d| close(d.lm, 0.1, 1e-12)));
    // second: L1 = 2 L0, change 0.5 > 0.1
    assert!(!c.augment(1));
    assert!(c.primary.data.iter().all(|d| close(d.lm, 0.2, 1e-12)));
    c.params.maxaug = 2;
    assert!(c.augment(2));
}

const MODEL: &str = r#"<?xml version="1.0" encoding="ISO-8859-1"?>
<febio_spec version="2.5">
  <Material>
    <material id="1" name="soft" type="neo-Hookean"><E>10</E><v>0.25</v></material>
  </Material>
  <Geometry>
    <Nodes>
      <node id="1">0,0,0</node><node id="2">1,0,0</node><node id="3">1,1,0</node><node id="4">0,1,0</node>
      <node id="5">0,0,1</node><node id="6">1,0,1</node><node id="7">1,1,1</node><node id="8">0,1,1</node>
      <node id="9">0,0,1.5</node><node id="10">1,0,1.5</node><node id="11">1,1,1.5</node><node id="12">0,1,1.5</node>
      <node id="13">0,0,3.5</node><node id="14">1,0,3.5</node><node id="15">1,1,3.5</node><node id="16">0,1,3.5</node>
    </Nodes>
    <Elements type="hex8" mat="1" name="lower"><elem id="1">1,2,3,4,5,6,7,8</elem></Elements>
    <Elements type="hex8" mat="1" name="upper"><elem id="2">9,10,11,12,13,14,15,16</elem></Elements>
    <Surface name="top"><quad4 id="1">5,6,7,8</quad4></Surface>
    <Surface name="bottom"><quad4 id="1">9,12,11,10</quad4></Surface>
    <SurfacePair name="pair"><master surface="top"/><slave surface="bottom"/></SurfacePair>
  </Geometry>
  <Contact>
    <contact type="sliding_with_gaps" name="c1" surface_pair="pair">
      <laugon>0</laugon><tolerance>0.2</tolerance><penalty>1</penalty><two_pass>0</two_pass>
      <auto_penalty>1</auto_penalty><fric_coeff>0</fric_coeff><fric_penalty>0</fric_penalty>
      <search_tol>0.01</search_tol><minaug>0</minaug><maxaug>10</maxaug><gaptol>0</gaptol><seg_up>0</seg_up>
    </contact>
  </Contact>
</febio_spec>"#;

#[test]
fn reads_interfaces_and_auto_penalty() {
    let m = read_str(MODEL).unwrap();
    let mut c = NodeOnFacet::from_model(&m).unwrap();
    assert_eq!(c.len(), 1);
    let c = &mut c[0];
    assert_eq!(
        (c.primary.name.as_str(), c.secondary.name.as_str()),
        ("bottom", "top")
    );
    c.init_penalty(&m).unwrap();
    // isotropic: E * area / volume = 10 / 2 for the upper block's face
    assert!(
        c.primary.data.iter().all(|d| close(d.eps, 5.0, 1e-12)),
        "{:?}",
        c.primary.data[0].eps
    );
    // separated by 0.5: projected (no search radius), negative gap
    c.update(&m.nodes);
    assert!(c
        .primary
        .data
        .iter()
        .all(|d| d.pme == Some(0) && close(d.gap, -0.5, 1e-12)));
    // friction: fric_coeff and fric_penalty; only ktmult = 0 (FEBio's default)
    let fric = MODEL.replace(
        "<fric_coeff>0</fric_coeff><fric_penalty>0</fric_penalty>",
        "<fric_coeff>0.3</fric_coeff><fric_penalty>2</fric_penalty>",
    );
    let c = NodeOnFacet::from_model(&read_str(&fric).unwrap()).unwrap();
    assert!(c[0].params.friction() && c[0].params.mu == 0.3 && c[0].params.epsf == 2.0);
    let bad = fric.replace("<seg_up>0</seg_up>", "<seg_up>0</seg_up><ktmult>1</ktmult>");
    assert!(NodeOnFacet::from_model(&read_str(&bad).unwrap()).is_err());
}

/// triangle pair for the friction checks: primary facet 0-2 penetrating the secondary
/// facet 3-5 by 0.03
fn tri_pair(mu: f64, epsf: f64) -> (NodeOnFacet, Vec<[f64; 3]>) {
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, -0.03],
        [0.0, 1.0, -0.03],
        [1.0, 0.1, -0.03],
        [-0.3, -0.2, 0.0],
        [1.6, -0.3, 0.0],
        [-0.25, 1.6, 0.0],
    ]
    .into_iter()
    .map(rot)
    .collect();
    let p = NodeSurface::new("p", &[(ElemType::Tri3, vec![0, 1, 2])]).unwrap();
    let s = NodeSurface::new("s", &[(ElemType::Tri3, vec![3, 4, 5])]).unwrap();
    let params = NodeFacetParams {
        penalty: 2.0,
        mu,
        epsf,
        ..Default::default()
    };
    let mut c = NodeOnFacet::new("t", params, p, s);
    c.set_reference(&x);
    (c, x)
}

#[test]
fn friction_stick_stiffness_matches_finite_differences() {
    // the nodes come into contact at x (rs_p = rs); in stick the tangential force is the
    // friction penalty times the slip, and its stiffness FEBio's stick term
    let (mut c, x) = tri_pair(10.0, 3.0);
    c.update(&x);
    let nn = x.len();
    let mut k = vec![vec![0.0; 3 * nn]; 3 * nn];
    for (nodes, ke) in c.stiffness(&x, &x) {
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        k[3 * na + i][3 * nb + j] += ke[3 * a + i][3 * b + j];
                    }
                }
            }
        }
    }
    let forces = |xc: &[[f64; 3]]| {
        let mut d = c.clone();
        d.update(xc);
        let mut f = vec![[0.0; 3]; nn];
        d.add_forces(&x, xc, &mut f);
        f
    };
    // the friction stiffness is a large part of K
    let (mut kf, mut c0) = (k.clone(), c.clone());
    c0.params.mu = 0.0;
    for (nodes, ke) in c0.stiffness(&x, &x) {
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        kf[3 * na + i][3 * nb + j] -= ke[3 * a + i][3 * b + j];
                    }
                }
            }
        }
    }
    let kmax = k.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let kfmax = kf.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(kfmax > 0.5 * kmax, "{kfmax} {kmax}");
    let h = 1e-6;
    let mut worst = 0.0f64;
    for b in 0..nn {
        for j in 0..3 {
            let (mut xp, mut xm) = (x.to_vec(), x.to_vec());
            xp[b][j] += h;
            xm[b][j] -= h;
            let (fp, fm) = (forces(&xp), forces(&xm));
            for a in 0..nn {
                for i in 0..3 {
                    let fd = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                    worst = worst.max((k[3 * a + i][3 * b + j] - fd).abs());
                }
            }
        }
    }
    assert!(worst < 1e-6 * kmax, "worst {worst}, max {kmax}");
}

#[test]
fn friction_slip_force_is_mu_times_normal_force() {
    // slide the primary facet tangentially, far beyond the stick limit: every node slips
    // and the tangential force is mu times the normal force, opposing the slip
    let mu = 0.3;
    let (mut c, x) = tri_pair(mu, 100.0);
    c.update(&x);
    let t = rot([0.2, 0.1, 0.0]);
    let mut xs = x.clone();
    for a in 0..3 {
        for i in 0..3 {
            xs[a][i] += t[i];
        }
    }
    c.update(&xs);
    let mut f = vec![[0.0; 3]; 6];
    c.add_forces(&x, &xs, &mut f);
    let n = rot([0.0, 0.0, 1.0]);
    let fp: Vec<f64> = (0..3).map(|i| (0..3).map(|a| f[a][i]).sum()).collect();
    let fs: Vec<f64> = (0..3).map(|i| (3..6).map(|a| f[a][i]).sum()).collect();
    let fn_ = fp[0] * n[0] + fp[1] * n[1] + fp[2] * n[2];
    let ft: Vec<f64> = (0..3).map(|i| fp[i] - fn_ * n[i]).collect();
    let ftn = (ft[0] * ft[0] + ft[1] * ft[1] + ft[2] * ft[2]).sqrt();
    let tn = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    assert!(fn_ > 0.0);
    assert!(close(ftn, mu * fn_, 1e-10), "{ftn} vs {}", mu * fn_);
    // opposing the slip of the primary surface
    let cosang = (ft[0] * t[0] + ft[1] * t[1] + ft[2] * t[2]) / (ftn * tn);
    assert!(close(cosang, -1.0, 1e-10), "{cosang}");
    // action = reaction
    for i in 0..3 {
        assert!(close(fp[i], -fs[i], 1e-12));
    }
    // with mu = 0 there is no tangential force
    let (mut c, _) = tri_pair(0.0, 100.0);
    c.update(&x);
    c.update(&xs);
    let mut f = vec![[0.0; 3]; 6];
    c.add_forces(&x, &xs, &mut f);
    let fp: Vec<f64> = (0..3).map(|i| (0..3).map(|a| f[a][i]).sum()).collect();
    let fpn = fp[0] * n[0] + fp[1] * n[1] + fp[2] * n[2];
    for i in 0..3 {
        assert!((fp[i] - fpn * n[i]).abs() < 1e-14);
    }
}

/// facet-on-facet (FEFacet2FacetSliding): integration-point gaps, total force = pressure
/// times area, and the stiffness (with the curvature terms) against finite differences
#[test]
fn facet_on_facet_forces_and_stiffness() {
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, -0.03],
        [0.0, 1.0, -0.03],
        [1.0, 0.1, -0.03],
        [-0.3, -0.2, 0.0],
        [1.6, -0.3, 0.02],
        [-0.25, 1.6, -0.01],
    ]
    .into_iter()
    .map(rot)
    .collect();
    let p = NodeSurface::new("p", &[(ElemType::Tri3, vec![0, 1, 2])]).unwrap();
    let s = NodeSurface::new("s", &[(ElemType::Tri3, vec![3, 4, 5])]).unwrap();
    let params = NodeFacetParams {
        penalty: 2.0,
        mu: 0.3,
        epsf: 1.0,
        ..Default::default()
    };
    let c0 = NodeOnFacet::facet_on_facet("f", params, p, s).unwrap();
    assert!(c0.f2f && !c0.params.friction());
    let mut c = c0.clone();
    c.update(&x);
    assert_eq!(c.primary.pts[0].len(), 3);
    assert!(c.primary.pts[0]
        .iter()
        .all(|d| d.pme == Some(0) && d.gap > 0.0));
    // a flat secondary facet: the forces on both surfaces balance
    let mut f = vec![[0.0; 3]; 6];
    c.add_forces(&x, &x, &mut f);
    for i in 0..3 {
        let tot: f64 = (0..6).map(|a| f[a][i]).sum();
        assert!(tot.abs() < 1e-12);
    }
    let sf = c.surface_forces(&x, &x);
    for i in 0..3 {
        assert!(close(sf[0][i], (0..3).map(|a| f[a][i]).sum(), 1e-12));
        assert!(close(sf[1][i], (3..6).map(|a| f[a][i]).sum(), 1e-12));
    }
    // consistent stiffness
    let nn = x.len();
    let mut k = vec![vec![0.0; 3 * nn]; 3 * nn];
    for (nodes, ke) in c.stiffness(&x, &x) {
        for (a, &na) in nodes.iter().enumerate() {
            for (b, &nb) in nodes.iter().enumerate() {
                for i in 0..3 {
                    for j in 0..3 {
                        k[3 * na + i][3 * nb + j] += ke[3 * a + i][3 * b + j];
                    }
                }
            }
        }
    }
    let forces = |xc: &[[f64; 3]]| {
        let mut d = c0.clone();
        d.update(xc);
        let mut f = vec![[0.0; 3]; nn];
        d.add_forces(&x, xc, &mut f);
        f
    };
    let h = 1e-6;
    let mut worst = 0.0f64;
    let kmax = k.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    for b in 0..nn {
        for j in 0..3 {
            let (mut xp, mut xm) = (x.clone(), x.clone());
            xp[b][j] += h;
            xm[b][j] -= h;
            let (fp, fm) = (forces(&xp), forces(&xm));
            for a in 0..nn {
                for i in 0..3 {
                    let fd = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                    worst = worst.max((k[3 * a + i][3 * b + j] - fd).abs());
                }
            }
        }
    }
    assert!(worst < 1e-7 * kmax, "worst {worst}, max {kmax}");
}
