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
    let bad = MODEL.replace("<fric_coeff>0</fric_coeff>", "<fric_coeff>0.3</fric_coeff>");
    assert!(NodeOnFacet::from_model(&read_str(&bad).unwrap()).is_err());
}
