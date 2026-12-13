//! Sliding-elastic contact tests (ROADMAP 4.7).
#![allow(clippy::needless_range_loop)]
use febio_core::contact::{ContactSurface, SlidingElastic, SlidingElasticParams, SlidingKind};
use febio_core::model::ElemType;
use febio_core::read_str;

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}

/// rotate a point about an arbitrary axis so that nothing is axis-aligned
fn rot(p: [f64; 3]) -> [f64; 3] {
    let (a, b) = (0.4f64, -0.7f64);
    let (ca, sa, cb, sb) = (a.cos(), a.sin(), b.cos(), b.sin());
    let q = [p[0], ca * p[1] - sa * p[2], sa * p[1] + ca * p[2]];
    [cb * q[0] + sb * q[2], q[1], -sb * q[0] + cb * q[2]]
}

/// primary: unit quad (nodes 0-3) facing +z at z = 0; secondary: a larger quad (nodes
/// 4-7) facing -z at height h, shifted in-plane
fn pair(h: f64) -> (SlidingElastic, Vec<[f64; 3]>) {
    pair_kind(h, SlidingKind::Elastic)
}

fn pair_kind(h: f64, kind: SlidingKind) -> (SlidingElastic, Vec<[f64; 3]>) {
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [-0.3, -0.2, h],
        [-0.25, 1.4, h],
        [1.3, 1.3, h],
        [1.2, -0.3, h],
    ]
    .into_iter()
    .map(rot)
    .collect();
    let primary = ContactSurface::new("p", &[(ElemType::Quad4, vec![0, 1, 2, 3])]).unwrap();
    let secondary = ContactSurface::new("s", &[(ElemType::Quad4, vec![4, 5, 6, 7])]).unwrap();
    let mut c = SlidingElastic {
        name: "c".into(),
        kind,
        params: SlidingElasticParams {
            penalty: 2.0,
            search_radius: 1.0,
            knmult: 1.0,
            ..Default::default()
        },
        primary,
        secondary,
        xp: Vec::new(),
    };
    for s in [&mut c.primary, &mut c.secondary] {
        for p in s.pts.iter_mut().flatten() {
            p.epsn = 1.5;
        }
    }
    (c, x)
}

#[test]
fn projection_gap_and_forces() {
    // secondary 0.05 below the primary along its normal: penetration g = 0.05
    let (mut c, x) = pair(-0.05);
    c.update(&x);
    let n = rot([0.0, 0.0, 1.0]);
    for p in c.primary.pts.iter().flatten() {
        assert!(p.pme == Some(0));
        assert!(close(p.gap, 0.05, 1e-12), "{}", p.gap);
        for i in 0..3 {
            assert!(close(p.nu[i], n[i], 1e-14));
        }
        // pressure eps g with eps = 2 * 1.5
        assert!(close(p.ln, 3.0 * 0.05, 1e-12));
    }
    let mut f = vec![[0.0; 3]; 8];
    c.add_forces(&x, &mut f);
    // primary pushed back along -n with p * area, secondary the opposite
    for i in 0..3 {
        let fp: f64 = (0..4).map(|a| f[a][i]).sum();
        let fs: f64 = (4..8).map(|a| f[a][i]).sum();
        assert!(close(fp, -0.15 * n[i], 1e-12), "{i}: {fp}");
        assert!(close(fs, 0.15 * n[i], 1e-12));
    }
    // separated (secondary above the primary): no pressure, negative gap reported
    let (mut c, x) = pair(0.05);
    c.update(&x);
    for p in c.primary.pts.iter().flatten() {
        assert!(p.pme.is_none() && p.ln == 0.0);
        assert!(close(p.gap, -0.05, 1e-12));
    }
}

#[test]
fn stiffness_matches_finite_differences_at_zero_gap() {
    // surfaces touching (g = 0) with a Lagrange multiplier: FEBio's frictionless
    // stiffness (knmult = 0) is exact there
    let (mut c, mut x) = pair(0.0);
    // warp the secondary in-plane only, keep it flat
    x[6] = rot([1.35, 1.25, 0.0]);
    for p in c.primary.pts.iter_mut().flatten() {
        p.lmd = 0.7;
    }
    let lmd = c.clone();
    c.update(&x);
    let ks = c.stiffness(&x);
    assert_eq!(ks.len(), 4);
    let nodes = ks[0].0.clone();
    assert_eq!(nodes, vec![0, 1, 2, 3, 4, 5, 6, 7]);
    let mut k = vec![vec![0.0; 24]; 24];
    for (_, ke) in &ks {
        for i in 0..24 {
            for j in 0..24 {
                k[i][j] += ke[i][j];
            }
        }
    }
    let forces = |x: &[[f64; 3]]| {
        let mut c = lmd.clone();
        c.update(x);
        let mut f = vec![[0.0; 3]; 8];
        c.add_forces(x, &mut f);
        f
    };
    let h = 1e-7;
    for b in 0..8 {
        for j in 0..3 {
            let (mut xp, mut xm) = (x.clone(), x.clone());
            xp[b][j] += h;
            xm[b][j] -= h;
            let (fp, fm) = (forces(&xp), forces(&xm));
            for a in 0..8 {
                for i in 0..3 {
                    let fd = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                    let kk = k[3 * a + i][3 * b + j];
                    assert!((kk - fd).abs() < 1e-6, "K[{a}{i}][{b}{j}] = {kk}, fd {fd}");
                }
            }
        }
    }
}

#[test]
fn augmentation_updates_multipliers_and_releases() {
    let (mut c, x) = pair(-0.05);
    c.params.laugon = true;
    c.params.tolerance = 0.2;
    c.update(&x);
    // first augmentation: lambda = eps g = 0.15 everywhere, relative change 1 > 0.2
    assert!(!c.augment(0, &x));
    for p in c.primary.pts.iter().flatten() {
        assert!(close(p.lmd, 0.15, 1e-12));
    }
    // second: lambda = 0.3, change (0.09 - 0.0225) / 0.09 = 0.75
    assert!(!c.augment(1, &x));
    // at maxaug the augmentations stop
    c.params.maxaug = 2;
    assert!(c.augment(2, &x));
    // separating: lambda + eps g < 0 releases the point
    let (_, xs) = pair(1.0);
    let mut d = c.clone();
    d.update(&xs);
    assert!(d
        .primary
        .pts
        .iter()
        .flatten()
        .all(|p| p.pme.is_none() && p.lmd == 0.0));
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
    <SurfacePair name="pair"><master surface="bottom"/><slave surface="top"/></SurfacePair>
  </Geometry>
  <Contact>
    <contact type="sliding-tension-compression" name="c1" surface_pair="pair">
      <laugon>1</laugon><tolerance>0.2</tolerance><penalty>0.5</penalty><auto_penalty>1</auto_penalty>
      <two_pass>1</two_pass><search_tol>0.01</search_tol><search_radius>0.01</search_radius>
      <seg_up>0</seg_up><tension>0</tension><minaug>0</minaug><maxaug>10</maxaug>
    </contact>
  </Contact>
</febio_spec>"#;

#[test]
fn reads_interfaces_and_auto_penalty() {
    let m = read_str(MODEL).unwrap();
    let mut c = SlidingElastic::from_model(&m).unwrap();
    assert_eq!(c.len(), 1);
    let c = &mut c[0];
    assert_eq!(
        (c.primary.name.as_str(), c.secondary.name.as_str()),
        ("top", "bottom")
    );
    assert!(c.params.laugon && c.params.two_pass && c.params.auto_penalty);
    assert_eq!(c.params.penalty, 0.5);
    c.init_penalty(&m).unwrap();
    // isotropic: 1 / (n C^-1 n) = E; area / volume = 1 (lower cube) and 1/2 (upper block)
    for p in c.primary.pts.iter().flatten() {
        assert!(close(p.epsn, 10.0, 1e-12), "{}", p.epsn);
    }
    for p in c.secondary.pts.iter().flatten() {
        assert!(close(p.epsn, 5.0, 1e-12), "{}", p.epsn);
    }
    // the surfaces are 0.5 apart: projections beyond the search radius are not found
    c.update(&m.nodes);
    assert!(c
        .primary
        .pts
        .iter()
        .flatten()
        .all(|p| p.pme.is_none() && p.gap == 0.0));
    // unsupported options are refused
    let bad = MODEL.replace("<tension>0</tension>", "<smooth_aug>1</smooth_aug>");
    assert!(SlidingElastic::from_model(&read_str(&bad).unwrap()).is_err());
    // friction (fric_coeff, slip_tol) is read
    let fr = MODEL.replace(
        "<tension>0</tension>",
        "<fric_coeff>0.2</fric_coeff><slip_tol>0.01</slip_tol>",
    );
    let c = SlidingElastic::from_model(&read_str(&fr).unwrap()).unwrap();
    assert!(c[0].friction() && c[0].params.mu == 0.2 && c[0].params.slip_tol == 0.01);
}

/// assembled 24x24 contact stiffness and finite-difference -d(forces)/dx of a pair
fn stiffness_and_fd(c: &SlidingElastic, x: &[[f64; 3]]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let mut d = c.clone();
    d.update(x);
    let mut k = vec![vec![0.0; 24]; 24];
    for (nodes, ke) in d.stiffness(x) {
        assert_eq!(nodes, vec![0, 1, 2, 3, 4, 5, 6, 7]);
        for i in 0..24 {
            for j in 0..24 {
                k[i][j] += ke[i][j];
            }
        }
    }
    let forces = |x: &[[f64; 3]]| {
        let mut e = c.clone();
        e.update(x);
        let mut f = vec![[0.0; 3]; 8];
        e.add_forces(x, &mut f);
        f
    };
    let h = 1e-7;
    let mut fd = vec![vec![0.0; 24]; 24];
    for b in 0..8 {
        for j in 0..3 {
            let (mut xp, mut xm) = (x.to_vec(), x.to_vec());
            xp[b][j] += h;
            xm[b][j] -= h;
            let (fp, fm) = (forces(&xp), forces(&xm));
            for a in 0..8 {
                for i in 0..3 {
                    fd[3 * a + i][3 * b + j] = -(fp[a][i] - fm[a][i]) / (2.0 * h);
                }
            }
        }
    }
    (k, fd)
}

#[test]
fn sliding2_projection_release_and_stiffness() {
    // penetrating: same gap and pressure as sliding-elastic
    let (mut c, x) = pair_kind(-0.05, SlidingKind::Sliding2);
    c.update(&x);
    for p in c.primary.pts.iter().flatten() {
        assert!(p.pme == Some(0) && close(p.gap, 0.05, 1e-12) && close(p.ln, 0.15, 1e-12));
    }
    // separated: released with the gap set to zero (sliding-elastic keeps it)
    let (mut c, x) = pair_kind(0.05, SlidingKind::Sliding2);
    c.update(&x);
    assert!(c
        .primary
        .pts
        .iter()
        .flatten()
        .all(|p| p.pme.is_none() && p.gap == 0.0));
    // touching with a multiplier: knmult = 1, non-symmetric stiffness is exact
    let (mut c, mut x) = pair_kind(0.0, SlidingKind::Sliding2);
    x[6] = rot([1.35, 1.25, 0.0]);
    c.params.symmetric_stiffness = false;
    for p in c.primary.pts.iter_mut().flatten() {
        p.lmd = 0.7;
    }
    let (k, fd) = stiffness_and_fd(&c, &x);
    for i in 0..24 {
        for j in 0..24 {
            assert!(
                (k[i][j] - fd[i][j]).abs() < 1e-6,
                "K[{i}][{j}] = {}, fd {}",
                k[i][j],
                fd[i][j]
            );
        }
    }
    // symmetric option (FEBio's): the symmetric part of the primary-normal (b) term; the
    // projection (c) term, which only has secondary-node rows, is mirrored block-wise
    // without transposing the 3x3 blocks, so the full matrix is not symmetric. On the
    // primary-primary block only the b-term acts: there ks = k0 + sym(k - k0).
    c.params.symmetric_stiffness = true;
    let (ks, _) = stiffness_and_fd(&c, &x);
    // knmult = 0: only the eps (nu x nu) term, which is symmetric
    c.params.knmult = 0.0;
    let (k0, _) = stiffness_and_fd(&c, &x);
    for i in 0..24 {
        for j in 0..24 {
            assert!((k0[i][j] - k0[j][i]).abs() < 1e-12);
        }
    }
    for i in 0..12 {
        for j in 0..12 {
            let sym = k0[i][j] + 0.5 * ((k[i][j] - k0[i][j]) + (k[j][i] - k0[j][i]));
            assert!((ks[i][j] - sym).abs() < 1e-12);
        }
    }
}

#[test]
fn sliding2_augmentation() {
    let (mut c, x) = pair_kind(-0.05, SlidingKind::Sliding2);
    c.params.laugon = true;
    c.params.tolerance = 0.0;
    c.params.gaptol = 0.01;
    c.update(&x);
    // gap 0.05 > gaptol: not converged; lambda = eps g, no re-projection
    assert!(!c.augment(0, &x));
    for p in c.primary.pts.iter().flatten() {
        assert!(close(p.lmd, 0.15, 1e-12) && close(p.gap, 0.05, 1e-12));
    }
    c.params.gaptol = 0.1;
    assert!(c.augment(1, &x));
    // converged: pressures updated to lambda + eps g
    for p in c.primary.pts.iter().flatten() {
        assert!(close(p.ln, 0.45, 1e-12), "{}", p.ln);
    }
}

#[test]
fn tri6_facets_project() {
    // a flat tri6 primary facet facing +z, a larger tri6 secondary facing -z below it
    let z = -0.02;
    let x: Vec<[f64; 3]> = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
        [-0.2, -0.2, z],
        [-0.2, 1.6, z],
        [1.6, -0.2, z],
        [-0.2, 0.7, z],
        [0.7, 0.7, z],
        [0.7, -0.2, z],
    ]
    .into_iter()
    .map(rot)
    .collect();
    for kind in [SlidingKind::Elastic, SlidingKind::Sliding2] {
        let mut c = SlidingElastic {
            name: "t6".into(),
            kind,
            params: SlidingElasticParams {
                search_radius: 1.0,
                knmult: 1.0,
                ..Default::default()
            },
            primary: ContactSurface::new("p", &[(ElemType::Tri6, vec![0, 1, 2, 3, 4, 5])]).unwrap(),
            secondary: ContactSurface::new("s", &[(ElemType::Tri6, vec![6, 7, 8, 9, 10, 11])])
                .unwrap(),
            xp: Vec::new(),
        };
        for s in [&mut c.primary, &mut c.secondary] {
            for p in s.pts.iter_mut().flatten() {
                p.epsn = 1.0;
            }
        }
        c.update(&x);
        assert_eq!(c.primary.pts[0].len(), 7);
        for p in c.primary.pts.iter().flatten() {
            assert!(
                p.pme == Some(0) && close(p.gap, 0.02, 1e-12),
                "{kind:?} {}",
                p.gap
            );
        }
        let mut f = vec![[0.0; 3]; 12];
        c.add_forces(&x, &mut f);
        let n = rot([0.0, 0.0, 1.0]);
        for i in 0..3 {
            let fp: f64 = (0..6).map(|a| f[a][i]).sum();
            assert!(close(fp, -0.02 * 0.5 * n[i], 1e-12));
        }
    }
}

/// Coulomb friction (ROADMAP 4.8d): a primary in contact with a secondary that moved by d
/// during the step slips, and is dragged along d with mu times the normal force
#[test]
fn friction_slip_force_is_mu_times_normal_force() {
    let mu = 0.3;
    let (mut c, x) = pair(-0.05);
    c.params.mu = mu;
    assert!(c.friction());
    let d = rot([0.02, 0.01, 0.0]);
    // positions at the start of the step: the secondary d back
    let mut x0 = x.clone();
    for p in x0.iter_mut().skip(4) {
        for i in 0..3 {
            p[i] -= d[i];
        }
    }
    c.prep_step(&x0);
    c.update(&x);
    let mut f = vec![[0.0; 3]; 8];
    c.add_forces(&x, &mut f);
    let n = rot([0.0, 0.0, 1.0]);
    let fp: Vec<f64> = (0..3).map(|i| (0..4).map(|a| f[a][i]).sum()).collect();
    let fs: Vec<f64> = (0..3).map(|i| (4..8).map(|a| f[a][i]).sum()).collect();
    let fnorm: f64 = (0..3).map(|i| fp[i] * n[i]).sum();
    let ft: Vec<f64> = (0..3).map(|i| fp[i] - fnorm * n[i]).collect();
    let ftn = ft.iter().map(|v| v * v).sum::<f64>().sqrt();
    assert!(close(fnorm, -0.15, 1e-12), "{fnorm}");
    assert!(close(ftn, mu * 0.15, 1e-12), "{ftn}");
    // along the secondary's motion
    let dn = d.iter().map(|v| v * v).sum::<f64>().sqrt();
    let cosang: f64 = (0..3).map(|i| ft[i] * d[i]).sum::<f64>() / (ftn * dn);
    assert!(close(cosang, 1.0, 1e-12), "{cosang}");
    for i in 0..3 {
        assert!((fp[i] + fs[i]).abs() < 1e-14);
    }
    for p in c.primary.pts.iter().flatten() {
        assert!(!p.stick);
    }
    // the slip stiffness is FEBio's (knmult = 1) linearization
    let (k, fd) = stiffness_and_fd(&c, &x);
    let kmax = k.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let worst = k
        .iter()
        .flatten()
        .zip(fd.iter().flatten())
        .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    assert!(worst < 1e-6 * kmax, "slip: worst {worst:e} of {kmax:e}");
}

/// a point that sticks to its anchor carries the penalty traction of the vector gap, and its
/// stiffness is the exact derivative of the stick forces
#[test]
fn friction_stick_stiffness_matches_finite_differences() {
    let (mut c, x) = pair(-0.05);
    c.params.mu = 5.0;
    c.update(&x);
    // anchors at the current projections, then the secondary moves a little in-plane
    c.prep_step(&x);
    let mut x1 = x.clone();
    let d = rot([0.003, -0.002, 0.0]);
    for p in x1.iter_mut().skip(4) {
        for i in 0..3 {
            p[i] += d[i];
        }
    }
    let mut e = c.clone();
    e.update(&x1);
    let mut f = vec![[0.0; 3]; 8];
    e.add_forces(&x1, &mut f);
    assert!(e.primary.pts.iter().flatten().all(|p| p.stick));
    let (k, fd) = stiffness_and_fd(&c, &x1);
    let kmax = k.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let worst = k
        .iter()
        .flatten()
        .zip(fd.iter().flatten())
        .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    assert!(worst < 1e-6 * kmax, "stick: worst {worst:e} of {kmax:e}");
    // friction with tension is refused, as in FEBio
    let txt = MODEL.replace(
        "<tension>0</tension>",
        "<tension>1</tension><fric_coeff>0.2</fric_coeff>",
    );
    assert!(SlidingElastic::from_model(&read_str(&txt).unwrap()).is_err());
}
