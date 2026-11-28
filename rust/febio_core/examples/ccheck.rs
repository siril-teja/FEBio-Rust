//! Check sliding-elastic contact (ROADMAP 4.7) against C++ FEBio, from a .feb model and
//! FEBio's 12-digit log data of one converged state (see rust/bench/core/ccheck.py):
//!
//! * per facet of every contact surface, the contact gap and pressure (FEBio's
//!   `contact gap` and `contact pressure` face data: averages over the facet's
//!   integration points) recomputed from FEBio's displacements; the logged states are
//!   replayed in order, since FEBio keeps a point's projection while it stays valid;
//! * with `--equilibrium` (penalty contact; every other force of the model supported):
//!   f_int = f_pressure + f_contact at the deformable contact nodes, with FEBio's
//!   internal forces (`Rx;Ry;Rz` = -f_int).
//!
//! usage: ccheck FILE.feb DUMP [--equilibrium]
//! DUMP (text): number of steps; per step: time, node count, then "id ux uy uz Rx Ry Rz";
//! then per contact surface
//! (in file order, primary then secondary): name, facet count, "facet gap pressure".
#![allow(clippy::needless_range_loop)]
use febio_core::contact::SlidingElastic;
use febio_core::forces::internal_forces;
use febio_core::loadcurve::LoadCurves;
use febio_core::node_facet::NodeOnFacet;
use febio_core::rigid::RigidSystem;
use febio_core::spring::Springs;
use febio_core::surface::PressureLoad;
use std::collections::{BTreeSet, HashMap};

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let eq = a.iter().any(|s| s == "--equilibrium");
    let m = febio_core::read_file(&a[1]).unwrap();
    let text = std::fs::read_to_string(&a[2]).unwrap();
    let mut lines = text.lines();
    let nsteps: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut steps: Vec<(f64, HashMap<i64, Vec<f64>>)> = Vec::new();
    for _ in 0..nsteps {
        let t: f64 = lines.next().unwrap().trim().parse().unwrap();
        let nn: usize = lines.next().unwrap().trim().parse().unwrap();
        let mut nd: HashMap<i64, Vec<f64>> = HashMap::new();
        for _ in 0..nn {
            let v: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            nd.insert(v[0] as i64, v[1..].to_vec());
        }
        steps.push((t, nd));
    }
    let mut faces: HashMap<String, Vec<[f64; 2]>> = HashMap::new();
    while let Some(name) = lines.next() {
        let k: usize = lines.next().unwrap().trim().parse().unwrap();
        let mut rows = vec![[0.0; 2]; k];
        for _ in 0..k {
            let v: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            rows[v[0] as usize - 1] = [v[1], v[2]];
        }
        faces.insert(name.trim().to_string(), rows);
    }
    let n = m.node_count();
    let pos = |nd: &HashMap<i64, Vec<f64>>| -> Vec<[f64; 3]> {
        (0..n)
            .map(|i| {
                let u = &nd[&m.node_ids[i]];
                [
                    m.nodes[i][0] + u[0],
                    m.nodes[i][1] + u[1],
                    m.nodes[i][2] + u[2],
                ]
            })
            .collect()
    };
    let (t, nd) = steps.last().unwrap();
    let t = *t;
    let x = pos(nd);
    let mut ifs = SlidingElastic::from_model(&m).unwrap();
    let mut fc = vec![[0.0; 3]; n];
    let (mut gmax, mut gdiff, mut pmax, mut pdiff) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut gcmax, mut gcdiff) = (0.0f64, 0.0f64);
    let (mut facets, mut contact_facets) = (0usize, 0usize);
    for ci in ifs.iter_mut() {
        ci.init_penalty(&m).unwrap();
        // replay the logged states (projections carry over), then the last one
        for (_, ndk) in &steps[..steps.len() - 1] {
            let xk = pos(ndk);
            ci.update(&xk);
            ci.add_forces(&xk, &mut vec![[0.0; 3]; n]);
        }
        ci.update(&x);
        ci.add_forces(&x, &mut fc);
        for s in [&ci.primary, &ci.secondary] {
            let theirs = &faces[&s.name];
            for (f, pts) in s.pts.iter().enumerate() {
                let k = pts.len() as f64;
                let g = pts.iter().map(|p| p.gap).sum::<f64>() / k;
                let p = pts.iter().map(|p| p.ln).sum::<f64>() / k;
                gmax = gmax.max(theirs[f][0].abs());
                pmax = pmax.max(theirs[f][1].abs());
                if std::env::var("CCHECK_VERBOSE").is_ok()
                    && ((g - theirs[f][0]).abs() > 1e-9 || (p - theirs[f][1]).abs() > 1e-9)
                {
                    let pm: Vec<String> = pts
                        .iter()
                        .map(|q| {
                            format!(
                                "{:?}/{:.4},{:.4}/{:.3e}/{:.3e}",
                                q.pme, q.rs[0], q.rs[1], q.gap, q.ln
                            )
                        })
                        .collect();
                    eprintln!(
                        "{} facet {}: gap {g:.9e} vs {:.9e}, p {p:.9e} vs {:.9e} | {}",
                        s.name,
                        f + 1,
                        theirs[f][0],
                        theirs[f][1],
                        pm.join(" ")
                    );
                }
                gdiff = gdiff.max((g - theirs[f][0]).abs());
                if theirs[f][1] > 0.0 {
                    gcmax = gcmax.max(theirs[f][0].abs());
                    gcdiff = gcdiff.max((g - theirs[f][0]).abs());
                }
                pdiff = pdiff.max((p - theirs[f][1]).abs());
                facets += 1;
                if theirs[f][1] != 0.0 {
                    contact_facets += 1;
                }
            }
        }
    }
    // node-on-facet interfaces: face values are averages over the facet's nodes
    let mut nofs = NodeOnFacet::from_model(&m).unwrap();
    for ci in nofs.iter_mut() {
        ci.init_penalty(&m).unwrap();
        for (_, ndk) in &steps[..steps.len() - 1] {
            ci.update(&pos(ndk));
        }
        ci.update(&x);
        ci.add_forces(&m.nodes, &x, &mut fc);
        for s in [&ci.primary, &ci.secondary] {
            let theirs = &faces[&s.name];
            for (f, facet) in s.facets.iter().enumerate() {
                let k = facet.len() as f64;
                let local = |a: &usize| s.nodes.iter().position(|b| b == a).unwrap();
                let g = facet.iter().map(|a| s.data[local(a)].gap).sum::<f64>() / k;
                let p = facet.iter().map(|a| s.data[local(a)].ln).sum::<f64>() / k;
                if std::env::var("CCHECK_VERBOSE").is_ok()
                    && ((p - theirs[f][1]).abs() > 1e-10 || (g - theirs[f][0]).abs() > 1e-8)
                {
                    let nd: Vec<String> = facet
                        .iter()
                        .map(|a| {
                            let d = &s.data[local(a)];
                            format!(
                                "{:?}/{:.5},{:.5}/{:.4e}/{:.4e}/eps{:.6e}",
                                d.pme, d.rs[0], d.rs[1], d.gap, d.ln, d.eps
                            )
                        })
                        .collect();
                    eprintln!(
                        "{} facet {}: g {g:.6e} vs {:.6e} p {p:.9e} vs {:.9e} | {}",
                        s.name,
                        f + 1,
                        theirs[f][0],
                        theirs[f][1],
                        nd.join(" ")
                    );
                }
                gmax = gmax.max(theirs[f][0].abs());
                pmax = pmax.max(theirs[f][1].abs());
                gdiff = gdiff.max((g - theirs[f][0]).abs());
                if theirs[f][1] > 0.0 {
                    gcmax = gcmax.max(theirs[f][0].abs());
                    gcdiff = gcdiff.max((g - theirs[f][0]).abs());
                }
                pdiff = pdiff.max((p - theirs[f][1]).abs());
                facets += 1;
                if theirs[f][1] != 0.0 {
                    contact_facets += 1;
                }
            }
        }
    }
    let rel = |d: f64, s: f64| if s > 0.0 { d / s } else { d };
    println!(
        "t={t}: {} interfaces, {facets} facets ({contact_facets} in contact): gap max diff / max |gap| {:.3e}, pressure max diff / max pressure {:.3e} (max gap {:.3e}, max pressure {:.3e}); facets in contact: gap max diff / max |gap| {:.3e}",
        ifs.len() + nofs.len(),
        rel(gdiff, gmax),
        rel(pdiff, pmax),
        gmax,
        pmax,
        rel(gcdiff, gcmax)
    );
    if !eq {
        return;
    }
    // equilibrium at the deformable contact nodes: f_int = f_pressure + f_contact
    let lcs = LoadCurves::from_model(&m).unwrap();
    let rs = RigidSystem::from_model(&m).unwrap();
    let mut fi = vec![[0.0; 3]; n];
    internal_forces(&m, &x, &mut fi).unwrap();
    Springs::from_model(&m, &lcs)
        .unwrap()
        .internal_forces(&m.nodes, &x, &mut fi);
    let mut fp = vec![[0.0; 3]; n];
    for l in PressureLoad::from_model(&m).unwrap() {
        l.add_forces(&lcs, t, &m.nodes, &x, &mut fp).unwrap();
    }
    let cnodes: BTreeSet<usize> = ifs
        .iter()
        .flat_map(|c| {
            c.primary
                .nodes
                .iter()
                .chain(c.secondary.nodes.iter())
                .copied()
        })
        .chain(nofs.iter().flat_map(|c| {
            c.primary
                .nodes
                .iter()
                .chain(c.secondary.nodes.iter())
                .copied()
        }))
        .collect();
    let (mut cmax, mut res, mut res0, mut rint) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for &i in &cnodes {
        if rs.node_body[i].is_some() {
            continue;
        }
        let r = &nd[&m.node_ids[i]][3..6];
        // our internal forces against FEBio's
        rint = rint.max(norm(&[fi[i][0] + r[0], fi[i][1] + r[1], fi[i][2] + r[2]]));
        cmax = cmax.max(norm(&fc[i]));
        let ri = norm(&[
            fi[i][0] - fp[i][0] - fc[i][0],
            fi[i][1] - fp[i][1] - fc[i][1],
            fi[i][2] - fp[i][2] - fc[i][2],
        ]);
        if std::env::var("CCHECK_VERBOSE").is_ok() && ri > 0.5 * res && ri > 0.0 {
            eprintln!(
                "node {}: residual {ri:.3e}, contact force {:.3e}, internal {:.3e}",
                m.node_ids[i],
                norm(&fc[i]),
                norm(&fi[i])
            );
        }
        res = res.max(ri);
        // the same without contact forces, for scale
        res0 = res0.max(norm(&[
            fi[i][0] - fp[i][0],
            fi[i][1] - fp[i][1],
            fi[i][2] - fp[i][2],
        ]));
    }
    // FEBio's own residual at the other deformable nodes off the loaded surfaces and off
    // the node sets (where FEBio's nodal forces include reactions)
    let loaded: BTreeSet<usize> = PressureLoad::from_model(&m)
        .unwrap()
        .iter()
        .flat_map(|l| {
            l.facets
                .iter()
                .flat_map(|(_, v)| v.iter().copied())
                .collect::<Vec<_>>()
        })
        .collect();
    let in_sets: BTreeSet<usize> = m.node_sets.values().flatten().copied().collect();
    let mut base = 0.0f64;
    for i in 0..n {
        if rs.node_body[i].is_none()
            && !cnodes.contains(&i)
            && !loaded.contains(&i)
            && !in_sets.contains(&i)
        {
            base = base.max(norm(&fi[i]));
        }
    }
    println!(
        "contact nodes: equilibrium residual / max contact force {:.3e} (without contact forces {:.3e}; FEBio's residual elsewhere {:.3e}; internal force diff {:.3e})",
        rel(res, cmax),
        rel(res0, cmax),
        rel(base, cmax),
        rel(rint, cmax)
    );
}
