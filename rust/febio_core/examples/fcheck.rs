//! Check springs, pressure loads and rigid bodies (ROADMAP 4.6) against C++ FEBio, from a
//! .feb model and FEBio's 12-digit log data of one converged step (see
//! rust/bench/core/jcheck.py):
//!
//! * rigid bodies: center of mass (step 0) and rigid-node positions from the logged
//!   center of mass and quaternion;
//! * nodal internal forces of the solid elements and springs at every deformable node,
//!   against FEBio's nodal forces `Rx;Ry;Rz` (which hold -f_int at free nodes);
//! * spring forces alone, at the spring nodes;
//! * rigid-body reactions: the resultant (about the current center of mass) of internal
//!   minus pressure forces over each body's nodes, against FEBio's `Fx..Mz`;
//! * pressure loads: equilibrium f_int = f_pressure at the loaded nodes outside the
//!   contact surfaces, which holds to FEBio's convergence tolerance.
//!
//! usage: fcheck FILE.feb DUMP   (DUMP: text, see jcheck.py)
use febio_core::forces::internal_forces;
use febio_core::loadcurve::LoadCurves;
use febio_core::rigid::{Quat, RigidSystem};
use febio_core::spring::Springs;
use febio_core::surface::PressureLoad;
use std::collections::{BTreeSet, HashMap};

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let m = febio_core::read_file(&a[1]).unwrap();
    let text = std::fs::read_to_string(&a[2]).unwrap();
    let mut rows = text.lines().map(|l| {
        l.split_whitespace()
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<f64>>()
    });
    let t = rows.next().unwrap()[0];
    let table = |rows: &mut dyn Iterator<Item = Vec<f64>>| -> HashMap<i64, Vec<f64>> {
        let k = rows.next().unwrap()[0] as usize;
        (0..k)
            .map(|_| {
                let v = rows.next().unwrap();
                (v[0] as i64, v[1..].to_vec())
            })
            .collect()
    };
    let nd = table(&mut rows);
    let rb0 = table(&mut rows);
    let rb1 = table(&mut rows);

    let n = m.node_count();
    let x: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let u = &nd[&m.node_ids[i]];
            [
                m.nodes[i][0] + u[0],
                m.nodes[i][1] + u[1],
                m.nodes[i][2] + u[2],
            ]
        })
        .collect();
    let lcs = LoadCurves::from_model(&m).unwrap();
    let springs = Springs::from_model(&m, &lcs).unwrap();
    let loads = PressureLoad::from_model(&m).unwrap();
    let mut rs = RigidSystem::from_model(&m).unwrap();
    let size = m.nodes.iter().fold(0.0f64, |a, p| a.max(norm(p)));

    // rigid bodies: center of mass, then rigid-node positions from FEBio's state
    let (mut com_diff, mut pos_diff, mut umax) = (0.0f64, 0.0f64, 0.0f64);
    for b in rs.bodies.iter_mut() {
        let id = m.materials[b.material].id.unwrap_or(b.material as i64 + 1);
        let s0 = &rb0[&id];
        com_diff = com_diff.max(norm(&[s0[0] - b.r0[0], s0[1] - b.r0[1], s0[2] - b.r0[2]]));
        let s = &rb1[&id];
        b.rt = [s[0], s[1], s[2]];
        b.q = Quat {
            x: s[3],
            y: s[4],
            z: s[5],
            w: s[6],
        };
    }
    for (i, nb) in rs.node_body.iter().enumerate() {
        if let Some(b) = nb {
            let p = rs.bodies[*b].position(&m.nodes[i]);
            let d = [p[0] - x[i][0], p[1] - x[i][1], p[2] - x[i][2]];
            pos_diff = pos_diff.max(norm(&d));
            umax = umax.max(norm(&[
                x[i][0] - m.nodes[i][0],
                x[i][1] - m.nodes[i][1],
                x[i][2] - m.nodes[i][2],
            ]));
        }
    }

    // internal forces: solids + springs
    let mut fi = vec![[0.0; 3]; n];
    let ne = internal_forces(&m, &x, &mut fi).unwrap();
    let mut fs = vec![[0.0; 3]; n];
    springs.internal_forces(&m.nodes, &x, &mut fs);
    for (a, b) in fi.iter_mut().zip(&fs) {
        for i in 0..3 {
            a[i] += b[i];
        }
    }
    let (mut fmax, mut fdiff) = (0.0f64, 0.0f64);
    let (mut spmax, mut spdiff) = (0.0f64, 0.0f64);
    let spring_nodes: BTreeSet<usize> = springs
        .springs
        .iter()
        .flat_map(|&(a, b, _)| [a, b])
        .collect();
    for i in 0..n {
        if rs.node_body[i].is_some() {
            continue;
        }
        let r = &nd[&m.node_ids[i]][3..6];
        let d = [fi[i][0] + r[0], fi[i][1] + r[1], fi[i][2] + r[2]];
        fmax = fmax.max(norm(r));
        fdiff = fdiff.max(norm(&d));
        if spring_nodes.contains(&i) {
            spmax = spmax.max(norm(&fs[i]));
            spdiff = spdiff.max(norm(&d));
        }
    }

    // pressure loads
    let mut fp = vec![[0.0; 3]; n];
    for l in &loads {
        l.add_forces(&lcs, t, &m.nodes, &x, &mut fp).unwrap();
    }
    let contact: BTreeSet<usize> = m
        .surface_pairs
        .values()
        .flat_map(|(p, s)| [p, s])
        .filter_map(|s| m.surfaces.get(s))
        .flat_map(|f| f.iter().flat_map(|(_, v)| v.iter().copied()))
        .collect();
    let loaded: BTreeSet<usize> = loads
        .iter()
        .flat_map(|l| l.facets.iter().flat_map(|(_, v)| v.iter().copied()))
        .collect();
    let (mut pmax, mut pres, mut base) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..n {
        if rs.node_body[i].is_some() || contact.contains(&i) {
            continue;
        }
        let r = norm(&[
            fi[i][0] - fp[i][0],
            fi[i][1] - fp[i][1],
            fi[i][2] - fp[i][2],
        ]);
        if loaded.contains(&i) {
            pmax = pmax.max(norm(&fp[i]));
            pres = pres.max(r);
        } else {
            // unloaded free nodes: FEBio's own equilibrium residual
            base = base.max(r);
        }
    }

    // rigid reactions: FEBio's (Fr, Mr) = -sum of the residual contributions at the
    // body's nodes = resultant of (f_int - f_pressure)
    let mut net = vec![[0.0; 3]; n];
    for i in 0..n {
        for k in 0..3 {
            net[i][k] = fi[i][k] - fp[i][k];
        }
    }
    let (mut fr_diff, mut mr_diff, mut fr_max, mut mr_max) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut bal = Vec::new();
    for (bi, b) in rs.bodies.iter().enumerate() {
        let id = m.materials[b.material].id.unwrap_or(b.material as i64 + 1);
        let s = &rb1[&id];
        let nodes = rs.nodes(bi);
        let r = b.resultant(&nodes, &x, &net);
        fr_diff = fr_diff.max(norm(&[r[0] - s[7], r[1] - s[8], r[2] - s[9]]));
        mr_diff = mr_diff.max(norm(&[r[3] - s[10], r[4] - s[11], r[5] - s[12]]));
        // scales: gross nodal force and moment over the body's nodes (the resultants
        // themselves nearly cancel, e.g. the net force under a pure moment)
        for &i in &nodes {
            let arm = [x[i][0] - b.rt[0], x[i][1] - b.rt[1], x[i][2] - b.rt[2]];
            fr_max += norm(&net[i]);
            mr_max += norm(&arm) * norm(&net[i]);
        }
        // free dofs of a loaded body: applied load = reaction (to FEBio's tolerance)
        let app = b.applied(&lcs, t).unwrap();
        for d in 0..6 {
            if !b.fixed[d] && app[d] != 0.0 {
                bal.push(format!(
                    "body {id} dof {d}: applied {:.6e}, reaction {:.6e}",
                    app[d],
                    s[7 + d]
                ));
            }
        }
    }
    let rel = |d: f64, s: f64| if s > 0.0 { d / s } else { d };
    println!(
        "t={t}: {} rigid bodies, COM diff / size {:.3e}, rigid node position diff / max displacement {:.3e}",
        rs.bodies.len(),
        rel(com_diff, size),
        rel(pos_diff, umax)
    );
    println!(
        "internal forces ({ne} solid elements, {} springs): max diff / max force {:.3e}; at spring nodes, max diff / max spring force {:.3e}",
        springs.springs.len(),
        rel(fdiff, fmax),
        rel(spdiff, spmax)
    );
    println!(
        "rigid reactions: force diff / gross nodal force {:.3e}, moment diff / gross nodal moment {:.3e}",
        rel(fr_diff, fr_max),
        rel(mr_diff, mr_max)
    );
    println!(
        "pressure: {} loads, {} loaded nodes off contact, equilibrium residual / max pressure force {:.3e} (FEBio's residual at unloaded nodes {:.3e})",
        loads.len(),
        loaded.iter().filter(|i| !contact.contains(i)).count(),
        rel(pres, pmax),
        rel(base, pmax)
    );
    for b in bal {
        println!("{b}");
    }
}
