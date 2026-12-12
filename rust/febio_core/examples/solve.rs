//! Solve a .feb model with the Rust static solver (ROADMAP 4.1a).
//!
//! usage: solve FILE.feb [OUT] [--threads N] [--log] [--plot FILE.xplt] [--logfile FILE.log]
//!
//! Prints one line per converged step (time, iterations, reformations, residual
//! evaluations, retries); with OUT, writes the final nodal displacements
//! (`id ux uy uz`, 17 significant digits). `--plot` / `--logfile` write FEBio's plot file
//! (`<plotfile>` variables) and the log file's data records (`<logfile>`).
use febio_core::solver::StaticSolver;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut pos = Vec::new();
    let (mut threads, mut log) = (1usize, false);
    let (mut plot, mut logfile) = (None::<String>, None::<String>);
    let mut i = 1;
    while i < a.len() {
        match a[i].as_str() {
            "--threads" => {
                threads = a[i + 1].parse().unwrap();
                i += 1;
            }
            "--log" => log = true,
            "--plot" => {
                plot = Some(a[i + 1].clone());
                i += 1;
            }
            "--logfile" => {
                logfile = Some(a[i + 1].clone());
                i += 1;
            }
            s => pos.push(s.to_string()),
        }
        i += 1;
    }
    let m = febio_core::read_file(&pos[0]).unwrap_or_else(|e| panic!("{e}"));
    let t0 = std::time::Instant::now();
    let mut s = StaticSolver::new(&m, threads).unwrap_or_else(|e| panic!("{e}"));
    s.log = log;
    if plot.is_some() || logfile.is_some() {
        let o = febio_core::output::Output::new(
            &m,
            plot.as_deref().map(std::path::Path::new),
            logfile.as_deref().map(std::path::Path::new),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        s.output = Some(Box::new(o));
    }
    let r = s.solve();
    for st in &s.steps {
        println!(
            "step {:.12} {} {} {} {}",
            st.time, st.iterations, st.reformations, st.rhs_evaluations, st.retries
        );
    }
    let elapsed = t0.elapsed().as_secs_f64();
    for b in &s.rigid.bodies {
        let q = b.q;
        println!(
            "rigid {} q {:.12e} {:.12e} {:.12e} {:.12e} r {:.12e} {:.12e} {:.12e}",
            m.materials[b.material].id.unwrap_or(-1),
            q.x,
            q.y,
            q.z,
            q.w,
            b.rt[0],
            b.rt[1],
            b.rt[2]
        );
    }
    let q = s.qoi();
    for (id, r) in &q.rom_deg {
        println!("qoi rom {id} {r:.15e}");
    }
    for (name, sum, n) in &q.idp {
        println!("qoi idp {name} {:.15e}", sum / *n as f64);
    }
    for (name, f) in &q.facet_force {
        println!(
            "qoi facet {name} {:.15e}",
            (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt()
        );
    }
    let it: usize = s.steps.iter().map(|x| x.iterations).sum();
    let rf: usize = s.steps.iter().map(|x| x.reformations).sum();
    let au: usize = s.steps.iter().map(|x| x.augmentations).sum();
    println!(
        "equations {} steps {} iterations {it} reformations {rf} augmentations {au} time {elapsed:.3}s",
        s.neq,
        s.steps.len()
    );
    let p = &s.prof;
    println!(
        "profile res_elems {:.2} (scatter {:.2}) res_contact {:.2} res_other {:.2} update_contact {:.2} ref_contact {:.2} ref_elems {:.2} (compute {:.2} scatter {:.2}) ref_other {:.2} factor {:.2} solve {:.2}",
        p.res_elems, p.res_scatter, p.res_contact, p.res_other, p.update_contact, p.ref_contact, p.ref_elems, p.ref_elem_compute, p.ref_elem_scatter, p.ref_other, p.factor, p.solve
    );
    if let Some(out) = pos.get(1) {
        let mut f = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
        for (k, u) in s.u.iter().enumerate() {
            writeln!(
                f,
                "{} {:.17e} {:.17e} {:.17e}",
                m.node_ids[k], u[0], u[1], u[2]
            )
            .unwrap();
        }
    }
    if let Err(e) = r {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
