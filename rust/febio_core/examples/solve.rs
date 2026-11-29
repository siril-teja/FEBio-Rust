//! Solve a .feb model with the Rust static solver (ROADMAP 4.1a).
//!
//! usage: solve FILE.feb [OUT] [--threads N] [--log]
//!
//! Prints one line per converged step (time, iterations, reformations, residual
//! evaluations, retries); with OUT, writes the final nodal displacements
//! (`id ux uy uz`, 17 significant digits).
use febio_core::solver::StaticSolver;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut pos = Vec::new();
    let (mut threads, mut log) = (1usize, false);
    let mut i = 1;
    while i < a.len() {
        match a[i].as_str() {
            "--threads" => {
                threads = a[i + 1].parse().unwrap();
                i += 1;
            }
            "--log" => log = true,
            s => pos.push(s.to_string()),
        }
        i += 1;
    }
    let m = febio_core::read_file(&pos[0]).unwrap_or_else(|e| panic!("{e}"));
    let t0 = std::time::Instant::now();
    let mut s = StaticSolver::new(&m, threads).unwrap_or_else(|e| panic!("{e}"));
    s.log = log;
    let r = s.solve();
    for st in &s.steps {
        println!(
            "step {:.12} {} {} {} {}",
            st.time, st.iterations, st.reformations, st.rhs_evaluations, st.retries
        );
    }
    println!(
        "equations {} time {:.3}s",
        s.neq,
        t0.elapsed().as_secs_f64()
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
