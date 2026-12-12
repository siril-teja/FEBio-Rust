//! febio-rs: run a .feb model with the Rust FE core, FEBio style (ROADMAP 5.4).
//!
//! usage: febio-rs -i FILE.feb [-o FILE.log] [-p FILE.xplt] [-threads N] [-silent]
//!
//! Writes FEBio's log file (step and iteration lines, `<logfile>` data records, iteration
//! statistics, timings and the termination banner) and plot file, by default next to the
//! model as FILE.log / FILE.xplt. Exit status 0 on normal termination, 1 on an error
//! termination, 2 on bad input. Results do not depend on the thread count.
use febio_core::output::Output;
use febio_core::solver::StaticSolver;
use std::path::{Path, PathBuf};
use std::process::exit;

const USAGE: &str =
    "usage: febio-rs -i FILE.feb [-o FILE.log] [-p FILE.xplt] [-threads N] [-silent]";

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mut input, mut log, mut plot) = (None::<PathBuf>, None::<PathBuf>, None::<PathBuf>);
    let (mut threads, mut silent) = (
        std::thread::available_parallelism().map_or(1, |n| n.get()),
        false,
    );
    let mut i = 0;
    let val = |i: usize| -> &str {
        a.get(i + 1).map(String::as_str).unwrap_or_else(|| {
            eprintln!("{USAGE}");
            exit(2)
        })
    };
    while i < a.len() {
        match a[i].as_str() {
            "-i" => input = Some(val(i).into()),
            "-o" => log = Some(val(i).into()),
            "-p" => plot = Some(val(i).into()),
            "-threads" | "--threads" => {
                threads = val(i).parse().unwrap_or_else(|_| {
                    eprintln!("{USAGE}");
                    exit(2)
                })
            }
            "-silent" => {
                silent = true;
                i += 1;
                continue;
            }
            "-h" | "-help" | "--help" => {
                println!("{USAGE}");
                return;
            }
            o if o.ends_with(".feb") && input.is_none() => {
                input = Some(o.into());
                i += 1;
                continue;
            }
            o => {
                eprintln!("unknown option {o}\n{USAGE}");
                exit(2)
            }
        }
        i += 2;
    }
    let Some(input) = input else {
        eprintln!("{USAGE}");
        exit(2)
    };
    let log = log.unwrap_or_else(|| input.with_extension("log"));
    let plot = plot.unwrap_or_else(|| input.with_extension("xplt"));
    let fail = |e: String| -> ! {
        eprintln!("{}: {e}", input.display());
        exit(2)
    };
    let m = febio_core::read_file(&input).unwrap_or_else(|e| fail(e.to_string()));
    let mut s = StaticSolver::new(&m, threads.max(1)).unwrap_or_else(|e| fail(e));
    let o =
        Output::new(&m, Some(Path::new(&plot)), Some(Path::new(&log))).unwrap_or_else(|e| fail(e));
    s.output = Some(Box::new(o));
    let t0 = std::time::Instant::now();
    let r = s.solve();
    let it: usize = s.steps.iter().map(|x| x.iterations).sum();
    if !silent {
        println!(
            "{}: {} equations, {} steps, {it} iterations, {:.3} s on {threads} threads",
            input.display(),
            s.neq,
            s.steps.len(),
            t0.elapsed().as_secs_f64()
        );
    }
    match r {
        Ok(()) => {
            if !silent {
                println!(" N O R M A L   T E R M I N A T I O N");
            }
        }
        Err(e) => {
            eprintln!("{e}\n E R R O R   T E R M I N A T I O N");
            exit(1)
        }
    }
}
