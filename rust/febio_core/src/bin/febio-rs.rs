//! febio-rs: run a .feb model with the Rust FE core, FEBio style (ROADMAP 5.4).
//!
//! usage: febio-rs -i FILE.feb [-o FILE.log] [-p FILE.xplt] [-plot-format xplt|vtk|vtk.gz|none]
//!                 [-qoi FILE|none] [-threads N] [-silent] [-solution-norm] [-version]
//!
//! Writes FEBio's log file (step and iteration lines, `<logfile>` data records, iteration
//! statistics, timings and the termination banner) and plot file, by default next to the
//! model as FILE.log / FILE.xplt. The plot format follows the model's `<plotfile type>`
//! unless `-plot-format` sets it: `vtk` writes ASCII FILE.N.vtk per state plus
//! FILE.vtk.series (`vtk.gz`: the same files gzip-compressed), `none` writes no plot file (batch runs that need only the log).
//! `-qoi` sets the per-step QoI record (ROM, IDP, facet force; CSV), FILE.qoi.csv by
//! default. `-solution-norm` prints `solution_norm = X` (L2 norm of the total solution vector,
//! FEBio's test-suite data value) after the run. Exit status 0 on normal termination, 1 on an error termination, 2 on bad
//! input. Results do not depend on the thread count.
use febio_core::output::{record_meta, Output, PlotFormat, VERSION};
use febio_core::solver::StaticSolver;
use std::path::{Path, PathBuf};
use std::process::exit;

const USAGE: &str = "usage: febio-rs -i FILE.feb [-o FILE.log] [-p FILE.xplt] \
                     [-plot-format xplt|vtk|vtk.gz|none] [-qoi FILE|none] [-threads N] [-silent] [-solution-norm] [-version]";

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mut input, mut log, mut plot) = (None::<PathBuf>, None::<PathBuf>, None::<PathBuf>);
    let mut format: Option<Option<PlotFormat>> = None;
    let mut qoi: Option<Option<PathBuf>> = None;
    let mut norm = false;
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
            "-plot-format" | "--plot-format" => {
                format = Some(match val(i) {
                    "none" => None,
                    f => Some(PlotFormat::parse(f).unwrap_or_else(|e| {
                        eprintln!("{e}\n{USAGE}");
                        exit(2)
                    })),
                })
            }
            "-qoi" | "--qoi" => {
                qoi = Some(match val(i) {
                    "none" => None,
                    f => Some(f.into()),
                })
            }
            "-threads" | "--threads" => {
                threads = val(i).parse().unwrap_or_else(|_| {
                    eprintln!("{USAGE}");
                    exit(2)
                })
            }
            "-solution-norm" => {
                norm = true;
                i += 1;
                continue;
            }
            "-silent" => {
                silent = true;
                i += 1;
                continue;
            }
            "-version" | "--version" | "-v" => {
                println!("febio-rs {}", VERSION.trim());
                return;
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
    let fail = |e: String| -> ! {
        eprintln!("{}: {e}", input.display());
        exit(2)
    };
    let m = febio_core::read_file(&input).unwrap_or_else(|e| fail(e.to_string()));
    let format = match format {
        Some(f) => f,
        None => Some(PlotFormat::of_model(&m).unwrap_or_else(|e| fail(e))),
    };
    let plot = plot.unwrap_or_else(|| {
        input.with_extension(match format {
            Some(PlotFormat::Vtk | PlotFormat::VtkGz) => "vtk",
            _ => "xplt",
        })
    });
    let mut s = StaticSolver::new(&m, threads.max(1)).unwrap_or_else(|e| fail(e));
    let o = Output::with_format(
        &m,
        format.map(|_| Path::new(&plot)),
        format.unwrap_or(PlotFormat::Xplt),
        Some(Path::new(&log)),
    )
    .unwrap_or_else(|e| fail(e));
    let o = match qoi.unwrap_or_else(|| Some(input.with_extension("qoi.csv"))) {
        Some(q) => o
            .with_record(
                &q,
                &record_meta(
                    &input.display().to_string(),
                    &std::fs::read(&input).unwrap_or_default(),
                    s.neq,
                    threads.max(1),
                ),
            )
            .unwrap_or_else(|e| fail(e)),
        None => o,
    };
    s.output = Some(Box::new(o));
    let t0 = std::time::Instant::now();
    let r = s.solve();
    let wall = t0.elapsed().as_secs_f64();
    if norm {
        println!("solution_norm = {:.12e}", s.solution_norm());
    }
    if let Some(o) = s.output.as_mut() {
        let status = if r.is_ok() { "normal" } else { "error" };
        if let Err(e) = o.finish_record(status, wall) {
            eprintln!("{e}");
        }
    }
    let it: usize = s.steps.iter().map(|x| x.iterations).sum();
    if !silent {
        println!(
            "{}: {} equations, {} steps, {it} iterations, {:.3} s on {threads} threads",
            input.display(),
            s.neq,
            s.steps.len(),
            wall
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
