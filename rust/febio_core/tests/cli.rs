//! The febio-rs executable (ROADMAP 5.4): FEBio-style log and plot file, exit status.
mod common;
use common::cube;
use std::process::Command;

#[test]
fn febio_rs_runs_a_model_like_febio() {
    let dir = std::env::temp_dir().join(format!("febio_rs_cli_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let feb = dir.join("cube.feb");
    std::fs::write(&feb, cube(1.2, "")).unwrap();
    let exe = env!("CARGO_BIN_EXE_febio-rs");
    let run = |threads: &str| {
        Command::new(exe)
            .args(["-i", feb.to_str().unwrap(), "-threads", threads, "-silent"])
            .status()
            .unwrap()
    };
    assert!(run("1").success());
    let log1 = std::fs::read_to_string(dir.join("cube.log")).unwrap();
    let plot1 = std::fs::read(dir.join("cube.xplt")).unwrap();
    assert!(run("3").success());
    let log3 = std::fs::read_to_string(dir.join("cube.log")).unwrap();
    let plot3 = std::fs::read(dir.join("cube.xplt")).unwrap();
    // the plot does not depend on the thread count; the log only in its timings
    assert_eq!(plot1, plot3);
    let no_times = |s: &str| {
        s.lines()
            .filter(|l| !l.contains(" sec)"))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(no_times(&log1), no_times(&log3));
    // FEBio's structure: equations, one block per step and iteration, statistics, banner
    assert!(log1.contains("\tNr of equations ........................... : "));
    let steps = log1.matches("------- converged at time : ").count();
    assert!(steps > 0);
    assert_eq!(log1.matches("===== beginning time step ").count(), steps);
    let iters = log1.matches(" Nonlinear solution status: time= ").count();
    assert!(log1.contains(&format!(
        "\tTotal number of equilibrium iterations ............ : {iters}\n"
    )));
    assert!(log1.contains(&format!(
        "\tNumber of time steps completed .................... : {steps}\n"
    )));
    assert!(log1
        .trim_end()
        .ends_with("N O R M A L   T E R M I N A T I O N"));
    // bad input: exit status 2, no log
    let bad = dir.join("bad.feb");
    std::fs::write(&bad, "<febio_spec version='4.0'><Nonsense/></febio_spec>").unwrap();
    let st = Command::new(exe)
        .args(["-i", bad.to_str().unwrap(), "-silent"])
        .output()
        .unwrap();
    assert_eq!(st.status.code(), Some(2));
    std::fs::remove_dir_all(&dir).ok();
}
