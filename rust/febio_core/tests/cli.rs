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
    let qoi1 = std::fs::read_to_string(dir.join("cube.qoi.csv")).unwrap();
    assert!(run("3").success());
    let log3 = std::fs::read_to_string(dir.join("cube.log")).unwrap();
    let plot3 = std::fs::read(dir.join("cube.xplt")).unwrap();
    let qoi3 = std::fs::read_to_string(dir.join("cube.qoi.csv")).unwrap();
    // QoI record: metadata, header, one row per state (step 0 too), status; the rows do
    // not depend on the thread count
    let sha = febio_core::output::sha256_hex(&std::fs::read(&feb).unwrap());
    assert!(qoi1.contains(&format!("# input_sha256: {sha}\n")));
    assert!(qoi1.contains("# threads: 1\n") && qoi3.contains("# threads: 3\n"));
    assert!(qoi1.contains("\n# status: normal\n"));
    let rows = |s: &str| {
        s.lines()
            .filter(|l| !l.starts_with('#'))
            .map(String::from)
            .collect::<Vec<_>>()
    };
    let (r1, r3) = (rows(&qoi1), rows(&qoi3));
    assert_eq!(r1, r3);
    assert!(r1[0].starts_with("step,time,iterations,reformations,retries"));
    assert!(r1[1].starts_with("0,0,0,0,0"));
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
    // -qoi none: no record
    std::fs::remove_file(dir.join("cube.qoi.csv")).unwrap();
    let st = Command::new(exe)
        .args(["-i", feb.to_str().unwrap(), "-qoi", "none", "-silent"])
        .status()
        .unwrap();
    assert!(st.success() && !dir.join("cube.qoi.csv").exists());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn sha256_known_answers() {
    use febio_core::output::sha256_hex;
    // FIPS 180-4 examples: one block, two blocks, and the empty string
    assert_eq!(
        sha256_hex(b"abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(
        sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
}
