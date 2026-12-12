//! Python bindings of the FEBio-Rust FE core (ROADMAP 4.10): the extension module
//! `febio_rs._core`. The Python package wraps it in `febio_rs.core` (see python/README.md).
//!
//! `solve` reads a `.feb` file (or its text), runs the static solver with the GIL released
//! (threads of a Python process can solve models side by side) and returns a dict of NumPy
//! arrays and plain values. With `plot` / `log` paths it also writes FEBio's plot file and
//! the log file's data records (`febio_core::output`).
use febio_core::solver::StaticSolver;
use numpy::{IntoPyArray, PyArray2, PyArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::Path;

/// everything `solve` hands back, built without the GIL
struct Outcome {
    error: Option<String>,
    /// plot format written ("xplt" / "vtk"), None without a plot file
    plot_format: Option<&'static str>,
    neq: usize,
    node_ids: Vec<i64>,
    u: Vec<f64>,
    x0: Vec<f64>,
    /// time, iterations, reformations, rhs evaluations, augmentations, retries
    steps: Vec<(f64, usize, usize, usize, usize, usize)>,
    /// rigid material id, position, rotation quaternion (x, y, z, w)
    rigid: Vec<(i64, [f64; 3], [f64; 4])>,
    qoi: febio_core::solver::Qoi,
    /// heap bytes of the solver's large buffers, by part
    memory: Vec<(String, usize)>,
    elapsed: f64,
}

fn run(
    path: Option<String>,
    text: Option<String>,
    threads: usize,
    plot: Option<String>,
    plot_format: Option<String>,
    log: Option<String>,
    record: Option<String>,
) -> Result<Outcome, String> {
    let (m, name, src) = match (path, text) {
        (Some(p), None) => {
            let src = std::fs::read(&p).map_err(|e| format!("{p}: {e}"))?;
            let m = febio_core::read_file(&p).map_err(|e| format!("{p}: {e}"))?;
            (m, p, src)
        }
        (None, Some(t)) => (
            febio_core::read_str(&t).map_err(|e| e.to_string())?,
            "<text>".to_string(),
            t.into_bytes(),
        ),
        _ => return Err("pass exactly one of path and text".into()),
    };
    let t0 = std::time::Instant::now();
    let mut s = StaticSolver::new(&m, threads.max(1))?;
    use febio_core::output::{Output, PlotFormat};
    let format = match plot_format.as_deref() {
        Some(f) => PlotFormat::parse(f)?,
        None => PlotFormat::of_model(&m)?,
    };
    let written = plot.as_ref().map(|_| match format {
        PlotFormat::Xplt => "xplt",
        PlotFormat::Vtk => "vtk",
        PlotFormat::VtkGz => "vtk.gz",
    });
    if plot.is_some() || log.is_some() || record.is_some() {
        let mut o = Output::with_format(
            &m,
            plot.as_deref().map(Path::new),
            format,
            log.as_deref().map(Path::new),
        )?;
        if let Some(r) = &record {
            let meta = febio_core::output::record_meta(&name, &src, s.neq, threads.max(1));
            o = o.with_record(Path::new(r), &meta)?;
        }
        s.output = Some(Box::new(o));
    }
    drop(src);
    let error = s.solve().err().map(|e| e.to_string());
    let elapsed = t0.elapsed().as_secs_f64();
    if let Some(o) = s.output.as_mut() {
        let status = if error.is_none() { "normal" } else { "error" };
        o.finish_record(status, elapsed)?;
    }
    let rigid = s
        .rigid
        .bodies
        .iter()
        .map(|b| {
            (
                m.materials[b.material].id.unwrap_or(-1),
                b.rt,
                [b.q.x, b.q.y, b.q.z, b.q.w],
            )
        })
        .collect();
    Ok(Outcome {
        error,
        plot_format: written,
        neq: s.neq,
        node_ids: m.node_ids.clone(),
        u: s.u.iter().flatten().copied().collect(),
        x0: m.nodes.iter().flatten().copied().collect(),
        steps: s
            .steps
            .iter()
            .map(|st| {
                (
                    st.time,
                    st.iterations,
                    st.reformations,
                    st.rhs_evaluations,
                    st.augmentations,
                    st.retries,
                )
            })
            .collect(),
        rigid,
        qoi: s.qoi(),
        memory: s.memory(),
        elapsed,
    })
}

fn nx3<'py>(py: Python<'py>, v: Vec<f64>) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let n = v.len() / 3;
    v.into_pyarray(py)
        .reshape([n, 3])
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Solve a model with the Rust static solver.
///
/// path / text   the .feb file, or its text (exactly one)
/// threads       worker threads (results do not depend on it)
/// plot, log     write FEBio's plot file / the log file's data records there
/// plot_format   "xplt" or "vtk" (ASCII, plot names the stem); None: the model's
///               `<plotfile type>`
/// record        write the per-step QoI record (CSV: ROM, IDP, facet force) there
///
/// Returns a dict: ok, error, equations, elapsed (s), plot_format ("xplt", "vtk" or None),
/// node_ids (n), x0 (n x 3),
/// u (n x 3, final displacements), steps (list of dict(time, iterations, reformations,
/// rhs_evaluations, augmentations, retries)), rigid (list of dict(id, position, q)),
/// qoi (dict(rom_deg={id: deg}, idp={material: mean pressure}, facet_force={surface: |F|})),
/// memory (dict: heap bytes of the solver's large buffers by part, at the end of the run).
/// A run that stops early (no convergence) returns ok=False with the state reached;
/// errors in the input raise ValueError.
#[pyfunction]
#[pyo3(signature = (path=None, *, text=None, threads=1, plot=None, plot_format=None, log=None, record=None))]
fn solve<'py>(
    py: Python<'py>,
    path: Option<String>,
    text: Option<String>,
    threads: usize,
    plot: Option<String>,
    plot_format: Option<String>,
    log: Option<String>,
    record: Option<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let o = py
        .detach(|| run(path, text, threads, plot, plot_format, log, record))
        .map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("ok", o.error.is_none())?;
    d.set_item("error", o.error)?;
    d.set_item("equations", o.neq)?;
    d.set_item("elapsed", o.elapsed)?;
    d.set_item("plot_format", o.plot_format)?;
    let mem = PyDict::new(py);
    for (k, v) in &o.memory {
        mem.set_item(k, v)?;
    }
    d.set_item("memory", mem)?;
    d.set_item("node_ids", o.node_ids.into_pyarray(py))?;
    d.set_item("x0", nx3(py, o.x0)?)?;
    d.set_item("u", nx3(py, o.u)?)?;
    let steps = o
        .steps
        .iter()
        .map(|&(t, it, rf, rhs, aug, rt)| {
            let s = PyDict::new(py);
            s.set_item("time", t)?;
            s.set_item("iterations", it)?;
            s.set_item("reformations", rf)?;
            s.set_item("rhs_evaluations", rhs)?;
            s.set_item("augmentations", aug)?;
            s.set_item("retries", rt)?;
            Ok(s)
        })
        .collect::<PyResult<Vec<_>>>()?;
    d.set_item("steps", steps)?;
    let rigid = o
        .rigid
        .iter()
        .map(|(id, r, q)| {
            let b = PyDict::new(py);
            b.set_item("id", id)?;
            b.set_item("position", r.to_vec())?;
            b.set_item("q", q.to_vec())?;
            Ok(b)
        })
        .collect::<PyResult<Vec<_>>>()?;
    d.set_item("rigid", rigid)?;
    let q = PyDict::new(py);
    let rom = PyDict::new(py);
    for (id, v) in &o.qoi.rom_deg {
        rom.set_item(id.to_string(), v)?;
    }
    let idp = PyDict::new(py);
    for (name, sum, n) in &o.qoi.idp {
        idp.set_item(name, sum / *n as f64)?;
    }
    let ff = PyDict::new(py);
    for (name, f) in &o.qoi.facet_force {
        ff.set_item(name, (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt())?;
    }
    q.set_item("rom_deg", rom)?;
    q.set_item("idp", idp)?;
    q.set_item("facet_force", ff)?;
    d.set_item("qoi", q)?;
    Ok(d)
}

/// Read a .feb file: dict(node_ids (n), nodes (n x 3), materials [names], surfaces [names],
/// node_sets [names]). Raises ValueError on bad input.
#[pyfunction]
fn read<'py>(py: Python<'py>, path: String) -> PyResult<Bound<'py, PyDict>> {
    let m = py
        .detach(|| febio_core::read_file(&path).map_err(|e| format!("{path}: {e}")))
        .map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("node_ids", m.node_ids.clone().into_pyarray(py))?;
    d.set_item(
        "nodes",
        nx3(py, m.nodes.iter().flatten().copied().collect())?,
    )?;
    let mats: Vec<String> = m
        .materials
        .iter()
        .map(|x| x.name.clone().unwrap_or_default())
        .collect();
    d.set_item("materials", mats)?;
    d.set_item("surfaces", m.surface_order.clone())?;
    d.set_item("node_sets", m.node_set_order.clone())?;
    Ok(d)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(solve, m)?)?;
    m.add_function(wrap_pyfunction!(read, m)?)?;
    m.add("__version__", include_str!("../../../VERSION").trim())?;
    Ok(())
}
