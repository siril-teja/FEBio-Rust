//! Plot and log output (ROADMAP 4.9). The chunk layout and values were checked against
//! FEBio's own files with rust/bench/core/xplt_compare.py; here: a homogeneous stretch
//! whose stresses, reactions and data records are known.
use febio_core::output::Output;
use febio_core::read_str;
use febio_core::solver::StaticSolver;

mod common;
use common::cube;

/// (id, payload) of the chunks in buf
fn chunks(buf: &[u8]) -> Vec<(u32, &[u8])> {
    let mut out = Vec::new();
    let mut p = 0;
    while p + 8 <= buf.len() {
        let id = u32::from_le_bytes(buf[p..p + 4].try_into().unwrap());
        let n = u32::from_le_bytes(buf[p + 4..p + 8].try_into().unwrap()) as usize;
        out.push((id, &buf[p + 8..p + 8 + n]));
        p += 8 + n;
    }
    assert_eq!(p, buf.len(), "chunk sizes do not add up");
    out
}

fn child(buf: &[u8], id: u32) -> &[u8] {
    chunks(buf)
        .into_iter()
        .find(|c| c.0 == id)
        .unwrap_or_else(|| panic!("no chunk {id:08x}"))
        .1
}

fn floats(b: &[u8]) -> Vec<f32> {
    b.chunks(4)
        .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

/// region data of the var-th variable of a state data class
fn var_data(class: &[u8], var: usize) -> Vec<(u32, Vec<f32>)> {
    let v = chunks(class)
        .into_iter()
        .filter(|c| c.0 == 0x0202_0001)
        .nth(var)
        .unwrap()
        .1;
    chunks(child(v, 0x0202_0003))
        .into_iter()
        .map(|(r, d)| (r, floats(d)))
        .collect()
}

#[test]
fn plot_and_log_of_a_uniaxial_stretch() {
    let lam = 1.2;
    let out = r#"<Output><plotfile type="febio"><var type="displacement"/>
<var type="reaction forces"/><var type="stress"/><var type="relative volume"/>
<var type="not a variable"/></plotfile>
<logfile><node_data data="uz;Rz">27</node_data><element_data data="sz;J" delim=",">1,8</element_data></logfile></Output>
</febio_spec>"#;
    let txt = cube(
        lam,
        "<dtol>1e-10</dtol><etol>1e-14</etol><rtol>1e-14</rtol>",
    )
    .replace("</febio_spec>", out);
    let m = read_str(&txt).unwrap();
    let dir = std::env::temp_dir().join(format!("febio_rs_out_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (pp, lp) = (dir.join("c.xplt"), dir.join("c.log"));
    let mut s = StaticSolver::new(&m, 2).unwrap();
    s.output = Some(Box::new(Output::new(&m, Some(&pp), Some(&lp)).unwrap()));
    s.solve().unwrap();

    // analytic state: lateral stretch l, sigma_zz
    let (e, v) = (1.0f64, 0.3f64);
    let (mu, la) = (e / (2.0 * (1.0 + v)), e * v / ((1.0 + v) * (1.0 - 2.0 * v)));
    let mut l = 1.0f64;
    for _ in 0..50 {
        let f = mu * (l * l - 1.0) + la * (lam * l * l).ln();
        l -= f / (2.0 * mu * l + 2.0 * la / l);
    }
    let j = lam * l * l;
    let szz = mu / j * (lam * lam - 1.0) + la * j.ln() / j;

    let buf = std::fs::read(&pp).unwrap();
    assert_eq!(&buf[..4], &0x0046_4542u32.to_le_bytes());
    let top = chunks(&buf[4..]);
    let ids: Vec<u32> = top.iter().map(|c| c.0).collect();
    assert_eq!(
        ids,
        [
            0x0100_0000,
            0x0104_0000,
            0x0200_0000,
            0x0200_0000,
            0x0200_0000,
            0x0200_0000,
            0x0200_0000
        ]
    );
    // dictionary: 2 nodal + 2 domain variables (the unknown one skipped)
    let dic = child(top[0].1, 0x0102_0000);
    assert_eq!(chunks(child(dic, 0x0102_3000)).len(), 2);
    assert_eq!(chunks(child(dic, 0x0102_4000)).len(), 2);
    // mesh: 27 nodes, one hex domain of 8 elements, the named <Nodes> + 4 node sets
    let mesh = top[1].1;
    let nodes = child(child(mesh, 0x0104_1000), 0x0104_1200);
    assert_eq!(nodes.len(), 27 * 16);
    assert_eq!(chunks(child(mesh, 0x0104_4000)).len(), 5);
    let dom = child(child(mesh, 0x0104_2000), 0x0104_2100);
    assert_eq!(chunks(child(dom, 0x0104_2200)).len(), 8);

    let times: Vec<f32> = top[2..]
        .iter()
        .map(|c| floats(child(child(c.1, 0x0201_0000), 0x0201_0002))[0])
        .collect();
    assert_eq!(times, [0.0, 0.25, 0.5, 0.75, 1.0]);
    let last = child(top[6].1, 0x0202_0000);
    let nd = child(last, 0x0202_0300);
    let u = &var_data(nd, 0)[0].1;
    for (k, uk) in s.u.iter().enumerate() {
        for i in 0..3 {
            assert_eq!(u[3 * k + i], uk[i] as f32);
        }
    }
    // reactions: the top face carries sigma_zz times its current area l^2; FEBio stores
    // -m_Fr, minus the internal force, so a tensile reaction is negative
    let r = &var_data(nd, 1)[0].1;
    let fz: f64 = m
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, x)| x[2] == 1.0)
        .map(|(k, _)| r[3 * k + 2] as f64)
        .sum();
    assert!(
        (fz + szz * l * l).abs() < 1e-5 * szz,
        "{fz} vs {}",
        -szz * l * l
    );
    let el = child(last, 0x0202_0400);
    let st = var_data(el, 0);
    assert_eq!(st[0].0, 1);
    for e in 0..8 {
        let sg = &st[0].1[6 * e..6 * e + 6];
        assert!((sg[2] as f64 - szz).abs() < 1e-5 * szz);
        assert!(sg[0].abs() < 1e-6 && sg[3].abs() < 1e-6);
    }
    let jv = var_data(el, 1);
    assert!(jv[0].1.iter().all(|&x| (x as f64 - j).abs() < 1e-6));
    // the initial state: zero stress, J = 1
    let first = child(child(top[2].1, 0x0202_0000), 0x0202_0400);
    assert!(var_data(first, 0)[0].1.iter().all(|&x| x == 0.0));
    assert!(var_data(first, 1)[0].1.iter().all(|&x| x == 1.0));

    // log: two records per state, FEBio's layout
    let log = std::fs::read_to_string(&lp).unwrap();
    assert_eq!(log.matches("Data Record #").count(), 10);
    let tail = log.rsplit("Data Record #2").next().unwrap();
    let lines: Vec<&str> = tail.lines().collect();
    assert_eq!(lines[2], "Step = 4");
    assert_eq!(lines[3], "Time = 1");
    assert_eq!(lines[4], "Data = sz;J");
    let v: Vec<f64> = lines[5].split(',').map(|t| t.parse().unwrap()).collect();
    assert_eq!(v[0], 1.0);
    assert!((v[1] - szz).abs() < 1e-9 * szz && (v[2] - j).abs() < 1e-9);
    assert!(lines[6].starts_with("8,"));
    let node = log
        .rsplit("Data = uz;Rz\n")
        .next()
        .unwrap()
        .lines()
        .next()
        .unwrap();
    let nv: Vec<f64> = node.split(' ').map(|t| t.parse().unwrap()).collect();
    assert_eq!(nv[0], 27.0);
    assert!((nv[1] - (lam - 1.0)).abs() < 1e-12);
    std::fs::remove_dir_all(&dir).ok();
}

/// ASCII VTK output (FEBio's VTKPlotFile layout) with <plot_stride>: the initial state,
/// every stride-th step and the last step
#[test]
fn vtk_plot_with_stride() {
    use febio_core::output::PlotFormat;
    let out = r#"<Output><plotfile type="vtk"><var type="displacement"/>
<var type="reaction forces"/><var type="stress"/><var type="relative volume"/></plotfile></Output>
</febio_spec>"#;
    let txt = cube(1.2, "")
        .replace(
            "<analysis>STATIC</analysis>",
            "<analysis>STATIC</analysis><plot_stride>3</plot_stride>",
        )
        .replace("</febio_spec>", out);
    let m = read_str(&txt).unwrap();
    assert_eq!(PlotFormat::of_model(&m).unwrap(), PlotFormat::Vtk);
    let dir = std::env::temp_dir().join(format!("febio_rs_vtk_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = StaticSolver::new(&m, 2).unwrap();
    s.output = Some(Box::new(
        Output::new(&m, Some(&dir.join("c.vtk")), None).unwrap(),
    ));
    s.solve().unwrap();
    // 4 steps of 0.25, stride 3: t = 0, 0.75 and the last step
    let series = std::fs::read_to_string(dir.join("c.vtk.series")).unwrap();
    for (k, t) in ["0", "0.75", "1"].iter().enumerate() {
        assert!(series.contains(&format!("\"name\": \"c.{k}.vtk\", \"time\": {t} ")));
    }
    assert!(!dir.join("c.3.vtk").exists());
    let v = std::fs::read_to_string(dir.join("c.2.vtk")).unwrap();
    let lines: Vec<&str> = v.lines().collect();
    assert_eq!(lines[0], "# vtk DataFile Version 3.0");
    assert_eq!(lines[1], "time 1");
    assert!(lines.contains(&"POINTS 27 float"));
    assert!(lines.contains(&"CELLS 8 72"));
    assert!(lines.contains(&"POINT_DATA 27"));
    assert!(lines.contains(&"CELL_DATA 8"));
    // displacements: float32, exactly as solved
    let at = |key: &str| lines.iter().position(|l| *l == key).unwrap() + 1;
    let d0 = at("VECTORS displacement float");
    for (k, uk) in s.u.iter().enumerate() {
        let got: Vec<f32> = lines[d0 + k]
            .split(' ')
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(got, uk.map(|x| x as f32));
    }
    // uniform stress, 6 components xx yy zz xy yz xz: every cell has the same sigma_zz
    let s0 = at("FIELD FieldData 1") + 1;
    assert_eq!(lines[s0 - 1], "stress 6 8 float");
    let szz: Vec<f32> = (0..8)
        .map(|e| {
            let c: Vec<&str> = lines[s0 + e].split(' ').collect();
            assert_eq!(c.len(), 6);
            c[2].parse().unwrap()
        })
        .collect();
    assert!(szz
        .iter()
        .all(|&x| (x - szz[0]).abs() < 1e-5 * szz[0].abs()));
    assert!(szz[0] > 0.0);
    // vtk.gz: the same files, gzip-compressed
    let gzdir = dir.join("gz");
    std::fs::create_dir_all(&gzdir).unwrap();
    let mut g = StaticSolver::new(&m, 2).unwrap();
    g.output = Some(Box::new(
        Output::with_format(&m, Some(&gzdir.join("c.vtk")), PlotFormat::VtkGz, None).unwrap(),
    ));
    g.solve().unwrap();
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut flate2::read::GzDecoder::new(std::fs::File::open(gzdir.join("c.2.vtk.gz")).unwrap()),
        &mut text,
    )
    .unwrap();
    assert_eq!(text, v);
    // the series lists the plain names: ParaView reads the files after `gunzip`
    let series = std::fs::read_to_string(gzdir.join("c.vtk.series")).unwrap();
    assert!(series.contains("\"c.2.vtk\"") && !series.contains(".gz"));
}

/// contact surfaces in the VTK output (ROADMAP 6.5): their own grid per state
#[test]
fn vtk_contact_surfaces() {
    let txt = include_str!("data/blocks_contact.feb");
    let m = read_str(txt).unwrap();
    let mut files = Vec::new();
    for threads in [1, 3] {
        let dir =
            std::env::temp_dir().join(format!("febio_rs_vtkc_{}_{threads}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut s = StaticSolver::new(&m, threads).unwrap();
        s.output = Some(Box::new(
            Output::new(&m, Some(&dir.join("b.vtk")), None).unwrap(),
        ));
        s.solve().unwrap();
        let series = std::fs::read_to_string(dir.join("b.surface.vtk.series")).unwrap();
        // one surface file per state, like the solid files
        let solid = std::fs::read_to_string(dir.join("b.vtk.series")).unwrap();
        let n = solid.matches("\"name\"").count();
        assert!(n >= 3);
        assert_eq!(series.matches("\"name\"").count(), n);
        files.push(std::fs::read_to_string(dir.join(format!("b.surface.{}.vtk", n - 1))).unwrap());
        std::fs::remove_dir_all(&dir).ok();
    }
    assert_eq!(
        files[0], files[1],
        "surface output depends on the thread count"
    );
    let v = &files[0];
    // both surfaces' facets, with all four variables
    let nf: usize = ["lower_top", "upper_bottom"]
        .iter()
        .map(|n| m.surfaces[*n].len())
        .sum();
    assert!(v.contains(&format!("\nCELL_DATA {nf}\n")));
    for a in [
        "SCALARS surface_id int",
        "SCALARS contact_gap float",
        "SCALARS contact_pressure float",
        "VECTORS contact_traction float",
        "VECTORS contact_force float",
        "VECTORS displacement float",
    ] {
        assert!(v.contains(a), "{a}");
    }
    // the blocks are pressed together: some facet carries pressure
    let lines: Vec<&str> = v.lines().collect();
    let i = lines
        .iter()
        .position(|l| l.starts_with("SCALARS contact_pressure"))
        .unwrap()
        + 2;
    let pmax = lines[i..i + nf]
        .iter()
        .map(|l| l.parse::<f64>().unwrap())
        .fold(0.0, f64::max);
    assert!(pmax > 0.0);
}
