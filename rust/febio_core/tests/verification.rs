//! Analytical verification (ROADMAP 4.12, OPEN_ITEMS V7): the core against closed-form solutions, not
//! against FEBio. Each test states the exact solution it checks and why the tolerance is
//! what it is.
//!
//! | test                          | exact solution                                    |
//! |-------------------------------|---------------------------------------------------|
//! | `patch_test_*`                | affine deformation, any F, distorted mesh         |
//! | `neo_hookean_follower_tension`| uniaxial Cauchy stress under a follower pressure  |
//! | `lame_cylinder_converges`     | Lamé thick cylinder, second-order mesh convergence|
//! | `hertz_line_contact`          | Hertz cylinder on a flat: half-width, peak pressure|
//! | `sliding_block_coulomb`       | Coulomb block on a rigid base: Ft = mu Fn          |
//! | `rigid_wall_compression`      | block pressed on a rigid wall: affine, gap p A/(e A0)|
use febio_core::read_str;
use febio_core::solver::StaticSolver;

// ---------------------------------------------------------------- model builder

type V3 = [f64; 3];

#[derive(Default)]
struct Feb {
    nodes: Vec<V3>,
    /// (element type, domain name, material name, connectivity)
    blocks: Vec<(&'static str, String, String, Vec<Vec<usize>>)>,
    surfaces: Vec<(String, Vec<Vec<usize>>)>,
    nodesets: Vec<(String, Vec<usize>)>,
    materials: String,
    control: String,
    boundary: String,
    loads: String,
    contact: String,
    pairs: String,
    /// extra sections (e.g. `<Rigid>`)
    extra: String,
    curves: String,
}

impl Feb {
    fn add_node(&mut self, x: V3) -> usize {
        self.nodes.push(x);
        self.nodes.len() - 1
    }

    /// structured hex8 block: `map(i, j, k)` gives the node position; elements are
    /// renumbered to a positive Jacobian
    fn hex_block(
        &mut self,
        n: [usize; 3],
        map: impl Fn(usize, usize, usize) -> V3,
    ) -> (
        impl Fn(usize, usize, usize) -> usize + Copy,
        Vec<Vec<usize>>,
    ) {
        let base = self.nodes.len();
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    self.add_node(map(i, j, k));
                }
            }
        }
        let id = move |i: usize, j: usize, k: usize| base + i + (n[0] + 1) * (j + (n[1] + 1) * k);
        let mut el = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let mut e = vec![
                        id(i, j, k),
                        id(i + 1, j, k),
                        id(i + 1, j + 1, k),
                        id(i, j + 1, k),
                        id(i, j, k + 1),
                        id(i + 1, j, k + 1),
                        id(i + 1, j + 1, k + 1),
                        id(i, j + 1, k + 1),
                    ];
                    let x = |a: usize| self.nodes[e[a]];
                    if triple(sub(x(1), x(0)), sub(x(3), x(0)), sub(x(4), x(0))) < 0.0 {
                        e = [0, 3, 2, 1, 4, 7, 6, 5].iter().map(|&a| e[a]).collect();
                    }
                    el.push(e);
                }
            }
        }
        (id, el)
    }

    /// orient every facet so its normal points along `out(centroid)`
    fn surface(&mut self, name: &str, mut f: Vec<Vec<usize>>, out: impl Fn(V3) -> V3) {
        for q in f.iter_mut() {
            let x: Vec<V3> = q.iter().map(|&a| self.nodes[a]).collect();
            let c = x
                .iter()
                .fold([0.0; 3], |s, p| add(s, scale(*p, 1.0 / x.len() as f64)));
            let nrm = cross(sub(x[1], x[0]), sub(x[x.len() - 1], x[0]));
            if dot(nrm, out(c)) < 0.0 {
                q.reverse();
            }
        }
        self.surfaces.push((name.into(), f));
    }

    fn nodeset(&mut self, name: &str, pred: impl Fn(V3) -> bool) -> Vec<usize> {
        let v: Vec<usize> = (0..self.nodes.len())
            .filter(|&a| pred(self.nodes[a]))
            .collect();
        self.nodesets.push((name.into(), v.clone()));
        v
    }

    fn fix(&mut self, set: &str, dofs: [bool; 3]) {
        let b = |x: bool| x as i32;
        self.boundary += &format!(
            "<bc type=\"zero displacement\" node_set=\"{set}\"><x_dof>{}</x_dof><y_dof>{}</y_dof><z_dof>{}</z_dof></bc>\n",
            b(dofs[0]), b(dofs[1]), b(dofs[2])
        );
    }

    fn prescribe(&mut self, set: &str, dof: &str, value: f64, lc: usize) {
        self.boundary += &format!(
            "<bc type=\"prescribed displacement\" node_set=\"{set}\"><dof>{dof}</dof><value lc=\"{lc}\">{value:e}</value><relative>0</relative></bc>\n"
        );
    }

    fn text(&self) -> String {
        let mut s = String::from(
            "<?xml version=\"1.0\"?>\n<febio_spec version=\"4.0\"><Module type=\"solid\"/>\n",
        );
        s += &format!(
            "<Control>{}</Control>\n<Material>{}</Material>\n<Mesh><Nodes name=\"all\">\n",
            self.control, self.materials
        );
        for (a, x) in self.nodes.iter().enumerate() {
            s += &format!(
                "<node id=\"{}\">{:e},{:e},{:e}</node>\n",
                a + 1,
                x[0],
                x[1],
                x[2]
            );
        }
        s += "</Nodes>\n";
        let mut eid = 0;
        for (ty, name, _, el) in &self.blocks {
            s += &format!("<Elements type=\"{ty}\" name=\"{name}\">\n");
            for e in el {
                eid += 1;
                s += &format!("<elem id=\"{eid}\">{}</elem>\n", ids(e));
            }
            s += "</Elements>\n";
        }
        for (name, f) in &self.surfaces {
            s += &format!("<Surface name=\"{name}\">\n");
            for (k, q) in f.iter().enumerate() {
                let t = if q.len() == 4 { "quad4" } else { "tri3" };
                s += &format!("<{t} id=\"{}\">{}</{t}>\n", k + 1, ids(q));
            }
            s += "</Surface>\n";
        }
        for (name, v) in &self.nodesets {
            s += &format!("<NodeSet name=\"{name}\">{}</NodeSet>\n", ids(v));
        }
        s += &self.pairs;
        s += "</Mesh>\n<MeshDomains>";
        for (_, name, mat, _) in &self.blocks {
            s += &format!("<SolidDomain name=\"{name}\" mat=\"{mat}\"/>");
        }
        s += "</MeshDomains>\n";
        s += &format!("<Boundary>\n{}</Boundary>\n", self.boundary);
        if !self.loads.is_empty() {
            s += &format!("<Loads>{}</Loads>\n", self.loads);
        }
        if !self.contact.is_empty() {
            s += &format!("<Contact>{}</Contact>\n", self.contact);
        }
        s += &self.extra;
        s += &format!("<LoadData>{}</LoadData>\n</febio_spec>\n", self.curves);
        s
    }

    fn solve(&self, threads: usize) -> (febio_core::model::Model, Vec<V3>) {
        let m = read_str(&self.text()).unwrap();
        let u = {
            let mut s = StaticSolver::new(&m, threads).unwrap();
            s.solve().unwrap();
            s.u.clone()
        };
        (m, u)
    }
}

fn ids(v: &[usize]) -> String {
    v.iter()
        .map(|a| (a + 1).to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn control(steps: usize, extra: &str) -> String {
    format!(
        "<analysis>STATIC</analysis><time_steps>{steps}</time_steps><step_size>{}</step_size>\
         <solver type=\"solid\"><dtol>1e-10</dtol><etol>1e-14</etol><rtol>1e-14</rtol>{extra}\
         <qn_method type=\"BFGS\"><max_ups>10</max_ups></qn_method></solver>",
        1.0 / steps as f64
    )
}

fn neo_hookean(name: &str, e: f64, v: f64) -> String {
    format!("<material id=\"{name}\" name=\"{name}\" type=\"neo-Hookean\"><E>{e}</E><v>{v}</v></material>")
}

const RAMP: &str = "<load_controller id=\"1\" type=\"loadcurve\"><points><pt>0,0</pt><pt>1,1</pt></points></load_controller>";

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn triple(a: V3, b: V3, c: V3) -> f64 {
    dot(a, cross(b, c))
}

type M3 = [[f64; 3]; 3];

fn mul(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}
fn transpose(a: &M3) -> M3 {
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            t[i][j] = a[j][i];
        }
    }
    t
}
fn det(a: &M3) -> f64 {
    triple(a[0], a[1], a[2])
}
fn inverse(a: &M3) -> M3 {
    let d = det(a);
    let c = [cross(a[1], a[2]), cross(a[2], a[0]), cross(a[0], a[1])];
    // rows of a^-T are c / d, so a^-1 = c^T / d
    let mut r = transpose(&c);
    for row in r.iter_mut() {
        *row = scale(*row, 1.0 / d);
    }
    r
}

/// FEBio's compressible neo-Hookean first Piola stress P = J sigma F^-T with
/// sigma = mu/J (b - I) + lambda ln J / J I
fn neo_hookean_piola(f: &M3, e: f64, v: f64) -> M3 {
    let (mu, la) = (e / (2.0 * (1.0 + v)), e * v / ((1.0 + v) * (1.0 - 2.0 * v)));
    let j = det(f);
    let mut s = mul(f, &transpose(f));
    for (i, row) in s.iter_mut().enumerate() {
        for (k, x) in row.iter_mut().enumerate() {
            let d = if i == k { 1.0 } else { 0.0 };
            *x = mu * (*x - d) + la * j.ln() * d; // J sigma
        }
    }
    mul(&s, &transpose(&inverse(f)))
}

/// FEBio's Mooney-Rivlin (uncoupled, default pressure model U = k/2 (ln J)^2) first
/// Piola stress, written independently: with b~ = J^-2/3 F F^T, T = (c1 + c2 I1~) b~ -
/// c2 b~^2, sigma = 2/J dev(T) + k ln J / J I
fn mooney_rivlin_piola(f: &M3, c1: f64, c2: f64, k: f64) -> M3 {
    let j = det(f);
    let mut b = mul(f, &transpose(f));
    b = b.map(|r| r.map(|x| x * j.powf(-2.0 / 3.0)));
    let i1 = b[0][0] + b[1][1] + b[2][2];
    let b2 = mul(&b, &b);
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        for q in 0..3 {
            t[i][q] = (c1 + c2 * i1) * b[i][q] - c2 * b2[i][q];
        }
    }
    let tr = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
    let mut s = [[0.0; 3]; 3];
    for i in 0..3 {
        for q in 0..3 {
            let d = if i == q { 1.0 } else { 0.0 };
            s[i][q] = 2.0 * (t[i][q] - tr * d) + k * j.ln() * d; // J sigma
        }
    }
    mul(&s, &transpose(&inverse(f)))
}

const MOONEY_RIVLIN: (f64, f64, f64) = (0.3, 0.05, 20.0);

// ------------------------------------------------------------------ patch tests

/// Patch test: a cube meshed with distorted elements (interior nodes moved off the
/// grid, and tet10 interior edges curved), every boundary node prescribed to the affine
/// field u = (F - I) X with a general F (stretch, shear, J = 1.31). The exact solution is
/// the affine field everywhere, which every isoparametric element reproduces exactly, so
/// interior nodes must land on it to solver tolerance, and the reaction "virial"
/// sum_j R_j (x) X_j = integral of P over the reference volume = P V0 must match the
/// closed-form neo-Hookean first Piola stress.
fn patch_test(kind: &'static str, mooney_rivlin: bool) {
    let n = 3;
    let f: M3 = [[1.2, 0.15, 0.05], [-0.1, 0.95, 0.1], [0.05, 0.0, 1.1]];
    // deterministic interior perturbation, at most 0.25 h
    let jitter = |i: usize, j: usize, k: usize, c: usize| {
        let h = ((i * 73 + j * 151 + k * 283 + c * 37) % 97) as f64 / 97.0 - 0.5;
        0.5 * h / n as f64
    };
    let interior = |i: usize, j: usize, k: usize| {
        let ins = |a| a > 0 && a < 2 * n;
        ins(i) && ins(j) && ins(k)
    };
    // the grid is laid out at half spacing (index 2a) so tet10 midside nodes have indices
    let pos = |i: usize, j: usize, k: usize| {
        let mut x = [i as f64, j as f64, k as f64].map(|a| a / (2 * n) as f64);
        if interior(i, j, k) {
            // corners move up to 0.25 h; tet10 midside nodes (odd index) 0.05 h, which
            // curves interior edges without folding the element
            let w = if i % 2 + j % 2 + k % 2 == 0 { 1.0 } else { 0.2 };
            for (c, xc) in x.iter_mut().enumerate() {
                *xc += w * jitter(i, j, k, c);
            }
        }
        x
    };
    let mut b = Feb::default();
    let mut at = std::collections::HashMap::new();
    let mut node = |b: &mut Feb, i: usize, j: usize, k: usize| {
        *at.entry((i, j, k))
            .or_insert_with(|| b.add_node(pos(i, j, k)))
    };
    let mut el = Vec::new();
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let c = |a: usize, bb: usize, cc: usize| (2 * (i + a), 2 * (j + bb), 2 * (k + cc));
                let hex = [
                    c(0, 0, 0),
                    c(1, 0, 0),
                    c(1, 1, 0),
                    c(0, 1, 0),
                    c(0, 0, 1),
                    c(1, 0, 1),
                    c(1, 1, 1),
                    c(0, 1, 1),
                ];
                if kind == "hex8" {
                    el.push(
                        hex.iter()
                            .map(|&(a, bb, cc)| node(&mut b, a, bb, cc))
                            .collect::<Vec<_>>(),
                    );
                    continue;
                }
                // Freudenthal split into six tets along the 0-6 diagonal (conforming)
                let paths: [[usize; 3]; 6] = [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ];
                for p in paths {
                    let mut v = [0usize; 3];
                    let mut t = vec![(2 * i, 2 * j, 2 * k)];
                    for d in p {
                        v[d] = 1;
                        t.push(c(v[0], v[1], v[2]));
                    }
                    let xs: Vec<V3> = t
                        .iter()
                        .map(|&(a, bb, cc)| [a as f64, bb as f64, cc as f64])
                        .collect();
                    if triple(sub(xs[1], xs[0]), sub(xs[2], xs[0]), sub(xs[3], xs[0])) < 0.0 {
                        t.swap(1, 2);
                    }
                    if kind == "tet10" {
                        let mid = |a: (usize, usize, usize), bb: (usize, usize, usize)| {
                            ((a.0 + bb.0) / 2, (a.1 + bb.1) / 2, (a.2 + bb.2) / 2)
                        };
                        for (a, bb) in [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)] {
                            t.push(mid(t[a], t[bb]));
                        }
                    }
                    el.push(
                        t.iter()
                            .map(|&(a, bb, cc)| node(&mut b, a, bb, cc))
                            .collect(),
                    );
                }
            }
        }
    }
    // node positions in reference index space give the boundary flag
    let on_boundary: Vec<bool> = {
        let mut v = vec![false; b.nodes.len()];
        for (&(i, j, k), &a) in &at {
            v[a] = !interior(i, j, k);
        }
        v
    };
    b.blocks.push((kind, "b".into(), "m".into(), el));
    let (c1, c2, k) = MOONEY_RIVLIN;
    if mooney_rivlin {
        // uncoupled: hex8 runs the three-field domain by default; tet10 when asked
        b.materials = format!(
            "<material id=\"m\" name=\"m\" type=\"Mooney-Rivlin\">\
             <c1>{c1}</c1><c2>{c2}</c2><k>{k}</k></material>"
        );
        b.control = control(4, "") + "<use_three_field_tet>1</use_three_field_tet>";
    } else {
        b.materials = neo_hookean("m", 1.0, 0.3);
        b.control = control(4, "");
    }
    b.curves = RAMP.into();
    for (a, _) in on_boundary.iter().enumerate().filter(|(_, &on)| on) {
        let x = b.nodes[a];
        let set = format!("n{a}");
        b.nodesets.push((set.clone(), vec![a]));
        for (c, dof) in ["x", "y", "z"].iter().enumerate() {
            let u = dot(f[c], x) - x[c];
            b.prescribe(&set, dof, u, 1);
        }
    }
    let m = read_str(&b.text()).unwrap();
    let mut s = StaticSolver::new(&m, 2).unwrap();
    s.track_reactions = true;
    s.solve().unwrap();
    let mut err = 0.0f64;
    for (a, x) in b.nodes.iter().enumerate() {
        for c in 0..3 {
            err = err.max((s.u[a][c] - (dot(f[c], *x) - x[c])).abs());
        }
    }
    // the nearly incompressible Mooney-Rivlin (k / mu = 29) stops at a looser residual
    let tol = if mooney_rivlin { 5e-9 } else { 1e-10 };
    assert!(err < tol, "{kind}: affine field error {err:e}");
    // reaction virial against the closed-form first Piola stress (FEBio's reaction is
    // minus the internal force)
    let r = &s.react.as_ref().unwrap().node;
    let mut vir = [[0.0; 3]; 3];
    for (a, x) in b.nodes.iter().enumerate() {
        for i in 0..3 {
            for j in 0..3 {
                vir[i][j] -= r[a][i] * x[j];
            }
        }
    }
    let p = if mooney_rivlin {
        mooney_rivlin_piola(&f, c1, c2, k)
    } else {
        neo_hookean_piola(&f, 1.0, 0.3)
    };
    let scale_p = p.iter().flatten().fold(0.0f64, |s, x| s.max(x.abs()));
    let e = (0..9).fold(0.0f64, |e, q| {
        e.max((vir[q / 3][q % 3] - p[q / 3][q % 3]).abs())
    });
    assert!(e < 1e-9 * scale_p, "{kind}: virial {vir:?} vs P {p:?}");
}

#[test]
fn patch_test_hex8() {
    patch_test("hex8", false);
}

#[test]
fn patch_test_tet4() {
    patch_test("tet4", false);
}

#[test]
fn patch_test_tet10() {
    patch_test("tet10", false);
}

/// Mooney-Rivlin patch tests: the affine field has a uniform J, so the three-field
/// (mean dilatation) hex8 and tet10 domains must reproduce the closed form exactly
#[test]
fn patch_test_mooney_rivlin_hex8_three_field() {
    patch_test("hex8", true);
}

#[test]
fn patch_test_mooney_rivlin_tet4() {
    patch_test("tet4", true);
}

#[test]
fn patch_test_mooney_rivlin_tet10_three_field() {
    patch_test("tet10", true);
}

// --------------------------------------------- neo-Hookean closed form, follower load

/// Uniaxial tension by a follower pressure on the top face (Cauchy traction p on the
/// deformed area) at 30 % of E. Closed form: the stretches (lam, l) solve
/// sigma_zz = (mu (lam^2 - 1) + lambda ln J) / J = p and sigma_xx = 0 with J = lam l^2.
#[test]
fn neo_hookean_follower_tension() {
    let (e, v, p) = (1.0f64, 0.3f64, 0.3f64);
    let mut b = Feb::default();
    let (_, el) = b.hex_block([2, 2, 2], |i, j, k| {
        [i as f64 / 2.0, j as f64 / 2.0, k as f64 / 2.0]
    });
    let top: Vec<Vec<usize>> = el
        .iter()
        .filter_map(|h| {
            let q = vec![h[4], h[5], h[6], h[7]];
            q.iter().all(|&a| b.nodes[a][2] == 1.0).then_some(q)
        })
        .collect();
    b.surface("top", top, |_| [0.0, 0.0, 1.0]);
    b.blocks.push(("hex8", "b".into(), "m".into(), el));
    b.nodeset("x0", |x| x[0] == 0.0);
    b.nodeset("y0", |x| x[1] == 0.0);
    b.nodeset("z0", |x| x[2] == 0.0);
    b.fix("x0", [true, false, false]);
    b.fix("y0", [false, true, false]);
    b.fix("z0", [false, false, true]);
    b.materials = neo_hookean("m", e, v);
    b.control = control(6, "");
    b.curves = RAMP.into();
    // FEBio: a positive pressure pushes against the outward normal; tension is negative
    b.loads = format!(
        "<surface_load type=\"pressure\" surface=\"top\"><pressure lc=\"1\">{}</pressure><linear>0</linear><symmetric_stiffness>0</symmetric_stiffness></surface_load>",
        -p
    );
    let (_, u) = b.solve(1);
    let (mu, la) = (e / (2.0 * (1.0 + v)), e * v / ((1.0 + v) * (1.0 - 2.0 * v)));
    let (mut lz, mut l) = (1.2f64, 0.95f64);
    for _ in 0..50 {
        let j = lz * l * l;
        let f1 = mu * (lz * lz - 1.0) + la * j.ln() - p * j;
        let f2 = mu * (l * l - 1.0) + la * j.ln();
        // d/d lz, d/d l
        let (a11, a12) = (
            2.0 * mu * lz + la / lz - p * l * l,
            2.0 * la / l - 2.0 * p * lz * l,
        );
        let (a21, a22) = (la / lz, 2.0 * mu * l + 2.0 * la / l);
        let d = a11 * a22 - a12 * a21;
        lz -= (f1 * a22 - f2 * a12) / d;
        l -= (a11 * f2 - a21 * f1) / d;
    }
    assert!(lz > 1.2, "a large stretch is tested: {lz}");
    for (a, x) in b.nodes.iter().enumerate() {
        let ex = [(l - 1.0) * x[0], (l - 1.0) * x[1], (lz - 1.0) * x[2]];
        for c in 0..3 {
            assert!((u[a][c] - ex[c]).abs() < 1e-9, "{:?} vs {ex:?}", u[a]);
        }
    }
}

// --------------------------------------------------------- Lamé thick cylinder

/// Plane-strain thick cylinder (a = 1, b = 2) under internal pressure p = 1e-4 E,
/// quarter model one element thick. Lamé: u_r = (1 + v)/E p a^2/(b^2 - a^2)
/// ((1 - 2v) r + b^2 / r). Three meshes, each twice as fine: the error must fall at
/// second order (hex8 displacements, faceted boundary), and the finest mesh within 0.1 %.
/// The geometric nonlinearity at this load is O(1e-4) of u, below every mesh error here.
#[test]
fn lame_cylinder_converges() {
    let (e, v, p, a, bo) = (1.0f64, 0.3f64, 1e-4f64, 1.0f64, 2.0f64);
    let exact = |r: f64| {
        (1.0 + v) / e * p * a * a / (bo * bo - a * a) * ((1.0 - 2.0 * v) * r + bo * bo / r)
    };
    let mut errs = Vec::new();
    for n in [4usize, 8, 16] {
        let (nr, nt) = (n, 2 * n);
        let mut b = Feb::default();
        let (id, el) = b.hex_block([nr, nt, 1], |i, j, k| {
            let r = a + (bo - a) * i as f64 / nr as f64;
            let t = std::f64::consts::FRAC_PI_2 * j as f64 / nt as f64;
            [r * t.cos(), r * t.sin(), 0.1 * k as f64]
        });
        let inner: Vec<Vec<usize>> = (0..nt)
            .map(|j| vec![id(0, j, 0), id(0, j + 1, 0), id(0, j + 1, 1), id(0, j, 1)])
            .collect();
        b.surface("inner", inner, |c| [c[0], c[1], 0.0]);
        // the load acts against the facet normal: point it out of the body (into the bore)
        let (_, f) = b.surfaces.pop().unwrap();
        let f = f
            .into_iter()
            .map(|mut q| {
                q.reverse();
                q
            })
            .collect();
        b.surfaces.push(("inner".into(), f));
        b.blocks.push(("hex8", "b".into(), "m".into(), el));
        b.nodeset("x0", |x| x[0].abs() < 1e-12);
        b.nodeset("y0", |x| x[1].abs() < 1e-12);
        b.nodeset("all", |_| true);
        b.fix("x0", [true, false, false]);
        b.fix("y0", [false, true, false]);
        b.fix("all", [false, false, true]);
        b.materials = neo_hookean("m", e, v);
        b.control = control(1, "");
        b.curves = RAMP.into();
        b.loads = format!("<surface_load type=\"pressure\" surface=\"inner\"><pressure lc=\"1\">{p}</pressure></surface_load>");
        let (_, u) = b.solve(2);
        let mut err = 0.0f64;
        for (q, x) in b.nodes.iter().enumerate() {
            let r = x[0].hypot(x[1]);
            if (r - a).abs() < 1e-9 || (r - bo).abs() < 1e-9 {
                let ur = (u[q][0] * x[0] + u[q][1] * x[1]) / r;
                err = err.max((ur / exact(r) - 1.0).abs());
            }
        }
        errs.push(err);
    }
    let order: Vec<f64> = errs.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
    eprintln!("Lamé: relative errors {errs:?}, observed order {order:?}");
    assert!(order.iter().all(|&o| o > 1.8), "{errs:?} {order:?}");
    assert!(errs[2] < 1e-3, "{errs:?}");
}

// ------------------------------------------------------------------ Hertz contact

/// contact parameters shared by the contact verifications
fn sliding_elastic(extra: &str) -> String {
    format!(
        "<contact type=\"sliding-elastic\" surface_pair=\"pair\"><laugon>1</laugon><tolerance>0.001</tolerance>\
         <gaptol>0</gaptol><penalty>1</penalty><auto_penalty>1</auto_penalty><two_pass>0</two_pass>\
         <search_tol>0.01</search_tol><search_radius>0.2</search_radius><minaug>0</minaug><maxaug>50</maxaug>{extra}</contact>"
    )
}

/// Hertz line contact (plane strain): an elastic cylinder (R = 1, E = 1, v = 0.3) pressed
/// on a flat block 1000x stiffer. Quarter-annulus model (r in [0.3, 1], symmetry at x = 0),
/// one element thick, graded towards the contact point; the hub r = 0.3 is pushed down.
/// Hertz, from the computed load P per unit length of the full cylinder:
/// a = sqrt(4 P R / (pi E*)), p0 = 2 P / (pi a), 1/E* = sum (1 - v_i^2)/E_i.
/// Checked: the half-width from the second moment of the nodal contact forces
/// (sum f x^2 / sum f = a^2 / 4 for the elliptical distribution) and the peak
/// pressure from the nodal force on the symmetry line. a/R is about 0.05, so finite-strain effects are a few
/// 1e-3; the tolerances (1 % on a, 2.5 % on p0) cover those and the discretization.
#[test]
fn hertz_line_contact() {
    let (r0, rr, t) = (0.3f64, 1.0f64, 0.02f64);
    let (e1, v1, e2, v2) = (1.0f64, 0.3f64, 1000.0f64, 0.3f64);
    let (nphi, nr, g) = (48usize, 24usize, 2.2f64);
    let mut b = Feb::default();
    let (cid, cel) = b.hex_block([nr, nphi, 1], |i, j, k| {
        let r = rr - (rr - r0) * (1.0 - i as f64 / nr as f64).powf(g);
        let phi = std::f64::consts::FRAC_PI_2 * (j as f64 / nphi as f64).powf(g);
        [r * phi.sin(), -r * phi.cos(), t * k as f64]
    });
    let arc: Vec<Vec<usize>> = (0..nphi)
        .map(|j| {
            vec![
                cid(nr, j, 0),
                cid(nr, j + 1, 0),
                cid(nr, j + 1, 1),
                cid(nr, j, 1),
            ]
        })
        .collect();
    b.surface("arc", arc, |c| [c[0], c[1], 0.0]);
    let hub: Vec<usize> = (0..=nphi)
        .flat_map(|j| [cid(0, j, 0), cid(0, j, 1)])
        .collect();
    b.blocks.push(("hex8", "cyl".into(), "soft".into(), cel));
    let (w, h, nx, ny) = (0.4f64, 0.2f64, 40usize, 6usize);
    let (bid, bel) = b.hex_block([nx, ny, 1], |i, j, k| {
        [
            w * (i as f64 / nx as f64).powf(1.5),
            -rr - h * (1.0 - j as f64 / ny as f64),
            t * k as f64,
        ]
    });
    let flat: Vec<Vec<usize>> = (0..nx)
        .map(|i| {
            vec![
                bid(i, ny, 0),
                bid(i + 1, ny, 0),
                bid(i + 1, ny, 1),
                bid(i, ny, 1),
            ]
        })
        .collect();
    b.surface("flat", flat, |_| [0.0, 1.0, 0.0]);
    b.blocks.push(("hex8", "block".into(), "stiff".into(), bel));
    b.pairs = "<SurfacePair name=\"pair\"><primary>arc</primary><secondary>flat</secondary></SurfacePair>".into();
    b.nodesets.push(("hub".into(), hub.clone()));
    b.nodeset("x0", |x| x[0].abs() < 1e-12);
    b.nodeset("bottom", |x| (x[1] + rr + h).abs() < 1e-12);
    b.nodeset("all", |_| true);
    b.fix("x0", [true, false, false]);
    b.fix("bottom", [true, true, true]);
    b.fix("all", [false, false, true]);
    b.fix("hub", [true, false, false]);
    b.prescribe("hub", "y", -0.0035, 1);
    b.materials = neo_hookean("soft", e1, v1) + &neo_hookean("stiff", e2, v2);
    b.control = control(5, "<max_refs>50</max_refs>");
    b.curves = RAMP.into();
    b.contact = sliding_elastic("");
    let m = read_str(&b.text()).unwrap();
    let mut s = StaticSolver::new(&m, 4).unwrap();
    s.track_reactions = true;
    s.solve().unwrap();
    let x = s.positions();
    // load of the full cylinder per unit length: twice the half model's, over the thickness
    let react = &s.react.as_ref().unwrap().node;
    let fy: f64 = hub.iter().map(|&a| react[a][1]).sum();
    let p = 2.0 * fy.abs() / t;
    let es = 1.0 / ((1.0 - v1 * v1) / e1 + (1.0 - v2 * v2) / e2);
    let a = (4.0 * p * rr / (std::f64::consts::PI * es)).sqrt();
    let p0 = 2.0 * p / (std::f64::consts::PI * a);
    // nodal contact forces on the primary (single pass: they carry the whole load)
    let c = &mut s.sliding[0];
    let mut f = vec![[0.0; 3]; x.len()];
    c.add_forces(&x, &mut f);
    let (mut f0, mut f2) = (0.0, 0.0);
    for &n in &c.primary.nodes {
        f0 += f[n][1];
        f2 += f[n][1] * x[n][0] * x[n][0];
    }
    let a_fe = 2.0 * (f2 / f0).sqrt();
    // contact equilibrium: the contact force equals the applied load
    let p_fe = 2.0 * f0.abs() / t;
    // peak pressure from the nodal contact forces: the force on the line x = 0 over its
    // tributary strip (half the first spacing). Integration-point pressures of this
    // single-pass point-on-facet formulation oscillate about the Hertz curve (the
    // pressure is over-constrained); the nodal forces, which equilibrium fixes, do not.
    let first = c
        .primary
        .nodes
        .iter()
        .map(|&n| x[n][0])
        .filter(|&v| v > 1e-7)
        .fold(f64::MAX, f64::min);
    let f_axis: f64 = c
        .primary
        .nodes
        .iter()
        .filter(|&&n| x[n][0].abs() < 1e-7)
        .map(|&n| f[n][1])
        .sum();
    let pmax = f_axis.abs() / (t * 0.5 * first);
    eprintln!(
        "Hertz: P {p:.6e} (contact {p_fe:.6e}), a/R {:.5} vs FE {:.5}, p0 {p0:.5e} vs FE {pmax:.5e}",
        a / rr, a_fe / rr
    );
    assert!((p_fe / p - 1.0).abs() < 1e-3, "{p} {p_fe}");
    assert!(a > 0.03 && a < 0.08, "a/R = {a}");
    assert!((a_fe / a - 1.0).abs() < 0.01, "a {a} vs {a_fe}");
    assert!((pmax / p0 - 1.0).abs() < 0.025, "p0 {p0} vs {pmax}");
}

// ---------------------------------------------------------------- Coulomb block

/// A soft block pressed on a rigid base (prescribed 2 % compression), then dragged 0.3
/// along x with mu = 0.3 and slip_tol = 0 (unregularized Coulomb). Once the whole
/// interface slips, the tangential contact force is exactly mu times the normal force,
/// for any mesh; at the end of pressing (time 1) the lateral friction forces of the
/// centred block cancel. The residual error (7e-7 on Fx/Fz) is set by the gap tolerance.
#[test]
fn sliding_block_coulomb() {
    let mu = 0.3f64;
    let mut b = Feb::default();
    let (lid, lel) = b.hex_block([6, 3, 2], |i, j, k| {
        [2.0 * i as f64 / 6.0, j as f64 / 3.0, 0.25 * k as f64]
    });
    let base: Vec<Vec<usize>> = (0..6)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| {
            vec![
                lid(i, j, 2),
                lid(i + 1, j, 2),
                lid(i + 1, j + 1, 2),
                lid(i, j + 1, 2),
            ]
        })
        .collect();
    b.surface("base", base, |_| [0.0, 0.0, 1.0]);
    b.blocks.push(("hex8", "lower".into(), "base".into(), lel));
    let (uid, uel) = b.hex_block([4, 4, 2], |i, j, k| {
        [
            0.75 + 0.5 * i as f64 / 4.0,
            j as f64 / 4.0,
            0.5 + 0.25 * k as f64,
        ]
    });
    let bot: Vec<Vec<usize>> = (0..4)
        .flat_map(|i| (0..4).map(move |j| (i, j)))
        .map(|(i, j)| {
            vec![
                uid(i, j, 0),
                uid(i + 1, j, 0),
                uid(i + 1, j + 1, 0),
                uid(i, j + 1, 0),
            ]
        })
        .collect();
    b.surface("bot", bot, |_| [0.0, 0.0, -1.0]);
    let top: Vec<usize> = (0..=4)
        .flat_map(|i| (0..=4).map(move |j| uid(i, j, 2)))
        .collect();
    b.blocks.push(("hex8", "upper".into(), "m".into(), uel));
    b.pairs = "<SurfacePair name=\"pair\"><primary>bot</primary><secondary>base</secondary></SurfacePair>".into();
    b.nodesets.push(("top".into(), top.clone()));
    b.fix("top", [false, true, false]);
    b.prescribe("top", "z", -0.005, 1);
    b.prescribe("top", "x", 0.3, 2);
    b.materials = neo_hookean("m", 1.0, 0.3)
        + "<material id=\"base\" name=\"base\" type=\"rigid body\"><density>1</density></material>";
    b.extra = "<Rigid><rigid_bc type=\"rigid_fixed\"><rb>base</rb><Rx_dof>1</Rx_dof><Ry_dof>1</Ry_dof><Rz_dof>1</Rz_dof><Ru_dof>1</Ru_dof><Rv_dof>1</Rv_dof><Rw_dof>1</Rw_dof></rigid_bc></Rigid>\n".into();
    b.curves = "<load_controller id=\"1\" type=\"loadcurve\"><points><pt>0,0</pt><pt>1,1</pt><pt>2,1</pt></points></load_controller>\
                <load_controller id=\"2\" type=\"loadcurve\"><points><pt>0,0</pt><pt>1,0</pt><pt>2,1</pt></points></load_controller>".into();
    // the gap is closed to 1e-7: sliding-elastic splits the traction along the primary
    // (soft block) normal, which tilts with any uneven penetration
    b.contact = sliding_elastic(&format!(
        "<fric_coeff>{mu}</fric_coeff><slip_tol>0</slip_tol>"
    ))
    .replace("<gaptol>0</gaptol>", "<gaptol>1e-7</gaptol>");
    // run to time 1 (pressed, sticking) and to time 2 (dragged); Fx/Fz and Fz on the top
    let mut run = |steps: usize| {
        b.control = control(
            steps,
            "<max_refs>50</max_refs><symmetric_stiffness>0</symmetric_stiffness>",
        )
        .replace(
            &format!("<step_size>{}</step_size>", 1.0 / steps as f64),
            "<step_size>0.1</step_size>",
        );
        let m = read_str(&b.text()).unwrap();
        let mut s = StaticSolver::new(&m, 2).unwrap();
        s.track_reactions = true;
        s.solve().unwrap();
        let r = &s.react.as_ref().unwrap().node;
        let f = top.iter().fold([0.0; 3], |a, &n| add(a, r[n]));
        (s.time, f[0] / f[2], f[2])
    };
    let (t1, stick, _) = run(10);
    let (t2, slip, fz) = run(20);
    eprintln!("Coulomb: time {t1} Fx/Fz {stick:e}; time {t2} Fx/Fz {slip:.12} Fz {fz:e}");
    assert!(stick.abs() < 1e-6, "no net drag before sliding: {stick}");
    assert!(fz.abs() > 1e-3);
    assert!((slip.abs() - mu).abs() < 1e-5, "Fx/Fz = {slip}");
}

// ------------------------------------------------------- prescribed rigid motion

/// A deformable block attached only to a rigid plate whose motion is fully prescribed
/// (rigid_displacement x, z; rigid_fixed y, Ru, Rv; rigid_rotation Rw = 1 rad): the exact
/// solution is the same rigid motion for every node, x = r0 + d + R_z(theta) (X - r0)
/// about the plate's center of mass r0, with no stress. Also: the 2.5 `<prescribed>` form
/// gives the same result, and prescribed rotations mixed with free ones are refused.
#[test]
fn prescribed_rigid_motion_is_exact() {
    let (dx, dz, th) = (0.2f64, 0.1f64, 1.0f64);
    let mut b = Feb::default();
    let (_, el) = b.hex_block([2, 2, 3], |i, j, k| {
        [i as f64 / 2.0, j as f64 / 2.0, k as f64 / 2.0]
    });
    b.blocks
        .push(("hex8", "soft".into(), "m".into(), el[..8].to_vec()));
    b.blocks
        .push(("hex8", "plate".into(), "rb".into(), el[8..].to_vec()));
    b.materials = neo_hookean("m", 1.0, 0.3)
        + "<material id=\"rb\" name=\"rb\" type=\"rigid body\"><density>1</density></material>";
    b.control = control(5, "");
    b.curves = RAMP.into();
    let rbc = |ty: &str, dof: &str, v: f64| {
        format!("<rigid_bc type=\"{ty}\"><rb>rb</rb><dof>{dof}</dof><value lc=\"1\">{v}</value><relative>0</relative></rigid_bc>")
    };
    b.extra = format!(
        "<Rigid>{}{}{}<rigid_bc type=\"rigid_fixed\"><rb>rb</rb><Ry_dof>1</Ry_dof><Ru_dof>1</Ru_dof><Rv_dof>1</Rv_dof></rigid_bc></Rigid>\n",
        rbc("rigid_displacement", "x", dx),
        rbc("rigid_displacement", "z", dz),
        rbc("rigid_rotation", "Rw", th)
    );
    let (_, u) = b.solve(2);
    let r0 = [0.5, 0.5, 1.25];
    let (c, s) = (th.cos(), th.sin());
    let exact = |x: V3| {
        let a = sub(x, r0);
        [
            r0[0] + dx + c * a[0] - s * a[1],
            r0[1] + s * a[0] + c * a[1],
            r0[2] + dz + a[2],
        ]
    };
    let mut err = 0.0f64;
    for (a, x) in b.nodes.iter().enumerate() {
        let e = exact(*x);
        for k in 0..3 {
            err = err.max((x[k] + u[a][k] - e[k]).abs());
        }
    }
    assert!(err < 1e-10, "rigid motion error {err:e}");
    // FEBio 2.5: <Boundary><rigid_body mat><prescribed bc lc>
    let v25 = b.text().replace(&b.extra, "").replace(
        "</Boundary>",
        &format!(
            "<rigid_body mat=\"rb\"><prescribed bc=\"x\" lc=\"1\">{dx}</prescribed><fixed bc=\"y\"/>\
             <prescribed bc=\"z\" lc=\"1\">{dz}</prescribed><fixed bc=\"Ru\"/><fixed bc=\"Rv\"/>\
             <prescribed bc=\"Rw\" lc=\"1\">{th}</prescribed></rigid_body></Boundary>"
        ),
    );
    let m = read_str(&v25).unwrap();
    let mut s25 = StaticSolver::new(&m, 2).unwrap();
    s25.solve().unwrap();
    assert!(s25
        .u
        .iter()
        .flatten()
        .zip(u.iter().flatten())
        .all(|(p, q)| (p - q).abs() < 1e-12));
    // a prescribed rotation with a free rotation dof is refused
    let mixed = b.text().replace("<Ru_dof>1</Ru_dof>", "");
    let e = StaticSolver::new(&read_str(&mixed).unwrap(), 1)
        .err()
        .unwrap();
    assert!(e.contains("cannot mix prescribed and free"), "{e}");
}

// ------------------------------------------------------------ rigid wall (Constraints)

/// A unit cube on rollers (x = 0, y = 0) pressed by a follower pressure p onto a penalty
/// rigid wall z = 0 under its bottom face. The state stays homogeneous: FEBio's wall
/// weights each node by its reference facet area share, the same split a uniform traction
/// has, so every bottom node penetrates by the same δ. Uniaxial compression gives the
/// stretches (λz, l) of `neo_hookean_follower_tension` with -p, and equilibrium of the
/// wall force ε δ A0 with the pressure resultant p l² A0 gives δ = p l² / ε. With the
/// augmented Lagrangian the multipliers carry the load and the penetration is small.
fn rigid_wall_block(laugon: &str, eps: f64) -> (Vec<V3>, Vec<V3>, f64, f64) {
    let (e, v, p) = (1.0f64, 0.3f64, 0.2f64);
    let mut b = Feb::default();
    let (_, el) = b.hex_block([2, 2, 2], |i, j, k| {
        [i as f64 / 2.0, j as f64 / 2.0, k as f64 / 2.0]
    });
    let face = |b: &Feb, z: f64, lo: bool| -> Vec<Vec<usize>> {
        el.iter()
            .filter_map(|h| {
                let q = if lo {
                    vec![h[0], h[3], h[2], h[1]]
                } else {
                    vec![h[4], h[5], h[6], h[7]]
                };
                q.iter().all(|&a| b.nodes[a][2] == z).then_some(q)
            })
            .collect()
    };
    let top = face(&b, 1.0, false);
    let bottom = face(&b, 0.0, true);
    b.surface("top", top, |_| [0.0, 0.0, 1.0]);
    b.surface("bottom", bottom, |_| [0.0, 0.0, -1.0]);
    b.blocks.push(("hex8", "b".into(), "m".into(), el.clone()));
    b.nodeset("x0", |x| x[0] == 0.0);
    b.nodeset("y0", |x| x[1] == 0.0);
    b.fix("x0", [true, false, false]);
    b.fix("y0", [false, true, false]);
    b.materials = neo_hookean("m", e, v);
    b.control = control(4, "");
    b.curves = RAMP.into();
    b.loads = format!(
        "<surface_load type=\"pressure\" surface=\"top\"><pressure lc=\"1\">{p}</pressure>\
         <linear>0</linear><symmetric_stiffness>0</symmetric_stiffness></surface_load>"
    );
    b.extra = format!(
        "<Constraints><constraint name=\"wall\" surface=\"bottom\" type=\"rigid_wall\">\
         <laugon>{laugon}</laugon><tolerance>1e-6</tolerance><penalty>{eps}</penalty>\
         <offset>0</offset><plane>0,0,1,0</plane></constraint></Constraints>\n"
    );
    let (_, u) = b.solve(1);
    // closed-form stretches under uniaxial Cauchy compression -p
    let (mu, la) = (e / (2.0 * (1.0 + v)), e * v / ((1.0 + v) * (1.0 - 2.0 * v)));
    let q = -p;
    let (mut lz, mut l) = (0.85f64, 1.03f64);
    for _ in 0..50 {
        let j = lz * l * l;
        let f1 = mu * (lz * lz - 1.0) + la * j.ln() - q * j;
        let f2 = mu * (l * l - 1.0) + la * j.ln();
        let (a11, a12) = (
            2.0 * mu * lz + la / lz - q * l * l,
            2.0 * la / l - 2.0 * q * lz * l,
        );
        let (a21, a22) = (la / lz, 2.0 * mu * l + 2.0 * la / l);
        let d = a11 * a22 - a12 * a21;
        lz -= (f1 * a22 - f2 * a12) / d;
        l -= (a11 * f2 - a21 * f1) / d;
    }
    (b.nodes.clone(), u, lz, l)
}

#[test]
fn rigid_wall_compression() {
    let eps = 100.0;
    let (x, u, lz, l) = rigid_wall_block("PENALTY", eps);
    assert!(lz < 0.85, "a large compression is tested: {lz}");
    let delta = 0.2 * l * l / eps;
    for (a, xa) in x.iter().enumerate() {
        let ex = [
            (l - 1.0) * xa[0],
            (l - 1.0) * xa[1],
            (lz - 1.0) * xa[2] - delta,
        ];
        for c in 0..3 {
            assert!(
                (u[a][c] - ex[c]).abs() < 1e-9,
                "node {a}: {:?} vs {ex:?}",
                u[a]
            );
        }
    }
    // augmented Lagrangian: same stretches, penetration driven towards zero
    let (x, u, lz, l) = rigid_wall_block("AUGLAG", eps);
    for (a, xa) in x.iter().enumerate() {
        let ex = [(l - 1.0) * xa[0], (l - 1.0) * xa[1], (lz - 1.0) * xa[2]];
        for c in 0..3 {
            assert!(
                (u[a][c] - ex[c]).abs() < 1e-4 * delta,
                "node {a}: {:?} vs {ex:?}",
                u[a]
            );
        }
    }
}
