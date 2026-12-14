//! Rigid connectors between two rigid bodies (FEBioMech/FERigidConnector.cpp), static
//! (alpha = 1):
//!
//! * `rigid joint` (FERigidJoint): a spherical joint at `joint`, enforced by a penalty ε on
//!   the separation c = r_b + z_b − r_a − z_a of the two body points (z = Q q0), with
//!   augmented Lagrangian updates λ ← λ + ε c (`laugon` = 1, the default) until |λ|
//!   changes by less than `tolerance`. Lagrange multipliers (`laugon` = 2) are refused.
//! * `rigid spring` (FERigidSpring): a linear spring of stiffness `k` between the
//!   insertion points, with `free_length` (default: the initial distance).
//!
//! Each connector acts on the 12 equations of its two bodies; forces, moments and the
//! (unsymmetric) stiffness are FEBio's.
use crate::element::Mat3;
use crate::model::{Model, Node};
use crate::rigid::{RigidBody, RigidSystem};
use crate::surface::skew;

type V3 = [f64; 3];

fn num(n: &Node) -> Result<f64, String> {
    n.value()
        .ok_or_else(|| format!("<{}>: not a number", n.name))
}

fn vec3(n: &Node) -> Result<V3, String> {
    let v: Vec<f64> = n
        .text
        .split(',')
        .map(|s| s.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("<{}>: bad vector '{}'", n.name, n.text))?;
    if v.len() != 3 {
        return Err(format!("<{}>: bad vector '{}'", n.name, n.text));
    }
    Ok([v[0], v[1], v[2]])
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn mm(a: &Mat3, b: &Mat3) -> Mat3 {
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
fn ms(a: &Mat3, s: f64) -> Mat3 {
    a.map(|r| r.map(|v| v * s))
}
const I3: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// a 12 x 12 matrix in 3 x 3 blocks
struct Ke([[f64; 12]; 12]);

#[allow(clippy::needless_range_loop)]
impl Ke {
    fn set(&mut self, i: usize, j: usize, m: Mat3) {
        for r in 0..3 {
            for c in 0..3 {
                self.0[i + r][j + c] = m[r][c];
            }
        }
    }
    fn add(&mut self, i: usize, j: usize, m: Mat3) {
        for r in 0..3 {
            for c in 0..3 {
                self.0[i + r][j + c] += m[r][c];
            }
        }
    }
    fn rows(&self) -> Vec<Vec<f64>> {
        self.0.iter().map(|r| r.to_vec()).collect()
    }
}

#[derive(Clone, Debug)]
pub enum Kind {
    Joint {
        auglag: bool,
        atol: f64,
        eps: f64,
        /// body-relative joint positions q0 − r0
        qa0: V3,
        qb0: V3,
        /// Lagrange multiplier
        lam: V3,
    },
    Spring {
        k: f64,
        l0: f64,
        qa0: V3,
        qb0: V3,
    },
}

#[derive(Clone, Debug)]
pub struct Connector {
    pub name: String,
    pub a: usize,
    pub b: usize,
    pub kind: Kind,
}

/// rotated body point: Q q0
fn point(body: &RigidBody, q0: V3) -> V3 {
    body.q.rotate(&q0)
}

impl Connector {
    fn new(m: &Model, rs: &RigidSystem, c: &Node, ty: &str) -> Result<Connector, String> {
        let name = c.attr("name").unwrap_or("").to_string();
        if !matches!(ty, "rigid joint" | "rigid spring") {
            return Err(format!("rigid connector type '{ty}' not supported"));
        }
        let child = |k: &str| c.child(k);
        let body = |k: &str| -> Result<usize, String> {
            let n = child(k).ok_or_else(|| format!("{ty} {name}: missing <{k}>"))?;
            rs.body(m, &n.text)
        };
        let (a, b) = (body("body_a")?, body("body_b")?);
        for k in &c.children {
            if k.attr("lc").is_some() {
                return Err(format!(
                    "{ty}: load-curve driven <{}> not supported",
                    k.name
                ));
            }
        }
        let (ra0, rb0) = (rs.bodies[a].r0, rs.bodies[b].r0);
        let kind = match ty {
            "rigid joint" => {
                let (mut auglag, mut atol, mut eps, mut q0) = (true, 0.01, 0.0, [0.0; 3]);
                for k in &c.children {
                    match k.name.as_str() {
                        "body_a" | "body_b" => {}
                        "laugon" => {
                            auglag = match k.text.trim() {
                                "0" | "false" | "PENALTY" => false,
                                "1" | "true" | "AUGLAG" => true,
                                _ => {
                                    return Err(
                                        "rigid joint: Lagrange multipliers not supported".into()
                                    )
                                }
                            }
                        }
                        "tolerance" => atol = num(k)?,
                        "penalty" => eps = num(k)?,
                        "joint" => q0 = vec3(k)?,
                        o => return Err(format!("rigid joint: <{o}> not supported")),
                    }
                }
                if eps == 0.0 {
                    return Err(format!("rigid joint {name}: penalty must be nonzero"));
                }
                Kind::Joint {
                    auglag,
                    atol,
                    eps,
                    qa0: sub(q0, ra0),
                    qb0: sub(q0, rb0),
                    lam: [0.0; 3],
                }
            }
            "rigid spring" => {
                let (mut k_, mut l0, mut ia, mut ib) = (1.0, 0.0, [0.0; 3], [0.0; 3]);
                for k in &c.children {
                    match k.name.as_str() {
                        "body_a" | "body_b" => {}
                        "k" => k_ = num(k)?,
                        "free_length" => l0 = num(k)?,
                        "insertion_a" => ia = vec3(k)?,
                        "insertion_b" => ib = vec3(k)?,
                        o => return Err(format!("rigid spring: <{o}> not supported")),
                    }
                }
                if l0 == 0.0 {
                    l0 = norm(sub(ib, ia));
                }
                Kind::Spring {
                    k: k_,
                    l0,
                    qa0: sub(ia, ra0),
                    qb0: sub(ib, rb0),
                }
            }
            o => return Err(format!("rigid connector type '{o}' not supported")),
        };
        Ok(Connector { name, a, b, kind })
    }

    /// generalized forces on bodies a and b (force, moment), added to the residual
    pub fn forces(&self, rs: &RigidSystem) -> [f64; 12] {
        let (ba, bb) = (&rs.bodies[self.a], &rs.bodies[self.b]);
        let mut fe = [0.0; 12];
        match &self.kind {
            Kind::Joint {
                eps, qa0, qb0, lam, ..
            } => {
                let (za, zb) = (point(ba, *qa0), point(bb, *qb0));
                let c = sub(sub(add(bb.rt, zb), ba.rt), za);
                let f = add(*lam, scale(c, *eps));
                let ma = cross(za, f);
                let mb = scale(cross(zb, f), -1.0);
                fe[..3].copy_from_slice(&f);
                fe[3..6].copy_from_slice(&ma);
                fe[6..9].copy_from_slice(&scale(f, -1.0));
                fe[9..].copy_from_slice(&mb);
            }
            Kind::Spring { k, l0, qa0, qb0 } => {
                let (za, zb) = (point(ba, *qa0), point(bb, *qb0));
                let c = sub(sub(add(bb.rt, zb), ba.rt), za);
                let l = norm(c);
                let f = if l > 0.0 {
                    scale(c, (1.0 - l0 / l) * k)
                } else {
                    scale(c, *k)
                };
                fe[..3].copy_from_slice(&f);
                fe[3] = za[1] * f[2] - za[2] * f[1];
                fe[4] = za[2] * f[0] - za[0] * f[2];
                fe[5] = za[0] * f[1] - za[1] * f[0];
                fe[6] = -f[0];
                fe[7] = -f[1];
                fe[8] = -f[2];
                fe[9] = -zb[1] * f[2] + zb[2] * f[1];
                fe[10] = -zb[2] * f[0] + zb[0] * f[2];
                fe[11] = -zb[0] * f[1] + zb[1] * f[0];
            }
        }
        fe
    }

    /// stiffness on the 12 equations of bodies a and b (rows and columns: a then b)
    pub fn stiffness(&self, rs: &RigidSystem) -> Vec<Vec<f64>> {
        let (ba, bb) = (&rs.bodies[self.a], &rs.bodies[self.b]);
        let mut ke = Ke([[0.0; 12]; 12]);
        match &self.kind {
            Kind::Joint {
                eps, qa0, qb0, lam, ..
            } => {
                let (za, zb) = (point(ba, *qa0), point(bb, *qb0));
                let c = sub(sub(add(bb.rt, zb), ba.rt), za);
                let f = add(*lam, scale(c, *eps));
                let (fh, zah, zbh) = (skew(&f), skew(&za), skew(&zb));
                let mi = ms(&I3, -1.0);
                ke.set(0, 0, I3);
                ke.set(0, 3, ms(&zah, -1.0));
                ke.set(0, 6, mi);
                ke.set(0, 9, zbh);
                ke.set(3, 0, zah);
                ke.set(3, 3, ms(&mm(&zah, &zah), -1.0));
                ke.set(3, 6, ms(&zah, -1.0));
                ke.set(3, 9, mm(&zah, &zbh));
                ke.set(6, 0, mi);
                ke.set(6, 3, zah);
                ke.set(6, 6, I3);
                ke.set(6, 9, ms(&zbh, -1.0));
                ke.set(9, 0, ms(&zbh, -1.0));
                ke.set(9, 3, mm(&zbh, &zah));
                ke.set(9, 6, zbh);
                ke.set(9, 9, ms(&mm(&zbh, &zbh), -1.0));
                for r in ke.0.iter_mut() {
                    for v in r.iter_mut() {
                        *v *= eps;
                    }
                }
                ke.add(3, 3, ms(&mm(&fh, &zah), -1.0));
                ke.add(9, 9, mm(&fh, &zbh));
            }
            Kind::Spring { k, l0, qa0, qb0 } => {
                let (za, zb) = (point(ba, *qa0), point(bb, *qb0));
                let c = sub(sub(add(bb.rt, zb), ba.rt), za);
                let l = norm(c);
                let n = scale(c, 1.0 / l);
                let f = if l > 0.0 {
                    scale(c, (1.0 - l0 / l) * k)
                } else {
                    scale(c, *k)
                };
                let mut p = I3;
                if l > 0.0 {
                    for i in 0..3 {
                        for j in 0..3 {
                            p[i][j] = I3[i][j] * (1.0 - l0 / l) + n[i] * n[j] * (l0 / l);
                        }
                    }
                }
                let (fh, zah, zbh) = (skew(&f), skew(&za), skew(&zb));
                let k = *k;
                ke.set(0, 0, ms(&p, k));
                ke.set(0, 3, ms(&mm(&p, &zah), -k));
                ke.set(0, 6, ms(&p, -k));
                ke.set(0, 9, ms(&mm(&p, &zbh), k));
                ke.set(3, 0, ms(&mm(&zah, &p), k));
                let mut m33 = ms(&mm(&mm(&zah, &p), &zah), -k);
                let fz = mm(&fh, &zah);
                for i in 0..3 {
                    for j in 0..3 {
                        m33[i][j] -= fz[i][j];
                    }
                }
                ke.set(3, 3, m33);
                ke.set(3, 6, ms(&mm(&zah, &p), -k));
                ke.set(3, 9, ms(&mm(&mm(&zah, &p), &zbh), k));
                ke.set(6, 0, ms(&p, -k));
                ke.set(6, 3, ms(&mm(&p, &zah), k));
                ke.set(6, 6, ms(&p, k));
                ke.set(6, 9, ms(&mm(&p, &zbh), -k));
                ke.set(9, 0, ms(&mm(&zbh, &p), -k));
                ke.set(9, 3, ms(&mm(&mm(&zbh, &p), &zah), k));
                ke.set(9, 6, ms(&mm(&zbh, &p), k));
                let mut m99 = ms(&mm(&mm(&zbh, &p), &zbh), -k);
                let fz = mm(&fh, &zbh);
                for i in 0..3 {
                    for j in 0..3 {
                        m99[i][j] += fz[i][j];
                    }
                }
                ke.set(9, 9, m99);
            }
        }
        ke.rows()
    }

    /// FERigidJoint::Augment; springs are always converged
    pub fn augment(&mut self, rs: &RigidSystem) -> bool {
        let (ba, bb) = (&rs.bodies[self.a], &rs.bodies[self.b]);
        let Kind::Joint {
            auglag,
            atol,
            eps,
            qa0,
            qb0,
            lam,
        } = &mut self.kind
        else {
            return true;
        };
        if !*auglag {
            return true;
        }
        let (qa, qb) = (point(ba, *qa0), point(bb, *qb0));
        let c = sub(sub(add(bb.rt, qb), ba.rt), qa);
        let n0 = norm(*lam);
        let lm = add(*lam, scale(c, *eps));
        let n1 = norm(lm);
        let pctn = if n1.abs() > 1e-10 {
            ((n1 - n0) / n1).abs()
        } else {
            0.0
        };
        if pctn >= *atol {
            *lam = lm;
            return false;
        }
        true
    }
}

/// the rigid connectors of a model: 4.0 `<Rigid><rigid_connector>`, 2.5
/// `<Constraints><constraint type="rigid joint|rigid spring">`
pub fn from_model(m: &Model, rs: &RigidSystem) -> Result<Vec<Connector>, String> {
    let mut out = Vec::new();
    if let Some(sec) = m.section("Rigid") {
        for c in sec.children_named("rigid_connector") {
            let ty = c.attr("type").unwrap_or("");
            out.push(Connector::new(m, rs, c, ty)?);
        }
    }
    if let Some(sec) = m.section("Constraints") {
        for c in sec.children_named("constraint") {
            let ty = c.attr("type").unwrap_or("");
            if matches!(ty, "rigid joint" | "rigid spring") {
                out.push(Connector::new(m, rs, c, ty)?);
            }
        }
    }
    Ok(out)
}
