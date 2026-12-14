//! Rigid connectors between two rigid bodies (FEBioMech/FERigidConnector.cpp), static
//! (alpha = 1):
//!
//! * `rigid joint` (FERigidJoint): a spherical joint at `joint`, enforced by a penalty ε on
//!   the separation c = r_b + z_b − r_a − z_a of the two body points (z = Q q0), with
//!   augmented Lagrangian updates λ ← λ + ε c (`laugon` = 1, the default) until |λ|
//!   changes by less than `tolerance`. Lagrange multipliers (`laugon` = 2) are refused.
//! * `rigid spring` (FERigidSpring): a linear spring of stiffness `k` between the
//!   insertion points, with `free_length` (default: the initial distance).
//! * `rigid revolute joint`, `rigid prismatic joint`, `rigid cylindrical joint`
//!   (FERigidRevoluteJoint, FERigidPrismaticJoint, FERigidCylindricalJoint): penalties ε
//!   on the separation of the joint points (projected off the joint axis where it may
//!   slide) and υ on the misalignment of the joint axes, with augmented Lagrangian updates
//!   until `gaptol`, `angtol` and `tolerance` are met (at most `maxaug`). Load-curve driven
//!   `translation`, `rotation` (prescribed) or `force`, `moment` (applied) along the axis.
//!   Damping (dynamics) is refused. FEBio's tangents leave out the derivative of an applied
//!   joint force or moment; that is kept, so iterations match FEBio's.
//!
//! Each connector acts on the 12 equations of its two bodies; forces, moments and the
//! (unsymmetric) stiffness are FEBio's.
use crate::constraints::Param;
use crate::element::Mat3;
use crate::loadcurve::LoadCurves;
use crate::model::{Model, Node};
use crate::rigid::{Quat, RigidBody, RigidSystem};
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
fn madd(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut c = *a;
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] += b[i][j];
        }
    }
    c
}
fn msub(a: &Mat3, b: &Mat3) -> Mat3 {
    madd(a, &ms(b, -1.0))
}
fn mv(a: &Mat3, v: V3) -> V3 {
    [
        a[0][0] * v[0] + a[0][1] * v[1] + a[0][2] * v[2],
        a[1][0] * v[0] + a[1][1] * v[1] + a[1][2] * v[2],
        a[2][0] * v[0] + a[2][1] * v[1] + a[2][2] * v[2],
    ]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
/// a (x) b
fn dyad(a: V3, b: V3) -> Mat3 {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = a[i] * b[j];
        }
    }
    m
}
fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n != 0.0 {
        scale(a, 1.0 / n)
    } else {
        a
    }
}
/// quatd::RotateVector (leaves v unchanged when w = 0 or the vector part is 0)
fn rotv(q: &Quat, v: V3) -> V3 {
    if q.w == 0.0 || (q.x == 0.0 && q.y == 0.0 && q.z == 0.0) {
        v
    } else {
        q.rotate(&v)
    }
}
/// quatd::Inverse
fn qinv(q: &Quat) -> Quat {
    let n = q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z;
    if n == 0.0 {
        *q
    } else {
        Quat {
            x: -q.x / n,
            y: -q.y / n,
            z: -q.z / n,
            w: q.w / n,
        }
    }
}
/// quatd::RotationMatrix
fn qmat(q: &Quat) -> Mat3 {
    let (x, y, z, w) = (q.x, q.y, q.z, q.w);
    [
        [
            w * w + x * x - y * y - z * z,
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            w * w - x * x + y * y - z * z,
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            w * w - x * x - y * y + z * z,
        ],
    ]
}
/// quatd::GetVector() * quatd::GetAngle()
fn qrotvec(q: &Quat) -> V3 {
    let v = [q.x, q.y, q.z];
    let a = 2.0 * norm(v).atan2(q.w);
    scale(unit(v), a)
}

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
    Hinge(Box<Hinge>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HingeType {
    Revolute,
    Prismatic,
    Cylindrical,
}

/// FERigidRevoluteJoint, FERigidPrismaticJoint, FERigidCylindricalJoint (penalty and
/// augmented Lagrangian, static)
#[derive(Clone, Debug)]
pub struct Hinge {
    pub ty: HingeType,
    auglag: bool,
    atol: f64,
    gtol: f64,
    qtol: f64,
    eps: f64,
    ups: f64,
    naugmin: i64,
    naugmax: i64,
    autopen: bool,
    torsion: f64,
    qa0: V3,
    qb0: V3,
    /// joint axes e0 (axis, transverse, normal)
    e0: [V3; 3],
    /// force and moment multipliers
    lam: V3,
    u: V3,
    /// prescribed translation / rotation flags and their (load-curve) values
    bd: bool,
    bq: bool,
    dp: Param,
    fp: Param,
    qp: Param,
    mp: Param,
    /// the parameter values at the current time
    dpv: f64,
    fpv: f64,
    qpv: f64,
    mpv: f64,
}

/// the state of a hinge at the current body positions
struct HingeState {
    za: V3,
    zb: V3,
    ea: [V3; 3],
    eb: [V3; 3],
    d: V3,
    p: Mat3,
    c: V3,
    ksi: V3,
    /// quatd a(rotation, ea0) and r = a q^-1 (prescribed rotation)
    qa: Quat,
    qr: Quat,
}

impl Hinge {
    fn state(&self, ba: &RigidBody, bb: &RigidBody) -> HingeState {
        let za = rotv(&ba.q, self.qa0);
        let zb = rotv(&bb.q, self.qb0);
        let ea = self.e0.map(|e| rotv(&ba.q, e));
        let eb = self.e0.map(|e| rotv(&bb.q, e));
        let d = sub(sub(add(bb.rt, zb), ba.rt), za);
        let free = self.ty != HingeType::Revolute && !self.bd;
        let p = if free {
            msub(&I3, &dyad(ea[0], ea[0]))
        } else {
            I3
        };
        let pv = if self.ty != HingeType::Revolute && self.bd {
            scale(ea[0], self.dpv)
        } else {
            [0.0; 3]
        };
        let c = sub(mv(&p, d), pv);
        let (mut qa, mut qr) = (Quat::IDENTITY, Quat::IDENTITY);
        let ksi = if self.ty == HingeType::Prismatic {
            scale(
                add(
                    add(cross(ea[0], eb[0]), cross(ea[1], eb[1])),
                    cross(ea[2], eb[2]),
                ),
                0.5,
            )
        } else if self.bq {
            let q = bb.q.mul(&qinv(&ba.q));
            qa = Quat::from_angle_axis(self.qpv, ea[0]);
            qr = qa.mul(&qinv(&q)).unit();
            qrotvec(&qr)
        } else {
            scale(cross(ea[0], eb[0]), 0.5)
        };
        HingeState {
            za,
            zb,
            ea,
            eb,
            d,
            p,
            c,
            ksi,
            qa,
            qr,
        }
    }

    fn force(&self, s: &HingeState) -> V3 {
        add(
            add(self.lam, scale(s.c, self.eps)),
            scale(s.ea[0], self.fpv),
        )
    }

    fn moment(&self, s: &HingeState) -> V3 {
        let mut m = add(self.u, scale(s.ksi, self.ups));
        if self.ty != HingeType::Prismatic {
            m = add(m, scale(s.ea[0], self.mpv));
        }
        m
    }

    /// torsion_stiffness (revolute): rotation of b's joint arm relative to a's, about
    /// t = n_b x n_ba
    fn torsion(&self, ba: &RigidBody, s: &HingeState) -> (V3, f64, V3) {
        let zba = rotv(&ba.q, self.qb0);
        let (nb, nba) = (unit(s.zb), unit(zba));
        let t = unit(cross(nb, nba));
        let angle = dot(nb, nba).clamp(-1.0, 1.0).acos();
        (t, angle, nb)
    }

    fn forces(&self, ba: &RigidBody, bb: &RigidBody) -> [f64; 12] {
        let s = self.state(ba, bb);
        let (f, m) = (self.force(&s), self.moment(&s));
        let (za, zb) = (s.za, s.zb);
        let mut fe = [
            f[0],
            f[1],
            f[2],
            za[1] * f[2] - za[2] * f[1] + m[0],
            za[2] * f[0] - za[0] * f[2] + m[1],
            za[0] * f[1] - za[1] * f[0] + m[2],
            -f[0],
            -f[1],
            -f[2],
            -zb[1] * f[2] + zb[2] * f[1] - m[0],
            -zb[2] * f[0] + zb[0] * f[2] - m[1],
            -zb[0] * f[1] + zb[1] * f[0] - m[2],
        ];
        if self.torsion != 0.0 {
            let (t, angle, _) = self.torsion(ba, &s);
            let tq = scale(t, angle * self.torsion);
            for i in 0..3 {
                fe[3 + i] -= tq[i];
                fe[9 + i] += tq[i];
            }
        }
        fe
    }

    /// the generalized forces without the torsion spring (FERigidBody::m_Fr, m_Mr)
    fn reaction(&self, ba: &RigidBody, bb: &RigidBody) -> [f64; 12] {
        let t = Hinge {
            torsion: 0.0,
            ..self.clone()
        };
        t.forces(ba, bb)
    }

    fn stiffness(&self, ba: &RigidBody, bb: &RigidBody, ke: &mut Ke) {
        let s = self.state(ba, bb);
        let f = self.force(&s);
        let (eps, ups) = (self.eps, self.ups);
        let zat = ba.q.rotate(&self.qa0);
        let zbt = bb.q.rotate(&self.qb0);
        let (zah, zbh, zath, zbth) = (skew(&s.za), skew(&s.zb), skew(&zat), skew(&zbt));
        let eah = s.ea.map(|e| skew(&e));
        let ebh = s.eb.map(|e| skew(&e));
        let p = &s.p;
        let q: Mat3 = match self.ty {
            HingeType::Revolute => [[0.0; 3]; 3],
            _ if self.bd => ms(&eah[0], self.dpv),
            _ => mm(
                &madd(&dyad(s.ea[0], s.d), &ms(&I3, dot(s.ea[0], s.d))),
                &eah[0],
            ),
        };
        let (wba, wab) = if self.ty == HingeType::Prismatic {
            let mut wba = [[0.0; 3]; 3];
            let mut wab = [[0.0; 3]; 3];
            for j in 0..3 {
                wba = madd(&wba, &mm(&ebh[j], &eah[j]));
                wab = madd(&wab, &mm(&eah[j], &ebh[j]));
            }
            (ms(&wba, 0.5), ms(&wab, 0.5))
        } else if self.bq {
            let tr = |q: &Quat| {
                let m = qmat(&q.mul(&qinv(q)).unit());
                ms(&msub(&ms(&I3, m[0][0] + m[1][1] + m[2][2]), &m), 0.5)
            };
            (mm(&qmat(&s.qa), &tr(&ba.q)), mm(&qmat(&s.qr), &tr(&bb.q)))
        } else {
            (
                ms(&mm(&ebh[0], &eah[0]), 0.5),
                ms(&mm(&eah[0], &ebh[0]), 0.5),
            )
        };
        let fh = skew(&f);
        let pzq = madd(&mm(p, &zath), &q);
        let fpe = ms(&eah[0], self.fpv);
        let mpe = if self.ty == HingeType::Cylindrical {
            ms(&eah[0], self.mpv)
        } else {
            [[0.0; 3]; 3]
        };
        ke.set(0, 0, ms(p, eps));
        ke.set(0, 3, madd(&ms(&pzq, -eps), &fpe));
        ke.set(0, 6, ms(p, -eps));
        ke.set(0, 9, ms(&mm(p, &zbth), eps));
        ke.set(3, 0, ms(&mm(&zah, p), eps));
        let k33 = msub(
            &msub(&ms(&mm(&zah, &pzq), -eps), &mm(&fh, &zath)),
            &ms(&wba, ups),
        );
        ke.set(3, 3, madd(&k33, &mpe));
        ke.set(3, 6, ms(&mm(&zah, p), -eps));
        ke.set(
            3,
            9,
            madd(&ms(&mm(&mm(&zah, p), &zbth), eps), &ms(&wab, ups)),
        );
        ke.set(6, 0, ms(p, -eps));
        ke.set(6, 3, msub(&ms(&pzq, eps), &fpe));
        ke.set(6, 6, ms(p, eps));
        ke.set(6, 9, ms(&mm(p, &zbth), -eps));
        ke.set(9, 0, ms(&mm(&zbh, p), -eps));
        let k93 = madd(&ms(&mm(&zbh, &pzq), eps), &ms(&wba, ups));
        ke.set(9, 3, msub(&k93, &mpe));
        ke.set(9, 6, ms(&mm(&zbh, p), eps));
        let k99 = madd(&ms(&mm(&mm(&zbh, p), &zbth), -eps), &mm(&fh, &zbth));
        ke.set(9, 9, msub(&k99, &ms(&wab, ups)));
        if self.torsion != 0.0 {
            let (mut t, angle, _) = self.torsion(ba, &s);
            if angle.abs() < 1e-12 {
                t = s.ea[0];
            }
            let nt = ms(&dyad(s.ea[0], t), self.torsion);
            let ea = ms(&eah[0], angle * self.torsion);
            let nte = madd(&nt, &ea);
            ke.add(3, 3, nte);
            ke.add(3, 9, ms(&nt, -1.0));
            ke.add(9, 3, ms(&nte, -1.0));
            ke.add(9, 9, nt);
        }
    }

    fn augment(&mut self, naug: usize, ba: &RigidBody, bb: &RigidBody) -> bool {
        if !self.auglag {
            return true;
        }
        let s = self.state(ba, bb);
        let n0 = norm(self.lam);
        let lm = add(self.lam, scale(s.c, self.eps));
        let n1 = norm(lm);
        let m0 = norm(self.u);
        let um = add(self.u, scale(s.ksi, self.ups));
        let m1 = norm(um);
        let pctn = if n1.abs() > 1e-10 {
            ((n1 - n0) / n1).abs()
        } else {
            0.0
        };
        let qctn = if m1.abs() > 1e-10 {
            ((m1 - m0) / m1).abs()
        } else {
            0.0
        };
        let (gap, qap) = (norm(s.c), norm(s.ksi));
        let naug = naug as i64;
        let mut conv = true;
        if self.atol != 0.0 && (pctn >= self.atol || qctn >= self.atol) {
            conv = false;
        }
        if self.gtol != 0.0 && gap >= self.gtol {
            conv = false;
        }
        if self.qtol != 0.0 && qap >= self.qtol {
            conv = false;
        }
        if naug < self.naugmin {
            conv = false;
        }
        if naug >= self.naugmax {
            conv = true;
        }
        if !conv {
            self.lam = lm;
            self.u = um;
        }
        if self.autopen {
            if self.gtol != 0.0 && gap > self.gtol {
                self.eps *= (gap / self.gtol).max(100.0);
            }
            if self.qtol != 0.0 && qap > self.qtol {
                self.ups *= (qap / self.qtol).max(100.0);
            }
        }
        conv
    }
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
        if !is_connector(ty) {
            return Err(format!("rigid connector type '{ty}' not supported"));
        }
        let child = |k: &str| c.child(k);
        let body = |k: &str| -> Result<usize, String> {
            let n = child(k).ok_or_else(|| format!("{ty} {name}: missing <{k}>"))?;
            rs.body(m, &n.text)
        };
        let (a, b) = (body("body_a")?, body("body_b")?);
        let hinge = hinge_type(ty);
        for k in &c.children {
            let driven = matches!(
                k.name.as_str(),
                "translation" | "force" | "rotation" | "moment"
            );
            if k.attr("lc").is_some() && !(hinge.is_some() && driven) {
                return Err(format!(
                    "{ty}: load-curve driven <{}> not supported",
                    k.name
                ));
            }
        }
        let (ra0, rb0) = (rs.bodies[a].r0, rs.bodies[b].r0);
        let kind = match ty {
            _ if hinge.is_some() => {
                Kind::Hinge(Box::new(Hinge::new(c, hinge.unwrap(), &name, ra0, rb0)?))
            }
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
            Kind::Hinge(h) => return h.forces(ba, bb),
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
            Kind::Hinge(h) => h.stiffness(ba, bb, &mut ke),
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

    /// evaluate the load-curve driven parameters at time t (FEModel::EvaluateLoadParameters)
    pub fn set_time(&mut self, lcs: &LoadCurves, t: f64) -> Result<(), String> {
        if let Kind::Hinge(h) = &mut self.kind {
            h.dpv = h.dp.at(lcs, t)?;
            h.fpv = h.fp.at(lcs, t)?;
            h.qpv = h.qp.at(lcs, t)?;
            h.mpv = h.mp.at(lcs, t)?;
        }
        Ok(())
    }

    /// the generalized forces this connector subtracts from the reaction force and
    /// moment of bodies a and b (FERigidBody::m_Fr, m_Mr)
    pub fn reaction(&self, rs: &RigidSystem) -> [f64; 12] {
        match &self.kind {
            Kind::Hinge(h) => h.reaction(&rs.bodies[self.a], &rs.bodies[self.b]),
            _ => self.forces(rs),
        }
    }

    /// FERigidJoint::Augment and the joints' Augment; springs are always converged
    pub fn augment(&mut self, naug: usize, rs: &RigidSystem) -> bool {
        let (ba, bb) = (&rs.bodies[self.a], &rs.bodies[self.b]);
        if let Kind::Hinge(h) = &mut self.kind {
            return h.augment(naug, ba, bb);
        }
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

fn hinge_type(ty: &str) -> Option<HingeType> {
    match ty {
        "rigid revolute joint" => Some(HingeType::Revolute),
        "rigid prismatic joint" => Some(HingeType::Prismatic),
        "rigid cylindrical joint" => Some(HingeType::Cylindrical),
        _ => None,
    }
}

/// the connector types the core supports
pub fn is_connector(ty: &str) -> bool {
    matches!(ty, "rigid joint" | "rigid spring") || hinge_type(ty).is_some()
}

impl Hinge {
    fn new(c: &Node, ty: HingeType, name: &str, ra0: V3, rb0: V3) -> Result<Hinge, String> {
        let what = match ty {
            HingeType::Revolute => "rigid revolute joint",
            HingeType::Prismatic => "rigid prismatic joint",
            HingeType::Cylindrical => "rigid cylindrical joint",
        };
        let zero = Param {
            value: 0.0,
            lc: None,
        };
        let mut h = Hinge {
            ty,
            auglag: true,
            atol: 0.0,
            gtol: 0.0,
            qtol: 0.0,
            eps: 1.0,
            ups: 1.0,
            naugmin: 0,
            naugmax: 10,
            autopen: false,
            torsion: 0.0,
            qa0: [0.0; 3],
            qb0: [0.0; 3],
            e0: match ty {
                HingeType::Prismatic => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0; 3]],
                _ => [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0; 3]],
            },
            lam: [0.0; 3],
            u: [0.0; 3],
            bd: false,
            bq: false,
            dp: zero.clone(),
            fp: zero.clone(),
            qp: zero.clone(),
            mp: zero,
            dpv: 0.0,
            fpv: 0.0,
            qpv: 0.0,
            mpv: 0.0,
        };
        let flag = |k: &Node| -> Result<bool, String> {
            match k.text.trim() {
                "0" | "false" => Ok(false),
                "1" | "true" => Ok(true),
                o => Err(format!("{what} {name}: bad <{}> '{o}'", k.name)),
            }
        };
        let (rot, trans) = (ty != HingeType::Prismatic, ty != HingeType::Revolute);
        let mut q0 = [0.0; 3];
        for k in &c.children {
            match (k.name.as_str(), rot, trans) {
                ("body_a" | "body_b", _, _) => {}
                ("laugon", _, _) => {
                    h.auglag = match k.text.trim() {
                        "0" | "false" | "PENALTY" => false,
                        "1" | "true" | "AUGLAG" => true,
                        _ => return Err(format!("{what}: Lagrange multipliers not supported")),
                    }
                }
                ("tolerance", _, _) => h.atol = num(k)?,
                ("gaptol", _, _) => h.gtol = num(k)?,
                ("angtol", _, _) => h.qtol = num(k)?,
                ("force_penalty", _, _) => h.eps = num(k)?,
                ("moment_penalty", _, _) => h.ups = num(k)?,
                ("force_damping" | "moment_damping", _, _) => {
                    if num(k)? != 0.0 {
                        return Err(format!("{what}: <{}> (dynamic) not supported", k.name));
                    }
                }
                ("joint_origin", _, _) => q0 = vec3(k)?,
                ("rotation_axis", true, false)
                | ("translation_axis", false, true)
                | ("joint_axis", true, true) => h.e0[0] = vec3(k)?,
                ("transverse_axis", _, _) => h.e0[1] = vec3(k)?,
                ("minaug", _, _) => h.naugmin = num(k)? as i64,
                ("maxaug", _, _) => h.naugmax = num(k)? as i64,
                ("auto_penalty", _, _) => h.autopen = flag(k)?,
                ("prescribed_rotation", true, _) => h.bq = flag(k)?,
                ("rotation", true, _) => h.qp = Param::new(k)?,
                ("moment", true, _) => h.mp = Param::new(k)?,
                ("prescribed_translation", _, true) => h.bd = flag(k)?,
                ("translation", _, true) => h.dp = Param::new(k)?,
                ("force", _, true) => h.fp = Param::new(k)?,
                ("torsion_stiffness", true, false) => h.torsion = num(k)?,
                (o, _, _) => return Err(format!("{what}: <{o}> not supported")),
            }
        }
        if h.bq && h.mp.value != 0.0 {
            return Err(format!(
                "{what} {name}: rotation and moment cannot be prescribed simultaneously"
            ));
        }
        if h.bd && h.fp.value != 0.0 {
            return Err(format!(
                "{what} {name}: translation and force cannot be prescribed simultaneously"
            ));
        }
        // FEBio's Init: orthonormal joint axes
        let e = &mut h.e0;
        e[0] = unit(e[0]);
        e[2] = unit(cross(e[0], e[1]));
        e[1] = cross(e[2], e[0]);
        if ty != HingeType::Revolute {
            e[1] = unit(e[1]);
        }
        h.qa0 = sub(q0, ra0);
        h.qb0 = sub(q0, rb0);
        Ok(h)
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
            if is_connector(ty) {
                out.push(Connector::new(m, rs, c, ty)?);
            }
        }
    }
    Ok(out)
}
