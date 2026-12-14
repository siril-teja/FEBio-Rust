//! Rigid bodies (ROADMAP 4.6), as FEBio defines them (FEBioMech/FERigidBody.cpp,
//! FERigidSolidDomain.cpp, FERigidSystem.cpp, FERigidSolver.cpp, FERigidForce.cpp).
//!
//! * Every `rigid body` material is one body, except that materials whose elements share
//!   nodes are merged into one (FERigidSystem::CreateObjects; the body takes the first
//!   material's data). Its mass and center of mass come from its elements, integrated
//!   with the elements' default rules (density * det J0 * w), unless `center_of_mass` is
//!   given.
//! * The nodes of its elements, and of its rigid node sets (`bc type="rigid"`), are rigid
//!   nodes: x = r_t + Q (X - r_0), with r_0, r_t the
//!   reference and current center of mass and Q the body's unit quaternion.
//! * Six degrees of freedom: translation of the center of mass and rotation (global axes).
//!   `fixed` removes some; `force` loads them (bc x/y/z: force, Rx/Ry/Rz: moment about
//!   the global axes, both not following the body).
//! * Prescribed motion (FERigidDisplacement, FERigidRotation, FERigidSolverNew): 4.0
//!   `rigid_displacement` (x, y, z) and `rigid_rotation` (Ru, Rv, Rw), 2.5
//!   `<prescribed bc>`. A prescribed dof gets an equation with a unit diagonal and its
//!   stiffness columns move to the right-hand side, like a prescribed nodal dof. The center
//!   of mass follows r_t = r_p + (value - U_p); prescribed rotations set Q from the rotation
//!   vector of the prescribed values, so the other rotation dofs must be fixed (FEBio's
//!   "cannot mix prescribed and free components"). Prescribed overrides fixed.
//! * Forces f_a acting on rigid nodes reduce to the resultant sum f_a and the moment
//!   sum (x_a - r_t) × f_a about the current center of mass.
use crate::element::{det3, ElementTraits};
use crate::loadcurve::LoadCurves;
use crate::model::{Model, Node};
use crate::surface::cross;

/// Unit quaternion (x, y, z, w), FEBio's quatd.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quat {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub w: f64,
}

impl Quat {
    /// FEBio's quatd::GetEuler: roll X, pitch Y, yaw Z (radians); at gimbal lock
    /// (pitch +-90 degrees) Z = 0 and the whole rotation is in X
    pub fn euler(&self) -> [f64; 3] {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        let pi = std::f64::consts::PI;
        let ex = (2.0 * (w * x + y * z)).atan2(1.0 - 2.0 * (x * x + y * y));
        let t2 = (2.0 * (w * y - z * x)).clamp(-1.0, 1.0);
        let ey = t2.asin();
        if t2.abs() > 1.0 - 1e-14 {
            let mut gx = 2.0 * x.atan2(w);
            if gx > pi {
                gx -= 2.0 * pi;
            } else if gx <= -pi {
                gx += 2.0 * pi;
            }
            return [gx, ey, 0.0];
        }
        let ez = (2.0 * (w * z + x * y)).atan2(1.0 - 2.0 * (y * y + z * z));
        [ex, ey, ez]
    }

    pub const IDENTITY: Quat = Quat {
        x: 0.0,
        y: 0.0,
        z: 0.0,
        w: 1.0,
    };

    /// rotation by `angle` about axis v (normalized here)
    pub fn from_angle_axis(angle: f64, v: [f64; 3]) -> Quat {
        let w = (angle * 0.5).cos();
        let s = (angle * 0.5).sin();
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let u = if n != 0.0 {
            [v[0] / n, v[1] / n, v[2] / n]
        } else {
            v
        };
        Quat {
            x: u[0] * s,
            y: u[1] * s,
            z: u[2] * s,
            w,
        }
    }

    /// rotation vector (axis * angle)
    pub fn from_rotation_vector(v: [f64; 3]) -> Quat {
        let a = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        Quat::from_angle_axis(a, v)
    }

    /// Hamilton product self * q
    pub fn mul(&self, q: &Quat) -> Quat {
        Quat {
            w: self.w * q.w - self.x * q.x - self.y * q.y - self.z * q.z,
            x: self.w * q.x + self.x * q.w + self.y * q.z - self.z * q.y,
            y: self.w * q.y + self.y * q.w + self.z * q.x - self.x * q.z,
            z: self.w * q.z + self.z * q.w + self.x * q.y - self.y * q.x,
        }
    }

    /// normalize (quatd::MakeUnit)
    pub fn unit(&self) -> Quat {
        let n = (self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z).sqrt();
        if n != 0.0 {
            Quat {
                x: self.x / n,
                y: self.y / n,
                z: self.z / n,
                w: self.w / n,
            }
        } else {
            Quat { w: 1.0, ..*self }
        }
    }

    /// rotate v (quatd::operator*(vec3d), for unit quaternions)
    pub fn rotate(&self, r: &[f64; 3]) -> [f64; 3] {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        let qw = r[0] * x + r[1] * y + r[2] * z;
        let qx = r[0] * w - r[1] * z + r[2] * y;
        let qy = r[1] * w - r[2] * x + r[0] * z;
        let qz = r[2] * w - r[0] * y + r[1] * x;
        [
            w * qx + x * qw + y * qz - z * qy,
            w * qy + y * qw + z * qx - x * qz,
            w * qz + z * qw + x * qy - y * qx,
        ]
    }
}

/// A rigid body.
#[derive(Clone, Debug)]
pub struct RigidBody {
    /// index of its material in [`Model::materials`]
    pub material: usize,
    pub mass: f64,
    /// reference center of mass
    pub r0: [f64; 3],
    /// current center of mass and rotation
    pub rt: [f64; 3],
    pub q: Quat,
    /// x-y-z Euler angles (radians) of `q`, unwrapped over time: continuous past +-180
    /// degrees and through gimbal lock (FEBio's `FERigidBody::SetRotation`, 4.13 develop)
    pub euler: [f64; 3],
    /// fixed degrees of freedom: x, y, z, Rx, Ry, Rz
    pub fixed: [bool; 6],
    /// applied loads: (dof 0..6, value, load curve)
    pub loads: Vec<(usize, f64, Option<i64>)>,
    /// prescribed dofs: (value, load curve)
    pub presc: [Option<(f64, Option<i64>)>; 6],
    /// FERigidBody::m_Ut, m_Up: total displacement of the center of mass and, for
    /// prescribed rotations, the prescribed rotation vector; now and at the step start
    pub ut: [f64; 6],
    pub up: [f64; 6],
}

impl RigidBody {
    /// current position of a rigid node with reference position x0
    pub fn position(&self, x0: &[f64; 3]) -> [f64; 3] {
        let a0 = [x0[0] - self.r0[0], x0[1] - self.r0[1], x0[2] - self.r0[2]];
        let at = self.q.rotate(&a0);
        [self.rt[0] + at[0], self.rt[1] + at[1], self.rt[2] + at[2]]
    }

    /// FEBio's rigid update from the converged state (rp, qp) and the increment du
    /// (translation, rotation vector): r_t = r_p + du, Q = unit(dQ(du) Q_p)
    pub fn update(&mut self, rp: [f64; 3], qp: Quat, du: [f64; 6]) {
        self.rt = [rp[0] + du[0], rp[1] + du[1], rp[2] + du[2]];
        let dq = Quat::from_rotation_vector([du[3], du[4], du[5]]);
        self.set_rotation(dq.mul(&qp).unit());
    }

    /// set the current rotation and unwrap the Euler angles against their previous values
    pub fn set_rotation(&mut self, q: Quat) {
        self.q = q;
        let pi = std::f64::consts::PI;
        let unwrap = |a: f64, r: f64| a + 2.0 * pi * ((r - a) / (2.0 * pi) + 0.5).floor();
        let [mut x, y, mut z] = q.euler();
        let e0 = self.euler;
        // gimbal lock: euler() puts the whole rotation in X; keep the previous yaw
        if y.sin().abs() > 1.0 - 1e-14 {
            z = e0[2];
            x += if y > 0.0 { z } else { -z };
        }
        // (X, Y, Z) and (X + pi, pi - Y, Z + pi) are the same orientation: keep the closer
        let e1 = [unwrap(x, e0[0]), unwrap(y, e0[1]), unwrap(z, e0[2])];
        let e2 = [
            unwrap(x + pi, e0[0]),
            unwrap(pi - y, e0[1]),
            unwrap(z + pi, e0[2]),
        ];
        let d = |e: &[f64; 3]| (0..3).map(|i| (e[i] - e0[i]).powi(2)).sum::<f64>();
        self.euler = if d(&e1) <= d(&e2) { e1 } else { e2 };
    }

    /// generalized load (Fx, Fy, Fz, Mx, My, Mz) applied at time t
    /// FERigidPrescribedBC::Value: the prescribed value of dof j at time t (0 if free)
    pub fn prescribed(&self, j: usize, lcs: &LoadCurves, t: f64) -> f64 {
        match self.presc[j] {
            None => 0.0,
            Some((v, None)) => v,
            Some((v, Some(id))) => v * lcs.get(id).map_or(1.0, |c| c.value(t)),
        }
    }

    /// all rotation dofs are prescribed or fixed, at least one prescribed (m_bpofr)
    pub fn prescribed_rotation(&self) -> bool {
        self.presc[3..].iter().any(|p| p.is_some())
    }

    pub fn applied(&self, lcs: &LoadCurves, t: f64) -> Result<[f64; 6], String> {
        let mut f = [0.0; 6];
        for &(dof, v, lc) in &self.loads {
            let s = match lc {
                None => 1.0,
                Some(id) => lcs
                    .get(id)
                    .ok_or_else(|| format!("unknown load curve {id}"))?
                    .value(t),
            };
            f[dof] += v * s;
        }
        Ok(f)
    }

    /// resultant force and moment about the current center of mass of nodal forces f at
    /// the body's nodes (current positions x)
    pub fn resultant(&self, nodes: &[usize], x: &[[f64; 3]], f: &[[f64; 3]]) -> [f64; 6] {
        let mut r = [0.0; 6];
        for &a in nodes {
            let arm = [
                x[a][0] - self.rt[0],
                x[a][1] - self.rt[1],
                x[a][2] - self.rt[2],
            ];
            let m = cross(&arm, &f[a]);
            for i in 0..3 {
                r[i] += f[a][i];
                r[3 + i] += m[i];
            }
        }
        r
    }
}

/// The rigid bodies of a model and its rigid nodes.
#[derive(Clone, Debug, Default)]
pub struct RigidSystem {
    /// rigid body of each material (None: not rigid)
    pub mat_body: Vec<Option<usize>>,
    pub bodies: Vec<RigidBody>,
    /// body of each node, if the node is rigid
    pub node_body: Vec<Option<usize>>,
}

fn dof_of(s: &str) -> Result<usize, String> {
    Ok(match s.trim() {
        "x" | "Rx_dof" => 0,
        "y" | "Ry_dof" => 1,
        "z" | "Rz_dof" => 2,
        "Rx" | "Ru" | "Ru_dof" => 3,
        "Ry" | "Rv" | "Rv_dof" => 4,
        "Rz" | "Rw" | "Rw_dof" => 5,
        o => return Err(format!("bad rigid dof '{o}'")),
    })
}

fn lc_of(n: &Node) -> Result<Option<i64>, String> {
    match n.attr("lc") {
        None => Ok(None),
        Some(s) => s
            .trim()
            .parse()
            .map(Some)
            .map_err(|_| format!("bad lc '{s}'")),
    }
}

impl RigidSystem {
    pub fn from_model(m: &Model) -> Result<RigidSystem, String> {
        // FERigidSystem::CreateObjects: one body per rigid material, then bodies whose
        // elements share nodes are merged (the lower index wins); a node takes the rigid
        // material of the last solid domain (in order) that contains it
        let nmat = m.materials.len();
        let mut mrb: Vec<i64> = vec![-1; nmat];
        let mut n = 0;
        for (k, mat) in m.materials.iter().enumerate() {
            if mat.kind == "rigid body" {
                mrb[k] = n;
                n += 1;
            }
        }
        let rigid_blocks: Vec<(usize, &crate::model::ElementBlock)> = m
            .blocks
            .iter()
            .filter_map(|blk| {
                let mk = blk.material.as_deref().and_then(|s| m.material_index(s))?;
                (mrb[mk] >= 0).then_some((mk, blk))
            })
            .collect();
        if let Some((_, b)) = rigid_blocks.iter().find(|(_, b)| !b.kind.is_solid()) {
            return Err(format!(
                "rigid shell domain {} is not supported",
                b.name.as_deref().unwrap_or("?")
            ));
        }
        let mut rid: Vec<Option<usize>> = vec![None; m.node_count()];
        for (mk, blk) in &rigid_blocks {
            for e in 0..blk.len() {
                for &a in blk.element(e) {
                    rid[a] = Some(*mk);
                }
            }
        }
        loop {
            let mut done = true;
            for (_, blk) in &rigid_blocks {
                for e in 0..blk.len() {
                    let conn = blk.element(e);
                    let mm = rid[conn[0]].expect("rigid element node");
                    for &a in &conn[1..] {
                        let nn = rid[a].expect("rigid element node");
                        if mrb[nn] != mrb[mm] {
                            if mrb[nn] < mrb[mm] {
                                mrb[mm] = mrb[nn];
                            } else {
                                mrb[nn] = mrb[mm];
                            }
                            done = false;
                        }
                    }
                }
            }
            if done {
                break;
            }
        }
        // reindex the bodies left after merging
        let mut mrc: Vec<i64> = vec![-1; nmat];
        for &b in &mrb {
            if b >= 0 {
                mrc[b as usize] = 0;
            }
        }
        let mut nrb = 0;
        for c in mrc.iter_mut() {
            if *c == 0 {
                *c = nrb;
                nrb += 1;
            }
        }
        let mat_body: Vec<Option<usize>> = mrb
            .iter()
            .map(|&b| (b >= 0).then(|| mrc[b as usize] as usize))
            .collect();
        let mut bodies: Vec<RigidBody> = Vec::new();
        for i in 0..nrb as usize {
            // the body takes the data of its first material
            let k = mat_body.iter().position(|&b| b == Some(i)).unwrap();
            bodies.push(RigidBody {
                material: k,
                mass: 0.0,
                r0: [0.0; 3],
                rt: [0.0; 3],
                q: Quat::IDENTITY,
                euler: [0.0; 3],
                fixed: [false; 6],
                loads: Vec::new(),
                presc: [None; 6],
                ut: [0.0; 6],
                up: [0.0; 6],
            });
        }
        let node_body: Vec<Option<usize>> =
            rid.iter().map(|r| r.and_then(|mk| mat_body[mk])).collect();
        // mass and center of mass: domain sums, added per body (FERigidBody::UpdateCOM)
        let mut com = vec![[0.0; 3]; bodies.len()];
        for (mk, blk) in &rigid_blocks {
            let bi = mat_body[*mk].unwrap();
            let dens = m.materials[*mk].param("density").unwrap_or(1.0);
            let tr = ElementTraits::new(&blk.kind);
            let (mut mass, mut c) = (0.0, [0.0; 3]);
            for e in 0..blk.len() {
                let conn = blk.element(e);
                let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
                for g in 0..tr.gauss_points() {
                    let dm = dens * det3(&tr.jacobian(&x0, g)) * tr.weights[g];
                    mass += dm;
                    for (a, h) in tr.h[g].iter().enumerate() {
                        for i in 0..3 {
                            c[i] += x0[a][i] * h * dm;
                        }
                    }
                }
            }
            bodies[bi].mass += mass;
            for i in 0..3 {
                com[bi][i] += c[i];
            }
        }
        for (b, c) in bodies.iter_mut().zip(&com) {
            let given = m.materials[b.material]
                .tree
                .child("center_of_mass")
                .map(|n| {
                    let v: Vec<f64> = n
                        .text
                        .split(',')
                        .filter_map(|s| s.trim().parse().ok())
                        .collect();
                    v
                });
            b.r0 = match given {
                Some(v) if v.len() == 3 => [v[0], v[1], v[2]],
                Some(_) => return Err("bad center_of_mass".to_string()),
                None if b.mass != 0.0 => [c[0] / b.mass, c[1] / b.mass, c[2] / b.mass],
                None => *c,
            };
            b.rt = b.r0;
        }
        let mut rs = RigidSystem {
            bodies,
            node_body,
            mat_body,
        };
        rs.read_bcs(m)?;
        rs.read_node_sets(m)?;
        Ok(rs)
    }

    /// the rigid body of a rigid material (by id or name)
    pub fn body(&self, m: &Model, key: &str) -> Result<usize, String> {
        let mk = m
            .material_index(key)
            .ok_or_else(|| format!("unknown rigid material {key}"))?;
        self.mat_body[mk].ok_or_else(|| format!("material {key} is not a rigid body"))
    }

    /// rigid node sets (FERigidNodeSet): 4.0 `<bc type="rigid" node_set><rb>`, 2.5
    /// `<rigid rb node_set>`; the nodes move with the body from the start
    fn read_node_sets(&mut self, m: &Model) -> Result<(), String> {
        let Some(sec) = m.section("Boundary") else {
            return Ok(());
        };
        for b in &sec.children {
            let key = match (b.name.as_str(), b.attr("type").unwrap_or("")) {
                ("bc", "rigid") => b
                    .child("rb")
                    .map(|n| n.text.clone())
                    .ok_or("rigid node set without rb")?,
                ("rigid", _) => b.attr("rb").ok_or("<rigid> without rb")?.to_string(),
                _ => continue,
            };
            for c in &b.children {
                if !matches!(c.name.as_str(), "rb" | "node") {
                    return Err(format!("rigid node set: <{}> not supported", c.name));
                }
            }
            let body = self.body(m, &key)?;
            for a in crate::solver::node_list(m, b)? {
                self.node_body[a] = Some(body);
            }
        }
        Ok(())
    }

    /// fixed dofs and applied forces and moments: 2.5 `<Boundary><rigid_body mat>`,
    /// 4.0 `<Rigid>` `rigid_fixed`, `rigid_force`, `rigid_moment`
    fn read_bcs(&mut self, m: &Model) -> Result<(), String> {
        if let Some(sec) = m.section("Boundary") {
            for rb in sec.children_named("rigid_body") {
                let b = self.body(m, rb.attr("mat").ok_or("rigid_body without mat")?)?;
                for c in &rb.children {
                    let dof = dof_of(c.attr("bc").ok_or("rigid_body entry without bc")?)?;
                    match c.name.as_str() {
                        "fixed" => self.bodies[b].fixed[dof] = true,
                        "force" => {
                            if c.attr("type").is_some_and(|t| t != "load") {
                                return Err("rigid follower/target forces not supported".into());
                            }
                            let v = c.value().ok_or("rigid force: not a number")?;
                            self.bodies[b].loads.push((dof, v, lc_of(c)?));
                        }
                        "prescribed" => {
                            let v = c.value().ok_or("rigid prescribed: not a number")?;
                            self.prescribe(
                                b,
                                dof,
                                v,
                                lc_of(c)?,
                                c.attr("type") == Some("relative"),
                            )?;
                        }
                        o => return Err(format!("rigid_body <{o}> not supported")),
                    }
                }
            }
        }
        if let Some(sec) = m.section("Rigid") {
            for c in &sec.children {
                if c.name == "rigid_connector" {
                    // read by connectors::from_model
                    continue;
                }
                let ty = c.attr("type").unwrap_or("");
                let rb = c
                    .child("rb")
                    .map(|n| n.text.clone())
                    .ok_or("rigid entry without rb")?;
                let b = self.body(m, &rb)?;
                match (c.name.as_str(), ty) {
                    ("rigid_bc", "rigid_fixed") => {
                        for d in ["Rx_dof", "Ry_dof", "Rz_dof", "Ru_dof", "Rv_dof", "Rw_dof"] {
                            if c.child(d).is_some_and(|n| n.text.trim() == "1") {
                                self.bodies[b].fixed[dof_of(d)?] = true;
                            }
                        }
                    }
                    ("rigid_load", "rigid_force") | ("rigid_load", "rigid_moment") => {
                        if c.child("load_type")
                            .is_some_and(|n| !matches!(n.text.trim(), "0" | "LOAD"))
                        {
                            return Err("rigid follower/target loads not supported".into());
                        }
                        // 4.0 names: rigid_force dof Rx/Ry/Rz (translations),
                        // rigid_moment dof Ru/Rv/Rw (or their enum indices)
                        let d = c.child("dof").ok_or("rigid load without dof")?;
                        let dof = match (ty, d.text.trim()) {
                            ("rigid_force", "Rx" | "0") => 0,
                            ("rigid_force", "Ry" | "1") => 1,
                            ("rigid_force", "Rz" | "2") => 2,
                            ("rigid_moment", "Ru" | "0") => 3,
                            ("rigid_moment", "Rv" | "1") => 4,
                            ("rigid_moment", "Rw" | "2") => 5,
                            (_, o) => return Err(format!("bad {ty} dof '{o}'")),
                        };
                        let v = c.child("value").ok_or("rigid load without value")?;
                        let val = v.value().ok_or("rigid load value: not a number")?;
                        self.bodies[b].loads.push((dof, val, lc_of(v)?));
                    }
                    ("rigid_bc", "rigid_displacement") | ("rigid_bc", "rigid_rotation") => {
                        let d = c.child("dof").ok_or("prescribed rigid dof without dof")?;
                        let dof = match (ty, d.text.trim()) {
                            ("rigid_displacement", "x" | "0") => 0,
                            ("rigid_displacement", "y" | "1") => 1,
                            ("rigid_displacement", "z" | "2") => 2,
                            ("rigid_rotation", "Ru" | "0") => 3,
                            ("rigid_rotation", "Rv" | "1") => 4,
                            ("rigid_rotation", "Rw" | "2") => 5,
                            (_, o) => return Err(format!("bad {ty} dof '{o}'")),
                        };
                        let v = c
                            .child("value")
                            .ok_or("prescribed rigid dof without value")?;
                        let val = v.value().ok_or("prescribed rigid value: not a number")?;
                        let rel = c.child("relative").is_some_and(|n| n.text.trim() == "1");
                        self.prescribe(b, dof, val, lc_of(v)?, rel)?;
                    }
                    (n, t) => return Err(format!("<{n} type=\"{t}\"> not supported")),
                }
            }
        }
        // prescribed overrides fixed (FERigidFixedBCNew fixes open dofs only); prescribed
        // rotations cannot be mixed with free ones (FERigidSolver::PrepStep)
        for (k, b) in self.bodies.iter_mut().enumerate() {
            for j in 0..6 {
                if b.presc[j].is_some() {
                    b.fixed[j] = false;
                }
            }
            if b.prescribed_rotation() && (3..6).any(|j| b.presc[j].is_none() && !b.fixed[j]) {
                return Err(format!(
                    "rigid body {}: rotations cannot mix prescribed and free components",
                    k + 1
                ));
            }
        }
        Ok(())
    }

    /// a prescribed rigid dof. `relative` offsets the value by the body's displacement when
    /// the condition activates; with one analysis step that is the reference state, so the
    /// offset is zero
    fn prescribe(
        &mut self,
        b: usize,
        dof: usize,
        v: f64,
        lc: Option<i64>,
        _relative: bool,
    ) -> Result<(), String> {
        if self.bodies[b].presc[dof].is_some() {
            return Err(format!("rigid body {}: dof {dof} prescribed twice", b + 1));
        }
        self.bodies[b].presc[dof] = Some((v, lc));
        Ok(())
    }

    /// nodes of body b
    pub fn nodes(&self, b: usize) -> Vec<usize> {
        self.node_body
            .iter()
            .enumerate()
            .filter(|(_, nb)| **nb == Some(b))
            .map(|(a, _)| a)
            .collect()
    }

    /// place all rigid nodes: x[a] = r_t + Q (X_a - r_0)
    pub fn place_nodes(&self, x0: &[[f64; 3]], x: &mut [[f64; 3]]) {
        for (a, nb) in self.node_body.iter().enumerate() {
            if let Some(b) = nb {
                x[a] = self.bodies[*b].position(&x0[a]);
            }
        }
    }
}
