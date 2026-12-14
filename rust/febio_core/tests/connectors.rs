//! Rigid connectors (ROADMAP 4.6d): the tangent of the rigid spring and rigid joint is the
//! derivative of their generalized forces with respect to the bodies' translations and
//! (spatial, incremental) rotations, checked by central differences.
use febio_core::connectors;
use febio_core::loadcurve::LoadCurves;
use febio_core::read_str;
use febio_core::rigid::{Quat, RigidSystem};

fn model(connector: &str) -> String {
    let hex = |o: f64| -> String {
        let mut s = String::new();
        for (k, (x, y, z)) in [
            (0., 0., 0.),
            (1., 0., 0.),
            (1., 1., 0.),
            (0., 1., 0.),
            (0., 0., 1.),
            (1., 0., 1.),
            (1., 1., 1.),
            (0., 1., 1.),
        ]
        .iter()
        .enumerate()
        {
            s += &format!(
                "<node id=\"{}\">{},{},{}</node>",
                k + 1 + if o > 0.0 { 8 } else { 0 },
                x + o,
                y,
                z
            );
        }
        s
    };
    format!(
        r#"<?xml version="1.0"?><febio_spec version="4.0"><Module type="solid"/>
<Material><material id="1" name="A" type="rigid body"><density>1</density></material>
<material id="2" name="B" type="rigid body"><density>2</density></material></Material>
<Mesh><Nodes name="all">{}{}</Nodes>
<Elements type="hex8" name="a"><elem id="1">1,2,3,4,5,6,7,8</elem></Elements>
<Elements type="hex8" name="b"><elem id="2">9,10,11,12,13,14,15,16</elem></Elements></Mesh>
<MeshDomains><SolidDomain name="a" mat="A"/><SolidDomain name="b" mat="B"/></MeshDomains>
<Rigid>{connector}</Rigid></febio_spec>"#,
        hex(0.0),
        hex(2.5)
    )
}

#[allow(clippy::needless_range_loop)]
fn check(connector: &str) {
    let m = read_str(&model(connector)).unwrap();
    let mut rs = RigidSystem::from_model(&m).unwrap();
    // a general current state of both bodies
    rs.bodies[0].rt = [0.1, -0.2, 0.05];
    rs.bodies[0].set_rotation(Quat::from_rotation_vector([0.3, -0.2, 0.4]));
    rs.bodies[1].rt = [3.3, 0.4, -0.3];
    rs.bodies[1].set_rotation(Quat::from_rotation_vector([-0.1, 0.5, 0.2]));
    let mut c = connectors::from_model(&m, &rs).unwrap().remove(0);
    c.set_time(&LoadCurves::from_model(&m).unwrap(), 0.0)
        .unwrap();
    let ke = c.stiffness(&rs);
    let h = 1e-6;
    let perturb = |rs: &RigidSystem, j: usize, d: f64| -> [f64; 12] {
        let mut p = rs.clone();
        let b = &mut p.bodies[j / 6];
        let k = j % 6;
        if k < 3 {
            b.rt[k] += d;
        } else {
            let mut v = [0.0; 3];
            v[k - 3] = d;
            let q = Quat::from_rotation_vector(v).mul(&b.q);
            b.set_rotation(q);
        }
        c.forces(&p)
    };
    let scale = ke.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
    let mut worst = 0.0f64;
    for j in 0..12 {
        let (fp, fm) = (perturb(&rs, j, h), perturb(&rs, j, -h));
        for i in 0..12 {
            // K = -dR/du, R += f
            let fd = -(fp[i] - fm[i]) / (2.0 * h);
            worst = worst.max((fd - ke[i][j]).abs());
        }
    }
    assert!(
        worst < 1e-6 * scale,
        "{connector}: worst {worst:e} (scale {scale:e})"
    );
}

#[test]
fn rigid_spring_tangent() {
    check(
        r#"<rigid_connector type="rigid spring"><body_a>A</body_a><body_b>B</body_b>
<k>7</k><insertion_a>1,0.5,0.5</insertion_a><insertion_b>2.5,0.2,0.8</insertion_b><free_length>0.6</free_length></rigid_connector>"#,
    );
}

#[test]
fn rigid_joint_tangent() {
    check(
        r#"<rigid_connector type="rigid joint"><body_a>A</body_a><body_b>B</body_b>
<laugon>0</laugon><penalty>50</penalty><joint>1.75,0.5,0.5</joint></rigid_connector>"#,
    );
}

/// FEBio's joint tangents leave out the derivative of an applied joint force or moment
/// (ea0 Fp, ea0 Mp) with respect to the rotation of body a, so they are exact without them
fn joint(ty: &str, axis: &str, extra: &str) -> String {
    format!(
        r#"<rigid_connector type="rigid {ty} joint"><body_a>A</body_a><body_b>B</body_b>
<laugon>0</laugon><force_penalty>50</force_penalty><moment_penalty>30</moment_penalty>
<joint_origin>1.75,0.5,0.5</joint_origin><{axis}>0.2,0.3,1</{axis}><transverse_axis>1,0,0</transverse_axis>{extra}</rigid_connector>"#
    )
}

#[test]
fn rigid_revolute_joint_tangent() {
    check(&joint("revolute", "rotation_axis", ""));
}

#[test]
fn rigid_prismatic_joint_tangent() {
    check(&joint("prismatic", "translation_axis", ""));
    check(&joint(
        "prismatic",
        "translation_axis",
        "<prescribed_translation>1</prescribed_translation><translation>0.4</translation>",
    ));
}

#[test]
fn rigid_cylindrical_joint_tangent() {
    check(&joint("cylindrical", "joint_axis", ""));
    check(&joint(
        "cylindrical",
        "joint_axis",
        "<prescribed_translation>1</prescribed_translation><translation>0.4</translation>",
    ));
}
