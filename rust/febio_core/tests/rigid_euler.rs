//! Unwrapped rigid-body Euler angles (FEBio's FERigidBody::SetRotation, 4.13 develop).
use febio_core::rigid::{Quat, RigidBody};
use std::f64::consts::PI;

fn body() -> RigidBody {
    RigidBody {
        material: 0,
        mass: 1.0,
        r0: [0.0; 3],
        rt: [0.0; 3],
        q: Quat::IDENTITY,
        euler: [0.0; 3],
        fixed: [false; 6],
        loads: Vec::new(),
        presc: [None; 6],
        ut: [0.0; 6],
        up: [0.0; 6],
    }
}

#[test]
fn yaw_continues_past_180_degrees() {
    let mut b = body();
    // 400 degrees about z in 10-degree steps: the yaw keeps growing instead of wrapping
    for k in 1..=40 {
        let a = (10 * k) as f64 * PI / 180.0;
        b.set_rotation(Quat::from_rotation_vector([0.0, 0.0, a]));
        assert!((b.euler[2] - a).abs() < 1e-12, "step {k}: {:?}", b.euler);
        assert!(b.euler[0].abs() < 1e-12 && b.euler[1].abs() < 1e-12);
    }
}

#[test]
fn small_rotations_match_principal_angles() {
    let mut b = body();
    let q = Quat::from_rotation_vector([0.05, -0.08, 0.03]);
    b.set_rotation(q);
    let e = q.euler();
    for i in 0..3 {
        assert!((b.euler[i] - e[i]).abs() < 1e-15);
    }
}

#[test]
fn pitch_through_gimbal_lock_stays_continuous() {
    let mut b = body();
    // pitch about y from 0 to 120 degrees, through 90 (gimbal lock)
    let mut prev = b.euler;
    for k in 1..=24 {
        let a = (5 * k) as f64 * PI / 180.0;
        b.set_rotation(Quat::from_rotation_vector([0.0, a, 0.0]));
        let jump: f64 = (0..3).map(|i| (b.euler[i] - prev[i]).abs()).sum();
        assert!(
            jump < 0.1 + 1e-9,
            "step {k}: {:?} after {:?}",
            b.euler,
            prev
        );
        // a pure pitch: sin(Y) = sin(a) whatever branch the unwrapping picks
        assert!((b.euler[1].sin() - a.sin()).abs() < 1e-9, "{:?}", b.euler);
        prev = b.euler;
    }
    assert!(
        (b.euler[1] - 120f64.to_radians()).abs() < 1e-9,
        "{:?}",
        b.euler
    );
}
