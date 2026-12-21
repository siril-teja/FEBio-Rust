//! Nodal internal forces of the solid elements (FEBio FEElasticSolidDomain::ElementInternalForce):
//! f_a = sum_g sigma_g grad_x(H_a) det(J_t) w_g, with grad_x and J_t on the current
//! configuration. Rigid elements carry no internal forces.
use crate::element::ElementTraits;
use crate::material::{from_model, Point};
use crate::model::Model;

/// Add the internal forces of all deformable solid elements at current positions x to f
/// (by node). Returns the number of elements evaluated.
pub fn internal_forces(m: &Model, x: &[[f64; 3]], f: &mut [[f64; 3]]) -> Result<usize, String> {
    let mut count = 0;
    for b in m.blocks.iter().filter(|b| b.kind.is_solid()) {
        let key = b
            .material
            .as_deref()
            .ok_or("element block without material")?;
        let mk = m
            .material_index(key)
            .ok_or_else(|| format!("unknown material {key}"))?;
        if m.materials[mk].kind == "rigid body" {
            continue;
        }
        let mat = from_model(&m.materials[mk])?;
        let tr = ElementTraits::new(&b.kind);
        for e in 0..b.len() {
            let conn = b.element(e);
            let x0: Vec<[f64; 3]> = conn.iter().map(|&a| m.nodes[a]).collect();
            let xt: Vec<[f64; 3]> = conn.iter().map(|&a| x[a]).collect();
            let q = mat.local_cs(&x0);
            for g in 0..tr.gauss_points() {
                let fg = tr.deformation_gradient(&x0, &xt, g);
                let mut r0 = [0.0; 3];
                for (a, h) in tr.h[g].iter().enumerate() {
                    for k in 0..3 {
                        r0[k] += h * x0[a][k];
                    }
                }
                let s = mat.stress(
                    &fg,
                    &Point {
                        q,
                        r0,
                        a: [0.0; 3],
                        hist: 0.0,
                        id: 0,
                        t: 0.0,
                    },
                );
                let (grads, detj) = tr.gradients(&xt, g);
                let w = detj * tr.weights[g];
                for (&a, gx) in conn.iter().zip(&grads) {
                    for i in 0..3 {
                        f[a][i] += (gx[0] * s[i][0] + gx[1] * s[i][1] + gx[2] * s[i][2]) * w;
                    }
                }
            }
            count += 1;
        }
    }
    Ok(count)
}
