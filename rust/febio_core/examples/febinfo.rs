//! Print a summary of a .feb file: febinfo FILE.feb
fn main() {
    let path = std::env::args().nth(1).expect("usage: febinfo FILE.feb");
    let t = std::time::Instant::now();
    let m = febio_core::read_file(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    println!(
        "febio_spec {} module {:?} ({:.2} s)",
        m.version,
        m.module,
        t.elapsed().as_secs_f64()
    );
    println!("nodes {}", m.node_count());
    println!("solid elements {}", m.solid_element_count());
    println!("element blocks {}", m.blocks.len());
    println!(
        "materials {} + discrete {}",
        m.materials.len(),
        m.discrete_materials.len()
    );
    println!(
        "node sets {}, surfaces {}, discrete sets {}",
        m.node_sets.len(),
        m.surfaces.len(),
        m.discrete_sets.len()
    );
    let secs: Vec<_> = m.sections.iter().map(|s| s.name.as_str()).collect();
    println!("other sections {secs:?}");
    // materials the core cannot build yet, with the number of elements using them
    let mut unsupported: std::collections::BTreeMap<String, usize> = Default::default();
    for b in m.blocks.iter().filter(|b| b.kind.is_solid()) {
        let mat = b.material.as_ref().and_then(|k| {
            m.materials.iter().find(|x| {
                x.id.map(|i| i.to_string()).as_deref() == Some(k.as_str())
                    || x.name.as_deref() == Some(k.as_str())
            })
        });
        // rigid elements are handled by the rigid system (4.6)
        if let Some(mat) = mat.filter(|x| x.kind != "rigid body") {
            if let Err(e) = febio_core::material::from_model(mat) {
                *unsupported.entry(e).or_default() += b.len();
            }
        }
    }
    for (e, n) in &unsupported {
        println!("unsupported: {n} elements: {e}");
    }
    // load curves, springs, pressure loads and rigid bodies (4.6)
    match febio_core::loadcurve::LoadCurves::from_model(&m) {
        Ok(lcs) => {
            println!("load curves {}", lcs.curves.len());
            match febio_core::spring::Springs::from_model(&m, &lcs) {
                Ok(s) => println!("springs {}", s.springs.len()),
                Err(e) => println!("unsupported: springs: {e}"),
            }
        }
        Err(e) => println!("unsupported: load curves: {e}"),
    }
    match febio_core::surface::PressureLoad::from_model(&m) {
        Ok(p) => println!("pressure loads {}", p.len()),
        Err(e) => println!("unsupported: pressure loads: {e}"),
    }
    // contact (4.7): sliding-elastic; other contact types are listed as unsupported
    match febio_core::contact::SlidingInterface::from_model(&m) {
        Ok(c) => {
            let s2 = c
                .iter()
                .filter(|i| i.kind == febio_core::contact::SlidingKind::Sliding2)
                .count();
            println!("sliding-elastic interfaces {}, sliding2 {s2}", c.len() - s2)
        }
        Err(e) => println!("unsupported: sliding contact: {e}"),
    }
    match febio_core::node_facet::NodeOnFacet::from_model(&m) {
        Ok(c) => println!("node-on-facet interfaces {}", c.len()),
        Err(e) => println!("unsupported: node-on-facet contact: {e}"),
    }
    if let Some(sec) = m.section("Contact") {
        let mut other: std::collections::BTreeMap<&str, usize> = Default::default();
        for c in sec.children_named("contact") {
            let ty = c.attr("type").unwrap_or("");
            if !matches!(
                ty,
                "sliding-elastic"
                    | "sliding-tension-compression"
                    | "sliding2"
                    | "sliding_with_gaps"
                    | "sliding-node-on-facet"
            ) {
                *other.entry(ty).or_default() += 1;
            }
        }
        for (ty, k) in other {
            println!("unsupported: {k} contact interfaces: {ty}");
        }
    }
    match febio_core::rigid::RigidSystem::from_model(&m) {
        Ok(r) => println!(
            "rigid bodies {}, rigid nodes {}",
            r.bodies.len(),
            r.node_body.iter().filter(|b| b.is_some()).count()
        ),
        Err(e) => println!("unsupported: rigid bodies: {e}"),
    }
}
