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
        if let Some(mat) = mat {
            if let Err(e) = febio_core::material::from_model(mat) {
                *unsupported.entry(e).or_default() += b.len();
            }
        }
    }
    for (e, n) in &unsupported {
        println!("unsupported: {n} elements: {e}");
    }
}
