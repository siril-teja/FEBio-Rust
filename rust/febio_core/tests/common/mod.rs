//! Shared test models.

/// unit cube of 2x2x2 neo-Hookean hex8, symmetry planes fixed, top face pulled to stretch
/// `lam` along z
pub fn cube(lam: f64, extra_control: &str) -> String {
    let mut nodes = String::new();
    let id = |i: usize, j: usize, k: usize| 1 + i + 3 * (j + 3 * k);
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                nodes += &format!(
                    "<node id=\"{}\">{},{},{}</node>",
                    id(i, j, k),
                    i as f64 / 2.0,
                    j as f64 / 2.0,
                    k as f64 / 2.0
                );
            }
        }
    }
    let mut el = String::new();
    let mut e = 0;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                e += 1;
                el += &format!(
                    "<elem id=\"{e}\">{},{},{},{},{},{},{},{}</elem>",
                    id(i, j, k),
                    id(i + 1, j, k),
                    id(i + 1, j + 1, k),
                    id(i, j + 1, k),
                    id(i, j, k + 1),
                    id(i + 1, j, k + 1),
                    id(i + 1, j + 1, k + 1),
                    id(i, j + 1, k + 1)
                );
            }
        }
    }
    let set = |f: &dyn Fn(usize, usize, usize) -> bool| {
        let mut v = Vec::new();
        for k in 0..3 {
            for j in 0..3 {
                for i in 0..3 {
                    if f(i, j, k) {
                        v.push(id(i, j, k).to_string());
                    }
                }
            }
        }
        v.join(",")
    };
    format!(
        r#"<?xml version="1.0"?>
<febio_spec version="4.0"><Module type="solid"/>
<Control><analysis>STATIC</analysis><time_steps>4</time_steps><step_size>0.25</step_size>
<solver type="solid">{extra_control}<qn_method type="BFGS"><max_ups>10</max_ups></qn_method></solver></Control>
<Material><material id="1" name="m" type="neo-Hookean"><E>1</E><v>0.3</v></material></Material>
<Mesh><Nodes name="all">{nodes}</Nodes><Elements type="hex8" name="b">{el}</Elements>
<NodeSet name="x0">{}</NodeSet><NodeSet name="y0">{}</NodeSet><NodeSet name="z0">{}</NodeSet>
<NodeSet name="top">{}</NodeSet></Mesh>
<MeshDomains><SolidDomain name="b" mat="m"/></MeshDomains>
<Boundary>
<bc name="a" type="zero displacement" node_set="x0"><x_dof>1</x_dof><y_dof>0</y_dof><z_dof>0</z_dof></bc>
<bc name="b" type="zero displacement" node_set="y0"><x_dof>0</x_dof><y_dof>1</y_dof><z_dof>0</z_dof></bc>
<bc name="c" type="zero displacement" node_set="z0"><x_dof>0</x_dof><y_dof>0</y_dof><z_dof>1</z_dof></bc>
<bc name="d" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">{}</value><relative>0</relative></bc>
</Boundary>
<LoadData><load_controller id="1" type="loadcurve"><points><pt>0,0</pt><pt>1,1</pt></points></load_controller></LoadData>
</febio_spec>"#,
        set(&|i, _, _| i == 0),
        set(&|_, j, _| j == 0),
        set(&|_, _, k| k == 0),
        set(&|_, _, k| k == 2),
        lam - 1.0
    )
}
