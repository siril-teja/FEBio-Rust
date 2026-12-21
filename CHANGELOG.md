# Changelog

All notable changes to FEBio-Rust. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

Every pull request into `main` bumps `VERSION` according to its [conventional-commit](https://www.conventionalcommits.org/en/v1.0.0/) type:

| type | bump |
|---|---|
| breaking change (`!` or `BREAKING CHANGE:`) | major |
| `feat` | minor |
| everything else (`fix`, `perf`, `refactor`, `docs`, `test`, `build`, `ci`, `chore`, `revert`) | patch |

The FEBio version this fork is based on (`FEBioLib/version.h`, currently 4.13.0) is upstream's and is not changed here.

## [3.24.0] - 2026-12-21

### Added
- **Reactive viscoelasticity** (ROADMAP 4.4g): FEBio's `reactive viscoelastic` and `uncoupled reactive viscoelastic` (strong bonds plus weak bonds that break and reform in generations). Each integration point keeps its generations, updated at every residual evaluation as FEBio's UpdateSpecializedMaterialPoints does, kept when a step converges and restored when a step is retried. Supported: kinetics types I and II, the any-strain, distortional and dilatational triggers, `emin`, `wmin` with generation culling, an `elastic damage` strong-bond material, and the relaxations `relaxation-exponential`, `-exp-distortion`, `-Fung`, `-Park`, `-Park-distortion`, `-power`, `-power-distortion`, `-Prony`, `-Malkin`, `-Malkin-distortion` and `-CSexp`, with FEBio's special functions (Ei, upper incomplete gamma, K1). Test-suite ma28–ma31, ma35, ma38, ma39, ma41, ma43, ma45, ma46 and ma67 match FEBio's gold standards; ma26 and ma27 are round-off sensitive (one or two iterations; data within 2e-12). 101 of 109 models with a gold standard are identical.
- A material can keep per-point state that changes within a step (`ElasticMaterial::has_state` and its update, commit and rollback hooks); material points carry their index and the current time.

## [3.23.0] - 2026-12-21

### Added
- **Ogden** (ROADMAP 4.4f): FEBio's uncoupled `Ogden` and coupled `Ogden unconstrained` (`cp`), up to six terms (`c1`..`c6`, `m1`..`m6`), evaluated with FEBio's cyclic Jacobi eigen-decomposition and its tangent for equal principal stretches. Test-suite co28, co29, co38, co39, co40, ma01 and ma02 match FEBio's gold standards (89 of 95 models with a gold standard identical); co37 is round-off sensitive (347 iterations, gold 345, this repository's C++ FEBio 348).

### Fixed
- The solver's guard against accepting a diverged state compared the residual with the step's first residual only, which can be round-off zero (1e-68 before contact engages, co37); the reference is now the largest residual of an iterate that did not diverge in energy.

## [3.22.0] - 2026-12-21

### Added
- **Facet-on-facet sliding contact** (ROADMAP 4.8e): FEBio's `sliding-facet-on-facet` (`facet-to-facet sliding`) with Gauss-point closest-point projection, augmented Lagrangian, two-pass contact pressures projected to the facet Gauss points, auto penalty and the higher-order (`knmult`) stiffness. Test-suite co01, co13 and co35 match FEBio's gold standards (82 of 87 models with a gold standard identical). Friction parameters are ignored with FEBio's warning; self-contact, `knmult` < 0, `seg_up`, `node_reloc`, `update_penalty`, `smooth_aug` and `dxtol` are refused.

## [3.21.0] - 2026-12-21

### Added
- **Single-step `<Step>`** (ROADMAP 4.1e): a `<Step>` holding one `<step>`, the layout FEBio Studio writes, is the whole analysis; its sections are merged into the model-level ones (the step's `<Control>` entries replace the model-level ones; its boundary conditions, loads and contact follow the model-level ones, as FEBio applies them). Several steps are still refused.
- **`logSolve`**: FESolidSolver2's logarithmic residual transform (Aggarwal), applied after the first time step as FEBio does. It was accepted and ignored before.
- **`Veronda-Westmann`** (ROADMAP 4.4e): FEBio's isotropic uncoupled Veronda-Westmann, the matrix of `trans iso Veronda-Westmann` with the same operations.
- Test suite: mi35 (single step, `logSolve`, Veronda-Westmann) matches FEBio's gold standard exactly and joins the CI `--check` list; oi01 and oi03 (no gold standard) give this repository's C++ FEBio's iterations and convergence norms exactly. 89 of 552 models run; 79 of the 84 with a gold standard are identical.

### Fixed
- `Control <arc_length>` > 0 (arc-length continuation) is refused; it was ignored.

## [3.20.0] - 2026-12-21

### Added
- **Penta6 elements** (ROADMAP 4.3b): FEBio's 6-node wedge with its default 6-point rule (FE_PENTA6G6). Uncoupled materials on penta6 use the three-field domain, as FEBio's `use_three_field_hex` does; xplt and VTK output.
- Verification: the suite's 31 Penta6 models are biphasic, fluid or dynamic, so 64 hex8 suite models were converted to wedges (each hex split into two; matching surface facets split into triangles) and run in febio-rs and this repository's C++ FEBio. 52 of the 61 that finish in both give identical iteration counts and every convergence norm within 1e-6 (44 within 1e-8). The rest are round-off in converged norms or runs that fail in both codes.

### Fixed
- A `local` fiber or `mat_axis` that names an element node beyond the element's node count is refused at input (it panicked; FEBio reads out of range).

## [3.19.0] - 2026-12-21

### Added
- **Elastic damage** (ROADMAP 4.4d): ports of FEDamageMaterial (`elastic damage`) and FEDamageMaterialUC (`uncoupled elastic damage`). Stress and tangent are the base material's scaled by 1 − D, D = Dmax·F(Ξ) with Ξ the largest criterion value reached at a converged state (updated at the start of each time step, as FEBio does). CDFs: Simo, log-normal, Weibull, step, quintic polynomial. Criteria: Simo, strain energy density, specific strain energy, von Mises stress, max shear stress, max normal stress, max normal Lagrange strain, octahedral shear strain. Principal values use a port of FEBio's symmetric eigen-solver, so criteria match to round-off.
- **`fiber-pow-linear`** (FEElasticFiberPowLinear) and **`fiber-pow-linear-uncoupled`** (FEFiberPowLinearUC): power-law toe, linear beyond `lam0`; usable as damage base materials and mixture components.
- Per-integration-point history storage in the solver for materials that need it.
- Test suite: dm01–dm16 match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations (data within 2e-12) and are added to the CI `--check` list; their convergence norms equal this repository's C++ FEBio's to the printed digits (dm12–dm16 differ only in round-off tails of converged norms). 86 of 552 models run; 78 of the 83 with a gold standard are identical. dm17 needs shell thickness.

## [3.18.0] - 2026-12-21

### Added
- **Uncoupled solid mixture** (ROADMAP 4.5c): port of FEUncoupledElasticMixture, the sum of its uncoupled components' deviatoric stresses and tangents with the mixture's own `k` and `pressure_model`, solved on the three-field domain where FEBio does. `mat_axis` (`vector`, `local`) and `<ElementData type="mat_axis">` apply as for the solid mixture.
- **`uncoupled fiber-exp-linear`** (FEUncoupledFiberExpLinear): the tension-only exponential-linear fiber of the trans-iso materials on its own (`c3`, `c4`, `c5`, `lambda`).
- Test suite: ma63 and ma65 now match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 3e-12, and are added to the CI `--check` list. 70 of 552 models run; 62 of the 67 with a gold standard are identical. The other twelve uncoupled-mixture models each need another component (elastic damage, active contraction, viscous, fiber-CDF, reactive viscoelastic). Uncoupled mixtures with material and element axes give this repository's C++ FEBio's iterations and convergence norms in every step.

### Changed
- An uncoupled material's `k` defaults to 0 as in FEBio; a top-level uncoupled material needs k > 0 ("K must be a positive number"), and a component's `k` is ignored.

## [3.17.0] - 2026-12-20

### Added
- **Material axes** (ROADMAP 4.5b):
  - `<mat_axis type="vector">` (FEMat3dVectorMap, with its fallback when `d` is parallel to `a`) and `type="local"` on orthotropic elastic and solid mixtures, the materials that have FEBio's `mat_axis` property, top-level or (vector) inside a mixture, where the mixture's axes compose with the component's as in FEMaterial::GetLocalCS.
  - **`<MeshData><ElementData type="mat_axis">`**: per-element axes mat3d(a, d) (FEBioMeshDataSection4::ParseMaterialAxes). On a material with the `mat_axis` property they replace its axes; on any other material they rotate the material point (FEMaterialPoint::m_Q), through FEBio's quaternion round trip. Element axes together with the material's own `mat_axis` are refused.
  - `mat_axis` on trans-iso Mooney-Rivlin, Veronda-Westmann and fiber-exp-pow is refused as FEBio does (invalid tag).
- **Fiber generators**: `local` (FELocalVectorGenerator, element nodes n0 → n1), `spherical` (FESphericalVectorGenerator), and `vector` given as a `<vector>` parameter as well as text. A `local` or `user` fiber inside a mixture component is refused.
- Test suite: fi02, fi04–fi09 and ma15 now match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12, and are added to the CI `--check` list. 68 of 552 models run; 60 of the 65 with a gold standard are identical. Element `mat_axis` data on orthotropic, trans-iso and mixture models, and `local` and `vector` axes on mixtures, give this repository's C++ FEBio's iterations and convergence norms in every step.

### Fixed
- Fiber directions are normalized once, where the material uses them, by division as FEVec3dValuator::unitVector does; the `vector` generator keeps its raw value. Before, a non-axis fiber could differ by an ulp in length and switch the tension-only fiber at the reference state (fi06 took 31 iterations instead of 30).

## [3.16.0] - 2026-12-14

### Added
- **Transversely isotropic Mooney-Rivlin and Veronda-Westmann** (ROADMAP 4.4c): ports of FETransIsoMooneyRivlin and FETransIsoVerondaWestmann, uncoupled (three-field on hex8 as in FEBio), with FEBio's FEFiberExpLinearUC fiber: tension-only, exponential (c3, c4) up to `lam_max` and linear (c5) beyond. Stress and tangent are FEBio's; the tangent matches the finite-difference Truesdell rate in both fiber branches. `mat_axis` and `active_contraction` on these materials are refused.
- **`<MeshData><ElementData type="fiber">`**: per-element fiber directions for a material with `<fiber type="user"/>`, read as FEBioMeshDataSection4::ParseMaterialFibers does (the element set is the domain, vectors normalized). Other mesh data (`mat_axis`, mapped parameters, node and surface data, shell thickness) is refused by name.
- Test suite: fi10 and fi11 now match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 7e-13, and are added to the CI `--check` list. 60 of 552 models run; 52 of the 57 with a gold standard are identical.

## [3.15.0] - 2026-12-14

### Added
- **Revolute, prismatic and cylindrical rigid joints** (ROADMAP 4.6e): ports of FERigidRevoluteJoint, FERigidPrismaticJoint and FERigidCylindricalJoint, static, penalty and augmented Lagrangian.
  - Load-curve driven `translation` and `rotation` (prescribed, with `prescribed_translation` / `prescribed_rotation`) or `force` and `moment` (applied) along the joint axis; `torsion_stiffness` on revolute joints; `auto_penalty`.
  - Forces, moments, the 12 × 12 tangent and the augmentation tests (`gaptol`, `angtol`, `tolerance`, `minaug`, `maxaug`) are FEBio's. The tangents match central differences without applied joint loads; FEBio leaves out the derivative of an applied joint force or moment, and so does the core, so iterations match FEBio's. Damping (dynamics) and Lagrange multipliers are refused.
- **`full Newton`** quasi-Newton strategy (FEFullNewtonStrategy): a reformation every iteration.
- Rigid body reaction forces and moments (log `Fx` … `Mz`) include the connectors' forces, as FEBio's `m_Fr`, `m_Mr` do.
- Test suite: rj01, rj06, rj08, rj09 and rj15 now match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12, and are added to the CI `--check` list. rj05 (moment penalty 1e18) matches its data (6e-13) but takes two more iterations in its near-singular first step. rj18 runs and fails at t = 1.8 exactly as this repository's C++ FEBio does; its gold standard is from an FEBio version that converges. 58 of 552 models run; 50 of the 55 with a gold standard are identical.

## [3.14.0] - 2026-12-14

### Added
- **Rigid connectors** (ROADMAP 4.6d): ports of FERigidJoint and FERigidSpring, static.
  - `rigid joint`: a spherical joint enforced by a penalty on the separation of the two body points, with augmented-Lagrangian updates (`laugon` = 1, the default). Lagrange multipliers are refused.
  - `rigid spring`: a linear spring between insertion points, with an optional free length.
  - Both are read from 4.0 `<Rigid><rigid_connector>` and the 2.5 `<Constraints>` form. Forces, moments and the 12 × 12 tangent are FEBio's, and the tangents match central differences of the forces in the bodies' translations and rotations.
  - Other connector types are refused by name.
- **Rigid bodies merged through shared nodes**, as FERigidSystem::CreateObjects does. Rigid materials whose elements share nodes form one body, which takes the first material's data; mass and center of mass are summed per domain.
- **Rigid node sets**: 4.0 `<bc type="rigid">` and 2.5 `<rigid>` attach nodes to a rigid body (FERigidNodeSet).
- Node sets can be given as `@elem_set:NAME`, the nodes of an element block.
- Test suite: co27, ri01, ri02, ri04, ri05, ri06 and tu02 now run and match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 3e-12. They are added to the CI `--check` list. 52 of 552 models run; 45 of the 49 with a gold standard are identical.

## [3.13.0] - 2026-12-14

### Added
- **`<Constraints>`** (ROADMAP 4.6c), the first two of FEBio's nonlinear constraints:
  - `rigid_wall` (FERigidWallInterface): penalty or augmented-Lagrangian contact of a surface's nodes with a fixed plane, with a load-curve driven `offset` and `penalty`. FEBio's per-node weights (the facet integration point of the node's index) and its unnormalized plane projection are kept.
  - `linear constraint` (FELinearConstraintSet): sets of linear equations on nodal displacements, by penalty or augmented Lagrangian. Lagrange multipliers (`laugon` = 2) and constraints on rigid nodes are refused.
  - Constraint forces, stiffness and augmentations follow the contact interfaces, as in FEBio. Any constraint turns augmentations on (FESolidSolver2). A step retry restores the rigid walls but not the linear-constraint multipliers, as FEBio's shallow restart snapshot does.
  - Other constraint types are refused by name.
- Verification: a block pressed by a follower pressure onto a penalty rigid wall. It stays homogeneous, with the closed-form stretches and the penetration p l²/ε, exact to 1e-9. With the augmented Lagrangian the penetration falls below 1e-4 of the penalty value.
- Test suite: co08, co10, mi01, mi19 and tu03 now run and match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 4e-9 (co08's gold value is 1.7e-8). They are added to the CI `--check` list. 45 of 552 models run; 38 of the 42 with a gold standard are identical.

## [3.12.0] - 2026-12-14

### Added
- **Mooney-Rivlin and the uncoupled-material framework** (ROADMAP 4.4b). A port of FEUncoupledMaterial and FEMooneyRivlin:
  - Deviatoric stress and tangent of the uncoupled energy W(Ĩ1, Ĩ2), plus FEBio's four volumetric energies (`pressure_model`: default, NIKE3D, Abaqus, Abaqus (GOH)) with bulk modulus `k`.
  - The material tangent matches a finite-difference Truesdell rate for every pressure model, and reduces to μ = 2(c1 + c2), K = k at small strain.
- **Three-field (mean dilatation) solid domain** (FE3FieldElasticSolidDomain, static). The pressure is U′(J̄) with J̄ = v/V per element; the stiffness adds the dilatational term U″(J̄)/V ∇N ⊗ ∇N.
  - Domain selection follows FEBio: uncoupled materials on hex8, penta6 and pyra5 use it by default (`use_three_field_hex`, default on), tet10 when `use_three_field_tet` is on, or any element when `<SolidDomain type="three-field-solid">` is given.
  - The augmented-Lagrangian incompressibility constraint (`laugon` = 1) is refused.
  - The element stiffness matches a finite-difference derivative of the internal force on a distorted hex8 with non-uniform J.
- Verification: Mooney-Rivlin patch tests on distorted hex8 (three-field), tet4 and curved tet10 (three-field) meshes reproduce the affine field, and the reaction virial matches a closed-form Mooney-Rivlin first Piola stress.
- Test suite: 10 more models run (40 of 552). co02, co04, co31, mi03, mi09, mi26, mi27, mi30, ri07 and tu01 match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12. They are added to the CI `--check` list: 33 of the 37 models with a gold standard are now identical.

### Fixed
- Full Newton (`max_ups` = 0) and `reform_augment` = 1 now reform the stiffness after each augmentation, as FEBio does (FENewtonSolver::DoAugmentations). `reform_augment` was previously ignored. co31 (augmented node-on-facet contact, full Newton) went from [24, 197, 274, 144] to FEBio's [24, 185, 257, 185].
- The total solution vector's rigid-rotation entries now compose each step's rotation with the exponential map, as FEBio's UpdateIncrements does at convergence. They were previously added. This changes only `solution_norm`, not the motion: ri07 went from 2.2e-6 to 2.5e-13 against the gold standard.

## [3.11.0] - 2026-12-14

### Added
- **Prescribed rigid motion** (ROADMAP 4.6b): 4.0 `rigid_displacement` (x, y, z) and `rigid_rotation` (Ru, Rv, Rw), and the 2.5 `<rigid_body><prescribed bc lc>` form. It is a port of FERigidPrescribedBC and FERigidSolverNew:
  - A prescribed rigid dof gets an equation (−eq − 2) with a unit diagonal; its stiffness columns times the step's prescribed increment go to the right-hand side.
  - The center of mass follows r_t = r_p + (value − U_p). Prescribed rotations set the rotation from the rotation vector of the prescribed values, so the remaining rotation dofs must be fixed (mixing with free ones is refused, as in FEBio). Prescribed overrides fixed.
  - `relative` is accepted; with one analysis step its offset is zero.
- Test suite: co11, co12, co22 and ri03 now run and match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12 (co11, co12: 8e-15 absolute against a round-off-zero gold `solution_norm`). They are added to the CI `--check` list. 30 of 552 models run; 23 of the 27 with a gold standard are identical.
- `run_testsuite.py` compares data absolutely when the gold value is round-off zero (below 1e-10).
- Verification test: a block attached only to a rigid plate under prescribed translation and a 1 rad rotation moves rigidly, exact to 1e-10; the 2.5 form gives the same result; mixed prescribed and free rotations are refused.

## [3.10.1] - 2026-12-14

### Added
- **Analytical verification** (ROADMAP 4.12, OPEN_ITEMS V7): `rust/febio_core/tests/verification.rs` checks the core against closed-form solutions rather than against FEBio. Each model is generated in the test.
  - Patch tests: distorted hex8, tet4 and curved-edge tet10 meshes, all boundary nodes on u = (F − I)X for a general finite F (J = 1.31). Interior nodes reproduce the affine field to 1e-10; the reaction virial Σ R ⊗ X equals the closed-form neo-Hookean first Piola stress times the volume to 1e-9.
  - Neo-Hookean uniaxial tension by a follower pressure of 0.3 E (axial stretch 1.31): nodal displacements equal the closed form to 1e-9.
  - Lamé thick cylinder, plane strain, three meshes: relative errors 1.26 %, 0.30 %, 0.058 % (observed order 2.0 and 2.4).
  - Hertz line contact (cylinder on a 1000× stiffer flat, a/R = 0.043): half-width from the second moment of the nodal contact forces −0.5 %; peak pressure from the nodal force on the symmetry line +1.2 %; contact force equals the applied load to 6e-5. Integration-point pressures oscillate about the Hertz curve (±25 %), as single-pass point-on-facet contact over-constrains the pressure; only the nodal values are checked.
  - Coulomb sliding block on a rigid base, μ = 0.3, unregularized: F_t/F_n = 0.2999993 once sliding; no net drag after pressing (2e-8).
- The suite runs in under 2 s (release).

## [3.10.0] - 2026-12-13

### Added
- **Coulomb friction for sliding-elastic contact** (`fric_coeff`, `slip_tol`; ROADMAP 4.8d). It is a port of `FESlidingElasticInterface` friction:
  - The trial stick traction at the step's anchor point (projection at the start of the step), with stick when the tangential part is below μ times the normal part. A sticking point stays attached to its anchor; a tensile stick point is released.
  - Slip traction −(ν + μ s₁) p, with the slip direction s₁ from the slip increment over the step, regularized by `slip_tol`.
  - The stick and slip stiffness, with all of FEBio's higher-order terms (`knmult` = 1, as FEBio sets with friction).
  - Augmented traction multipliers (stick: vector multiplier; slip: −(ν + μ s₁) λ).
  - Friction in the reported pressures and tractions and in the surface contact force (facet force QoI). Friction with `tension` is refused, as in FEBio.
- Test-suite results (all five models use Broyden, 3.9.0):
  - co45, co46 and co47 match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12. They are added to the CI `--check` list.
  - co44 (μ = 0.99, the sliding-elastic twin of co16) takes the same iterations as FEBio's own build here (419) and one residual evaluation more (607 vs 606); neither is the gold standard (427).
  - co48 is off by one reformation. Its secondary-pass points have a zero slip increment at first contact, so their slip direction is set by round-off: |w| ~ 1e-15, with opposite signs in FEBio and febio-rs. The primary pass agrees with FEBio's tractions to 1e-12.
  - co44 and co48 data are within 2e-7; the report explains both.
- Unit tests:
  - A slipping surface carries exactly μ times the normal force, along the secondary's motion, with action equal to reaction.
  - The slip and stick stiffnesses both match finite differences of the friction forces to 1e-6 of the largest entry.

Frictionless sliding-elastic and sliding2 arithmetic is unchanged; the 16 previously gated test-suite models give the same results.

## [3.9.0] - 2026-12-13

### Added
- **Broyden quasi-Newton** (ROADMAP 4.1d): a port of FEBio's `FEBroydenStrategy`. It is selected by `<qnmethod>1</qnmethod>` / `BROYDEN` or `<qn_method type="Broyden">`, and is the default for biphasic analyses, as in FEBio's biphasic solver. JFNK is refused.
- `max_buffer_size` and `cycle_buffer` are now honoured for both BFGS and Broyden. They used to be accepted and ignored; the defaults (buffer = `max_ups`, cycling) are unchanged.
- Validation: the 21 test-suite models febio-rs runs were switched to Broyden and run through febio-rs and C++ FEBio (`rust/bench/testsuite/qn_check.py`).
  - 18 give identical time steps, iterations, residual evaluations and reformations.
  - co16 and co21 are the known round-off-sensitive friction models.
  - co20 (two-pass friction) agrees with FEBio's Broyden update denominators to 1e-12 to 4e-10 (relative) over the first ten updates. It then splits at a line search with s ≈ 0.17: 740 vs 745 iterations. Changing only the summation order of the update already moves that iterate by 1e-6, so this is round-off amplification, not a porting difference.
- Unit test: BFGS, Broyden, short and non-cycling buffers all reach the same equilibrium, and both control forms parse.

BFGS arithmetic is unchanged: the FEBio test-suite check is identical (16 models with identical statistics), and the Finley models (`qnmethod` 0) take the same path. No current test-suite model is unblocked by Broyden alone: each of the suite's Broyden models also needs another unsupported feature (co44–co48 now need only sliding-elastic friction, ROADMAP 4.8d).

## [3.8.1] - 2026-12-13

### Fixed
- **Diverged iterates accepted as converged** (OPEN_ITEMS V6). When a step diverges, FEBio resets the reference norms to the diverged state, so with `rtol` = 0 a diverged iterate can pass the energy and displacement tests. febio-rs now fails a step whose converged residual is more than 1e10 times (in norm) the step's first residual, and the time stepper retries it. Finley 49F L1–L5 hybrid as loaded (no `max_residual`) used to fail with a negative Jacobian at t ≈ 1.69; it now follows C++ FEBio's step sequence through the step-17 retries and completes: 102 steps, 655 iterations, ROM 18.4079322743°, IDP L1–2 0.207269541515, facet force L3–4 0.222159918771, identical to the `max_residual` = 1e20 gate run (4 threads, 791 s). The FEBio test-suite check is unchanged (16 models with identical statistics).

## [3.8.0] - 2026-12-13

### Added
- **Coulomb friction for node-on-facet contact** (`sliding-node-on-facet` / `sliding_with_gaps` with `fric_coeff` and `fric_penalty`; ROADMAP 4.8c). It is a port of FEBio's `FESlidingInterface` friction:
  - penalty-regularized trial traction in the secondary facet's parametric coordinates, with the reference metric;
  - return map onto the Coulomb cone μ t_n;
  - traction multipliers updated by the augmentations;
  - frictional data carried over when a node moves to another facet;
  - FEBio's stick tangent (`ktmult` = 0, FEBio's default; other values are refused).

  The frictional traction is included in the surface contact force (facet force QoI). FEBio test-suite models co17 (penalty), co18 (augmented Lagrangian) and co20 (two-pass) match FEBio's gold standards exactly in steps, iterations, residual evaluations and reformations, with data within 2e-12; they are added to the CI `--check` list. co16 and co21 are round-off sensitive (stick-slip at μ = 0.99; an exact edge tie). FEBio's own build here also misses co16's gold standard. Their data values agree to 8e-6 and 3e-7; the report explains both.
- Unit tests: the stick stiffness matches finite differences of the friction forces, and a sliding facet carries a tangential force of exactly μ times the normal force, opposing the slip.

### Fixed
- **Node-on-facet re-projection** when a node leaves its facet. The new closest-point search now starts from the node's current position, as in FEBio, which only uses `q` as an output. It used to start from the node's projection onto the old facet's extended surface, which could pick a different facet or drop the node from contact. On test-suite co20 without friction, the first Newton iteration now gives FEBio's residual, and co20 with friction matches its gold standard. Finley 49F L1–L5 hybrid (node-on-facet, frictionless; gate settings, 4 threads) is unchanged: 102 steps and 655 iterations as before, ROM 18.4079322743°, IDP L1–2 0.207269541515, facet force L3–4 0.222159918771, all within 6e-12 of the 4.11 gate run; wall time 785 s.

## [3.7.3] - 2026-12-13

### Fixed
- Rigid-body Euler angles follow upstream FEBio (develop, 2026-12-01): they are unwrapped over time (continuous past ±180° and through gimbal lock at ±90° pitch), and the plot variable `Euler angle` now uses the same roll-pitch-yaw convention as the log (`thx`, `thy`, `thz`) and the plot object data. Rotations below 90° give the same values as before; ROM, IDP and facet-force QoIs are unchanged (Finley 49F L4–L5 bit-identical).
- Material parameter ranges as in upstream FEBio: `neo-Hookean` and `Holmes-Mow` require E > 0 and −1 < v < 0.5 (v = 0.5 was accepted), `Holmes-Mow` requires beta ≥ 0.

## [3.7.2] - 2026-12-13

### Changed
- OPEN_ITEMS: E3 (static linking into the C++ host) closed as moot and E5 (Rust as default) marked superseded by ROADMAP 5.4, since the release is the standalone Rust core and the C++ host is reference only. E4 (portability) done for Linux x86_64/aarch64 and macOS arm64, with the note that faer's run-time SIMD selection can change the last bits between CPU instruction sets; Windows stays unsupported. V4 (C++ host coverage, beams) closed and reframed as Rust-core coverage via the test-suite report (V5).

## [3.7.1] - 2026-12-13

### Fixed
- **Thread-count determinism of the sparse LU at spine scale.** The parallel descendant updates used a column-block width derived from the thread count (k / (8 nthreads)) and the serial path updated all columns at once, so on wide supernodes the factor depended on the thread count: on Finley 49F L4–L5 the 4-thread ROM differed from the 1-thread one at about 1e-14 relative. Both paths now use the same fixed 64-column blocks (as the LDLᵀ already did), so 1, 2, 3, 4 and 8 threads give bitwise identical results. Unsymmetric (contact) models run with 2 or more threads change at round-off level (Finley 49F L4–L5, 15 steps, 4 threads: ROM 5.00450711816°, IDP 0.108372011318, both within 4e-14 relative of 3.7.0, identical iterations, wall 38 s vs 43 s); no slowdown (L4–L5 factor at 4 threads 1.5 s, was 1.6 s). New CI check `rust/bench/finley/thread_check.py` (1 vs 4 threads, Finley 49F L4–L5, 2 steps).

### Changed
- **Faster recovery when static pivoting fails** (OPEN_ITEMS P5): the LU now refactors the equilibrated matrix (exact power-of-two row/column scaling) with the fast supernodal LU before falling back to faer's partial-pivoting LU, and keeps equilibrating that pattern. On the L4–L5 matrix scaled by 10^±6 this takes 1.5 s + 1.5 s instead of 17 s; faer (6.6× slower than the supernodal LU on this matrix) is now the last resort. Well-scaled systems never take this path.

## [3.7.0] - 2026-12-13

### Added
- **FEBio test suite runner** (OPEN_ITEMS V5): `rust/bench/testsuite/run_testsuite.py` fetches upstream's TestSuite at a pinned commit (not vendored: no licence file), runs all 552 `Verify` models through febio-rs and compares with FEBio's Linux gold standards. All 13 runnable models with a gold standard match exactly in steps, iterations, residual evaluations and reformations, with the final data value within 2e-11. CI runs it with `--check` (`expected.txt`); coverage report in `rust/bench/testsuite/REPORT.md`.
- `febio-rs -solution-norm` prints the L2 norm of the total solution vector (FEBio's test-task `solution_norm` record). `StaticSolver::solution_norm()` returns it.
- Control `time_stepper/dtforce`, `symmetric_stiffness="preferred"` (symmetric unless a load or contact interface sets `symmetric_stiffness` to 0, as in FEBio), and 4.0 `node_set="@surface:NAME"`. `rhoi` is accepted and ignored (dynamics only); `ls_check_jacobians` is accepted when 0.

### Fixed
- Inputs the core does not model are refused instead of silently ignored: `<MeshData>`, `<MeshAdaptor>`, `SolidDomain` formulations other than the default (`ut4-solid`, `three-field-solid`, `elem_type`, domain parameters), and `lc` (load-curve) attributes on parameters the core does not scale in time (for example a contact penalty or a material parameter). Before, three test-suite models ran to normal termination with such an input dropped. All Finley spine models are unaffected.

## [3.6.0] - 2026-12-12

### Added
- **Compact VTK output** (ROADMAP 6.6):
  - Stress is written as a 6-component field (xx yy zz xy yz xz) instead of a 9-component tensor.
  - `-plot-format vtk.gz` (Python `plot_format="vtk.gz"`) writes gzip-compressed `.vtk.gz` files: the same text after `zcat`/`gunzip`, using the pure-Rust `flate2` backend.
  - The `.vtk.series` files list the plain `.vtk` names, which is what ParaView opens after `gunzip`.
  - Compression and writing run on a background thread, so the solver does not wait for the disk.
  - 59F L4–L5, 100 steps, 4 threads:

    | output | disk | wall |
    |---|---|---|
    | none | 1 MB | 62.3 s |
    | xplt | 223 MB | 62.9 s |
    | vtk | 909 MB | 67.9 s |
    | vtk.gz | 351 MB (1.6× xplt) | 67.7 s |

  - QoIs are identical in all four: ROM 4.043286182°, IDP −0.7536449994.
  - Writing the mesh once per series is dropped: ParaView's legacy VTK series needs the mesh in every file.
- Python package 0.7.0.

### Changed
- `flate2 =1.1.11` (MIT OR Apache-2.0) added; `Licence.md` now lists 103 crates.

## [3.5.3] - 2026-12-12

### Documentation
- ROADMAP Phase 7, "Licences and provenance". The commercial-use requirement covers the standalone Rust release; the C++ host, MKL and the Finley models are a reference and a benchmark only. Items:
  - 7.1 pins and licence tracking (done);
  - 7.2 Numerical Recipes removal (done);
  - 7.3 moving the Finley models to a private repository, and 7.5 purging them from history (both deferred);
  - 7.4 our own MIT spine models for public CI;
  - 7.6 keeping the licence table current.
- The rule that new numerical code goes into the Rust core, so that the C++ host stays an independent reference.
- `Licence.md`: states the same scope, and corrects the CC BY-NC terms (non-commercial hosting is allowed).
- With #73 (3.5.2), the C++ reference results changed only at round-off level, with identical iteration counts on every regression model. The largest change was `hex8_joint_lagmult`, PARDISO vs Rust 5.6e-12 → 2.1e-10.

## [3.5.2] - 2026-12-12

### Fixed
- **Numerical Recipes code removed from the C++ host**: its licence does not allow redistribution. The routines (upstream FEBio ships them too) are replaced by clean-room implementations:
  - Dense LU, symmetric eigen-decomposition and SVD come from the new `FECore/dense_la.h`, written from Golub & Van Loan:
    - LU with partial pivoting, used by `matrix` and `LUSolver`;
    - a cyclic Jacobi eigen-solver, used by `mat3ds::eigen`, `mat3fs::eigen`, `matrix::eigen_vectors` and the wrinkle-Ogden 2-D eigen-solver;
    - a one-sided Jacobi SVD for `matrix::svd_inverse`, which now also drops singular values below the numerical-rank tolerance.
  - Incomplete gamma follows DLMF 8.7.1 and 8.9.2 (power series; Lentz continued fraction), with `std::lgamma`/`std::tgamma`. Its relative error against mpmath drops from 1e-7 to 2e-14.
  - I0/I1/K0/K1 use the public-domain Abramowitz & Stegun polynomials, with unchanged values (≤ 1 ulp).
  - The unused `powell`, `linmin`, `brent`, `mnbrak`, `golden`, `zbrent` and `zbrac` are deleted, along with `FECore/svd.cpp`.
- The Rust engine never contained this code and is unchanged. `Licence.md` records the replacement, and records that the Finley models are kept for non-commercial benchmarking only.

## [3.5.1] - 2026-12-12

### Added
- **Licence.md**: the licence, commercial-use status and use of every dependency: the repository (MIT), all Rust crates (generated table), the C++ host's libraries, Intel MKL, NumPy, GitHub Actions, the toolchain and the bundled models. It flags three items that do not allow commercial use, with replacements: the Finley models (CC BY-NC 3.0), the Numerical Recipes routines in the C++ host, and the optional pardiso-project solver.
- `ci/licenses.py`: regenerates the crate table. With `--check`, run in CI, it fails on a stale table, an unpinned direct dependency or a licence outside the commercial-use allow list. With `--notices`, it writes `THIRD_PARTY_LICENSES.txt`, which release archives now include together with `Licence.md`.

### Changed
- **All dependencies are pinned to exact versions**, for traceable builds:
  - Rust direct dependencies use `=x.y.z`, and cargo builds use `--locked` in CI, the installer, CMake and `febio_rs.core.build`;
  - the Rust toolchain is fixed at 1.97.0 in `rust-toolchain.toml`;
  - GitHub Actions are pinned to commit SHAs;
  - NumPy in CI is 2.5.3, and the MKL package set in `ci/rust/setup-mkl.sh` is pinned (MKL 2024.2.2).

## [3.5.0] - 2026-12-12

### Added
- **Contact surfaces in the VTK output** (ROADMAP 6.5): with `<var type="contact gap|contact pressure|contact traction|contact force">` in the plot file, VTK runs also write `<stem>.surface.N.vtk` per state (ParaView series `<stem>.surface.vtk.series`). Each holds only the contact facets, with displacement, `surface_id`, gap, pressure, traction (per facet) and the surface's total contact force. On Finley 59F L1–L5 the values equal the `.xplt` face data to float32, at 0.37 MB per state.

## [3.4.1] - 2026-12-12

### Documentation
- ROADMAP 6.9 (parse a model once per sweep) closed as not worthwhile: per-case setup is 0.28 s of a 63 s run on Finley 59F L4–L5 and 0.91 s of 641 s on L1–L5, and the parsed model is ~5 MB of a ~450 MB run.

## [3.4.0] - 2026-12-12

### Added
- **Memory-aware sweeps** (ROADMAP 6.8): `summary()` reports `peak_rss_mb` (febio4: the child process's peak; core: this process's peak) and, for the core, `solver_mb` and `rss_growth_mb`. With `jobs=None`, `sweep` runs case 0 alone and then plans concurrent runs from free memory as well as cores (`mem_fraction=0.8`; `sweep.jobs_used`). Finley 59F L4–L5: per-run estimate 450 MB vs 454 MB measured standalone.

## [3.3.1] - 2026-12-12

### Changed
- **Lower peak memory** (ROADMAP 6.7), results bit-identical: freed heap is returned to the OS after each symbolic analysis (glibc `malloc_trim`); the element-matrix position cache keeps one entry per symmetric pair; the symbolic scatter map uses 32-bit indices; the stiffness values move into the linear solver instead of being copied. Peak RSS, Finley 59F, 100 steps, 4 threads: L4–L5 540 → 474 MB (−12%), L1–L5 4,048 → 3,846 MB (−5%); QoI records identical at every step.

### Added
- `StaticSolver::memory()` and the Python result's `memory`: heap bytes of the solver's large buffers by part (pattern, element caches, quasi-Newton vectors, linear-solver matrix, symbolic analysis and factor).

## [3.3.0] - 2026-12-12

### Added
- **Per-run QoI record** (ROADMAP 6.4): every run writes `<stem>.qoi.csv` with ROM (per rigid body, degrees), IDP (per nucleus material) and facet force (per contact surface) after each converged step, plus iterations, reformations and retries. `#` header lines give the release, engine, input path and SHA-256, equations and threads; closing lines give the status and wall time. Values are the shortest decimals that read back to the same doubles, and rows do not depend on the thread count.
  - `febio-rs -qoi FILE|none` (default `<stem>.qoi.csv`).
  - Python: `record=` in `core.solve`, `run` and `sweep` (default on), `r.record_path`; febio4 runs get the same file from the log and plot file (`febio_rs.write_qoi_record`). Python package 0.5.0.

## [3.2.0] - 2026-12-12

### Added
- **A GitHub Release for every version from now on** (`.github/workflows/release.yml`). Each merge into `main` tags the commit `vX.Y.Z` and publishes a release: the version's CHANGELOG section as notes, `febio-rs` binaries for Linux x86-64 (glibc ≥ 2.35), Linux arm64 and macOS arm64, the source archive, and `SHA256SUMS`. A follow-up job installs the new release on Linux and macOS and checks `febio-rs -version`. Pull requests that change the workflow or the installer build the assets without publishing.
- **Installer with version selection:** `install.sh [VERSION] [--prefix DIR] [--from-source] [--python]`, default the latest release (`curl -fsSL .../install.sh | bash -s -- 3.2.0`). Prebuilt binary where one exists, otherwise a `cargo` build of the tagged source; `--python` builds the in-process core and puts `febio_rs` on the user's Python path; downloads are checked against `SHA256SUMS`.
- `febio-rs -version`.

### Changed
- **Docs for a fresh install:** README Installation section (installer, pinned versions, from a clone, checks); BUILD.md rewritten for this fork (prerequisites per OS, MKL via `ci/rust/setup-mkl.sh`, CMake options, checks, troubleshooting; it was upstream FEBio's GUI guide with missing images); CONTRIBUTING.md rewritten (issues, setup and tests, PR rules, release, determinism, text-only files).

## [3.1.0] - 2026-12-12

### Added
- **Human-readable plot output from the Rust core** (ROADMAP 6.2). `febio-rs -plot-format vtk` (Python: `plot_format="vtk"`) writes legacy ASCII VTK, one `stem.N.vtk` per state plus `stem.vtk.series` (ParaView time series), in the layout of FEBio's own VTK writer (`<plotfile type="vtk">`): reference coordinates, cells of every solid and spring domain, nodal displacement and reaction forces, per-element stress and relative volume, `part_id`. Field values are float32 (the `.xplt` precision), printed as the shortest decimal that reads back exactly. Checked against the C++ writer on a block model and on Finley 59F L4–L5 (all fields within its 6-digit print precision). Spring cells are VTK lines (the C++ writer writes type −1).
- `-plot-format xplt|vtk|none`; the default follows the model's `<plotfile type>`. `none` writes only the text log.
- `<plot_stride>` and `<output_stride>` are honored by the core (FEBio's rule: initial state, every n-th step, must points and the last step); before they were ignored.
- Python: `core.solve(..., plot_format=...)`; `fr.run(..., plot=..., plot_format=...)`; the core reports the format written (`plot_format` in the result).
- ROADMAP Phase 6 (batch runs: readable files, disk, memory) with measurements on 59F L4–L5.

### Changed
- `fr.sweep` writes no plot file per case by default (`plot=True` restores it); `qoi()`, `u` and `steps` come from the solver. On 59F L4–L5 this saves 233 MB per case.

## [3.0.1] - 2026-12-12

### Changed
- **Finley et al. (2018) models are stored as plain text.** The two nested SimTK zip archives in `models/finley2018/` are replaced by their 16 `.feb` inputs and 12 reference `.log` files (`49F/`, `59F/`), byte-identical to the archive contents (CRLF kept via `.gitattributes`; per-file `SHA256SUMS`; archive checksums recorded in the models README). The repository now tracks no binary simulation inputs, results or logs.
- `rust/bench/finley/run_finley.py` reads the models from those directories (no `zipfile`); `ci_smoke.py` checks for them.

## [3.0.0] - 2026-12-12

### Removed (breaking)
- **The C++ host is trimmed to solid mechanics and biphasic.** About 48,000 lines are removed.
  - **FEAMR** (adaptive meshing): mesh refinement, erosion and MMG remeshing adaptors. `<MeshAdaptor>` sections are no longer read. The two spherical-harmonics helpers used by the ODF fiber distribution moved into FEBioMech (without the optional MMG path).
  - **FEBioMix solute, triphasic and multiphasic mixtures and chemical reactions:** the `solute` and `multiphasic` modules, 144 source files. Kept: the `biphasic` module (materials, permeabilities, solvent supply, fluid-pressure BCs and loads, biphasic shells) and the biphasic contact interfaces, including `sliding2` used by the published spine models.
  - The CMake `USE_MMG` option.
  - Upstream release infrastructure: `infrastructure/` (Docker, AWS and Packer images), `docker-compose.yml`, the `ci/common` submodule (upstream CI scripts, unused here) and `CppProperties.json`.
- Issue templates renamed to plain ASCII file names.

### Validation
All 17 PARDISO-vs-Rust regression models pass on the trimmed build. They include biphasic (`fsu_biphasic`), `sliding2`, shells, prestrain and Lagrange multipliers, with identical iterations and unchanged differences.

## [2.0.5] - 2026-12-12

### Tests
- **Regression model `hex8_joint_lagmult` (OPEN_ITEMS V3 closed).** The top face of the block is bonded to a rigid body, which a rigid spherical joint enforced by Lagrange multipliers connects to a second, displaced rigid body (536 equations). Rust solver vs PARDISO: identical iterations (21/21), max rel. Δu 4.1e-10 for 1, 2 and 4 threads, bitwise deterministic.
- `gen_model.py`: new `--joint PENALTY|AUGLAG|LAGMULT`. Default output is unchanged.

### Documentation
- OPEN_ITEMS: V3 and P12 closed.

## [2.0.4] - 2026-12-12

### Build
- **CMake finds shared MKL libraries (OPEN_ITEMS E2).** On Linux and macOS, `findLib` now falls back to `lib<name>.so`, `lib<name>.dylib` and versioned `lib<name>.so.N` when there is no `lib<name>.a`. MKL installed from PyPI (`mkl-devel`, shared libraries only) now links without workarounds. Checked: configure and link `febio4` against a PyPI MKL 2024.2 directory containing only `.so.2` files; PARDISO runs normally.
- `ci/rust/setup-mkl.sh` no longer links the shared objects under `.a` names.
- BUILD.md: how to use MKL from PyPI.

## [2.0.3] - 2026-12-12

### Tests
- **CI regression set covers more solid mechanics (OPEN_ITEMS V3, V4).** Six new PARDISO-vs-Rust-solver models, each run twice per solver plus once on one thread. Results are bitwise deterministic in all cases. Displacement differences and iteration counts (local, 2 threads):

  | model | equations | iterations P/R | max rel. Δu |
  |---|---:|---|---:|
  | `hex8_follower_pressure` | 1715 | 30/30 | 8.6e-17 |
  | `hex20_follower_pressure` (Newton) | 968 | 23/23 | 3.8e-16 |
  | `hex8_prestrain` | 1715 | 19/19 | 2.9e-16 |
  | `hex8_prestrain_uncoupled` (three-field u–p) | 1715 | 17/17 | 4.0e-16 |
  | `shell_quad4` | 864 | 48/48 | 2.5e-13 |
  | `hex8_tied_lagmult` (tied interface, Lagrange multipliers: saddle point) | 725 | 15/15 | 2.0e-13 |
- `gen_model.py`: new `--load pressure` (follower pressure on the top face), `--prestrain` (prestrain elastic wrapper), `--elem quad4` (shell plate) and `--tied PENALTY|AUGLAG|LAGMULT` (block split at mid-height with a tied interface). Default output is unchanged.
- `ci_regression.py`: new `--models a,b` to run a subset.

### Documentation
- OPEN_ITEMS: V3 and V4 updated; P2, P3, P4 and P10 marked done (they were finished earlier: ROADMAP 3.7, 3.8, 3.12, PR #5, 0.4.1).

## [2.0.2] - 2026-12-12

### Fixed
- **Rust core: unsupported element types are refused.** A model with hex20, penta6, shell (quad4/tri3) or other element blocks the core cannot integrate now fails at setup with `element type … is not supported yet`. Before, solid types without an integration rule panicked, and shell blocks were skipped silently (deformable shells were left out of the model; rigid shells were left out of the rigid-body mass and center of mass). With `engine="auto"`, such models now fall back to `febio4`. The core supports hex8, tet4 and tet10.

## [2.0.1] - 2026-12-12

### Documentation
- Closed items measured as not worth doing (new ➖ status in the ROADMAP):
  - 3.1 restart snapshot: 2.2% of wall on Finley 49F (4 threads); the buffer is already reused.
  - 3.3 `dynamic_cast` material-point lookup: 0.64% of CPU.
  - 3.6 contact search: 0.13% of CPU in the C++ host, 0.7% of wall in the Rust core (both already use an octree).
  - 5.1 explicit SIMD across elements: element kernels are about 8% of CPU on Finley 59F (linear solver about 70%, `exp`/`log` 0.3%). To be re-checked on the 32-core profile (5.5).
  - OPEN_ITEMS P7, P8 and the P13 residual gap (about 1.5% of the run).

## [2.0.0] - 2026-12-12

### Changed (breaking)
- **The Rust FE core is the default engine (ROADMAP 5.4).** `febio_rs.run` and `febio_rs.sweep` take `engine=` and default to `"auto"`.
  - `"auto"` runs the model in-process with the Rust core when the extension is built and supports the model. Otherwise it runs `febio4`.
  - The core refuses unsupported features (it never ignores them), so the fallback is safe.
  - `solver` other than `"rust"`, `config`, `deterministic=False` and `timeout` select `febio4`.
  - `engine="febio"` keeps the 1.x behavior. `engine="core"` never falls back.
  - With the core, `run` returns a `febio_rs.core.CoreResult` instead of a `febio_rs.Result`. It has the same `ok`, `summary()`, `data()`, `plot()` and `qoi()`, plus NumPy arrays.
  - `python -m febio_rs run` takes `--engine` with the same default.
  - The C++ FEBio stays as the reference (`engine="febio"`, CI regression).

### Added
- **`febio-rs` executable** (`rust/febio_core/src/bin/febio-rs.rs`): `febio-rs -i model.feb [-o log] [-p plot] [-threads N] [-silent]`. It runs the Rust core with FEBio's command line and output files.
  - Exit status: 0 on normal termination, 1 on an error termination, 2 on bad input.
- **FEBio-style log from the Rust core.** Wherever a log file is written, it now has FEBio's structure:
  - equation count;
  - per step, `===== beginning time step` and, per iteration, `Nonlinear solution status` with the three convergence norms;
  - the convergence summary, `------- converged at time`, and retry lines;
  - iteration statistics, timings and the `N O R M A L` / `E R R O R   T E R M I N A T I O N` banner.

  FEBio's log parsers (`febio_rs.summary`, `scheck.py`) read it unchanged.
  - On the block models, the per-iteration lines match FEBio's line for line: stiffness updates, residual evaluations, reformations, line-search step and norms. The only differences are in the 7th digit of norms below 1e-17.
- Test `tests/cli.rs`:
  - The binary's plot is identical at 1 and 3 threads, and so is its log apart from timings.
  - The log structure and counts are checked.
  - Bad input gives exit status 2.
- Python tests for engine selection and the fallback to `febio4`.

### Fixed
- `febio_rs.core.build()` replaced a loaded extension in place, which crashed the calling process (`python -m febio_rs build-core` segfaulted on a rebuild). It now copies to a temporary file and renames it.
- `.gitignore` ignored `bin/` directories, including cargo's `src/bin` sources.

### Validation: 59F L4–L5 hybrid, 100 steps, 4 threads, same machine, back to back

| engine | wall | equations | iterations / reformations / residual evaluations | ROM (°) | IDP |
|---|---|---|---|---|---|
| FEBio-Rust C++ host, Rust linear solver | 91.6 s | 49,971 | 378 / 100 / 478 | 4.04328618201484 | −0.7536449993186921 |
| Rust core (`febio-rs`) | **65.0 s (1.41×)** | 49,971 | 378 / 100 / 478 | 4.043286182015056 | −0.7536449993186921 |

- Facet force is 0 for both (no facet contact under this load).
- `xplt_compare` / `compare_logs` between the two runs: PASS.
- 49F L4–L5 hex, 4 threads: 221 s for the C++ host (under perf sampling at 199 Hz) vs 147 s for the Rust core (1.16.0 validation run), about 1.5×.

## [1.17.1] - 2026-12-12

### Fixed
- **Rust LU: a supernode could be factored twice, making results depend on timing.** This affects non-symmetric systems (`<symmetric_stiffness>0</symmetric_stiffness>`, non-symmetric contact).
  - **Cause:** the task graph of the parallel LU factorization spawned the top supernodes without children while reading the live dependency counters. A task finishing early could bring a counter to zero, so that node was spawned both by the task and by the start-up loop. It then ran twice and released its parent too early. The parent read an unfinished child panel: zeros in a fresh factorization, stale values when buffers were reused.
  - **Effect:** a wrong factor, about once in 40 factorizations at 4 threads on a 54-equation test system. The caller's residual check usually caught it and fell back to partial pivoting, so solutions stayed correct but were not bitwise reproducible.
  - **Fix:** the initially ready supernodes are collected before any task starts.
  - **Check:** 200 solves of the non-symmetric cube model are bitwise identical at 1, 2, 3, 4 and 8 threads (before: 4 different results in 8 runs at 4 threads).
  - `controls_and_determinism` now repeats the solve 10 times at 2, 3, 4 and 8 threads.
- The LDLᵀ path (symmetric systems, including all spine models) uses a two-phase schedule and was not affected.

## [1.17.0] - 2026-12-12

### Added
- **Python bindings of the Rust FE core (ROADMAP 4.10).** The new crate `rust/febio_py` (PyO3 0.30, rust-numpy) builds the extension `febio_rs._core`, wrapped by `febio_rs.core`:
  - `solve(feb, threads, plot, log)` runs the static solver in-process and returns a `CoreResult`:
    - NumPy arrays: final displacements `u`, coordinates `x0`, `node_ids`.
    - Per-step statistics and rigid-body positions and quaternions.
    - Double-precision QoIs (ROM, IDP, facet force).
    - `summary()`, `data()` and `plot()` read the FEBio log and plot files written by 1.16.0.
  - `read(feb)` returns the mesh, materials, surfaces and node sets.
  - `build()` / `python -m febio_rs build-core` builds the extension with cargo.
  - The solver releases the GIL, so `febio_rs.sweep(..., engine="core")` runs cases in threads of one process.
  - `python -m febio_rs run --engine core` runs the core from the command line.
- CI builds the extension, lints the crate and runs the `febio_rs.core` tests.

### Fixed
- `StaticSolver::new` returns an error for a model without free degrees of freedom instead of panicking in the symbolic factorization.

### Validation
- 59F L4–L5 hybrid, 3 steps, 4 threads: `core.solve` displacements are bitwise identical to `examples/solve`.
  - QoIs: ROM 0.10620416°, IDP −0.26730871.
  - The same QoIs computed from the written plot and log files agree to float32 precision.
- Two concurrent solves (2 threads each) from Python threads give bitwise identical results.
- Block model: core and `febio4` give the same iteration count, and displacements agree to 1e-6 of the maximum (test `test_matches_febio4`).

## [1.16.0] - 2026-12-12

### Added
- **FEBio plot (`.xplt`) and log output from the Rust core (ROADMAP 4.9).** New module `febio_core::output`, and `--plot FILE` / `--logfile FILE` on `examples/solve`. The files open in FEBio Studio and follow FEBio's own output.
  - **Plot:** format 0x0035 (uncompressed).
    - Mesh: nodes; domains in `<MeshDomains>` order; discrete (spring) domains; surfaces, node / element / facet sets, parts and rigid-body objects.
    - States follow `plot_level` (t = 0 and every converged step by default).
    - Variables: displacement, reaction forces, stress, relative volume, Euler angle, rigid force / torque, contact force / gap / pressure / traction. Other `<var>`s are skipped with a warning.
  - **Log:** `<logfile>` data records `node_data`, `element_data`, `face_data` (contact gap, pressure) and `rigid_body_data`, in FEBio's format.
    - Supports item lists, `file`, `delim` and `name`, and follows `output_level`.
  - **Reactions use FEBio's convention.** Free dofs carry the internal force. Prescribed dofs carry every assembled force, external loads included. Rigid bodies carry the sum of their nodes' forces and moments.
  - **Rigid kinematics:** velocities and accelerations follow FEBio's Newmark update, which FEBio also runs in static analyses.
- `rust/bench/core/xplt_compare.py` compares two plot files (mesh structure and every state variable) and two log files. `scheck.py` now checks the plot and log of every case against FEBio's.

### Validation (against FEBio 4.13 runs of the same models)

| model | plot | log | max rel diff |
|---|---|---|---|
| 13 `scheck.py` block models (solids, rigid, springs, pressure; sliding-elastic, sliding2, node-on-facet contact) | identical structure | identical records | ≤ 1e-8 (largest: reaction 9.4e-9, node-on-facet) |
| 59F L4–L5 hybrid, 100 steps | identical structure | identical records | displacement 6.5e-9, stress 2.4e-8, reaction 2.7e-9 |
| 49F L4–L5 hex, 100 steps | identical structure | identical records | displacement 9.5e-10, stress 5.2e-8, contact exact |

QoIs computed from the Rust plot and log files:
- **59F:** ROM 4.043286°, IDP −0.75364, facet force 0.
- **49F:** ROM 4.041402°, IDP −0.68759, facet force right 0.44658, left 0.
- Against the FEBio files: ROM within 2.1e-12; IDP and facet force identical.

## [1.15.6] - 2026-12-12

### Performance
- **Linear solver: row-blocked parallel L21 solve.** After the dense LDLᵀ of a supernode's diagonal block, its off-diagonal rows are now solved in fixed blocks of 256 rows (`L21 = A21 L11⁻ᵀ D⁻¹`). Large supernodes solve the blocks concurrently with sequential kernels; before, one multithreaded triangular solve scaled poorly (about 1.5× on 4 cores).
  - The block height does not depend on the thread count, and results are bitwise identical to 1.15.5 at 1–4 threads.
  - Factorization alone (4 threads): 59F L4–L5 hybrid 0.36 → 0.33 s, 49F L4–L5 hex 0.82 → 0.77 s.

| model (4 threads, 2 runs each) | factor before | factor after | wall before | wall after | output |
|---|---|---|---|---|---|
| 49F L4–L5 hex | 90.1 / 94.3 s | 89.6 / 85.7 s | 152 / 158 s | 151 / 145 s | identical |
| 59F L4–L5 hybrid | 38.4 / 38.1 s | 37.0 / 38.1 s | 66 / 66 s | 65 / 66 s | identical |

The gain on 4 cores is small (within the 10–20 % timing noise on 59F); the change removes a poorly scaling serial step ahead of the multi-core scaling study (ROADMAP 2.4).

## [1.15.5] - 2026-12-11

### Performance
- **Linear solver: faster forward solves.** The forward substitution gathers each descendant's contribution into its supernode.
  - The target entries are now gathered once per update into a contiguous buffer, the columns are applied as vectorizable AXPYs, and the result is scattered back.
  - Large updates (≥ 131,072 entries) are split into 128-row blocks that run concurrently. The blocks write disjoint entries.
  - Every entry receives the same operations in the same order as before, so solutions are bitwise identical to 1.15.4 for any thread count.
  - Per solve at 4 threads: 59F L4–L5 hybrid 38 → 29 ms, 49F L4–L5 hex 94 → 75 ms.

| model (4 threads, 4-core container) | solve before | solve after | wall before | wall after | output |
|---|---|---|---|---|---|
| 59F L4–L5 hybrid | 16.2 s | 11.9 s | 75 s | 70 s | identical |
| 49F L4–L5 hex | 36.4 s | 28.4 s | 158 s | 145 s | identical |
| 49F L4–L5 hybrid | 10.9 s | 10.8 s | 45 s | 44 s | identical |

Output is byte-identical, so iterations and QoIs (ROM, IDP, facet force) are unchanged.

## [1.15.4] - 2026-12-11

### Performance
- **Linear solver: descendant updates skip the unused upper part.** In the supernodal LDLᵀ, each descendant update was computed as a full rectangle, although only the part on or below the target column is used. At the top of the tree that was 16–50 % of the update flops.
  - Updates are now applied in column blocks of a fixed width (64). The rows of each block start at its first column, so the upper part is never computed.
  - The block width does not depend on the thread count: the serial and parallel paths issue the same gemms, so results stay bitwise identical for any thread count (checked at 1–4 threads).
  - Factorization of the 59F L4–L5 hybrid stiffness matrix: 0.46–0.52 s → 0.37–0.42 s (4 threads).

| model (4 threads, 4-core container) | factor before | factor after | wall before | wall after | output |
|---|---|---|---|---|---|
| 59F L4–L5 hybrid | 51.5 s | 39.8 s | 88 s | 75 s | identical |
| 49F L4–L5 hybrid | 23.2–27.8 s | 22.9–29.5 s | 43–51 s | 43–54 s | identical (no gain: smaller top supernodes) |
| 49F L4–L5 hex | 111.6 s | 86.7 s | 190 s | 161 s | ≤ 8.6e-15 relative |

On 49F L4–L5 hex, the shorter gemms round differently: the displacements differ by ≤ 8.6e-15 relative, with the same steps and iterations; ROM, IDP and facet force agree to 5e-16, 4e-16 and 2.1e-13 relative. On the two hybrid models the output is byte-identical.

## [1.15.3] - 2026-12-11

### Performance
- **Rust static solver: parallel element loops** (ROADMAP 5.1, in part).
  - **Residual:** internal forces are computed in parallel and added into R in element order.
  - **Stiffness:** element matrices are computed in parallel, chunk by chunk. They are then assembled by threads that each own a contiguous range of matrix columns and right-hand-side rows and add the chunk in element order. Every entry is summed in the serial order, so results are bit-identical to the serial code for any thread count.
  - **Position cache:** the matrix positions of each element's entries are cached when the pattern is built (u32, at most ~250 MB on the largest Finley model).
- **Leaner element kernels** (same arithmetic per value):
  - reference shape-function gradients are computed once per element;
  - materials return the stress and the 6×6 Voigt tangent together (`ElasticMaterial::stress_tangent`), evaluating each `exp`/`powf` once and only the 36 tangent entries the stiffness uses;
  - element vectors and matrices are flat and stack-allocated.
- **Profile:** `StaticSolver::prof` holds per-phase wall times; the `solve` example prints them.

| model (4 threads, 4-core container) | equations | before | after | speedup | output |
|---|---|---|---|---|---|
| 49F L4–L5 hex | 110,508 | 249 s | 169 s | 1.48× | identical |
| 49F L4–L5 hybrid | 112,764 | 53 s | 41 s | 1.29× | identical |
| 59F L4–L5 hybrid | 49,971 | 102 s | 78 s | 1.31× | identical |
| 49F L1–L5 tet10 | 290,283 | 1001 s | 780 s | 1.28× | identical |

"Identical": the final displacements are byte-identical to 1.15.2, so iterations and QoIs are unchanged and still match FEBio. On 49F L4–L5 hybrid, element time fell from 17.2 s to 5.9 s. `scheck.py` passes at 1 and 4 threads. Element work is now 10–15 % of wall time; factorization and solves take 66–83 %.

## [1.15.2] - 2026-12-11

### CI
- **PR policy: the coding environment's session footer is removed automatically.** The environment appends "---" and "_Generated by Claude Code_" to every pull-request description it writes, which failed the no-AI-attribution check until someone edited the description by hand.
  - The workflow now removes exactly that trailing footer with its own token (`ci/strip_footer.py`) and then checks the cleaned description.
  - Any other attribution still fails the check.

## [1.15.1] - 2026-11-30

### Tests
- **ROADMAP 4.11 gate passed:** all 16 Finley et al. (2018) models solve in Rust and match C++ FEBio. Every model has the same equations, the same converged step times and the same iterations on every step. QoIs agree to ≤2.4e-12 (ROM), ≤7.1e-10 (IDP) and ≤2.5e-8 (facet force); FEBio's values are float32 from the plot file. Rust is 1.27–1.74× faster at 4 threads.
- **`fsolve.py --max-residual`** adds FEBio's `<max_residual>` control to both runs. See the 49F L1–L5 hybrid note below.
- Results in `rust/bench/results/finley_rust_gate.json`.

### Validation (Finley et al. 2018; 4 threads, 4-core container; FEBio with PARDISO; relative QoI differences)
| model | equations | steps | iterations (FEBio = Rust) | ROM | IDP | facet force | FEBio | Rust | speedup |
|---|---|---|---|---|---|---|---|---|---|
| 49F L1–L2 hex | 94,176 | 100 | 373 | 3.7e-13 | 4.9e-11 | 0 | 354 s | 243 s | 1.46× |
| 49F L2–L3 hex | 98,319 | 100 | 364 | 1.5e-12 | 2.8e-10 | 6.2e-9 | 361 s | 249 s | 1.45× |
| 49F L3–L4 hex | 103,857 | 100 | 372 | 7.1e-13 | 2.0e-10 | 2.4e-8 | 370 s | 254 s | 1.46× |
| 49F L4–L5 hex | 110,508 | 100 | 368 | 5.9e-13 | 1.3e-10 | 5.4e-9 | 400 s | 250 s | 1.60× |
| 49F L1–L5 hex | 280,467 | 100 | 958 | 1.2e-12 | 6.3e-10 | 1.6e-8 | 1786 s | 1092 s | 1.63× |
| 49F L1–L2 hybrid | 96,807 | 15 | 101 | 1.3e-12 | 7.1e-10 | 0 | 87 s | 57 s | 1.53× |
| 49F L2–L3 hybrid | 106,482 | 15 | 115 | 4.8e-13 | 3.9e-10 | 8.3e-9 | 99 s | 60 s | 1.64× |
| 49F L3–L4 hybrid | 113,238 | 15 | 159 | 1.1e-12 | 3.9e-10 | 1.0e-8 | 120 s | 78 s | 1.55× |
| 49F L4–L5 hybrid | 112,764 | 15 | 97 | 2.9e-14 | 2.3e-10 | 0 | 99 s | 59 s | 1.67× |
| 49F L1–L5 hybrid ¹ | 289,827 | 102 | 655 | 2.4e-12 | 6.5e-10 | 2.2e-8 | 1529 s | 1208 s | 1.27× |
| 49F L1–L5 tet10 | 290,283 | 100 | 668 | 1.7e-12 | 6.3e-10 | 0 | 1771 s | 1017 s | 1.74× |
| 59F L1–L2 hybrid | 51,465 | 100 | 347 | 3.3e-13 | 3.5e-10 | 0 | 185 s | 114 s | 1.63× |
| 59F L2–L3 hybrid | 61,413 | 100 | 345 | 1.3e-14 | 1.3e-10 | 0 | 183 s | 123 s | 1.49× |
| 59F L3–L4 hybrid | 62,811 | 100 | 344 | 1.1e-12 | 2.2e-10 | 0 | 224 s | 139 s | 1.61× |
| 59F L4–L5 hybrid | 49,971 | 100 | 378 | 4.5e-13 | 1.5e-10 | 0 | 165 s | 113 s | 1.46× |
| 59F L1–L5 hybrid | 170,478 | 100 | 867 | 2.4e-12 | 5.8e-10 | 2.5e-8 | 1250 s | 916 s | 1.37× |

¹ **49F L1–L5 hybrid** was run with `max_residual = 1e20` in both solvers.
- **Step 16:** both solvers blow up to a residual of ~1e11, then retry after inverted elements; they agree on the step to ~6 digits.
- **First attempt at step 17:** the residual reaches ~1e55. Whether elements then invert depends on round-off: with PARDISO, FEBio detects 17 inverted elements and retries. The Rust factorization's round-off leaves no element inverted, and with `rtol = 0` Rust accepts the state, then fails one step later.
- **Older FEBio:** the original FEBio log shipped with the model takes a third path through step 16 (residual ~1e9, no retries).
- **With the guard:** `max_residual` makes that blow-up a retry in both solvers, and the runs then agree on every step. FEBio's unguarded run gives the same 102 steps, 655 iterations and QoIs.

## [1.15.0] - 2026-11-30

### Added
- **Rust static solver: contact** (ROADMAP 4.1c). With it, the Finley spine models solve end to end in Rust.
  - **Interfaces:** sliding-elastic, sliding2 and node-on-facet.
  - **Initialization:** auto penalties and an initial projection at activation.
  - **Each update:** the interfaces are projected at every kinematic update (FEBio's `UpdateModel`), add their forces to every residual, and add their stiffness to every reformation, including at rigid nodes.
  - **Matrix pattern:** it grows with the contact couplings.
  - **Augmented Lagrangian:** augmentations run after convergence, as in FEBio's `DoAugmentations`: the residual is recomputed and the reformation counter reset.
  - **Retries:** a failed step restores the contact state.
- **Biphasic-module semantics** for `<Module type="biphasic">` (FEBiphasicSolver): the step increment is accumulated without rotation composition, and the displacement norm runs over the nodal displacement dofs, with each rigid node counting its body's translation.
- **QoIs:** `StaticSolver::qoi` and the `solve` example report the spine QoIs, defined as in `rust/bench/qoi.py`:
  - rigid-body rotation;
  - nucleus pressure;
  - contact force on each surface, taken from the last residual evaluation as in FEBio's plot output.
- **Tests and benchmarks:**
  - `scheck.py` (in CI) adds six contact cases: sliding-elastic, sliding2 and node-on-facet, on hex8 and tet10, with penalty and augmented Lagrangian enforcement. They match FEBio's iterations on every step; displacements agree to ≤9e-13.
  - New `rust/bench/core/fsolve.py` runs Finley models with FEBio and with Rust and compares them.

### Fixed
- **sliding2 symmetric stiffness:** as in FEBio, the projection term's mirrored part moves each 3×3 node block to the transposed position without transposing it.
- **fiber-exp-pow tension test:** In − 1 ≥ ε is now evaluated with FEBio's operation order. This covers the angles conversion θ·π/180, the reciprocal-norm unit fiber vector, and n0·(C n0). At the reference state In − 1 is pure round-off, so this decides whether the fiber tangent enters the first reformation.

### Validation (Finley et al. 2018, L4–L5, 4 threads; FEBio with PARDISO)
| model | equations | steps | iterations (FEBio = Rust) | ROM | IDP | facet force | FEBio | Rust |
|---|---|---|---|---|---|---|---|---|
| 59F hybrid (sliding2) | 49,971 | 100 | 378, every step equal | 4.5e-13 | 1.5e-10 | (no contact) | 165 s | 113 s |
| 49F hex (sliding2) | 110,508 | 100 | 368, every step equal | 5.9e-13 | 1.3e-10 | 5.4e-9 | 400 s | 251 s |
| 49F hybrid (sliding-elastic) | 112,764 | 15 | 97, every step equal | 2.9e-14 | 2.3e-10 | (no contact) | 99 s | 59 s |

QoI columns are relative differences between Rust and FEBio. FEBio's IDP and facet force come from its float32 plot file.

## [1.14.0] - 2026-11-29

### Added
- **Rust static solver: rigid bodies** (ROADMAP 4.1b), ported from FEBio's rigid solver (FERigidSolver):
  - **Equations:** six per body, after the nodal ones; fixed dofs get none. Rigid nodes have no equations of their own.
  - **Residual:** forces at rigid nodes (solids, springs, pressure) reduce to the body's force and moment about its current center of mass. Rigid forces and moments (load type LOAD) load the body directly.
  - **Stiffness:** element, spring and pressure stiffnesses at rigid nodes are transformed with the rigid kinematics, as in FEBio's `RigidStiffnessSolid`; prescribed deformable columns go to the right-hand side.
  - **Kinematics:** FEBio's Cayley-transform rotation increments, composed into the step increment (which enters the displacement norm) and applied to the rotation at the start of the step. Rigid nodes follow x = r + Q (X − r0). A failed step restores the bodies.
  - Rigid materials no longer form deformable domains; 2.5 `<rigid_body>` and 4.0 `<Rigid>` input is read by `RigidSystem`. Prescribed rigid dofs are not supported yet.
- **`scheck.py`:** two rigid cases (hex8 with automatic steps; tet10, non-symmetric): a fixed rigid base and a rigid cap loaded with forces and moments about all three axes, with springs and a follower pressure acting on rigid nodes. Same step times and iterations as FEBio; displacements agree to 3.4e-12.

## [1.13.0] - 2026-11-29

### Added
- **Rust FE core: static nonlinear solver** (ROADMAP 4.1a), `febio_core::solver::StaticSolver`, a port of FEBio's solid-mechanics solution loop. Models now solve end to end in Rust when they use solids, fixed and prescribed nodal BCs, discrete springs and pressure loads.
  - **Time stepping:** fixed steps, or FEBio's automatic stepper (`opt_iter`, `dtmin`, `dtmax` with its load curve's must points, retries with `aggressiveness`/`cutback`), restarting failed steps from the last converged state.
  - **Quasi-Newton:** FEBio's BFGS (`max_ups`, `cmax`, cycling buffer), line search (`lstol`, `lsmin`, `lsiter`), convergence on `dtol`/`etol`/`rtol`, reformations on divergence or a failed line search, `max_refs`, `min_residual`, `max_residual`.
  - **Equations and BCs:** FEBio's numbering; prescribed dofs carry a unit diagonal and their stiffness columns go to the right-hand side.
  - **Stiffness:** material + geometric element stiffness, springs and follower pressure, assembled into a symmetric (lower CSC) or non-symmetric (CSR) matrix and factored by the Rust sparse direct solver.
  - **Controls:** 2.5 and 4.0 `<Control>` (`<solver>`, `<qn_method>`, `<time_stepper>`). Unsupported controls, rigid bodies and contact are refused (4.1b, 4.1c).
  - **Deterministic:** bit-identical results across runs and thread counts.
  - New example `solve` (solve a `.feb`, write displacements and per-step iterations).
- **`rust/bench/core/scheck.py`** (in CI): FEBio and the Rust solver on the same models (neo-Hookean block, prescribed compression + shear, follower pressure, nonlinear springs; hex8/tet10; symmetric/non-symmetric; fixed and automatic steps with must points; a step that needs retries). Same converged times, iterations and retries on every step; final displacements agree to 1.7e-12 (relative). Where FEBio gives up after its retries, the Rust solver fails at the same time.
  - Unit tests: homogeneous uniaxial stretch against the closed-form neo-Hookean solution; controls; determinism across thread counts.

## [1.12.0] - 2026-11-28

### Added
- **Rust FE core: node-on-facet contact**, FEBio's `sliding-node-on-facet` (`sliding_with_gaps` in 2.5 files), frictionless, in the new `febio_core::node_facet`. It is used by 49F L1–L5 hybrid, the last Finley model that had a component the core could not build. All 16 Finley models now use only components the core supports.
  - **Projection:** FEBio's closest-point projection (closest node, then its facets, then FEBio's special cases: a wider patch, the edges at the closest node, the node itself). A node keeps its facet while the projection stays inside it.
  - **Gap and normal:** gap g = −ν·(x − q), with ν the secondary normal. Separated nodes keep their projection.
  - **Integration:** nodal, on the reference surface (FEBio's quad4/tri3 nodal rules).
  - **Stiffness:** FEBio's frictionless consistent stiffness, including the curvature terms scaled by `knmult`.
  - **Augmentation:** gap- and multiplier-norm convergence.
  - **Pressures:** reported per node, with the two-pass term.
  - **Auto penalty:** a node's penalty is the mean of its facets'. Facet areas use the surface's nodal rule, as FEBio's `FaceArea` does; `contact::auto_penalty_facet` takes that rule.
  - **Not yet supported:** friction and tri6 facets.
  - **Unit tests:**
    - Projection, gap and force (pressure × area) for penetrating and separated pairs.
    - Stiffness against finite differences: 1e-7 on tri3 facets. On quads it is limited to ~1e-5 by FEBio's closest-point tolerance, which the port reproduces.
    - Augmentation.
    - Reading and auto penalty.
  - **Check against C++ FEBio** (`ccheck.py`, CI): the two-block model with node-on-facet contact (two-pass, auto penalty, 137 of 145 facets in contact).
    - Gap agrees to 9.4e-12, pressure to 8e-8, and contact-node equilibrium to 2.6e-7.
    - FEBio's quad closest-point projection stops at a 1e-5 Newton step from a starting point carried over between iterations. Its (r, s) are therefore within ~1e-5 of the converged ones, which bounds the pressure (two-pass interpolation) and force-split comparisons. These checks use limits of 1e-6 and 1e-5; gap stays at 1e-9.
    - With `--finley` (not in CI), 49F L1–L5 hybrid as loaded: 8 interfaces, 18 facets in contact at t = 10, penalty, tight tolerances.
      - In-contact gaps agree to 2.8e-6 and pressures to 1.9e-7.
      - Contact-node equilibrium is 8e-4 of the largest contact force (internal-force data noise 4e-7). The worst nodes project within 2% of a facet edge, where FEBio keeps a node's previous facet within `search_tol` and splits the force differently among the secondary nodes.
      - Separated nodes far from contact (no force) project differently for the same reason.
      - This model uses data-limited gates (1e-5, 1e-6, 1e-3).
  - `febinfo` reports node-on-facet interfaces.

## [1.11.0] - 2026-11-28

### Added
- **Rust FE core: `sliding2` contact** (ROADMAP 4.8). This is FEBio's `sliding2` interface (FEBioMix FESlidingInterface2) on elastic surfaces, used by 12 of the 16 Finley models. Tri6 contact facets are also supported now.
  - `febio_core::contact` now has one `SlidingInterface` type with `kind` sliding-elastic or sliding2; `SlidingElastic` remains as an alias.
  - Both kinds share the octree projection, gap, auto penalty, forces and stiffness terms. sliding2 differs, as in FEBio, in four ways:
    - **Release:** a point is released, with its gap set to 0, unless λ + εg ≥ 0 and g ≤ search radius.
    - **Stiffness:** the normal- and projection-variation terms are scaled by `knmult` (default 1) and symmetrized with `symmetric_stiffness`.
    - **Augmentation:** λ ← ⟨λ + εg⟩, with no release and no re-projection.
    - **Two-pass pressure:** FEBio adds the primary element's own point pressures, interpolated at the projection, rather than the projected facet's. This is reproduced as is.
  - **Tri6 contact:** FEBio's ray–tri6 intersection; facets integrated with FEBio's 7-point rule.
  - **Still unsupported:** sliding2's biphasic-surface terms; the core has no biphasic materials.
  - **Model coverage:** every material, spring, load, rigid body and contact interface of 15 of the 16 Finley models can now be built. The exception is 49F L1–L5 hybrid, whose 8 interfaces use `sliding_with_gaps`.
  - **Unit tests:**
    - sliding2 projection and release.
    - Non-symmetric stiffness against finite differences, which is exact at zero gap.
    - The symmetric option equals the symmetric part.
    - knmult = 0 leaves only the symmetric penalty term.
    - sliding2 augmentation.
    - Tri6 projection and forces for both kinds.
  - **Check against C++ FEBio:** `rust/bench/core/ccheck.py`, in CI, now runs the two-block model with sliding-elastic and sliding2, each on hex8 (quad4 facets) and tet10 (tri6 facets).
    - Gap and pressure of every facet agree to ≤ 3.2e-11 relative.
    - Equilibrium at the contact nodes holds to ≤ 3.5e-8 of the largest contact force.
    - With `--finley`, 49F L4–L5 hex (sliding2, as loaded, 10 steps, tight tolerances) engages only one facet, with a tiny gap (1.1e-4) and contact force.
      - Gap differs by 2.6e-13 absolute (2.5e-9 relative) and pressure by 2.5e-9.
      - Contact-node equilibrium is 2.6e-5, which equals the internal-force noise of the 12-digit log data at that small force.
      - The Finley runs therefore use limits set by the data (1e-8 and 1e-4).
      - 59F L4–L5 hybrid has no contact within its 10 steps in either loading direction.

## [1.10.0] - 2026-11-28

### Added
- **Rust FE core: sliding-elastic contact** (ROADMAP 4.7), in `febio_core::contact`. This is FEBio's frictionless `sliding-elastic` interface, `sliding-tension-compression` in 2.5 files, used by 49F L4–L5 hybrid and 49F L1–L5 hex.
  - **Projection:** each integration point projects along its normal with FEBio's octree search (5 levels, 32 facets per leaf, search radius) and its ray–facet intersection (quad4, tri3).
    - A point keeps its previous facet while the ray still hits it within `search_tol`, as FEBio does.
  - **Gap and pressure:** gap g = ν·(x − q), and pressure ⟨λ + ε g⟩.
    - Two-pass contact adds the opposite surface's pressure, interpolated at the projection.
    - Auto penalty: the parent element's 1/(n·C⁻¹·n) × area / volume at the reference state.
  - **Forces, stiffness and augmentation:**
    - Contact forces.
    - FEBio's frictionless slip stiffness.
    - Augmented-Lagrangian updates and FEBio's convergence test.
  - **Not yet supported:** friction, node relocation, smooth augmentation, flipped and shell surfaces. These are refused when read.
  - **Fix to the 4.6 reader:** 2.5's `slave` surface is FEBio's primary surface and `master` the secondary one. 4.6 had them swapped.
  - **Unit tests:**
    - Projection, gap and pressure of a penetrating and a separated pair.
    - Equal and opposite contact forces equal to pressure × area.
    - Stiffness against finite differences at zero gap, where FEBio's frictionless stiffness is exact.
    - Augmentation and release.
    - Reading and auto penalty: E·A/V for neo-Hookean blocks.
  - **Check against C++ FEBio:** new `ccheck` example and `rust/bench/core/ccheck.py`, run in CI.
    - Model: a curved block pressed and slid against a block with a misaligned mesh. Two-pass, auto penalty, penalty contact, tight tolerances; 130 of 145 facets in contact.
    - Every facet's contact gap and pressure (FEBio face data) agree to 1.1e-11 relative.
    - Equilibrium f_int = f_contact at the contact nodes holds to 8.6e-9 of the largest contact force. FEBio's own residual elsewhere is 1.5e-9.
    - With `--finley`, also 49F L4–L5 hybrid in extension (moment reversed so the facets engage; 10 steps, tight tolerances, several minutes, not in CI). Over all 384 facets, gap agrees to 2.3e-12 and pressure to 1.5e-10, and contact-node equilibrium holds to 4.2e-8.
    - Augmented-Lagrangian runs can't be compared, because FEBio doesn't log its multipliers.
  - `febinfo` reports sliding-elastic interfaces and lists other contact types as unsupported.

## [1.9.0] - 2026-11-28

### Added
- **Rust FE core: rigid bodies, nonlinear springs and pressure loads** (ROADMAP 4.6), following FEBio's definitions.
  - `loadcurve`: FEBio's point curves.
    - Interpolation: linear, step, smooth and smooth-step.
    - Extend modes: constant, extrapolate, repeat and repeat offset.
    - Derivatives use FEBio's finite differences.
    - Read from 2.5 `loadcurve` and 4.0 `load_controller`.
  - `spring`: linear and nonlinear springs from `<Discrete>`, with their force and stiffness.
    - A `discrete` entry uses the first discrete set of that name, as FEBio does. 59F L4–L5 names two sets `ITL_L45`, and FEBio uses the first for both.
  - `surface`: follower pressure loads, with FEBio's symmetric (default) and non-symmetric stiffness.
    - Facet rules are those FEBio uses for loaded surfaces: quad4 2×2, tri3 3 points, tri6 7 points.
  - `rigid`: rigid bodies.
    - Center of mass and mass are computed from the rigid elements.
    - Rigid-node kinematics use FEBio's quaternion update.
    - Supports fixed dofs, applied forces and moments (2.5 `<Boundary>`, 4.0 `<Rigid>`), and resultants about the center of mass.
  - `forces`: nodal internal forces of the solid elements.
  - The reader now keeps discrete sets in file order and reads surface pairs.
  - **Unit tests:**
    - Load-curve interpolation and extension.
    - Spring and pressure stiffness against finite differences.
    - Pressure resultant equals pressure × area for quad4, tri3 and tri6.
    - FEBio's symmetric pressure stiffness is the symmetric part of the exact one.
    - Rigid composition of rotations and node placement.
    - Parsing of a model with all of the above.
  - **Check against C++ FEBio** (new `fcheck` example, run by `rust/bench/core/jcheck.py` and in CI), on 59F L4–L5, 49F L4–L5 and 49F L1–L5 tet10 at 2 and 40 steps:
    - Rigid center of mass: ≤ 3e-12 of the model size.
    - Rigid-node positions: ≤ 2e-9 of the largest displacement.
    - Nodal internal forces of solids and springs at every deformable node: ≤ 4.1e-7 of the largest nodal force, and ≤ 1e-6 of the largest spring force at the spring nodes (`Rx;Ry;Rz` log data).
    - Rigid-body reaction forces and moments: ≤ 1e-8 of the gross nodal force and moment.
    - Pressure loads are in equilibrium with the internal forces at the loaded nodes to ≤ 1.1e-5 of the largest pressure force. This is at or below FEBio's own residual elsewhere.
    - A bug found by this check and fixed before release: tri6 pressure surfaces used the 3-point rule, which left a residual of 3.9e-4.
    - Known limit of the 4.5 stress check: on 49F L1–L5 tet10 at 40 steps, stress differs by 2.7e-5 on elements above 1% of the peak (5e-7 of the peak), above the 1e-5 limit. J differs by 2.6e-10 there, consistent with rounding in the 12-digit displacements at the larger strains. CI runs 1 step.
  - `febinfo` reports load curves, springs, pressure loads and rigid bodies.

## [1.8.0] - 2026-11-28

### Added
- **Rust FE core: annulus materials** (ROADMAP 4.5), in `febio_core::material`.
  - Holmes–Mow ground matrix.
  - Tension-only fiber-exp-pow fibers (including the optional shear term), with fiber directions as `angles`, `vector` or `cylindrical`, following FEBio's generators including its quaternion construction.
  - Solid mixtures with `local` element axes (FEMat3dLocalElementMap); components inherit the mixture's axes.
  - The material interface now takes a material point (local axes and reference position), since cylindrical fibers depend on the point's position.
  - **Unit tests:** tangents of Holmes–Mow, fibers and the full annulus mixture against a finite-difference Truesdell rate; tension-only fibers; local axes of a rotated element; the cylindrical fiber direction.
  - **Check against C++ FEBio:** every deformable element of 59F L4–L5, 49F L4–L5 and 49F L1–L5 tet10 is now covered (156,604 of 165,430; the rest are rigid bodies, item 4.6). Stress agrees to 3.2e-6 relative on elements above 1% of the peak stress and to 9e-8 of the peak everywhere, at 2 and 40 steps.
  - `febinfo` lists the materials the core cannot build yet.

## [1.7.1] - 2026-11-28

### Documentation
- **Benchmarks: Finley 49F reruns with 1.4.0**, native and Rust back to back at 4 threads, with range of motion, IDP and facet forces identical.
  - L4–L5 hex: 226 s vs native 365 s (1.61×; 1.35× with 1.0.0).
  - L1–L5 hex: 1148 s vs native 1405 s (1.22×; 1.07× with 1.0.0).

## [1.7.0] - 2026-11-28

### Added
- **Rust FE core: neo-Hookean and orthotropic elastic materials** (ROADMAP 4.4), in `febio_core::material`.
  - Cauchy stress and spatial elasticity tensor, with FEBio's formulations and Lamé-parameter evaluation for the orthotropic law.
  - `from_model` builds a material from a `.feb` definition.
  - Orthotropic material axes (`mat_axis`) are not supported yet; the Finley cortical shells use the global axes.
  - **Unit tests:** stress-free reference state; the small-strain limit (isotropic Lamé law and the orthotropic compliance with engineering constants); and the tangent against a finite-difference Truesdell rate of the Kirchhoff stress, agreeing to 1e-6.
- **FEBio check uses 12-digit log data** (`rust/bench/core/jcheck.py`). It now reads nodal displacements and element J and stress from FEBio log data records (12 significant digits) instead of the float32 plot file, and also compares the element stress.
  - On 59F L4–L5, 49F L4–L5 and 49F L1–L5 tet10 (165,430 elements; 150,213 with these two materials), at 2 and 40 steps:
    - J agrees to 1.4e-11;
    - stress agrees to 3.2e-6 relative on elements above 1% of the peak stress, and to 9e-8 of the peak stress everywhere.

## [1.6.0] - 2026-11-28

### Added
- **Rust FE core: hex8, tet4 and tet10 elements** (ROADMAP 4.3), in `febio_core::element`.
  - Shape functions and parametric derivatives in FEBio's node order.
  - FEBio's default integration rules: hex8 2×2×2 Gauss, tet4 1 point, tet10 FEBio's 8-point rule.
  - Kinematics: Jacobian, shape-function gradients, deformation gradient, volume.
  - **Unit tests:** nodal interpolation, partition of unity, finite-difference derivatives, reference volumes, and an exact affine patch test on distorted elements, including curved tet10.
  - **Check against C++ FEBio** (`rust/bench/core/jcheck.py`): each element's mean J is recomputed from FEBio's nodal displacements and compared with FEBio's plotted relative volume. Over 165,430 elements of 59F L4–L5 (hex8 + tet4), 49F L4–L5 (hex8) and 49F L1–L5 (tet10), the largest relative difference is 1.1e-7 at 2 steps and 2.5e-7 at 40 steps (J 0.97–1.07). The plot file is float32.
  - CI runs this check for one step of 59F L4–L5 and 49F L1–L5 tet10, alongside the regression.

## [1.5.0] - 2026-11-28

### Added
- **Rust FE core, first item: `.feb` reader** (ROADMAP 4.2). New crate `rust/febio_core` reads `febio_spec` 2.5 and 4.0 files into a `Model`.
  - Typed data: nodes, element blocks (type, part, material), node sets, surfaces, discrete (spring) sets, and solid and discrete materials with their parameter trees.
  - Material assignment comes from 2.5 `mat` ids or 4.0 `MeshDomains`.
  - All other sections (Control, Boundary, Loads, Contact, Rigid, Step, Output) are kept as generic trees for the next Phase 4 items.
  - ISO-8859-1 files are read correctly.
  - On all 12 Finley et al. (2018) models with an FEBio log, node, solid-element and material counts match the log. The 17 MB 59F L1–L5 file reads in 0.3 s.
  - CI checks the crate (fmt, clippy, tests including every Finley model).

## [1.4.0] - 2026-11-27

### Added
- **Parallel parameter sweeps and load cases from Python** (ROADMAP 5.3).
  - `febio_rs.grid({path: [values]})` builds the cartesian product of `.feb` edits.
  - `febio_rs.sweep(feb, cases, workdir, threads, jobs)` runs one edited copy per case, `jobs` at a time with `threads` each (e.g. 8 × 4 on 32 cores), and returns the results in case order.
  - Every run is deterministic, so results do not depend on `jobs`. A test checks that parallel and sequential sweeps give identical plot data.

## [1.3.1] - 2026-11-27

### Build
- **Portable builds by default** (ROADMAP 3.9).
  - The Rust solver was built with `target-cpu=native` (`rust/febio_rs_solver/.cargo/config.toml`), so a binary could fail with an illegal instruction on a different CPU. It now builds for generic x86-64. faer's dense kernels select AVX2/AVX-512 at run time, so the same binary runs at full speed anywhere.
  - Measured on the Finley 59F L1–L5 matrix at 4 threads, the generic build gives a bitwise-identical solution (same hash). Factorization is 3.37–3.41 s vs 3.25–3.35 s native; solve is 0.158–0.162 s vs 0.164–0.168 s.
  - `-DRUST_TARGET_CPU=native` (or e.g. `x86-64-v3`) restores a host-tuned build.
  - CI no longer sets `target-cpu`.

## [1.3.0] - 2026-11-27

### Added
- **Scaling-study driver** `rust/bench/finley/scaling.py` (ROADMAP 2.4). For each model and thread count (default 4, 8, 16, 32) it runs native FEBio (PARDISO) and FEBio-Rust. It records total, linear-solver and phase times, iterations and QoI differences, and writes JSON plus a Markdown table. `--steps N` runs only the first N steps.

### Documentation
- OPEN_ITEMS P7 (restart snapshot) re-measured: 0.15 s per step, 1.7% of the full Finley 59F L1–L5 run.

## [1.2.1] - 2026-11-27

### Documentation
- **Roadmap: GPU items 3.13–3.15** for the target server (up to 32 cores and one NVIDIA L40).
  - 3.13: mixed-precision LU, with FP32 factorization and solves on the GPU and FP64 refinement on the CPU.
  - 3.14: optional cuDSS FP64 solver.
  - 3.15: overlap CPU assembly with GPU work.
- The speed target is now measured on up to 32 cores plus the L40.
- Items 3.2, 3.7 and 3.8 are marked done (#28, #22, #23).

## [1.2.0] - 2026-11-27

### Added
- **Python driver `febio_rs`** (ROADMAP 2.5), in `python/febio_rs`. Standard library only.
  - `run()` runs `febio4` with a chosen linear solver, thread count and determinism mode, and returns a `Result`.
  - `Result` gives the run summary (iterations, reformations, timings), the data blocks logged to the log file, the plot file (`read_xplt`) and the spine QoIs (range of motion, IDP, facet forces).
  - `set_values()` / `get_value()` edit `.feb` inputs for parameter studies.
  - CLI: `python -m febio_rs run model.feb --solver rust --qoi`.
  - The plot-file reader and QoI code moved from `rust/bench` into the package; the benchmark scripts import them through thin shims.
  - CI runs the package tests, including a check that the plot output is identical for 1 and 2 threads.

### Documentation
- The scaling study (ROADMAP 2.4, OPEN_ITEMS P1) now targets 4–32 cores instead of 4–64.

## [1.1.10] - 2026-11-27

### CI
- **Spine smoke test on a published model** (ROADMAP 2.3). `rust/bench/finley/ci_smoke.py` runs the first 12 time steps of the Finley et al. (2018) 59F L4–L5 functional spinal unit (49,971 equations, from `models/finley2018`) with PARDISO and with the Rust solver.
  - It checks that both terminate normally, with equal iterations and reformations.
  - Range of motion must agree within 1e-9, and IDP and facet forces within 1e-6.
  - `--repeat` adds a reproducibility check.
  - In CI it runs on 2 threads alongside the regression suite (about 1 min) and writes its table to the job summary.
## [1.1.9] - 2026-11-27

### Documentation
- **Benchmarks: full Finley 59F L1–L5 rerun with 1.1.8.** FEBio-Rust 884 s vs native 975 s: 1.10× (1.05× with 1.1.4). Range of motion, IDP and facet forces identical.
- **Linear-solver limits recorded:** factorization runs near dense-kernel peak, the solves at memory bandwidth. Mixed precision was rejected: refinement needs 7–8 solves per right-hand side.

## [1.1.8] - 2026-11-27

### Performance
- **The static matrix profile is reused across time steps** (OPEN_ITEMS P6).
  - Before, every reformation at the first iteration of a time step rebuilt the element ("static") part of the sparse-matrix profile. On the Finley models that is every reformation.
  - `FEGlobalMatrix::Create` now keeps it while `FEModel::StaticProfileKey()` is unchanged. The key is a hash of element connectivity and activity, nodal equation numbers, rigid-body attachment, node flags and, in `FEMechModel`, rigid-body equations.
  - Anything that changes the profile (erosion, mesh adaptation, a new equation numbering) changes the key and forces a rebuild. Models with linear constraints always rebuild.
  - Finley 59F L1–L5, first 6 steps, 4 threads: reformation time 4.14 s → 1.85 s. The matrix is unchanged (same nonzeros) and the output is identical to 1.1.7, value by value, for this model and all ten regression models.

## [1.1.7] - 2026-11-27

### Performance
- **Deterministic parallel surface loads and per-node solver loops** (ROADMAP 3.5).
  - **Surface-load vectors** (`FESurface::LoadVector`, e.g. pressure) use the colored assembly. The coloring cache moved from `FESolidDomain` to `FEMeshPartition`, so domains and surfaces share it.
  - **Per-node loops** run on all requested threads also in deterministic mode: displacement scatter, nodal positions, the biphasic pressure and velocity update, the nodal reaction loads, the increment update and the start-of-step node update. Each node writes only its own data.
  - **Springs and rigid-body coupling** stay serial. On Finley 59F L1–L5 (292 springs) they cost about 0.01 s per 6 steps, less than the threading overhead.
  - **Results:** the pressure-load summation order changed, so results differ in the last bits. They are still bitwise reproducible for any thread count.
  - **Finley 59F L1–L5, first 6 steps, 4 threads, alternated ×2 against 1.1.4:** residual 3.75/3.85 s → 3.26/3.45 s, model update 3.88/3.74 s → 3.51/3.69 s. The comparison includes the 1.1.6 contact change.

## [1.1.6] - 2026-11-27

### Performance
- **Deterministic parallel contact projection** (ROADMAP 3.4).
  - `sliding2`: the integration-point projection loop now runs in parallel. Its temporaries were shared between iterations; they are now per point.
  - `sliding-elastic`: the projection and contact-pressure loops already had OpenMP pragmas but ran on one thread in deterministic mode. They now use all requested threads.
  - Each integration point writes only its own data, so the output is unchanged. Plot-file data is identical to 1.1.4 for all ten regression models, and for the first 6 steps of Finley 59F L1–L5.
  - Finley 59F L1–L5, first 6 steps, 4 threads: contact update 0.69 s → 0.27 s.
  - Contact forces and stiffness stay serial. They cost 1.7 s of the full 59F run, too little to parallelize.

## [1.1.5] - 2026-11-27

### Documentation
- **Benchmarks: full Finley 59F L1–L5 rerun with 1.1.4.** FEBio-Rust 937 s vs native FEBio 981 s (1.05×; it was 0.74× with 1.0.0). Linear solver 636 s vs 709 s. Iterations, range of motion, IDP and facet forces are identical.

## [1.1.4] - 2026-11-27

### Performance
- **Graph-colored parallel element assembly** (ROADMAP 3.11) for solid, three-field and biphasic domains. It replaces the ordered pipeline (3.10), whose single assembling thread bounded the element loops.
  - Elements are grouped into blocks of up to 16 consecutive elements (fewer for small domains). Blocks are colored first-fit in index order so that blocks of one color share no node or rigid body.
  - Blocks run in parallel. A block waits only for the earlier-colored blocks it shares a node with, so there is no barrier between colors.
  - Every global entry receives its contributions in color order, so output is bitwise identical from run to run and for any thread count. It differs from earlier versions in the last bits, because the summation order changed.
  - Elements without rigid nodes no longer take the rigid-coupling lock.
  - Finley 59F L1–L5, first 20 steps, 4 threads: stiffness 16.5–17.1 s → 8.4 s (native FEBio: 7.9–8.7 s), residual 16.9–17.4 s → 11.0 s, total 182–194 s → 166–172 s. Native: 178–196 s. Iterations and rotation identical.
- **Rust solver `omp_blocktime` default 0 → 5 ms.** OpenMP threads now stay awake between the back-to-back per-domain loops of one assembly and still sleep before the Rust factorization.
- ROADMAP 3.12 is marked done: on the full 59F L1–L5 run, Rust linear-solver time is now below PARDISO's (644 s vs 700 s).

## [1.1.3] - 2026-11-27

### Performance
- **Rust LU factorization runs the elimination tree as a task graph** (ROADMAP 3.12, part 2). Every top-of-tree supernode starts as soon as its children are done, instead of the whole top running in sequence after all subtrees.
  - The factorization is unchanged, so results are bitwise identical.
  - On the Finley 59F L1–L5 matrix: 3.4–3.8 s instead of 4.0–4.3 s per factorization at 4 threads.
- **Tuning checked and rejected:**
  - A finer subtree split was slower.
  - AMD ordering roughly triples the factorization work.
  - Other METIS options increase fill.
  - The LU kernels run close to the dense-kernel peak on one core.

## [1.1.2] - 2026-11-27

### Performance
- **Rust LU triangular solves are now parallel and deterministic** (ROADMAP 3.12, part 1). They use the same elimination-tree method as the LDLᵀ path: chunked left-looking forward gather, then a top-down backward pass. Results are bitwise identical for any thread count.
  - On the Finley 59F L1–L5 matrix (170,478 equations), a solve takes 0.16–0.19 s instead of 0.40 s at 4 threads.
  - On the first 20 steps of that model: linear solver −22%, total −16%. Iterations, range of motion, IDP and facet forces are identical.
- **`FRS_DUMP`** now also dumps unsymmetric matrices, and the new `runlu` example times them.

## [1.1.1] - 2026-11-27

### CI
- **Linux only:** removed the upstream FEBio Linux, macOS and Windows workflows and the release-tag workflow. They needed `febiosoftware` infrastructure and never ran in this fork. Also removed their scripts: `ci/Linux`, `ci/macOS`, `ci/Windows`, the plugin scripts and `ci/febio.xml`.
- **`Rust solver CI`:**
  - runs once per pull request into `main`; there are no more duplicate push runs. A merge to `main` only rebuilds, without tests, to refresh the caches that later PRs restore;
  - skips documentation-only changes;
  - runs the crate and FEBio jobs in parallel;
  - caches compiled Rust dependencies, using a portable `x86-64-v3` target in CI, plus ccache C++ objects and the MKL download;
  - installs only `ccache` from apt.

## [1.1.0] - 2026-11-27

### Added
- **Spine quantities of interest**, compared between configurations:
  - range of motion (rotation of each rigid body);
  - intradiscal pressure (mean hydrostatic pressure per nucleus);
  - facet contact force (FEBio's total contact force per contact surface).
- **Code:**
  - `rust/bench/qoi.py` computes the quantities.
  - `rust/bench/xplt.py` is a minimal reader for FEBio `.xplt` plot files, including compressed states.
- **CI regression gate:** now fails when range of motion differs by more than 1e-9, or IDP or facet force by more than 1e-6, between PARDISO and the Rust solver. The spine surrogate writes `contact force` to its plot file for this.
- **Finley benchmark driver:** records the quantities and compares them against the first configuration.
- **`rust/BENCHMARKS.md`:** the quantities for all five Finley models are identical between native FEBio 4.13 and FEBio-Rust.

## [1.0.0] - 2026-11-27

### Breaking
- FEBio-Rust is now **solid-mechanics focused**. Removed modules: `FEBioFluid` (CFD, FSI, fluid–solutes, thermo- and polar fluids), `FEBioRVE`, `FEBioOpt`, `FEImgLib` and `FEBioTest` (material diagnostics, `-d`). Models that use them no longer load. `FEBioMix` is kept: published FEBio spine models (Finley et al. 2018) use its `sliding2` facet contact.
- Removed the `febio::RunMaterialTest` library API (it depended on `FEBioTest`).
- The `febio4 -d` (diagnose) and `-s` (optimize) options now stop with "Don't know how to do task".
- Removed the LEVMAR, NLOPT and FFTW build options (used only by the removed modules), `Documentation/` and the Xcode project.

### Changed
- Spine surrogate (`gen_fsu.py`): new `--friction mu` (frictional facets give a non-symmetric system; they engage in axial rotation and extension) and `--contact sliding2`. The CI regression set adds `fsu_ar_sliding2` and `fsu_friction_nonsym`.

## [0.5.1] - 2026-11-26

### Fixed
- **`convert_feb25.py`:** `<qnmethod>2</qnmethod>` (59F L1–L5) is mapped to BFGS. FEBio 4 reads 2 as JFNK, which upstream FEBio 4.13 rejects with a direct solver; FEBio 2.5/2.6 had only BFGS and Broyden. This is a documented assumption: it matches the authors' reformation count, and both methods converge to the same rotation.

### Documentation
- **`rust/BENCHMARKS.md`:** Finley L1–L5 results. FEBio-Rust is 1.07× native on 49F hex and 0.74× on 59F hybrid; the latter is a large non-symmetric LU, now ROADMAP 3.12. Results are identical to native.

## [0.5.0] - 2026-11-26

### Added
- **Models:** the published Finley et al. (2018) FEBio lumbar spine models are now in `models/finley2018/`, moved from the repository root, with citation, license and conversion notes.
- **`rust/bench/finley/convert_feb25.py`:** makes the FEBio 2.5 files readable by FEBio 4 with no value changes:
  - fiber angles become fiber generators;
  - material axes move from fiber components to their mixture;
  - the old `sliding-elastic` contact name is updated;
  - `sliding2` models get the biphasic module scope, keeping the symmetric stiffness of FEBio 2.x.
- **`rust/bench/finley/run_finley.py`:** benchmark driver.
- **`rust/BENCHMARKS.md`:** L4–L5 results. FEBio-Rust matches native FEBio 4.13's iterations and rotations exactly and is 0.92–1.35× its speed at 4 threads.

## [0.4.10] - 2026-11-26

### Performance
- **Rust solver, LU path:** iterative refinement now runs only while the relative residual is above 1e-10, and stops when a step does not halve it. A step that makes the residual worse is undone.
  - **Before:** refinement ran whenever the residual was above 1e-12, which is the rounding level for these systems.
  - **Published Finley 49F L4–L5 hybrid model:** 149 refinement solves were added on top of 97 regular ones. They are now gone. Linear solver time drops from 79.8 s to 46.3 s (PARDISO: 50.2 s), with the same iteration count and a final rotation identical to native FEBio to 12 digits.

## [0.4.9] - 2026-11-26

### Performance
- **Pipelined ordered assembly:** while one thread adds a chunk of element matrices/vectors to the global system in element order, the other threads compute the next chunk. Element buffers are reused across calls. Output is byte-identical. Stiffness evaluation is about 10% faster on the Finley 59F L4–L5 model at 4 threads; end to end, the difference is within run-to-run noise.
- **Rigid-body coupling:** elements without rigid nodes skip the rigid-body coupling, which saves two heap allocations per element and assembly.

## [0.4.8] - 2026-11-26

### Documentation
- `README.md`: shorter, restructured, with CI badges and links to the roadmap, benchmarks and changelog.

## [0.4.7] - 2026-11-26

### CI
- PR policy checks the pull request's current title and description, read from the GitHub API after a short wait, instead of the event snapshot. A newer run for the same PR cancels the older one. A description edited right after opening therefore no longer leaves a stale failed check. The rules themselves are unchanged.

## [0.4.6] - 2026-11-26

### Fixed
- Rust solver: the default pivot-perturbation threshold for LDLᵀ is now 1e-13·max|Aᵢⱼ| (was 1e-8), the same as for LU. On the published Finley 2018 L4–L5 model, the old default perturbed genuine pivots: rigid-body and penalty rows are much stiffer than soft tissue. The nonlinear solve then needed 60 instead of 20 iterations over the first 4 steps. Now the Rust solver matches PARDISO's iteration count. Results on the regression set are unchanged.

## [0.4.5] - 2026-11-26

### Documentation
- `ROADMAP.md`: objective, targets and the phased plan; each item is one pull request. Replaces upstream FEBio's roadmap.

## [0.4.4] - 2026-11-26

### CI
- FEBio build job: drop the runner image's third-party apt sources (packages.microsoft.com) before `apt-get update`, so an outage there no longer fails the regression gate.

## [0.4.3] - 2026-11-26

### Performance
- Rust solver: idle Intel OpenMP threads sleep instead of spinning while the Rust thread pool runs (`omp_blocktime`, default 0). Rust linear-solver time −3 to −15%; output byte-identical.

## [0.4.2] - 2026-11-26

### Performance
- Deterministic parallel element loops for the solid, three-field and biphasic domains:
  - material updates run on all threads;
  - element matrices and vectors are computed in parallel and assembled in element order.
  - −12 to −32% end to end; output byte-identical, also to a single-threaded run.

## [0.4.1] - 2026-11-26

### Performance
- Fiber materials memoize the reference fiber direction per material point when all material axes and fiber generators depend only on the reference geometry. Model update −3 to −18%, output byte-identical.

## [0.4.0] - 2026-11-26

First versioned release of FEBio-Rust. It covers everything merged so far.

### Added
- Rust sparse direct linear solver, `<linear_solver type="rust"/>` (#1):
  - supernodal LDLᵀ for symmetric systems and supernodal LU for unsymmetric ones;
  - METIS ordering, tree-parallel and dense-kernel-parallel factorization;
  - symbolic analysis reused across FEBio's matrix rebuilds.
- Deterministic mode, on by default (#4):
  - byte-identical output from run to run;
  - with the Rust solver, also identical for any thread count;
  - `-nondeterministic` / `FEBIO_DETERMINISTIC=0` opts out.
- CI gate: Rust tests, FEBio build with MKL and the Rust solver, PARDISO-vs-Rust regression, determinism checks (#1, #4).
- Project README and `OPEN_ITEMS.md` (#3).
- Versioning: `VERSION`, this changelog, the version in the `febio4` banner, and a CI policy check for PR titles, commits, version bumps and changelog entries.

### Changed
- PARDISO: reordering and symbolic factorization run once per sparsity pattern instead of at every reformation: −23 to −25% on Newton runs without contact (#5).

### Fixed
- CI no longer caches Rust build artifacts across runners. They are compiled for the runner's CPU (`-C target-cpu=native`), and reusing them on another CPU crashed the tests with SIGILL.
