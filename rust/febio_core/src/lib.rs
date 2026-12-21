//! FEBio-Rust FE core (ROADMAP Phase 4).
//!
//! 4.2: [`feb::read_file`] reads FEBio `.feb` input files (`febio_spec` 2.5 and 4.0)
//! into a [`model::Model`]: nodes, element blocks, named node sets and surfaces,
//! discrete (spring) sets and materials. Sections the core does not model yet are kept
//! as generic [`model::Node`] trees.
//!
//! 4.3: [`element::ElementTraits`]: hex8, penta6, tet4 and tet10 shape functions, FEBio's default
//! integration rules, and kinematics (Jacobian, shape-function gradients, deformation
//! gradient).
//!
//! 4.4: [`material`]: neo-Hookean and orthotropic elastic (Cauchy stress and spatial
//! elasticity tensor), FEBio's formulations.
//!
//! 4.4b: uncoupled materials (Mooney-Rivlin, FEBio's volumetric `pressure_model`s); the
//! solver runs them on FEBio's three-field (mean dilatation) domain where FEBio does.
//! 4.4c: transversely isotropic Mooney-Rivlin and Veronda-Westmann, with fiber directions
//! per element from `<MeshData><ElementData type="fiber">`.
//!
//! 4.5: Holmes-Mow, fiber-exp-pow and solid mixtures with local element axes.
//! 4.5b: `mat_axis` (`vector`, `local`) and per-element axes from
//! `<MeshData><ElementData type="mat_axis">`; `local` and `spherical` fiber generators.
//! 4.5c: uncoupled solid mixtures and the uncoupled fiber-exp-linear fiber.
//! 4.4d: elastic damage (coupled and uncoupled) and fiber-pow-linear fibers ([`damage`]).
//! 4.4e: isotropic Veronda-Westmann. 4.4f: Ogden and Ogden unconstrained ([`ogden`]).
//! 4.4g: reactive viscoelasticity ([`rve`]).
//!
//! 4.6: [`loadcurve`] (FEBio point curves), [`spring`] (linear and nonlinear springs of the
//! `<Discrete>` section), [`surface`] (surface facets, follower pressure loads with
//! FEBio's stiffness), [`rigid`] (rigid bodies: center of mass, rigid-node kinematics,
//! fixed, prescribed (4.6b) and loaded dofs). [`forces::internal_forces`] assembles the
//! nodal internal forces of the solid elements. 4.6c: [`constraints`] (`<Constraints>`:
//! rigid walls and linear constraint sets). 4.6d: [`connectors`] (rigid spherical,
//! revolute, prismatic and cylindrical joints and springs between rigid bodies).
//!
//! 4.7: [`contact`]: FEBio's sliding-elastic contact (projection with FEBio's octree
//! search, gap, auto penalty, two-pass pressures, forces, stiffness, augmented Lagrangian
//! updates), with optional Coulomb friction (4.8d).
//!
//! 4.8: [`contact`] also covers FEBio's `sliding2` interface (elastic surfaces), and tri6
//! contact facets.
//!
//! [`node_facet`]: FEBio's node-on-facet sliding contact (`sliding_with_gaps`), with
//! optional Coulomb friction, and facet-on-facet sliding (`sliding-facet-on-facet`).
//!
//! 4.1a: [`solver`]: FEBio's static solution loop (time stepping, BFGS/Broyden, line search,
//! convergence, reformations) for solids, springs, pressure loads and nodal boundary
//! conditions, with the Rust sparse direct solver.
pub mod connectors;
pub mod constraints;
pub mod contact;
pub mod damage;
pub mod element;
pub mod feb;
pub mod forces;
pub mod loadcurve;
pub mod material;
pub mod model;
pub mod node_facet;
pub mod ogden;
pub mod output;
pub mod rigid;
pub mod rve;
pub mod solver;
pub mod spring;
pub mod surface;

pub use feb::{read_file, read_str, Error};
pub use model::{ElemType, ElementBlock, Material, Model, Node};
