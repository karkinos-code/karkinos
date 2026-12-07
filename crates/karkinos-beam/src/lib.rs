//! Charged-particle beams: generation, equations of motion, and diagnostics.

/// Beam statistics: emittance and mean gamma
pub mod diagnostics;
/// Gaussian beam generation
pub mod generate;
/// Record results in a CSV
pub mod recorder;
/// Defines a `DynamicalSystem`
pub mod system;
