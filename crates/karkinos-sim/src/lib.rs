//! Simulation orchestration: species, steppers, and the builder.

/// Contains a simulation builder
pub mod builder;
/// Contains simulation error types
pub mod error;
/// Contains a scheduler for diagnostics
pub mod schedule;
/// Contains a simulation object that's created by the builder
pub mod simulation;
/// Contains a species object
pub mod species;
