//! Diagnostics: the interface for recording simulation output, and the read-
//! only views passed to it.

use crate::ensemble::ParticleSet;
use crate::error::CoreError;
use crate::medium::Medium;

/// A read-only view of one species: its name and its particles.
#[derive(Debug, Clone, Copy)]
pub struct SpeciesView<'a> {
    /// The species name, for labeling output
    pub name: &'a str,
    /// The particle data
    pub particles: &'a ParticleSet,
}

/// A read-only snapshot of the simulation, passed to every diagnostic.
#[derive(Debug, Clone, Copy)]
pub struct StepView<'a> {
    /// The current time
    pub t: f64,
    /// The step number (0 for the initial state)
    pub step: usize,
    /// One entry per species
    pub species: &'a [SpeciesView<'a>],
    /// The medium, so a diagnostic can sample the fields
    pub medium: &'a dyn Medium,
}

/// Something that records simulation output as the run progresses
pub trait Diagnostic: Send + Sync + std::fmt::Debug {
    /// Records the current state. Called by the simulation whenever this
    /// diagnostic is due, including step 0 and the final step.
    ///
    /// # Errors
    /// something
    fn record(&mut self, view: &StepView<'_>) -> Result<(), CoreError>;
    /// Called once after the last step, to flush and close any output. The
    /// default does nothing.
    ///
    /// # Errors
    /// something
    fn finalize(&mut self) -> Result<(), CoreError> {
        Ok(())
    }
}
