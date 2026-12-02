//! The context passed to dynamical systems and integrators when evaluating
//! a step.

use crate::medium::Medium;

/// The outside state needed to evaluate a dynamical system: the evaluation
/// time and the medium. Built by the simulation each step and passed down
/// through integrators.
#[derive(Debug, Clone, Copy)]
pub struct StepContext<'a> {
    /// Time at which the system is evaluated. For multi-stage integrators, this
    /// is the stage time, not the start of the step.
    pub t: f64,
    /// The medium supplying the electric and magnetic fields.
    pub medium: &'a dyn Medium,
}
