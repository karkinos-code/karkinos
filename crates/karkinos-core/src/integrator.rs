//! The integrator interface: time-stepping methods that advance a species.

use crate::context::StepContext;
use crate::ensemble::ParticleSet;
use crate::system::{DynamicalSystem, Form};

/// A time-stepping method that advances one species by one step. Each species
/// is paired with its own integrator instance.
pub trait Integrator: Send + Sync + std::fmt::Debug {
    /// The structure this integrator needs from a dynamical system, checked
    /// when the simulation is built.
    fn requires(&self) -> Form;
    /// Advances particles from t to t + dt using `system`
    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    );
    /// Short name of the integrator, used in error messages.
    fn name(&self) -> &str;
}
