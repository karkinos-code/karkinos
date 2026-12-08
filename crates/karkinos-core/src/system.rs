//! Dynamical systems: the equations of motion for each species, and the
//! forms integrators can require.

use crate::context::StepContext;
use crate::ensemble::ParticleSet;

/// The structure an integrator requires from a dynamical system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Form {
    /// Only the right-hand-side, f(t, y), is needed
    Plain,
    /// Needs the charge-to-mass ratio, with fields taken from the medium
    Lorentz,
    /// Needs the system split into linear and nonlinear parts
    Split,
}

/// Extra structure offered by charged-particle systems, used by integrators
/// such as Boris that need the charge-to-mass ratio separately.
pub trait LorentzForm: Send + Sync + std::fmt::Debug {
    /// Charge-to-mass ratio, normalized to `e/m_e` (-1 for electrons, +1 for
    /// positrons)
    fn charge_to_mass(&self) -> f64;
}

/// Split of the equations into a linear part and a nonlinear part for
/// exponential integrators. The two parts must add up to `rhs`.
pub trait SplitForm: Send + Sync + std::fmt::Debug {
    /// The linear operator L acting on each particle's phase-space vector.
    fn linear(&self, ctx: StepContext<'_>) -> [[f64; 6]; 6];
    /// Writes the nonlinear part into `out`, in the same layout as `rhs`.
    fn nonlinear(&mut self, ctx: StepContext<'_>, state: &ParticleSet, out: &mut ParticleSet);
}

/// Equations of motion for one species.
pub trait DynamicalSystem: Send + Sync + std::fmt::Debug {
    /// Writes the time derivatives of `state` into `out`. `out` must have the
    /// same number of particles as `state`.
    fn rhs(&mut self, ctx: StepContext<'_>, state: &ParticleSet, out: &mut ParticleSet);
    /// Returns this system's Lorentz form if it has one. The default returns
    /// None; charged-particle systems override it to return `Some(self)`.
    fn as_lorentz(&self) -> Option<&dyn LorentzForm> {
        None
    }
    /// Returns this system's ...
    fn as_split(&mut self) -> Option<&mut dyn SplitForm> {
        None
    }
}
