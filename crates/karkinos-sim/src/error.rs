//! This holds the error types for karkinos-sim.

use karkinos_core::error::CoreError;
use karkinos_core::system::Form;
use thiserror::Error;

/// Errors from assembling or running a simulation.
#[derive(Error, Debug)]
#[non_exhaustive]
pub enum SimError {
    /// Returned by `build` when no medium was set.
    #[error("no medium was set; call .medium(...) before build()")]
    MissingMedium,

    /// Returned by `build` when no species were added.
    #[error("no species were added; call .add_species(...) before build()")]
    NoSpecies,

    /// Returned by `build` when `dt` or `t_end` isn't positive or finite, or
    /// they give zero steps.
    #[error(
        "invalid time settings: dt = {dt}, t_end = {t_end} (both must be \
             positive and finite, and give at least one step)"
    )]
    InvalidTime {
        /// The timestep that was given
        dt: f64,
        /// The end time that was given
        t_end: f64,
    },

    /// Returned by `build` when an integrator requires a form its species'
    /// dynamical system doesn't provide.
    #[error(
        "integrator `{integrator}` requires the `{form:?}` form, but species \
             `{species}` doesn't provide it"
    )]
    Incompatible {
        /// Name of the integrator
        integrator: String,
        /// Name of the species
        species: String,
        /// The form the integrator requires
        form: Form,
    },

    /// An error from `karkinos-core` (e.g. invalid particle data or a file
    /// error), passed through.
    #[error(transparent)]
    Core(#[from] CoreError),
}
