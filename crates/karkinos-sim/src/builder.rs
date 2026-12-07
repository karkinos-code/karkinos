//! Builder that assembles and validates a simulation.

use karkinos_core::integrator::Integrator;
use karkinos_core::medium::Medium;
use karkinos_core::system::Form;

use crate::error::SimError;
use crate::schedule::Scheduled;
use crate::simulation::Simulation;
use crate::species::{Species, Stepper};

/// Collects the pieces of a simulation and checks them in `build`.
#[derive(Debug)]
pub struct SimulationBuilder {
    /// Time step
    dt: f64,
    /// End time
    t_end: f64,
    /// Medium
    medium: Option<Box<dyn Medium>>,
    /// Vector of steppers which contains species and their integrators
    steppers: Vec<Stepper>,
    /// Vector of diagnostics the user wants
    diagnostics: Vec<Scheduled>,
}

impl SimulationBuilder {
    /// Starts a builder with timestep `dt` and end time `t_end` (normalized).
    #[must_use]
    pub fn new(dt: f64, t_end: f64) -> Self {
        Self {
            dt,
            t_end,
            medium: None,
            steppers: Vec::new(),
            diagnostics: Vec::new(),
        }
    }

    /// Sets the medium that all species move through.
    #[must_use]
    pub fn medium(mut self, m: Box<dyn Medium>) -> Self {
        self.medium = Some(m);
        self
    }

    /// Adds a species, advanced by `integrator`.
    #[must_use]
    pub fn add_species(mut self, s: Species, i: Box<dyn Integrator>) -> Self {
        self.steppers.push(Stepper {
            species: s,
            integrator: i,
        });
        self
    }

    /// Adds a scheduled diagnostic.
    #[must_use]
    pub fn add_diagnostic(mut self, d: Scheduled) -> Self {
        self.diagnostics.push(d);
        self
    }

    /// Validates the configuration and creates the simulation.
    ///
    /// # Errors
    /// something here eventually
    pub fn build(mut self) -> Result<Simulation, SimError> {
        // First check: ensure that dt and t_end are positive and finite
        if !(self.dt.is_finite() && self.dt > 0.0 && self.t_end.is_finite() && self.t_end > 0.0) {
            return Err(SimError::InvalidTime {
                dt: self.dt,
                t_end: self.t_end,
            });
        }

        // Second check: ensure that there is at least one medium present
        let medium = self.medium.ok_or(SimError::MissingMedium)?;

        // Third check: ensure that there is at least one particle species
        if self.steppers.is_empty() {
            return Err(SimError::NoSpecies);
        }

        // Fourth check: ensure that the dynamical system matches the
        // integrator's capabilities
        for stepper in &mut self.steppers {
            let ok = match stepper.integrator.requires() {
                Form::Plain => true,
                Form::Lorentz => stepper.species.system.as_lorentz().is_some(),
                Form::Split => stepper.species.system.as_split().is_some(),
                _ => false,
            };

            if !ok {
                return Err(SimError::Incompatible {
                    integrator: stepper.integrator.name().to_string(),
                    species: stepper.species.name.clone(),
                    form: stepper.integrator.requires(),
                });
            }
        }

        // Use t_end and dt to calculate the number of steps
        // dt and t_end are positive and finite, as checked above
        #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n_steps = (self.t_end / self.dt).round() as usize;

        if n_steps == 0 {
            return Err(SimError::InvalidTime {
                dt: self.dt,
                t_end: self.t_end,
            });
        }

        // If all of the checks pass, return an Ok result
        Ok(Simulation::new(
            self.dt,
            n_steps,
            medium,
            self.steppers,
            self.diagnostics,
        ))
    }
}
