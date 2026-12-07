//! Simulation struct so that user may call `run` and this would run the simulation.

use crate::error::SimError;
use crate::schedule::Scheduled;
use crate::species::{Species, Stepper};
use karkinos_core::context::StepContext;
use karkinos_core::diagnostic::{SpeciesView, StepView};
use karkinos_core::medium::{Medium, Source};

/// Defines `Simulation` object. This is a public object.
#[derive(Debug)]
pub struct Simulation {
    /// Current time of the simulation
    time: f64,
    /// Time step size
    dt: f64,
    /// Time step count
    step_count: usize,
    /// Number of time steps
    nt: usize,
    /// Medium chosen at runtime
    medium: Box<dyn Medium>,
    /// Stepper that contains the dynamical system and its integrator
    steppers: Vec<Stepper>,
    /// Diagnostics to use for the run
    diagnostics: Vec<Scheduled>,
}

impl Simulation {
    /// Some docs here
    pub(crate) fn new(
        dt: f64,
        nt: usize,
        medium: Box<dyn Medium>,
        steppers: Vec<Stepper>,
        diagnostics: Vec<Scheduled>,
    ) -> Self {
        Self {
            time: 0.0,
            dt,
            step_count: 0,
            nt,
            medium,
            steppers,
            diagnostics,
        }
    }

    /// Some documentation here
    ///
    /// # Errors
    /// something here
    pub fn step(&mut self) -> Result<(), SimError> {
        // Build one Source per species
        let mut sources = Vec::new();
        for stepper in &self.steppers {
            sources.push(Source {
                particles: &stepper.species.particles,
                charge: stepper.species.charge,
            });
        }

        // Update medium
        self.medium.update(self.time, &sources);

        // Build StepContext
        let ctx = StepContext {
            t: self.time,
            medium: &*self.medium,
        };

        // For each stepper, call the integrator step
        for stepper in &mut self.steppers {
            // Borrowing steppers/species
            stepper.integrator.step(
                &mut stepper.species.particles,
                &mut *stepper.species.system,
                ctx,
                self.dt,
            );
        }

        // Advance time and step count
        self.time += self.dt; // May accumulate/incur floating-point error over many
        // time steps
        //self.time = self.t_init + self.nt as f64 * self.dt;   // Time update without roundoff err
        self.step_count += 1;

        // Build SpeciesViews and StepView for each diagnostic
        self.record_diagnostics()?;
        Ok(())
    }
    
    /// Some docs here
    fn record_diagnostics(&mut self) -> Result<(), SimError> {
        // Check if there are any diagnostics scheduled
        if !self
            .diagnostics
            .iter()
            .any(|s| s.is_due(self.step_count, self.nt))
        {
            return Ok(());
        }

        // Build SpeciesViews and StepView
        let mut species_views = Vec::new();
        for stepper in &self.steppers {
            species_views.push(SpeciesView {
                name: &stepper.species.name,
                particles: &stepper.species.particles,
            });
        }
        let step_view = StepView {
            t: self.time,
            step: self.step_count,
            species: &species_views,
            medium: &*self.medium,
        };

        // Loop over entries to record diagnostics that are scheduled
        for s in &mut self.diagnostics {
            if s.is_due(self.step_count, self.nt) {
                s.diagnostic.record(&step_view)?;
            }
        }
        Ok(())
    }

    /// Some docs here
    ///
    /// # Errors
    /// Some docs here
    pub fn run(&mut self) -> Result<(), SimError> {
        // Run record diagnostics function to record step_count == 0
        self.record_diagnostics()?;

        // Time loop for simulation to run every step until specified nt
        while self.step_count < self.nt {
            self.step()?;
        }
        Ok(())
    }

    /// Accessor for time
    #[must_use]
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Accessor for the step count
    #[must_use]
    pub fn step_count(&self) -> usize {
        self.step_count
    }

    /// Accessor for the species name
    #[must_use]
    pub fn species(&self, name: &str) -> Option<&Species> {
        self.steppers
            .iter()
            .map(|stepper| &stepper.species)
            .find(|sp| sp.name == name)
    }
}
