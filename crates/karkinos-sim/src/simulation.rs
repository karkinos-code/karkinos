//! Simulation struct so that user may call ``run'' and this would run the simulation.

use thiserror::Error;
use karkinos_core::diagnostic::{ SpeciesView, StepView };
use karkinos_core::context::StepContext;
use karkinos_core::medium::{ Medium, Source };
use karkinos_core::integrator::Integrator;
use karkinos_sim::species::{ Species, Stepper};
use karkinos_sim::schedule::Scheduled;

/// Define an enumeration for simulation errors.
#[derive(Error,Debug)]
#[non_exhaustive]
pub enum SimError {
    /// Field solve / medium update failed
    #[error("The simulation's medium update failed!")]
    MediumUpdate { step: usize, reason: String },
    
    /// Integrator fails while pushing species
    #[error("The integrator failed to push a species during the simulation run!")]
    Integrator { step: usize, species: String, reason: String },

    /// A diagnostic failed to record appropriately
    #[error("A diagnostic failed to record!")]
    Diagnostic { step: usize, reason: String },

    /// State became NaN/inf
    #[error("Experienced a possible instability! The state became NaN/inf!")]
    NaNInf { step: usize, species: String },

    /// Improper setup of the simulation
    InvalidConfig(String),
}

/// Defines `Simulation' object. This is a public object.
#[derive(Debug)]
#[allow(missing_docs)]
pub struct Simulation { 
    //pub t_init: f64,                            // Initial/start time of simulation
    pub time: f64,                              // Current time of simulation
    pub dt: f64,                                // Time step size
    pub step_count: usize,                      // Time step count
    pub nt: usize,                              // Number of time steps
    pub medium: Box<dyn Medium>,                // Write medium so it can be chosen at runtime
                                                // (e.g. input file, command line flag)
    pub steppers: Vec<Stepper>,
    pub diagnostics: Vec<Scheduled>,
}

impl Simulation { 
    pub fn new(time: f64, dt: f64, nt: usize, medium: Box<dyn Medium>, steppers: Vec<Stepper>, diagnostics: Vec<Scheduled> ) -> Self {
        Self { 
            time, dt, step_count: 0, nt, medium, steppers, diagnostics
        }
    }

    pub fn step (&mut self) -> Result<(),SimError> {
        // Build one Source per species
        let mut sources = Vec::new();
        for stepper in self.steppers.iter() {
            sources.push(Source {particles: &stepper.species.particles, charge: stepper.species.charge, });
        }

        // Update medium
        //self.medium.update(t,&sources)?;          // Inclusion of error propagation operator, ?,
                                                    // to unwrap value or pass up error
        self.medium.update(self.time, &sources);

        // Build StepContext
        let ctx = StepContext{ t: self.time, medium: &*self.medium };
        for stepper in self.steppers.iter_mut() {   // Borrowing steppers/species
            stepper.advance(&ctx)?;                 // Shared borrow of medium via ctx
        }
        
        // For each stepper, call the integrator step
        for stepper in self.steppers.iter_mut() {   // Borrowing steppers/species
            //integrator.step(&medium, species.particles, &mut *species.system, ctx, dt);
            stepper.integrator.step(&mut stepper.species.particles, &*stepper.species.system, &ctx, self.dt);
        }

        // Advance time and step count
        self.time += self.dt;               // May accumulate/incur floating-point error over many
                                            // time steps
        //self.time = self.t_init + self.nt as f64 * self.dt;   // Time update without roundoff err
        self.step_count += 1;
        
        // Build SpeciesViews and StepView for each diagnostic
        self.record_diagnostics()?;
        Ok(())

    }
    
    fn record_diagnostics(&mut self) -> Result<(),SimError> {
        // Check if there are any diagnostics scheduled
        if !self.diagnostics.iter().any(|s| s.is_due(self.step_count, self.nt)) {
            return Ok(());
        }
        
        // Build SpeciesViews and StepView
        let mut species_views = Vec::new(); 
        for stepper in self.steppers.iter() {
            species_views.push(SpeciesView {name: stepper.species.name.clone(), particles: &stepper.species.particles, });
        }
        let step_view = StepView {t: self.time, step: stepper, species: &stepper.species, medium: &*self.medium};
        
        // Loop over entries to record diagnostics that are scheduled
        for s in self.diagnostics.iter_mut() {
            if s.is_due(self.step_count, self.nt ) {
                s.diagnostic.record(&step_view)?;
            }
        }
        Ok(())
    }

    pub fn run (&mut self) -> Result<(), SimErr> {
        // Run record diagnostics function to record step_count == 0
        self.record_diagnostics()?;

        // Time loop for simulation to run every step until specified nt
        while self.step_count < self.nt {
            self.step()?;
        }
        Ok(())
    }
}
