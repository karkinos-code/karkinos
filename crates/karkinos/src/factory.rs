//! Ready-made simulation setups, starting with a beam in a linear bubble.

use std::path::PathBuf;

use karkinos_beam::generate::GaussianBeam;
use karkinos_beam::recorder::ParticleCsv;
use karkinos_beam::system::LorentzSystem;

use karkinos_integrators::boris::Boris;
//use karkinos_integrators::euler::Euler;
//use karkinos_integrators::rk4::RK4;
use karkinos_medium::analytic::LinearBubble;
use karkinos_sim::builder::SimulationBuilder;
use karkinos_sim::error::SimError;
use karkinos_sim::schedule::Scheduled;
use karkinos_sim::simulation::Simulation;
use karkinos_sim::species::Species;

/// Something here
#[derive(Debug, Clone)]
pub struct LinearBubbleDemo {
    /// Number of particles
    pub n_particles: usize,
    /// Initial Lorentz factor of the beam
    pub gamma0: f64,
    /// Initial x-position of the beam
    pub x0: f64,
    /// Initial z-position of the beam
    pub z0: f64,
    /// Seed for `StdRng::seed_from_u64`.
    pub seed: u64,
    /// RMS size in x
    pub sigma_x: f64,
    /// RMS size in y
    pub sigma_y: f64,
    /// RMS size in z
    pub sigma_z: f64,
    /// RMS momentum spread in x
    pub sigma_ux: f64,
    /// RMS momentum spread in y
    pub sigma_uy: f64,
    /// RMS momentum spread in z
    pub sigma_uz: f64,
    /// Fields associated with a linear bubble
    pub bubble: LinearBubble,
    /// Time step
    pub dt: f64,
    /// End time
    pub t_end: f64,
    /// Output directory
    pub output_dir: PathBuf,
    /// Frequency to output diagnostics
    pub output_every: usize,
}

impl Default for LinearBubbleDemo {
    fn default() -> Self {
        Self {
            n_particles: 10_000,
            gamma0: 200.0,
            x0: 0.0,
            z0: -0.5,
            seed: 1,
            sigma_x: 0.05,
            sigma_y: 0.05,
            sigma_z: 0.1,
            sigma_ux: 0.5,
            sigma_uy: 0.5,
            sigma_uz: 1.0,
            bubble: LinearBubble::default(),
            dt: 2.0,
            t_end: 1000.0,
            output_dir: PathBuf::from("out"),
            output_every: usize::MAX, //10,
        }
    }
}

impl LinearBubbleDemo {
    /// Build the linear bubble demo
    ///
    /// # Errors
    /// something here eventually
    pub fn build(&self) -> Result<Simulation, SimError> {
        let particles = GaussianBeam {
            n_particles: self.n_particles,
            x0: self.x0,
            y0: 0.0,
            z0: self.z0,
            sigma_x: self.sigma_x,
            sigma_y: self.sigma_y,
            sigma_z: self.sigma_z,
            uz0: self.gamma0,
            sigma_ux: self.sigma_ux,
            sigma_uy: self.sigma_uy,
            sigma_uz: self.sigma_uz,
            weight: 1.0,
            seed: self.seed,
        }
        .generate()?;

        let n = particles.len();
        let system = Box::new(LorentzSystem::new(-1.0, n));
        let integrator = Box::new(Boris::new(n));
        let species = Species::new("electrons", -1.0, particles, system);
        let output = Scheduled::new(
            Box::new(ParticleCsv::new(self.output_dir.clone())?),
            self.output_every,
        );
        SimulationBuilder::new(self.dt, self.t_end)
            .medium(Box::new(self.bubble.clone()))
            .add_species(species, integrator)
            .add_diagnostic(output)
            .build()
    }
}
