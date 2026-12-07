use karkinos_core::ensemble::ParticleSet;
use karkinos_core::integrator::Integrator;
use karkinos_core::system::DynamicalSystem;

/// Particles with their physics
#[derive(Debug)]
pub struct Species {
    /// Name of the species
    pub name: String,
    /// Charge of the particles
    pub charge: f64,
    /// particles in the species
    pub particles: ParticleSet,
    /// Dynamical system
    pub system: Box<dyn DynamicalSystem>,
}

impl Species {
    /// Create a species from its name, charge, particles, and dynamical system
    #[must_use]
    pub fn new(
        name: impl Into<String>,
        charge: f64,
        particles: ParticleSet,
        system: Box<dyn DynamicalSystem>,
    ) -> Self {
        Self {
            name: name.into(),
            charge,
            particles,
            system,
        }
    }
}

/// Stepper to advance in time
#[derive(Debug)]
pub struct Stepper {
    /// Species
    pub species: Species,
    /// The time integrator used for the species
    pub integrator: Box<dyn Integrator>,
}

impl Stepper {
    /// Stepper made from a species and an integrator
    #[must_use]
    pub fn new(species: Species, integrator: Box<dyn Integrator>) -> Self {
        Self {
            species,
            integrator,
        }
    }
}
