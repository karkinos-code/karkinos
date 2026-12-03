//! This file defines the Medium interface that every field model must follow.

use crate::ensemble::ParticleSet;

/// Defines the `Source` object, which holds a set of particles and their charges.
#[derive(Debug, Clone, Copy)]
pub struct Source<'a> {
    /// A borrowed reference to the species' particles
    pub particles: &'a ParticleSet,
    /// Charge per real particle
    pub charge: f64,
}

/// Defines the `FieldBuffer` object, which holds electric and magnetic field
/// arrays.
#[derive(Debug, Clone)]
pub struct FieldBuffer {
    /// x-component of the electric field at each particle's position
    pub ex: Vec<f64>,
    /// y-component of the electric field at each particle's position
    pub ey: Vec<f64>,
    /// z-component of the electric field at each particle's position
    pub ez: Vec<f64>,
    /// x-component of the magnetic field at each particle's position
    pub bx: Vec<f64>,
    /// y-component of the magnetic field at each particle's position
    pub by: Vec<f64>,
    /// z-component of the magnetic field at each particle's position
    pub bz: Vec<f64>,
}

impl FieldBuffer {
    /// Creates a buffer for n particles with every field value set to zero.
    #[must_use]
    pub fn zeros(n: usize) -> Self {
        Self {
            ex: vec![0.0; n],
            ey: vec![0.0; n],
            ez: vec![0.0; n],
            bx: vec![0.0; n],
            by: vec![0.0; n],
            bz: vec![0.0; n],
        }
    }
}

/// A field model that particles move through. Implemented by every medium:
/// `ZeroField`, `LinearBubble`, ...
pub trait Medium: Send + Sync + std::fmt::Debug {
    /// Writes the electric and magnetic fields at each position into `out`.
    /// Positions are lab-frame and normalized (see `frame`).
    fn fields(&self, t: f64, x: &[f64], y: &[f64], z: &[f64], out: &mut FieldBuffer);
    /// Called once per step, before particles are pushed, with the current
    /// particle sources. The default does nothing; only beam-driven media
    /// need to override it.
    fn update(&mut self, _t: f64, _sources: &[Source<'_>]) {}
}
