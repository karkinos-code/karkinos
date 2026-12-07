// Beam generation: [`GaussianBeam`] holds the parameters of a Gaussian beam and samples it into a [`ParticleSet`].

use rand::rngs::StdRng;
use rand::SeedableRng;
use rand_distr::{Distribution, Normal};

use crate::ensemble::{ParticleData, ParticleSet};
use crate::error:CodeError;

// Define Gaussian Beam as a struct and derive the capabilities: Debud, Clone, Copy, and PartialEq
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaussianBeam {
    /// Number of macroparticles.
    pub n_particles: usize,
    /// Centroid position in x.
    pub x0: f64,
    /// Centroid position in y.
    pub y0: f64,
    /// Centroid position in z.
    pub z0: f64,
    /// rms size in x, `σ_x`.
    pub sigma_x: f64,
    /// rms size in y, `σ_y`.
    pub sigma_y: f64,
    /// rms size in z, `σ_z`.
    pub sigma_z: f64,
    /// Mean longitudinal momentum `u_z0` (about `γ₀` for a relativistic beam).
    pub uz0: f64,
    /// rms momentum spread in x, `σ_ux`.
    pub sigma_ux: f64,
    /// rms momentum spread in y, `σ_uy`.
    pub sigma_uy: f64,
    /// rms momentum spread in z, `σ_uz`.
    pub sigma_uz: f64,
    /// Weight given to every macroparticle.
    pub weight: f64,
    /// Seed for `StdRng::seed_from_u64`.
    pub seed: u64,
}

impl GaussianBeam {
    /// Samples the beam into a validated [`ParticleSet`].
    ///
    /// Each coordinate of each particle is drawn independently from a normal
    /// distribution: `x ~ N(x0, σ_x²)`, `y ~ N(y0, σ_y²)`, `z ~ N(z0, σ_z²)`,
    /// `ux ~ N(0, σ_ux²)`, `uy ~ N(0, σ_uy²)` and `uz ~ N(uz0, σ_uz²)`. Every
    /// particle gets the same `weight`.
    ///
    /// Particles are drawn one at a time, so with the same seed a larger beam
    /// starts with exactly the particles of a smaller one. A zero σ is allowed
    /// and puts every particle on the centroid in that coordinate.
    ///
    /// # Errors
    ///
    /// Passes on the errors of [`ParticleSet::new`] for a non-empty beam:
    /// [`CoreError::NonFinite`] if a centroid, `uz0` or `weight` is NaN or
    /// infinite, and [`CoreError::NegativeWeight`] if `weight` is negative.
    ///
    /// # Panics
    ///
    /// Panics if an rms size or momentum spread is negative or not finite.
    pub fn generate(&self) -> Result<ParticleSet, CoreError> {
        // In the field order of `ParticleData`.
        let distributions = [
            normal("sigma_x", self.x0, self.sigma_x),
            normal("sigma_y", self.y0, self.sigma_y),
            normal("sigma_z", self.z0, self.sigma_z),
            normal("sigma_ux", 0.0, self.sigma_ux),
            normal("sigma_uy", 0.0, self.sigma_uy),
            normal("sigma_uz", self.uz0, self.sigma_uz),
        ];

        // All six coordinates of one particle, then the next particle, ..
        let n = self.n_particles;
        let mut columns: [Vec<f64>; 6] = std::array::from_fn(|_| Vec::with_capacity(n));
        let mut rng = StdRng::seed_from_u64(self.seed);
        for _ in 0..n {
            for (distribution, column) in distributions.iter().zip(&mut columns) {
                column.push(distribution.sample(&mut rng));
            }
        }

        let [x, y, z, ux, uy, uz] = columns;
        ParticleSet::new(ParticleData {
            x,
            y,
            z,
            ux,
            uy,
            uz,
            weights: vec![self.weight; n],
        })
    }
}

/// The normal distribution `N(mean, sigma²)` for the parameter `name`.
///
/// `rand_distr` rejects a non-finite `sigma` but accepts a negative one (it
/// samples the mirror image), so the sign is checked here: a negative rms
/// width is a mistake in the parameters.
fn normal(name: &str, mean: f64, sigma: f64) -> Normal<f64> {
    match Normal::new(mean, sigma) {
        Ok(distribution) if sigma >= 0.0 => distribution,
        _ => panic!("GaussianBeam::{name} must be finite and non-negative, got {sigma}"),
    }
}

