//! Forward Euler time integration: y^{n+1} = y^n + (dt * F)

use karkinos_core::integrator::Integrator;
use karkinos_core::system::{ Form, DynamicalSystem };
use karkinos_core::ensemble::ParticleSet;
use karkinos_core::context::StepContext;

/// Integrator implemention of Forward Euler.
#[derive(Debug, Default)]
#[allow(missing_docs)]
pub struct Euler {}

impl Integrator for Euler {
    fn requires(&self) -> Form {
        Form::Plain
    }

    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    ) {
        let n = particles.len();
        let mut rhs = ParticleSet::zeros(n);

        // Euler implementation
        system.rhs(ctx, particles, &mut rhs);
        add_scaled(particles, dt, &rhs);
    }

    fn name(&self) -> &'static str {
        "Euler"
    }
}

//Update for some field: out = out + a * k
fn add_scaled(out: &mut ParticleSet, a: f64, k: &ParticleSet) {
    let data = out.data_mut();
    for i in 0..k.len() {
        data.x[i] += a * k.x()[i];
        data.y[i] += a * k.y()[i];
        data.z[i] += a * k.z()[i];
        data.ux[i] += a * k.ux()[i];
        data.uy[i] += a * k.uy()[i];
        data.uz[i] += a * k.uz()[i];
    }
}
