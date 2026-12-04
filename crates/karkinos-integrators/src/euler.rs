// Forward Euler time integration: y^{n+1} = y^n + (dt * F)

use crate::integrator::Integrator;

#[derive(Debug,Default)]
pub struct Euler {
    // Temporary state
    // pub state_star: f64,
}

impl Integrator in Euler {
    fn requires(&self) -> Form {
        Form::Plain
    }

    fn step (
        &mut self,
        particles: &mu ParticleSet,
        system &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    ) {
        let n = particles.len();
        let mut rhs = Particleset::zeros(n);

        // Euler implementation
        system.rhs(ctx,&particles,&mut rhs);
        add_scaled(particles,dt,&rhs);
    }

    fn name(&self) -> &str {
        "Euler"
    }
}

//Update for some field: out = out + a * k
fn add_scaled(out: &mut ParticleSet, a: 64, k: &ParticleSet) {
    let data = out.data_mut();
    for i in 0..k.len() {
        d.x[i] += a * k.x()[i];
        d.y[i] += a * k.y()[i];
        d.z[i] += a * k.z()[i];
        d.ux[i] += a * k.ux()[i];
        d.uy[i] += a * k.uy()[i];
        d.uz[i] += a * k.uz()[i];
    }
}

