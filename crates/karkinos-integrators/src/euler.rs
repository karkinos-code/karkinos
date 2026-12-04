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
        let mut state_star = particles.clone();
        let mut rhs = Particleset::zeros(n);
        let mut dq = ParticleSet::zeros(n);

        // Euler implementation
        // Compute rhs
        let ctx_star = StepContext {t: ctx.t + dt, ..ctx };
        system.rhs(ctx_star,&state_star,&mut rhs);

        // Update term for quantity: dq = dq + (rhs * dt)
        add_scaled(&mut dq, dt, &rhs);

        // Update step for quantity: state = state + dq
        add_scaled(particles,1.0,&dq);
    }

    fn name(&self) -> &str {
        "Euler"
    }
}

//Update for some field: out = out + a * k
fn add_scaled(out: &mut ParticleSet, a: 64, k: &ParticleSet) {
    let ParticleDataMut { x,y,z,ux,uy,uz,weights } = out.data_mut();
    let pairs: [(&mut [f64], &[f64]); 7] = [
        (x,k.x()), (y,k.y()), (z,k.z()), (ux,k.ux()), (uy,k.uy()), (uz,k.uz()), (weights,k.weights()),
    ];

    for (out_field,k_field) in pairs {
        for i in 0..out_field.len() {
            out_field[i] += a * k_field[i];
        }
    }
}

