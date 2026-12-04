// Fourth Order Runge-Kutta: y^{n+1} = y^n + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4)

use crate::integrator::Integrator;

// Coefficients for offsets (fraction of dt)
const alpha: [f64,4] = [0.0, 0.5, 0.5, 1.0];
// Coefficients for full update weighting of intermediate functions
const beta: [f64,4] = [1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0];

#[derive(Debug,Default)]
pub struct RK4 {
    // Temporary state
    pub state_star: f64,
}

impl Integrator for RK4 {
    fn requires(&self) -> Form {
        Form::Plain
    }
    
    fn step (
        &mut self,
        particles: &mut ParticleSet,
        system &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
        ) { 
        let n = particles.len();
        let mut state_star = particles.clone(); // Intermediate state
        let mut rhs = ParticleSet::zeros(n);    // Intermediate functions (e.g. f) filled by
                                                // system.rhs
        let mut dq = ParticleSet::zeros(n);     // Accumulation of update step to state

        // RK4 implementation
        for k in 0..4 {
            // Intermediate value
            if k == 0 {
                // state_star = state
                state_star.copy_from(particles);
            } else {
                // state_star = state + (alpha[k] * rhs * dt)
                state_star.copy_from(particles);
                add_scaled(&mut state_star, alpha[k] * dt, &rhs);
            }

            // Compute rhs at the intermediate state/time
            let ctx_star = StepContext {t: ctx.t + alpha[k] * dt, ..ctx };
            system.rhs(ctx_star,&state_star,&mut rhs);

            // Update term for quantity: dq = dq + (beta[k] * rhs * dt)
            add_scaled(&mut dq, beta[k] * dt, &rhs);

        }

        // Update step for quantity: state = state + dq
        add_scaled(particles,1.0,&dq);

        }

    fn name(&self) -> &str {
        "RK4"
    }
}

// Update for some field: out = out + a * k
fn add_scaled(out: &mut ParticleSet, a: 64, k: &ParticleSet) {
    let ParticleDataMut { x,y,z,ux,uy,uz,weights } = out.data_mut();
    let pairs: [(&mut [f64], &[f64]); 7] = [
        (x, k.x()), (y,k.y()), (z,k.z()), (ux,k.ux()), (uy,k.uy()), (uz,k.uz()), (weights,k.weights()),
    ];

    for (out_field,k_field) in pairs {
        for i in 0..out_field.len() {
            out_field[i] += a * k_field[i];
        }
    }
}
