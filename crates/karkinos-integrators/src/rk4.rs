//! Fourth Order Runge-Kutta: y^{n+1} = y^n + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4)

use karkinos_core::integrator::Integrator;
use karkinos_core::system::{ Form, DynamicalSystem };
use karkinos_core::ensemble::{ ParticleSet, ParticleDataMut };
use karkinos_core::context::StepContext;

/// Coefficients for use in RK4. These are lists of four constant float64 values that are used for
/// fractional time stepping (alpha) or for the full time stepping update given fractional
/// intermediate functions (beta).
// Coefficients for offsets (fraction of dt)
const ALPHA: [f64; 4] = [0.0, 0.5, 0.5, 1.0];
// Coefficients for full update weighting of intermediate functions
const BETA: [f64; 4] = [1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0];

/// Defines RK4 object. This is a public object.
#[derive(Debug, Default)]
#[allow(missing_docs)]
pub struct RK4 {
    /// Initialize a new temporary/intermediate state as float64 value
    pub state_star: f64,
}

/// Integrator implementation of RK4.
impl Integrator for RK4 {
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
        let mut state_star = particles.clone(); // Intermediate state
        let mut rhs = ParticleSet::zeros(n); // Intermediate functions (e.g. f) filled by
        // system.rhs
        let mut dq = ParticleSet::zeros(n); // Accumulation of update step to state

        // RK4 implementation
        for k in 0..4 {
            // Intermediate value
            if k == 0 {
                // state_star = state
                state_star.copy_from(particles);
            } else {
                // state_star = state + (alpha[k] * rhs * dt)
                state_star.copy_from(particles);
                add_scaled(&mut state_star, ALPHA[k] * dt, &rhs);
            }

            // Compute rhs at the intermediate state/time
            let ctx_star = StepContext {
                t: ctx.t + ALPHA[k] * dt,
                ..ctx
            };
            system.rhs(ctx_star, &state_star, &mut rhs);

            // Update term for quantity: dq = dq + (beta[k] * rhs * dt)
            add_scaled(&mut dq, BETA[k] * dt, &rhs);
        }

        // Update step for quantity: state = state + dq
        add_scaled(particles, 1.0, &dq);
    }

    fn name(&self) -> &'static str {
        "RK4"
    }
}

// Update for some field: out = out + a * k
fn add_scaled(out: &mut ParticleSet, a: f64, k: &ParticleSet) {
    let ParticleDataMut {
        x,
        y,
        z,
        ux,
        uy,
        uz,
        ..
    } = out.data_mut();
    let pairs: [(&mut [f64], &[f64]); 6] = [
        (x, k.x()),
        (y, k.y()),
        (z, k.z()),
        (ux, k.ux()),
        (uy, k.uy()),
        (uz, k.uz()),
    ];

    for (out_field, k_field) in pairs {
        for i in 0..out_field.len() {
            out_field[i] += a * k_field[i];
        }
    }
}
