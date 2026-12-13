//! Fourth Order Runge-Kutta: y^{n+1} = y^n + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4)
// Parallelization
//use rayon::prelude::*;

use karkinos_core::context::StepContext;
use karkinos_core::ensemble::{ParticleDataMut, ParticleSet};
use karkinos_core::integrator::Integrator;
use karkinos_core::system::{DynamicalSystem, Form};

/// Coefficients for use in RK4. These are lists of four constant float64 values that are used for
/// fractional time stepping (alpha) or for the full time stepping update given fractional
/// intermediate functions (beta).
// Coefficients for offsets (fraction of dt)
const ALPHA: [f64; 4] = [0.0, 0.5, 0.5, 1.0];
// Coefficients for full update weighting of intermediate functions
const BETA: [f64; 4] = [1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0];

// Parallelization threshold; if beyond this point, then keep serial
//const PAR_THRESHOLD: usize = 100_000;

/// Defines RK4 object. This is a public object.
#[derive(Debug)]
#[allow(missing_docs)]
pub struct RK4 {
    /// Initialize a new temporary/intermediate state as float64 value
    pub state_star: ParticleSet,
    pub rhs: ParticleSet,
    pub dq: ParticleSet,
}

impl RK4 {
    /// Create RK4 integrator intermediate state
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self {
            state_star: ParticleSet::zeros(n),
            rhs: ParticleSet::zeros(n),
            dq: ParticleSet::zeros(n),
        }
    }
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
        //let mut state_star = particles.clone(); // Intermediate state
        //let mut rhs = ParticleSet::zeros(n); // Intermediate functions (e.g. f) filled by
       // system.rhs
        //let mut dq = ParticleSet::zeros(n); // Accumulation of update step to state

        // Reuse buffers in new();
        if self.rhs.len() != n {
            *self = RK4::new(n);
        }

        // One copy per step
        self.state_star.copy_from(particles);

        // Build `StepContext` at t + alpha[k] * dt
        let ctx_at = |k: usize| StepContext { t: ctx.t + ALPHA[k] * dt, ..ctx };

        // Stage 1: state_star = particles
        system.rhs(ctx_at(0), particles, &mut self.rhs);
        // Reset accumulation
        for f in fields_mut(&mut self.dq) {
            f.fill(0.0);
        }

        // RK4 implementation, stages 1-4
        for k in 0..4 {
            //state_star.copy_from(particles);
            //add_scaled(&mut state_star, ALPHA[k] * dt, &rhs);

            // Compute rhs at the intermediate state/time
            //let ctx_star = StepContext {
            //    t: ctx.t + ALPHA[k] * dt,
            //    ..ctx
            //};
            //system.rhs(ctx_star, &state_star, &mut rhs);

            // Update term for quantity: dq = dq + (beta[k] * rhs * dt)
            //add_scaled(&mut dq, BETA[k] * dt, &rhs);
       
            // Stage 2-4: state_star = state + (alpha[k] * dt)
            if k > 0 {
                intermediate_add_scaled(&mut self.state_star, particles, ALPHA[k] * dt, &self.rhs);
            }

            let ctx_star = StepContext { t: ctx.t + ALPHA[k] * dt, ..ctx };
            system.rhs(ctx_star, &self.state_star, &mut self.rhs);

            // Update term for quantity: dq = dq + beta[k] * dt * rhs
            add_scaled(&mut self.dq, BETA[k] * dt, &self.rhs);
        }

        // Update step for quantity: state = state + dq
        add_scaled(particles, 1.0, &self.dq);
    }

    fn name(&self) -> &'static str {
        "RK4"
    }
}

// Set fields
fn fields(p: &ParticleSet) -> [&[f64]; 6] {
    [p.x(), p.y(), p.z(), p.ux(), p.uy(), p.uz()]
}

fn fields_mut(p: &mut ParticleSet) -> [&mut [f64]; 6] {
    let ParticleDataMut { x, y, z, ux, uy, uz, .. } = p.data_mut();
    [x, y, z, ux, uy, uz]
}

// Intermediate update for field: out = y + a * k
fn intermediate_add_scaled(out: &mut ParticleSet, y: &ParticleSet, a: f64, k: &ParticleSet) {
    for ((o_f, y_f), k_f) in fields_mut(out).into_iter().zip(fields(y)).zip(fields(k)) {
        for ((o, yv), kv) in o_f.iter_mut().zip(y_f).zip(k_f) {
            *o = yv + a * kv;
        }
    }
    //let out_f = fields_mut(out);
    //let y_f = fields(y);
    //let k_f = fields(k);
    //for f in 0..6 {
    //    for i in 0..out_f[f].len() {
    //        out_f[f][i] = y_f[f][i] + a * k_f[f][i];
    //    }
    //}

}

// Update for field: out = out + a * k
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
   
    //for (out_field, k_field) in pairs {
    //    for i in 0..out_field.len() {
    //        out_field[i] += a * k_field[i];
    //    }
    //}

    // Addition of serialization improvement ==================
    // Tell compiler every fed in array has the same length
    for (out_field,k_field) in pairs {
        for (o, k) in out_field.iter_mut().zip(k_field.iter()) {
            *o += a * k;
        }
    }

    //for (out_field, k_field) in pairs {
    //    out_field.par_iter_mut().zip(k_field.par_iter()).for_each(|(o, k)| *o += a * k);
        //for i in 0..out_field.len() {
        //    out_field[i] += a * k_field[i];
        //}
    //}
}

/// Unit test: convergence test to ensure order of accuracy.
#[cfg(test)] // Compile only when running: cargo test -p karkinos-integrators
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
mod tests {
    use super::*; // Carries in everything from the file above
    use karkinos_core::ensemble::{ParticleData, ParticleDataMut};
    use karkinos_core::medium::{FieldBuffer, Medium};

    /// Function to set all fields in `FieldBuffer` to equal zero. Consider making this (along with
    /// application to `ParticleSet`) a trait.
    fn set_all_field_buffer_fields_zero(out: &mut FieldBuffer) {
        // out.ex.fill(0.0); out.ey.fill(0.0); out.ez.fill(0.0);
        // out.bx.fill(0.0); out.by.fill(0.0); out.bz.fill(0.0);
        for f in [
            &mut out.ex,
            &mut out.ey,
            &mut out.ez,
            &mut out.bx,
            &mut out.by,
            &mut out.bz,
        ] {
            f.fill(0.0);
        }
    }
    /// Function to set all fields in `ParticleSet` to equal zero. Consider making this (along with
    /// application to `FieldBuffer`) a trait.
    fn set_all_particle_set_fields_zero(out: &mut ParticleSet) {
        let ParticleDataMut {
            x,
            y,
            z,
            ux,
            uy,
            uz,
            weights,
        } = out.data_mut();
        for f in [x, y, z, ux, uy, uz, weights] {
            f.fill(0.0);
        }
    }

    /// Define a dummy medium (No medium/vacuum for oscillator test).
    #[derive(Debug)]
    struct NullMedium;
    impl Medium for NullMedium {
        fn fields(&self, _t: f64, _x: &[f64], _y: &[f64], _z: &[f64], out: &mut FieldBuffer) {
            // FieldBuffer has six fields (ex,ey,ez,bx,by,bz)
            set_all_field_buffer_fields_zero(out);
        }
    }

    /// Oscillator system (known analytical solution): dx/dt = ux, dux/dt = -x, all others = 0
    // Exact solution to system:
    // x(t) = x0 * cos(t) + u_0 * sin(t); u(t) = -x_0 * sin(t) + u_0 * cos(t)
    #[derive(Debug)]
    struct Oscillator;
    impl DynamicalSystem for Oscillator {
        /// Set up harmonic oscillator problem: dx/dt = ux, dux/dt = -x, all else = 0.
        #[allow(clippy::needless_range_loop)]
        fn rhs(&mut self, _ctx: StepContext<'_>, state: &ParticleSet, out: &mut ParticleSet) {
            let x = state.x();
            let ux = state.ux();

            // Zero-out particle data.
            set_all_particle_set_fields_zero(out);
            let data = out.data_mut();

            // Set dx/dt = ux, dux/dt = -x.
            data.x.copy_from_slice(ux);
            for i in 0..state.len() {
                data.ux[i] = -x[i];
            }
        }
    }

    /// Function to run time integration with simple oscillator system
    fn run(integrator: &mut dyn Integrator, n_timesteps: u32) -> f64 {
        // Define fields with the simplest exact solution by defining x0 = 1, ux0 = 0
        // Using 3 particles for some physical spread
        let x0 = vec![1.0, 0.0, 0.5];
        let ux0 = vec![0.0, 1.0, -0.3];
        let mut particles = ParticleSet::new(ParticleData {
            x: x0.clone(),
            y: vec![0.0; 3],
            z: vec![0.0; 3],
            ux: ux0.clone(),
            uy: vec![0.0; 3],
            uz: vec![0.0; 3],
            weights: vec![1.0; 3],
        })
        .unwrap(); // Panic if this returns an error
        let medium = NullMedium;
        let mut system = Oscillator;
        let t_final = 1.0;
        let dt = t_final / f64::from(n_timesteps);
        //let n_timesteps = (1.0 / dt).round() as usize; // Unsigned integer
        //let t_final = n_timesteps as f64 * dt;  // Final time
        let mut sum_err = 0.0; // Sum of squared errors (L2 error)

        // Time-stepping loop of integration scheme
        for n in 0..n_timesteps {
            let ctx = StepContext {
                //t: n as f64 * dt,
                t: f64::from(n) * dt,
                medium: &medium,
            };
            integrator.step(&mut particles, &mut system, ctx, dt);
        }

        // Compare the values of x and ux to exact solution by looping over all particles and
        // computing L2 error with difference to exact solution and storing
        for i in 0..particles.len() {
            let x_exact = x0[i] * t_final.cos() + ux0[i] * t_final.sin();
            let ux_exact = -x0[i] * t_final.sin() + ux0[i] * t_final.cos();

            sum_err +=
                (particles.x()[i] - x_exact).powi(2) + (particles.ux()[i] - ux_exact).powi(2);
        }

        // Squareroot sum and return
        sum_err.sqrt()
    }

    // Allow casting of nt (number of temporal resolutions)
    // nt << 2^53, so cast is exact
    #[allow(clippy::cast_precision_loss)]
    fn least_squares_slope(dts: &[f64], errors: &[f64]) -> f64 {
        let nt = dts.len();
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        // Logarithmic values of dt and error: X = ln(dt), Y = ln(error)
        for i in 0..nt {
            xs.push(dts[i].ln());
            ys.push(errors[i].ln());
        }
        // Means: X_tilde, Y_tilde
        let mut x_mean = 0.0;
        let mut y_mean = 0.0;
        for i in 0..nt {
            x_mean += xs[i];
            y_mean += ys[i];
        }
        x_mean /= nt as f64;
        y_mean /= nt as f64;
        // Least squares numerator sum, denominator sum
        let mut num = 0.0;
        let mut den = 0.0;
        for i in 0..nt {
            let dx = xs[i] - x_mean;
            let dy = ys[i] - y_mean;
            num += dx * dy;
            den += dx * dx;
        }
        // Return slope from least square
        num / den
    }

    #[test]
    fn fourth_order_accuracy() {
        let expected_order = 4.0;
        let tol = 0.1;

        let steps: [u32; 5] = [20, 40, 80, 160, 320];
        let mut dts = Vec::new();
        let mut errors = Vec::new();

        // Header for printout
        println!("{:>6} {:>12} {:>14}", "steps", "dt", "error");
        // Compute slope value from runs using least squares
        for n in steps {
            let dt = 1.0 / f64::from(n);
            let err = run(&mut RK4::new(3), n);
            dts.push(dt); // Calculate dt used for run
            errors.push(err); // Run with n steps
            println!("{n:>6} {dt:>12.4e} {err:>14.6e}");
        }

        let order = least_squares_slope(&dts, &errors);
        println!("Observed order of accuracy = {order:.4}");

        assert!(
            (order - expected_order).abs() < tol,
            "Observed order of accuracy = {order:.4}"
        );
    }
}
