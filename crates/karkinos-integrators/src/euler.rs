//! Forward Euler time integration: y^{n+1} = y^n + (dt * F)

use karkinos_core::context::StepContext;
use karkinos_core::ensemble::ParticleSet;
use karkinos_core::integrator::Integrator;
use karkinos_core::system::{DynamicalSystem, Form};

/// Integrator implemention of Forward Euler.
#[derive(Debug, Default)]
#[allow(missing_docs)]
pub struct Euler;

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

// Update for some field: out = out + a * k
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
    /// Exact solution to system:
    /// `x(t) = x0 * cos(t) + u_0 * sin(t)`; `u(t) = -x_0 * sin(t) + u_0 * cos(t)`
    #[derive(Debug)]
    struct Oscillator;
    impl DynamicalSystem for Oscillator {
        /// Set up harmonic oscillator problem: dx/dt = ux, dux/dt = -x, all else = 0.
        #[expect(clippy::needless_range_loop)]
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
    fn run(integrator: &mut dyn Integrator, dt: f64) -> f64 {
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
        let n_timesteps = (1.0 / dt).round() as usize; // Unsigned integer
        let t_final = n_timesteps as f64 * dt; // Final time
        let mut sum_err = 0.0; // Sum of squared errors (L2 error)

        // Time-stepping loop of integration scheme
        for n in 0..n_timesteps {
            let ctx = StepContext {
                t: n as f64 * dt,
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
    fn first_order_accuracy() {
        let expected_order = 1.0;
        let tol = 0.1;

        let dt1 = 0.1;
        let dt2 = 0.05; // Halve prior dt
        let dt3 = 0.025; // Halve prior dt
        let err1 = run(&mut Euler, dt1);
        let err2 = run(&mut Euler, dt2);
        let err3 = run(&mut Euler, dt3);

        // Compute slope value from runs using least squares
        let dts = vec![dt1, dt2, dt3];
        let errors = vec![err1, err2, err3];
        let order = least_squares_slope(&dts, &errors);
        // println!("{err1}");
        assert!(
            (order - expected_order).abs() < tol,
            "Observed order of accuracy = {order}"
        );
    }
}
