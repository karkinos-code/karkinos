use karkinos_core::context::StepContext;
use karkinos_core::ensemble::ParticleSet;
/// Boris particle pusher.
use karkinos_core::integrator::Integrator;
use karkinos_core::medium::FieldBuffer;
use karkinos_core::system::{DynamicalSystem, Form};

#[derive(Debug)]
/// Struct definition for boris particle pusher for charged particles in E and B fields.  
pub struct Boris {
    fields: FieldBuffer,
}

impl Boris {
    /// Create a Boris particle integrator for n particles.
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self {
            fields: FieldBuffer::zeros(n),
        }
    }
}

impl Integrator for Boris {
    fn name(&self) -> &'static str {
        "boris"
    }
    fn requires(&self) -> Form {
        Form::Lorentz
    }
    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    ) {
        let q_over_m = system
            .as_lorentz()
            .expect("The boris integrator needs a lorentz-form system.")
            .charge_to_mass();

        // Drift half a step (step 1)
        {
            let data = particles.data_mut();
            for i in 0..data.x.len() {
                let gamma = (1.0
                    + data.ux[i] * data.ux[i]
                    + data.uy[i] * data.uy[i]
                    + data.uz[i] * data.uz[i])
                    .sqrt();

                data.x[i] += data.ux[i] * (dt / 2.0) / gamma;
                data.y[i] += data.uy[i] * (dt / 2.0) / gamma;
                data.z[i] += data.uz[i] * (dt / 2.0) / gamma;
            }
        }

        // Get E and B at x^1/2 and t + dt/2.0 (step 2)
        ctx.medium.fields(
            ctx.t + dt / 2.0,
            particles.x(),
            particles.y(),
            particles.z(),
            &mut self.fields,
        );

        {
            let data = particles.data_mut();

            for i in 0..data.x.len() {
                // Field properties (electrical, magnetic)
                let ex = self.fields.ex[i];
                let ey = self.fields.ey[i];
                let ez = self.fields.ez[i];
                let bx = self.fields.bx[i];
                let by = self.fields.by[i];
                let bz = self.fields.bz[i];

                // Half electric kick (step 3)
                let u_minus_x = data.ux[i] + q_over_m * ex * (dt / 2.0);
                let u_minus_y = data.uy[i] + q_over_m * ey * (dt / 2.0);
                let u_minus_z = data.uz[i] + q_over_m * ez * (dt / 2.0);

                // Magnetic rotation (step 4)
                let gamma_minus =
                    (1.0 + u_minus_x * u_minus_x + u_minus_y * u_minus_y + u_minus_z * u_minus_z)
                        .sqrt();
                let t_minus_x = q_over_m * (dt / 2.0) * bx / gamma_minus;
                let t_minus_y = q_over_m * (dt / 2.0) * by / gamma_minus;
                let t_minus_z = q_over_m * (dt / 2.0) * bz / gamma_minus;
                let t_square =
                    t_minus_x * t_minus_x + t_minus_y * t_minus_y + t_minus_z * t_minus_z;
                let s_x = 2.0 * t_minus_x / (1.0 + t_square);
                let s_y = 2.0 * t_minus_y / (1.0 + t_square);
                let s_z = 2.0 * t_minus_z / (1.0 + t_square);
                let u_prime_x = u_minus_x + (u_minus_y * t_minus_z - u_minus_z * t_minus_y);
                let u_prime_y = u_minus_y + (u_minus_z * t_minus_x - u_minus_x * t_minus_z);
                let u_prime_z = u_minus_z + (u_minus_x * t_minus_y - u_minus_y * t_minus_x);
                let u_plus_x = u_minus_x + (u_prime_y * s_z - u_prime_z * s_y);
                let u_plus_y = u_minus_y + (u_prime_z * s_x - u_prime_x * s_z);
                let u_plus_z = u_minus_z + (u_prime_x * s_y - u_prime_y * s_x);

                // Second half electric kick (step 5)
                data.ux[i] = u_plus_x + q_over_m * ex * (dt / 2.0);
                data.uy[i] = u_plus_y + q_over_m * ey * (dt / 2.0);
                data.uz[i] = u_plus_z + q_over_m * ez * (dt / 2.0);

                // Second half drift (step 6)
                let gamma_next = (1.0
                    + data.ux[i] * data.ux[i]
                    + data.uy[i] * data.uy[i]
                    + data.uz[i] * data.uz[i])
                    .sqrt();
                data.x[i] += data.ux[i] * (dt / 2.0) / gamma_next;
                data.y[i] += data.uy[i] * (dt / 2.0) / gamma_next;
                data.z[i] += data.uz[i] * (dt / 2.0) / gamma_next;
            }
        }
    }
}

/// Unit test: convergence test to ensure order of accuracy.
#[cfg(test)] // Compile only when running: cargo test -p karkinos-integrators
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    non_snake_case
)]
mod tests {
    use super::*; // Carries in everything from the file above
    use karkinos_core::ensemble::{ParticleData, ParticleDataMut};
    use karkinos_core::medium::Medium;
    use karkinos_core::system::LorentzForm;

    /// Uniform magnetic field
    #[derive(Debug)]
    /// Medium with an electric field
    struct OscillatorMedium;
    impl Medium for OscillatorMedium {
        fn fields(&self, _t: f64, x: &[f64], _y: &[f64], _z: &[f64], out: &mut FieldBuffer) {
            set_all_field_buffer_fields_zero(out);
            for i in 0..x.len() {
                out.ex[i] = -x[i];
            }
        }
    }
    fn set_all_field_buffer_fields_zero(out: &mut FieldBuffer) {
        //out.ex.fill(0.0); out.ey.fill(0.0); out.ez.fill(0.0);
        //out.bx.fill(0.0); out.by.fill(0.0); out.bz.fill(0.0);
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

    /// Oscillator system (known analytical solution): dx/dt = ux, dux/dt = -x, all others = 0
    // Exact solution to system:
    // x(t) = x0 * cos(t) + u_0 * sin(t); u(t) = -x_0 * sin(t) + u_0 * cos(t)
    #[derive(Debug)]
    struct Oscillator;

    impl LorentzForm for Oscillator {
        fn charge_to_mass(&self) -> f64 {
            1.0
        }
    }
    impl DynamicalSystem for Oscillator {
        /// Set up harmonic oscillator problem: dx/dt = ux, dux/dt = -x, all else = 0.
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

        fn as_lorentz(&self) -> Option<&dyn LorentzForm> {
            Some(self)
        }
    }

    /// Function to run time integration with simple oscillator system
    fn run(integrator: &mut dyn Integrator, n_timesteps: u32) -> f64 {
        // Define fields with the simplest exact solution by defining x0 = 1, ux0 = 0
        // Using 3 particles for some physical spread
        let x0 = vec![1.0e-3, 0.0, 5.0e-4];
        let ux0 = vec![0.0, 1.0e-3, -3.0e-4];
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
        let medium = OscillatorMedium;
        let mut system = Oscillator;
        let t_final = 1.0;
        let dt = t_final / f64::from(n_timesteps);
        //let n_timesteps = (1.0 / dt).round() as usize; // Unsigned integer
        //let t_final = n_timesteps as f64 * dt; // Final time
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
    fn second_order_accuracy() {
        let expected_order = 2.0;
        let tol = 0.1;

        let steps: [u32; 5] = [20, 40, 80, 160, 320];
        let mut dts = Vec::new();
        let mut errors = Vec::new();

        // Header for printout
        println!("{:>6} {:>12} {:>14}", "steps", "dt", "error");
        for n in steps {
            let dt = 1.0 / f64::from(n); // Calculate dt used for run
            let mut boris = Boris::new(3);
            let err = run(&mut boris, n); // Run with n steps for error
            dts.push(dt);
            errors.push(err);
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
