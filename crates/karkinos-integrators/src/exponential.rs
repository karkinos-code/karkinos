use karkinos_core::context::StepContext;
use karkinos_core::ensemble::ParticleSet;
/// Exponential integrator.
use karkinos_core::integrator::Integrator;
use karkinos_core::system::{DynamicalSystem, Form};

#[derive(Debug)]
/// Struct for exponential integrator
pub struct Exponential {
    nonlinear_out: ParticleSet,
}

impl Exponential {
    /// Create an exponential integrator for particles
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self {
            nonlinear_out: ParticleSet::zeros(n),
        }
    }
}

impl Integrator for Exponential {
    fn name(&self) -> &'static str {
        "exponential"
    }
    fn requires(&self) -> Form {
        Form::Split
    }
    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    ) {
        let split = system
            .as_split()
            .expect("The exponential integrator uses a SplitForm");

        // scale the linear matrix by dt
        let l = split.linear(ctx);
        let mut ldt = [[0.0; 6]; 6];
        for row in 0..6 {
            for col in 0..6 {
                ldt[row][col] = dt * l[row][col];
            }
        }

        // Evaluate N(y_n)
        split.nonlinear(ctx, particles, &mut self.nonlinear_out);

        // Initialize exp(Ldt) and phi1(Ldt)
        let mut exp_ldt = [[0.0; 6]; 6];
        let mut phi1_ldt = [[0.0; 6]; 6];
        let mut ldt_pow_over_kfac = [[0.0; 6]; 6];

        // initialize exp(Ldt) = I, phi1(Ldt) = I and (Ldt)^k/k! = I for k = 0
        for i in 0..6 {
            exp_ldt[i][i] = 1.0;
            phi1_ldt[i][i] = 1.0;
            ldt_pow_over_kfac[i][i] = 1.0;
        }

        // Calculate the Taylor series for k >=1
        for k in 1..=12 {
            // product[i][j] = sum_k Ldt_pow_over_kfac[i][k]*Ldt[k][j]
            let mut product = [[0.0; 6]; 6];
            for i in 0..6 {
                for j in 0..6 {
                    for m in 0..6 {
                        product[i][j] += ldt_pow_over_kfac[i][m] * ldt[m][j];
                    }
                }
            }
            for i in 0..6 {
                for j in 0..6 {
                    ldt_pow_over_kfac[i][j] = product[i][j] / f64::from(k);
                    exp_ldt[i][j] += ldt_pow_over_kfac[i][j];
                    phi1_ldt[i][j] += ldt_pow_over_kfac[i][j] / f64::from(k + 1);
                }
            }
        }

        // Update the particles: y_{n+1}
        // Collect N(y_n)
        let non_lin = self.nonlinear_out.data_mut();
        // Collect particles information at t_n
        let data = particles.data_mut();

        for i in 0..data.x.len() {
            // Definition y_n and N_yn
            let y_n = [
                data.x[i], data.y[i], data.z[i], data.ux[i], data.uy[i], data.uz[i],
            ];
            let n_yn = [
                non_lin.x[i],
                non_lin.y[i],
                non_lin.z[i],
                non_lin.ux[i],
                non_lin.uy[i],
                non_lin.uz[i],
            ];

            // Define a new mutable for y_{n+1}
            let mut y_nplus1 = [0.0; 6];
            for row in 0..6 {
                for col in 0..6 {
                    y_nplus1[row] +=
                        exp_ldt[row][col] * y_n[col] + dt * phi1_ldt[row][col] * n_yn[col];
                }
            }

            data.x[i] = y_nplus1[0];
            data.y[i] = y_nplus1[1];
            data.z[i] = y_nplus1[2];
            data.ux[i] = y_nplus1[3];
            data.uy[i] = y_nplus1[4];
            data.uz[i] = y_nplus1[5];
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
    use karkinos_core::medium::{FieldBuffer, Medium};
    use karkinos_core::system::SplitForm;

    /// Function to set all fields in `FieldBuffer` to equal zero. Consider making this (along with
    /// application to `ParticleSet`) a trait.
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
    impl SplitForm for Oscillator {
        /// Set up harmonic oscillator problem: dx/dt = ux, dux/dt = -x, all else = 0.
        fn linear(&self, _ctx: StepContext<'_>) -> [[f64; 6]; 6] {
            let mut l = [[0.0; 6]; 6];
            l[0][3] = 1.0;
            l[3][0] = -1.0;
            l
        }

        fn nonlinear(
            &mut self,
            _ctx: StepContext<'_>,
            _state: &ParticleSet,
            out: &mut ParticleSet,
        ) {
            set_all_particle_set_fields_zero(out);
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

        fn as_split(&mut self) -> Option<&mut dyn SplitForm> {
            Some(self)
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

    #[test]
    fn exact_for_linear_system() {
        let steps: [u32; 5] = [20, 40, 80, 160, 320];
        let mut dts = Vec::new();
        let mut errors = Vec::new();

        // Header for printout
        println!("{:>6} {:>12} {:>14}", "steps", "dt", "error");
        for n in steps {
            let dt = 1.0 / f64::from(n); // Calculate dt used for run
            let mut exp = Exponential::new(3);
            let err = run(&mut exp, n); // Run with n steps for error
            dts.push(dt);
            errors.push(err);
            println!("{n:>6} {dt:>12.4e} {err:>14.6e}");
        }

        //let order = least_squares_slope(&dts, &errors);
        //println!("Observed order of accuracy = {order:.4}");

        //let dt1 = 0.1;
        //let dt2 = 0.05; // Halve prior dt
        //let dt3 = 0.025; // Halve prior dt
        //let mut exp = Exponential::new(3);
        //let err1 = run(&mut exp, dt1);
        //let err2 = run(&mut exp, dt2);
        //let err3 = run(&mut exp, dt3);

        // Compute slope value from runs using least squares
        //let errors = vec![err1, err2, err3];
        //println!("{err1}");
        //println!("dts = {:?}\nerrors = {:?}", dts, errors);
        for e in &errors {
            assert!(*e < 1e-10, "Error too large: e = {e}");
        }
    }
}
