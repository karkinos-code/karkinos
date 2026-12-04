// Fourth Order Runge-Kutta: y^{n+1} = y^n + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4)

use crate::integrator::Integrators;

pub struct RK4 {
    // Temporary state
    pub state_star: f64,
    
    //let rhs = 0; //TODO: this exists already in dynamicalsystem
}

impl Integrator for RK4 {
    // Coefficients for intermediate step updates
    pub const alpha: &'static [f64] = &[0,1/2,1/2,1];
    // Coefficients for full update with intermediate functions
    pub const beta: &'static [f64] = &[1/6,1/3,1/3,1/6];
    pub dq: f64 = 0; 


    fn requires(&self) -> Form {
        Form::Plain
    };
    
    fn step (
        &mut self,
        particles: &mut ParticleSet,
        system &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
        ) {
        let rhs = system.rhs(ctx: StepContext<'_>, state &ParticleSet, out: &mut ParticleSet);
        let mut state = particles.data_mut();

        // RK4 implementation
        for n in 0..t_end {
            dq = 0
            for k in 0..4 {
                // Intermediate value
                if k == 0 {
                    state_star = state
                } else {
                    state_star = state + (alpha[k] * rhs * dt)
                }

                // Update term for quantity
                dq = dq + (beta[k] * rhs * dt)
            }

            // Update step for quantity
            state = state + dq
        }
        
            return state;
    }

    fn name(&self) -> &str {
        "RK4"
    }
}
