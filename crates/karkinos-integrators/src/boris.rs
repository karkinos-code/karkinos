use crate::Integrators::Integrator;
use crate::medium::FieldBuffer;

pub struct Boris{
    fields:FieldBuffer,
}

impl Boris{
    pub fn new(n: usize) -> Self{
        Self{
            fields: FieldBuffer::zeros(n),
        }
    }
}

impl Integrator for Boris{
    fn(&self) -> &'static str{
        "boris"
    }
    fn requires(&self) -> Form{
        Form::Lorentz
    }
    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn Dynamical System,
        ctx: StepContext<'_>,
        dt: f64,
    ){
        let q_over_m = system.as_lorentz().charge_to_mass();

        /// Drift half a step (step 1)
        {
            let mut data = particles.data_mut();
            for i in 0..data.x.len(){
                let gamma = (1.0 + data.ux[i]*data.ux[i] + data.uy[i]*data.uy[i] + data.uz[i]*data.uz[i]).sqrt()
                
                data.x[i] += data.ux[i]*(dt/2.0)/gamma;
                data.y[i] += data.uy[i]*(dt/2.0)/gamma;
                data.z[i] += data.uz[i]*(dt/2.0)/gamma;
            }
        }
        
        // Get E and B at x^1/2 and t + dt/2.0 (step 2)
        ctx.medium.fields(ctx.t+dt/2.0, 
            particles.x(), 
            particles.y(), 
            particles.z(), 
            &mut self.fields
        );

        {
            let mut data = particles.data_mut();
            
            for i in 0..data.x.len() {
                /// Field properties (electrical, magnetic)
                let ex = fields.ex[i];
                let ey = fields.ey[i];
                let ez = fields.ez[i];
                let bx = fields.bx[i];
                let by = fields.by[i];
                let bz = fields.bz[i];

                /// Half electric kick (step 3)
                let u_minus_x = data.ux[i] + q_over_m*ex*(dt/2.0);
                let u_minus_y = data.uy[i] + q_over_m*ey*(dt/2.0);
                let u_minus_z = data.uz[i] + q_over_m*ez*(dt/2.0);

                /// Magnetic rotation (step 4)
                let gamma_minus = (1.0 + u_minus_x*u_minus_x + u_minus_y*u_minus_y + u_minus_z*u_minus_z).sqrt();
                let t_minus_x = q_over_m*(dt/2.0)*bx/gamma_minus;
                let t_minus_y = q_over_m*(dt/2.0)*by/gamma_minus;
                let t_minus_z = q_over_m*(dt/2.0)*bz/gamma_minus;
                let t_square = (t_minus_x*t_minus_x + t_minus_y*t_minus_y + t_minus_z*t_minus_z);
                let s_x = 2*t_minus_x/(1.0+t_square);
                let s_y = 2*t_minus_y/(1.0+t_square);
                let s_z = 2*t_minus_z/(1.0+t_square);
                let u_prime_x = u_minus_x + (u_minus_y*t_minus_z-u_minus_z*t_minus_y);
                let u_prime_y = u_minus_y + (u_minus_z*t_minus_x-u_minus_x*t_minus_z);
                let u_prime_z = u_minus_z + (u_minus_x*t_minus_y-u_minus_y*t_minus_x);
                let u_plus_x = u_minus_x + (u_prime_y*s_z-u_prime_z*s_y);
                let u_plus_y = u_minus_y + (u_prime_z*s_x-u_prime_x*s_z);
                let u_plus_z = u_minus_z + (u_prime_x*s_y-u_prime_y*s_x);

                /// Second half electric kick (step 5)
                data.ux[i] = u_plus_x + q_over_m*ex*(dt/2.0);
                data.uy[i] = u_plus_y + q_over_m*ey*(dt/2.0);
                data.uz[i] = u_plus_z + q_over_m*ez*(dt/2.0);

                /// Second half drift (step 6)
                let gamma_next = (1.0 + data.ux[i]*data.ux[i] + data.uy[i]*data.uy[i] + data.uz[i]*data.uz[i]).sqrt();
                data.x[i] = data.ux[i]*(dt/2.0)/gamma_next;
                data.y[i] = data.uy[i]*(dt/2.0)/gamma_next;
                data.z[i] = data.uz[i]*(dt/2.0)/gamma_next;
            }
        }

        
    }
}