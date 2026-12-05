use crate::Integrators::Integrator;

pub struct Exponential{
    nonlinear_out: ParticleSet,
}

impl Exponential{
    pub fn new(n: usize) -> Self{
        Self{
            nonlinear_out: ParticleSet::zeros(n),
        }
    }
}

impl Integrator for Exponential{
    fn name(&self) -> &'static str{
        "exponential"
    }
    fn requires(&self) -> Form{
        Form::Split
    }
    fn step(
        &mut self,
        particles: &mut ParticleSet,
        system: &mut dyn DynamicalSystem,
        ctx: StepContext<'_>,
        dt: f64,
    ){
        let split = system.as_split().expect("The exponential integrator uses a SplitForm");
        
        // scale the linear matrix by dt
        let L = split.linear(ctx);
        let mut Ldt = [[0.0; 6];6];
        for row in 0..6{
            for col in 0..6{
                Ldt[row][col]=dt*L[row][col];
            }
        }

        // Evaluate N(y_n)
        split.nonlinear(ctx, particles, &mut self.nonlinear_out);

        // Initialize exp(Ldt) and phi1(Ldt)
        let mut exp_Ldt = [[0.0;6];6];
        let mut phi1_Ldt = [[0.0;6];6];
        let mut Ldt_pow_over_kfac = [[0.0;6];6];
        
        // initialize exp(Ldt) = I, phi1(Ldt) = I and (Ldt)^k/k! = I for k = 0
        for i in 0..6{
            exp_Ldt[i][i] = 1.0;
            phi1_Ldt[i][i] = 1.0;
            Ldt_pow_over_kfac[i][i]= 1.0;
        }

        // Calculate the Taylor series for k >=1 
        for k in 1..=12{
            // product[i][j] = sum_k Ldt_pow_over_kfac[i][k]*Ldt[k][j]
            let mut product = [[0.0; 6]; 6];
            for i in 0..6 {
                for j in 0..6 {
                    for m in 0..6 {
                        product[i][j] += Ldt_pow_over_kfac[i][m]*Ldt[m][j];
                    }
                    
                }
            }
            for i in 0..6 {
                for j in 0..6 {
                    Ldt_pow_over_kfac[i][j] = product[i][j]/(k as f64);
                    exp_Ldt[i][j] += Ldt_pow_over_kfac[i][j];
                    phi1_Ldt[i][j] += Ldt_pow_over_kfac[i][j]/ ((k+1) as f64);                     
                }
            } 
        }

        // Update the particles: y_{n+1}
        // Collect N(y_n) 
        let non_lin = self.nonlinear_out.data();
        // Collect particles information at t_n 
        let mut data = particles.data_mut();
        
        for i in 0..data.x.len(){
            
            // Definition y_n and N_yn
            let y_n = [data.x[i], data.y[i], data.z[i], data.ux[i], data.uy[i], data.uz[i]];
            let N_yn = [non_lin.x[i], non_lin.y[i], non_lin.z[i], non_lin.ux[i], non_lin.uy[i], non_lin.uz[i]];
            
            // Define a new mutable for y_{n+1}
            let mut y_nplus1 = [0.0; 6];
            for row in 0..6{
                for col in 0..6{
                    y_nplus1[row] += exp_Ldt[row][col]*y_n[col] + dt*phi1_Ldt[row][col]*N_yn[col];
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