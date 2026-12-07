//! Equations of motion for charged particles.

use karkinos_core::context::StepContext;
use karkinos_core::ensemble::ParticleSet;
use karkinos_core::medium::FieldBuffer;
use karkinos_core::system::{DynamicalSystem, LorentzForm};

/// Lorentz force equations of motion for a charged particle species.
#[derive(Debug)]
pub struct LorentzSystem {
    /// Charge-to-mass ratio, normalized to ...
    charge_to_mass: f64,
    /// Scratch buffer for E and B at each particle
    fields: FieldBuffer,
}

impl LorentzSystem {
    /// Creates the system for `n` particles with charge-to-mass ratio
    /// `charge_to_mass` (normalized; -1 for electrons).
    #[must_use]
    pub fn new(charge_to_mass: f64, n: usize) -> Self {
        LorentzSystem {
            charge_to_mass,
            fields: FieldBuffer::zeros(n),
        }
    }
}

impl LorentzForm for LorentzSystem {
    fn charge_to_mass(&self) -> f64 {
        self.charge_to_mass
    }
}

impl DynamicalSystem for LorentzSystem {
    fn rhs(&mut self, ctx: StepContext<'_>, state: &ParticleSet, out: &mut ParticleSet) {
        ctx.medium
            .fields(ctx.t, state.x(), state.y(), state.z(), &mut self.fields);
        let ux = state.ux();
        let uy = state.uy();
        let uz = state.uz();

        // Grab the charge-to-mass ratio
        let qm = self.charge_to_mass();

        // Get a mutable view of `out`, which holds the derivatives (dx/dt, du/dt, ...)
        let deriv = out.data_mut();

        // Loop over every particle and calculate the RHS of both equations.
        // This means calculating dx/dt (velocity normalized by gamma) and
        // du/dt (the Lorentz force).
        for i in 0..state.len() {
            // Calculate the relativistic correction, gamma
            let gamma: f64 = (1.0 + ux[i] * ux[i] + uy[i] * uy[i] + uz[i] * uz[i]).sqrt();

            // Grab the electric field values
            let ex = self.fields.ex[i];
            let ey = self.fields.ey[i];
            let ez = self.fields.ez[i];

            // Grab the magnetic field values
            let bx = self.fields.bx[i];
            let by = self.fields.by[i];
            let bz = self.fields.bz[i];

            // Calculate the RHS of the dx/dt equation and place in the mutable view
            deriv.x[i] = ux[i] / gamma;
            deriv.y[i] = uy[i] / gamma;
            deriv.z[i] = uz[i] / gamma;

            // Calculate the RHS of the du/dt equation and place in the mutable view
            deriv.ux[i] = qm * (ex + (uy[i] * bz - uz[i] * by) / gamma);
            deriv.uy[i] = qm * (ey + (uz[i] * bx - ux[i] * bz) / gamma);
            deriv.uz[i] = qm * (ez + (ux[i] * by - uy[i] * bx) / gamma);

            // Assign the weights as zeros
            deriv.weights[i] = 0.0;
        }
    }

    fn as_lorentz(&self) -> Option<&dyn LorentzForm> {
        Some(self)
    }
}
