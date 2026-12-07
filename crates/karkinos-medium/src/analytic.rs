//! Analytic field models: a zero field and idealized linear plasma bubble.

use karkinos_core::medium::FieldBuffer;
use karkinos_core::medium::Medium;

/// A medium with no electric or magnetic fields anywhere; useful for tests.
#[derive(Debug, Clone)]
pub struct ZeroField;
impl Medium for ZeroField {
    /// Sets every field component to zero.
    fn fields(&self, _t: f64, _x: &[f64], _y: &[f64], _z: &[f64], out: &mut FieldBuffer) {
        out.ex.fill(0.0);
        out.ey.fill(0.0);
        out.ez.fill(0.0);
        out.bx.fill(0.0);
        out.by.fill(0.0);
        out.bz.fill(0.0);
    }
}

/// An idealized blowout bubble moving along +z: linear focusing towards the
/// axis and a longitudinal field that accelerates electrons behind the bubble
/// center. All quantities are in normalized units and fields are zero outside
/// the bubble radius.
#[derive(Debug, Clone)]
pub struct LinearBubble {
    /// The bubble speed, in units of c.
    pub v_b: f64,
    /// Position of the bubble center at t = 0.
    pub z_c0: f64,
    /// Bubble radius; fields are zero outside it.
    pub radius: f64,
    /// Scale factor on `E_z`.
    pub ez_scale: f64,
}

impl Default for LinearBubble {
    fn default() -> Self {
        Self {
            v_b: 1.0,
            z_c0: 0.0,
            radius: 4.0,
            ez_scale: 1.0,
        }
    }
}

impl Medium for LinearBubble {
    /// Writes the bubble fields at each position.
    fn fields(&self, t: f64, x: &[f64], y: &[f64], z: &[f64], out: &mut FieldBuffer) {
        for i in 0..x.len() {
            let xi = z[i] - self.z_c0 - (self.v_b * t);
            let r = x[i] * x[i] + y[i] * y[i] + xi * xi;
            if r > self.radius * self.radius {
                out.ex[i] = 0.0;
                out.ey[i] = 0.0;
                out.ez[i] = 0.0;
                out.bx[i] = 0.0;
                out.by[i] = 0.0;
                out.bz[i] = 0.0;
                continue;
            }

            out.ex[i] = x[i] / 4.0;
            out.ey[i] = y[i] / 4.0;
            out.ez[i] = self.ez_scale * xi / 2.0;
            out.bx[i] = y[i] / 4.0;
            out.by[i] = -x[i] / 4.0;
            out.bz[i] = 0.0;
        }
    }
}
