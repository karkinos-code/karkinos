//! Diagnostic scheduling: [`Scheduled`] pairs a `karkinos-core`
//! [`Diagnostic`] with how often it runs.
 
use std::num::NonZeroUsize;
 
use karkinos_core::diagnostic::Diagnostic;
 
/// A diagnostic together with how often it runs: every `every` steps, and
/// always at step 0 and at the final step of the run.
#[derive(Debug)]
pub struct Scheduled {
    /// The diagnostic to run.
    pub diagnostic: Box<dyn Diagnostic>,
    /// Run the diagnostic at every step that is a multiple of this.
    pub every: NonZeroUsize,
}
 
impl Scheduled {
    /// Pairs `diagnostic` with a period of `every` steps.
    ///
    /// # Panics
    ///
    /// Panics if `every` is zero.
    #[must_use]
    pub fn new(diagnostic: Box<dyn Diagnostic>, every: usize) -> Self {
        let every = NonZeroUsize::new(every).expect("Scheduled::new: `every` must be at least 1");
        Self { diagnostic, every }
    }
 
    /// Whether the diagnostic is due at `step` of a run over steps
    /// `0..=final_step`.
    ///
    /// It is due at every multiple of `every`, and always at step 0 and at
    /// `final_step`, so the initial and final states are recorded even when
    /// the run length is not a multiple of `every`.
    #[must_use]
    pub fn is_due(&self, step: usize, final_step: usize) -> bool {
        step == 0 || step == final_step || step % self.every == 0
    }
}
