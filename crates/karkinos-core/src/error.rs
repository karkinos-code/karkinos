//! This holds the error types for karkinos-core

use thiserror::Error;

/// This enum represents the core errors. We can have different variants of
/// this for different errors, all implemented in the same way.
#[derive(Error, Debug)]
#[non_exhaustive]
pub enum CoreError {
    /// Returned when arrays that should have equal lengths don't
    #[error("array `{name}` has length {found}, expected {expected}")]
    LengthMismatch {
        /// Which array was the wrong length/has the mismatch
        name: String,
        /// What the expected length is
        expected: usize,
        /// What length was actually found
        found: usize,
    },

    /// Returned when an array contains a NaN or infinite value
    #[error("array `{name}` has non-finite value {value} at index {index}")]
    NonFinite {
        /// Which array is it that contains the non-finite element
        name: String,
        /// The index of the non-finite element
        index: usize,
        /// The value at the index (we want to know if it's NaN or infinity)
        value: f64,
    },

    /// Returned if the `weights` array contains a negative weight
    #[error("weights array has a negative value {value} at index {index}")]
    NegativeWeight {
        /// The index of the negative element
        index: usize,
        /// The value at the index
        value: f64,
    },

    /// Returned when reading or writing a file fails.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}
