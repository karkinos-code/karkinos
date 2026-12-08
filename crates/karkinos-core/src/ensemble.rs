//! This file implements the `ParticleSet` object, which contains all of the data
//! for all particles.

use crate::error::CoreError;

/// Defines the `ParticleData` object. This is a public object and so can be
/// given data from any other module as needed.
#[derive(Debug, Clone)]
pub struct ParticleData {
    /// Some docs
    pub x: Vec<f64>,
    /// Some docs
    pub y: Vec<f64>,
    /// Some docs
    pub z: Vec<f64>,
    /// Some docs
    pub ux: Vec<f64>,
    /// Some docs
    pub uy: Vec<f64>,
    /// Some docs
    pub uz: Vec<f64>,
    /// Some docs
    pub weights: Vec<f64>,
}

/// Defines a `ParticleSet` object that holds the above data as well as the
/// particle IDs. The reasoning behind writing it this way is because of the
/// constructor below (trying to avoid a billion inputs).
#[derive(Debug, Clone)]
pub struct ParticleSet {
    /// Some docs
    data: ParticleData,
    /// Some docs
    ids: Vec<u64>,
}

/// A mutable view into the physics data of `ParticleSet`.
#[derive(Debug)]
pub struct ParticleDataMut<'a> {
    /// Some docs
    pub x: &'a mut [f64],
    /// Some docs
    pub y: &'a mut [f64],
    /// Some docs
    pub z: &'a mut [f64],
    /// Some docs
    pub ux: &'a mut [f64],
    /// Some docs
    pub uy: &'a mut [f64],
    /// Some docs
    pub uz: &'a mut [f64],
    /// Some docs
    pub weights: &'a mut [f64],
}

impl ParticleSet {
    /// Builds a `ParticleSet` from raw data after validating it.
    ///
    /// # Errors
    ///
    /// Returns [`CoreError::LengthMismatch`] if the arrays differ in length,
    /// [`CoreError::NonFinite`] if any value is NaN or infinite, or
    /// [`CoreError::NegativeWeight`] if any weight is negative.
    pub fn new(data: ParticleData) -> Result<Self, CoreError> {
        // Before returning the resulting ParticleSet object, we should check
        // that everything is in order with the data we were given.
        let len = data.weights.len();
        let fields: [(&str, &[f64]); 7] = [
            ("x", &data.x),
            ("y", &data.y),
            ("z", &data.z),
            ("ux", &data.ux),
            ("uy", &data.uy),
            ("uz", &data.uz),
            ("weights", &data.weights),
        ];

        // Check that all of the arrays are the same length
        for (name, arr) in fields {
            if arr.len() != len {
                return Err(CoreError::LengthMismatch {
                    name: name.to_string(),
                    expected: len,
                    found: arr.len(),
                });
            }

            // Check that the values in each array are finite
            if let Some(index) = arr.iter().position(|val| !val.is_finite()) {
                return Err(CoreError::NonFinite {
                    name: name.to_string(),
                    index,
                    value: arr[index],
                });
            }
        }

        // Check that none of the weights are negative
        if let Some(index) = data.weights.iter().position(|val| *val < 0.0) {
            return Err(CoreError::NegativeWeight {
                index,
                value: data.weights[index],
            });
        }

        // If all of these checks pass, generate the particle IDs
        let ids: Vec<u64> = (0..len as u64).collect();

        // Create a new ParticleSet object with the data and particle IDs
        Ok(Self { data, ids })
    }

    /// Creates a set of n particles with all positions, momenta, and weights
    /// zero, with IDs 0..n-1.
    #[must_use]
    pub fn zeros(n: usize) -> Self {
        let data = ParticleData {
            x: vec![0.0; n],
            y: vec![0.0; n],
            z: vec![0.0; n],
            ux: vec![0.0; n],
            uy: vec![0.0; n],
            uz: vec![0.0; n],
            weights: vec![0.0; n],
        };
        let ids: Vec<u64> = (0..n as u64).collect();
        Self { data, ids }
    }

    /// The number of particles
    #[must_use]
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    /// Determines whether or not an array is empty
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// x positions of particles
    #[must_use]
    pub fn x(&self) -> &[f64] {
        &self.data.x
    }

    /// y positions of particles
    #[must_use]
    pub fn y(&self) -> &[f64] {
        &self.data.y
    }

    /// z positions of particles
    #[must_use]
    pub fn z(&self) -> &[f64] {
        &self.data.z
    }

    /// x momenta of particles
    #[must_use]
    pub fn ux(&self) -> &[f64] {
        &self.data.ux
    }

    /// y momenta of particles
    #[must_use]
    pub fn uy(&self) -> &[f64] {
        &self.data.uy
    }

    /// z momenta of particles
    #[must_use]
    pub fn uz(&self) -> &[f64] {
        &self.data.uz
    }

    /// weights of each particle
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.data.weights
    }

    /// ID of each particle
    #[must_use]
    pub fn ids(&self) -> &[u64] {
        &self.ids
    }

    /// Returns a mutable view of the particle coordinates, momenta, and weights.
    #[must_use]
    pub fn data_mut(&mut self) -> ParticleDataMut<'_> {
        ParticleDataMut {
            x: &mut self.data.x,
            y: &mut self.data.y,
            z: &mut self.data.z,
            ux: &mut self.data.ux,
            uy: &mut self.data.uy,
            uz: &mut self.data.uz,
            weights: &mut self.data.weights,
        }
    }

    /// Overwrites this set's particle coordinates, momenta, and weights with
    /// values from `other`, leaving `ids` unchanged.
    ///
    /// # Panics
    ///
    /// Panics if `other` has a different number of particles than `self`.
    pub fn copy_from(&mut self, other: &Self) {
        self.data.x.copy_from_slice(&other.data.x);
        self.data.y.copy_from_slice(&other.data.y);
        self.data.z.copy_from_slice(&other.data.z);
        self.data.ux.copy_from_slice(&other.data.ux);
        self.data.uy.copy_from_slice(&other.data.uy);
        self.data.uz.copy_from_slice(&other.data.uz);
        self.data.weights.copy_from_slice(&other.data.weights);
    }
}
