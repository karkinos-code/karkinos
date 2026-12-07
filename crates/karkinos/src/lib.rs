//! Karkinos: fast particle tracking for plasma-based accelerators

pub use karkinos_beam as beam;
pub use karkinos_core as core;
pub use karkinos_integrators as integrators;
pub use karkinos_io as io;
pub use karkinos_medium as medium;
pub use karkinos_optics as optics;
pub use karkinos_radiation as radiation;
pub use karkinos_sim as sim;

pub mod factory;
pub use factory::LinearBubbleDemo;
