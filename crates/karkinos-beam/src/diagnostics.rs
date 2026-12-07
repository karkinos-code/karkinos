// Beam diagnostics: plain functions that reduce a [`ParticleSet`] to scalar beam quantities.

use karkinos_core::ensemble::ParticleSet;

//################################### Weighted_mean ###################################//
/// Checks that values have one entry per particle
/// Returns None if the total weight in zero
/// Weighted mean calculated as : <q> = Σᵢ wᵢ qᵢ / Σᵢ wᵢ
/// values is fo rthe quantity for which the weighted_sum is calculated like position, speed, etc.
///
/// # Panics
/// Something here eventually
#[must_use]
pub fn weighted_mean(particles: &ParticleSet, values: &[f64]) -> Option<f64> {
    assert_eq!(
        values.len(),
        particles.len(),
        "weighted_mean needs one value per particle"
    );
    let weights = particles.weights();
    let total = total_weight(weights)?;
    Some(weighted_sum(values.iter().copied(), weights) / total)
}

/// total weight fn
fn total_weight(weights: &[f64]) -> Option<f64> {
    let total: f64 = weights.iter().sum();
    (total != 0.0).then_some(total)
}

///  `Σᵢ wᵢ vᵢ` over paired values and weights.
fn weighted_sum(values: impl Iterator<Item = f64>, weights: &[f64]) -> f64 {
    values.zip(weights).map(|(v, w)| w * v).sum()
}

//################################### normalized_emittance ###################################//
/// Returns the normalized emittance
#[must_use]
pub fn normalized_emittance(q: &[f64], u: &[f64], weights: &[f64]) -> Option<f64> {
    let total = total_weight(weights)?;
    // let q be the dimension aong which the emittance is being calculated, e.g.: x, y
    // let u be the particle divergence angle along that direction: e.g.: dx/dz
    // the emittance is sqrt(<q^2><u^2> - <qu>^2)
    let q_mean = weighted_sum(q.iter().copied(), weights) / total;
    let u_mean = weighted_sum(u.iter().copied(), weights) / total;

    let (mut qq, mut uu, mut qu) = (0.0, 0.0, 0.0);
    for ((&qi, &ui), &wi) in q.iter().zip(u).zip(weights) {
        let dq = qi - q_mean;
        let du = ui - u_mean;
        qq += wi * dq * dq;
        uu += wi * du * du;
        qu += wi * dq * du;
    }
    let (qq, uu, qu) = (qq / total, uu / total, qu / total);
    let det = qq * uu - qu * qu;

    // dealing with the edge case of a negative determinant
    Some(if det < 0.0 { 0.0 } else { det.sqrt() })
}

/// Returns normalized emittance in x
#[must_use]
pub fn normalized_emittance_x(particles: &ParticleSet) -> Option<f64> {
    normalized_emittance(particles.x(), particles.ux(), particles.weights())
}

/// Returns normalized emittance in y
#[must_use]
pub fn normalized_emittance_y(particles: &ParticleSet) -> Option<f64> {
    normalized_emittance(particles.y(), particles.uy(), particles.weights())
}

//################################### mean_gamma ###################################//
/// Returns mean gamma
#[must_use]
pub fn mean_gamma(particles: &ParticleSet) -> Option<f64> {
    let weights = particles.weights();
    let total = total_weight(weights)?;
    let gammas = particles
        .ux()
        .iter()
        .zip(particles.uy())
        .zip(particles.uz())
        .map(|((&ux, &uy), &uz)| (1.0 + ux * ux + uy * uy + uz * uz).sqrt());
    Some(weighted_sum(gammas, weights) / total)
}
