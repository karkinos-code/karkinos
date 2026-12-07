//! Command-line interface for Karkinos.

use std::path::PathBuf;
use std::time::Instant;
use karkinos::LinearBubbleDemo;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::env::args()
              .nth(1)
              .unwrap_or_else(|| "out".to_string());

    let demo = LinearBubbleDemo {
        output_dir: PathBuf::from(dir),
        ..Default::default()
    };

    let mut sim = demo.build()?;

    let start = Instant::now();
    sim.run()?;
    let elapsed = start.elapsed();

    println!(
        "Particles: {}, Steps: {}, Final time: {}, Elapsed: {:?}",
        demo.n_particles,
        sim.step_count(),
        sim.time(),
        elapsed
    );

    Ok(())
}
