//! Some file comment here

// Imports from the standard library
use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

// Workspace-related imports
use karkinos_core::diagnostic::{Diagnostic, StepView};
use karkinos_core::error::CoreError;

/// Some comment here
#[derive(Debug)]
pub struct ParticleCsv {
    /// The output directory
    dir: PathBuf,
    /// One open file per species name
    files: HashMap<String, BufWriter<File>>,
}

impl ParticleCsv {
    /// Creates a recorder that writes into `dir` and creates the directory if needed
    ///
    /// # Errors
    /// blah blah blah
    pub fn new(dir: PathBuf) -> Result<Self, CoreError> {
        // Create a new directory if one doesn't exist
        fs::create_dir_all(&dir)?;
        // Return
        Ok(Self {
            dir,
            files: HashMap::new(),
        })
    }
}

impl Diagnostic for ParticleCsv {
    fn record(&mut self, view: &StepView<'_>) -> Result<(), CoreError> {
        // For each species,
        for species in view.species {
            let w = match self.files.entry(species.name.to_string()) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => {
                    let path = self.dir.join(format!("{}_particles.csv", species.name));
                    let mut writer = BufWriter::new(File::create(path)?);
                    writeln!(writer, "step,t,id,x,y,z,ux,uy,uz,weight")?;
                    e.insert(writer)
                }
            };

            let p = species.particles;
            let ids = p.ids();
            let weights = p.weights();
            let x = p.x();
            let y = p.y();
            let z = p.z();
            let ux = p.ux();
            let uy = p.uy();
            let uz = p.uz();

            // Loop over particles and write values
            for i in 0..p.len() {
                writeln!(
                    w,
                    "{},{},{},{},{},{},{},{},{},{}",
                    view.step, view.t, ids[i], x[i], y[i], z[i], ux[i], uy[i], uz[i], weights[i]
                )?;
            }
        }
        Ok(())
    }

    fn finalize(&mut self) -> Result<(), CoreError> {
        for w in self.files.values_mut() {
            w.flush()?;
        }
        Ok(())
    }
}
