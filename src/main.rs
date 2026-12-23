////use std::collections::{HashMap, HashSet};
//use std::fs;
//use std::process::Command;
//use std::process::Stdio;
//use std::path::PathBuf;
//use rayon::prelude::*;

mod args;
mod assign_reads;
mod crossovers;
mod logger;
mod merge_vcf;
mod newick;
mod output_files;
mod phase_summary;
mod phase_vcf;
mod pia;
mod pia_fasta;
mod placer;
mod read_bam;
mod read_fasta;
mod read_vcf;
mod validate_phase;
mod vcf_fasta;

use args::{Args, HaplotypeToolsStep, ValidatedInputs, phased_vcf_paths, validate_input_files};
use logger::Logger;
use std::io;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse_cli();
    let logger = Logger;
    let inputs = validate_input_files(&args, &logger)?;
    let run_dir = output_files::create_run_dir(args.output_dir())?;
    logger.information(&format!("Output directory: {}", run_dir.display()));
    if let Err(error) = run_steps(&args, inputs, &run_dir, &logger) {
        // An input error may leave an empty directory. Preserve any outputs already written.
        let _ = std::fs::remove_dir(&run_dir);
        return Err(error.into());
    }

    logger.information("HaplotypeTools: All requested steps completed.");
    Ok(())
}

fn run_steps(
    args: &Args,
    inputs: ValidatedInputs<'_>,
    run_dir: &Path,
    logger: &Logger,
) -> io::Result<()> {
    use HaplotypeToolsStep::*;

    let mut phased_vcf = None;
    let mut pia_tables = None;
    let mut haplotypes = None;

    if let Some(phase) = &inputs.phase {
        announce(logger, 1, "phase-vcf");
        for sample in &phase.samples {
            logger.information(&format!(
                "{} ({}) -> {}",
                sample.vcf, sample.sample_name, sample.bam
            ));
        }
        phased_vcf = Some(phase_vcf::run(
            args,
            &PhaseVcf.output_dir(run_dir),
            phase.vcf_list,
            &phase.samples,
            logger,
        )?);
    }

    if let Some(pia) = inputs.pia {
        announce(logger, 2, "phased-vcf-to-pia");
        let vcfs = pia.paths(phased_vcf.as_deref());
        pia_tables = Some(pia::run(
            args,
            &PhasedVcfToPia.output_dir(run_dir),
            pia.reference,
            &vcfs,
            logger,
        )?);
    }

    if let Some(fasta) = inputs.fasta {
        announce(logger, 3, "pia-to-fasta");
        let vcfs = fasta.paths(phased_vcf.as_deref());
        let tables = if let Some(ref generated) = pia_tables {
            generated.iter().map(|path| path.as_path()).collect()
        } else {
            inputs.pia_files
        };
        haplotypes = Some(pia_fasta::run(
            args,
            &PiaToFasta.output_dir(run_dir),
            fasta.reference,
            &vcfs,
            &tables,
            logger,
        )?);
    }

    if let Some(placement) = inputs.placement {
        announce(logger, 4, "haplotype-placer");
        let pairs = haplotypes.as_deref().unwrap_or(&placement.standalone_pairs);
        placer::run(
            args,
            &HaplotypePlacer.output_dir(run_dir),
            pairs,
            placement.consensus,
            placement.reference,
            logger,
        )?;
    }

    if let Some(vcf_list) = inputs.crossovers {
        announce(logger, 5, "identify-crossovers");
        let vcfs = phased_vcf_paths(vcf_list, phased_vcf.as_deref());
        crossovers::run(
            &IdentifyCrossovers.output_dir(run_dir),
            &vcfs,
            inputs.phase.as_ref().map(|phase| phase.samples.as_slice()),
            logger,
        )?;
    }

    if let Some(consensus) = inputs.consensus_fasta {
        vcf_fasta::run(consensus, &VcfToFasta.output_dir(run_dir), logger)?;
    }

    Ok(())
}

fn announce(logger: &Logger, step: usize, name: &str) {
    logger.information("──────────────────────────────");
    logger.information(&format!("Running Step {step}: {name}:"));
    logger.information("──────────────────────────────");
}
