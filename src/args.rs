use crate::Logger;
use crate::pia_fasta::HaplotypePair;
use crate::read_vcf::sample_names_from_vcf_header;

use clap::error::ErrorKind;
use clap::{CommandFactory, Parser, ValueEnum};
use std::io;
use std::num::{NonZeroU64, NonZeroUsize};
use std::path::{Path, PathBuf};
//use num_cpus;

const EXAMPLES: &str = r"Examples:
  Whole pipeline:
    HaplotypeTools -v calls.vcf -b reads.bam -r reference.fasta -n consensus.tsv

  Phase a VCF:
    HaplotypeTools -s phase-vcf -v calls.vcf -b reads.bam -r reference.fasta

  Make PIA tables from an existing phased VCF:
    HaplotypeTools -s phased-vcf-to-pia -v phased.vcf -r reference.fasta

  Convert existing PIA tables to FASTA:
    HaplotypeTools -s pia-to-fasta -v phased.vcf \
      -l phased-in-any.tab,phased-in-all.tab -r reference.fasta

  Place existing haplotype FASTAs:
    HaplotypeTools -s haplotype-placer \
      --haplotype-1 sample_1.fasta --haplotype-2 sample_2.fasta -n consensus.tsv

Placement requires FastTree on PATH or specified with --fasttree.
The consensus manifest lists genome name, FASTA, and path in tab-separated columns.";

// setting up the command line parameters
#[derive(Parser, Debug)]
#[command(name = "HaplotypeTools")]
#[command(version = "2.0")]
#[command(arg_required_else_help = true, after_help = EXAMPLES)]
#[command(about = "A toolkit for identifying recombination and recombinant genotypes", long_about = None)]

pub struct Args {
    /// Pipeline steps to run (comma separated). See possible values below.
    /// Example:
    ///   --haplotypetools_step phase-vcf,phased-vcf-to-pia,pia-to-fasta,haplotype-placer
    #[arg(
        short = 's',
        long = "haplotypetools_step",
        value_enum,
        value_delimiter = ',',
        default_values = [
            "phase-vcf",
            "phased-vcf-to-pia",
            "pia-to-fasta"
        ],
        default_value_if(
            "consensus_genomes",
            clap::builder::ArgPredicate::IsPresent,
            "phase-vcf,phased-vcf-to-pia,pia-to-fasta,haplotype-placer"
        ),
        long_help = "Run a comma-separated list of pipeline steps. With -s omitted, \
                     -n runs all four steps. Use -s to choose specific steps."
    )]
    pub haplotypetools_step: Vec<HaplotypeToolsStep>,

    /// Reference FASTA for phasing, PIA, FASTA conversion, or placement window reports.
    #[arg(short = 'r', long = "reference_fasta")]
    pub reference_sequence: Option<String>,

    /// One or more comma-separated VCF files. Samples are read in file order, then in VCF header order.
    #[arg(short = 'v', long = "vcf")]
    pub vcf: Option<String>,

    /// Comma-separated coordinate-sorted, indexed BAM files. Required for phase-vcf.
    #[arg(short = 'b', long = "bam")]
    pub bam: Option<String>,

    /// Minimum percentage of read evidence supporting either called allele at a site.
    #[arg(short = 'c', long = "cutoff_percent", value_parser = clap::value_parser!(u8).range(0..=100), default_value_t = 90)]
    pub cutoff_percent: u8,

    /// Minimum number of supporting reads per called allele at a site.
    #[arg(short = 'm', long = "min_read_depth", default_value_t = 4)]
    pub min_read_depth: u8,

    /// Length in bases of each non-overlapping phase-vcf window.
    #[arg(
        short = 'w',
        long = "window_size",
        visible_alias = "window-size",
        default_value = "100000"
    )]
    pub window_size: NonZeroU64,

    /// Worker threads for BAM extraction and phasing across windows.
    #[arg(short = 't', long = "threads", default_value = "1")]
    pub threads: NonZeroUsize,

    /// Keep intermediate phasing files after a successful run.
    #[arg(
        short = 'k',
        long = "keep-intermediates",
        visible_alias = "keep_intermediates"
    )]
    pub keep_intermediates: bool,

    /// Minimum length in bases of an emitted PIA region.
    #[arg(long = "pia-min-length", default_value_t = 10)]
    pub pia_min_length: u64,

    /// Comma-separated VCF sample names to include in PIA. Defaults to all samples.
    #[arg(long = "pia-samples", value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
    pub pia_samples: Vec<String>,

    /// Comma-separated PIA tables for standalone pia-to-fasta.
    #[arg(short = 'l', long = "pia-files", value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
    pub pia_files: Vec<String>,

    /// Comma-separated sample names for pia-to-fasta. Defaults to the PIA selection or all samples.
    #[arg(long = "fasta-samples", value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
    pub fasta_samples: Vec<String>,

    /// Minimum length of both haplotype sequences in an emitted FASTA pair.
    #[arg(long = "fasta-min-length", default_value_t = 10)]
    pub fasta_min_length: usize,

    /// Include phased insertions and deletions in FASTA sequences.
    #[arg(long = "fasta-include-indels")]
    pub fasta_include_indels: bool,

    /// Omit FASTA pairs whose sequences are identical.
    #[arg(long = "fasta-exclude-identical")]
    pub fasta_exclude_identical: bool,

    /// First haplotype FASTA in each standalone placement pair, in comma-separated order.
    #[arg(short = 'a', long = "haplotype-1", value_delimiter = ',')]
    pub haplotype_1: Vec<PathBuf>,

    /// Second haplotype FASTA in each standalone placement pair, in the same order.
    #[arg(long = "haplotype-2", value_delimiter = ',')]
    pub haplotype_2: Vec<PathBuf>,

    /// Consensus genome manifest with name, FASTA type, and path columns.
    #[arg(short = 'n', long = "consensus-genomes")]
    pub consensus_genomes: Option<PathBuf>,

    /// FastTree executable for placement (searched on PATH by default).
    #[arg(long = "fasttree")]
    pub fasttree: Option<PathBuf>,

    /// Minimum reference interval length for placement.
    #[arg(long = "placer-min-length", default_value_t = 100)]
    pub placer_min_length: usize,

    /// Optional two-column consensus name and clade table.
    #[arg(long = "placer-clades")]
    pub placer_clades: Option<PathBuf>,

    /// Placement window size with a reference FASTA (default: 10000 bases).
    #[arg(long = "placer-window-size")]
    pub placer_window_size: Option<NonZeroUsize>,

    /// Width scale for the placement plot. Larger values make a narrower figure.
    #[arg(long = "placer-plot-scale", default_value = "7000")]
    pub placer_plot_scale: NonZeroUsize,

    /// Parent directory for the numbered pipeline output folders.
    #[arg(
        short = 'o',
        long = "output_dir",
        default_value = "haplotypetools_output"
    )]
    pub output_dir: String,
}

impl Args {
    pub fn step_output_dir(&self, step: HaplotypeToolsStep) -> PathBuf {
        let folder = match step {
            HaplotypeToolsStep::PhaseVcf => "haplotypetools_step1-phase-vcf",
            HaplotypeToolsStep::PhasedVcfToPia => "haplotypetools_step2-phased-vcf-to-pia",
            HaplotypeToolsStep::PiaToFasta => "haplotypetools_step3-pia-to-fasta",
            HaplotypeToolsStep::HaplotypePlacer => "haplotypetools_step4-haplotype-placer",
        };
        Path::new(&self.output_dir).join(folder)
    }

    pub fn parse_cli() -> Self {
        Self::try_parse().unwrap_or_else(|error| {
            if error.kind() == ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand {
                let mut phase_help = Self::command()
                    .about("phase-vcf — Phase VCF samples using reads from indexed BAM files")
                    .override_usage(
                        "HaplotypeTools -s phase-vcf -v <VCF> -b <BAM> -r <REFERENCE_FASTA> [OPTIONS]",
                    )
                    .mut_args(|arg| {
                        let phase_option = matches!(
                            arg.get_id().as_str(),
                            "vcf" | "bam" | "reference_sequence" | "cutoff_percent" |
                            "min_read_depth" | "window_size" | "threads" |
                            "keep_intermediates" | "output_dir" | "help" | "version"
                        );
                        arg.hide(!phase_option)
                    })
                    .mut_arg("reference_sequence", |arg| arg.help("Reference FASTA."))
                    .after_help(
                        "Example:\n  HaplotypeTools -s phase-vcf -v calls.vcf -b reads.bam -r reference.fasta\n\nRun HaplotypeTools --help for all steps and full pipeline examples.",
                    );
                eprint!("{}", phase_help.render_help());
                std::process::exit(error.exit_code());
            }
            error.exit();
        })
    }
}

/// Steps of the Synima pipeline, in execution order.
/// Only one of the 'blast_to_*' options (3a/3b/3c) should be used in a given run.
#[derive(Debug, Clone, ValueEnum, PartialEq, Eq)]
#[clap(rename_all = "kebab-case")]
pub enum HaplotypeToolsStep {
    #[value(name = "phase-vcf", help = "phase VCF files to identify haplotypes")]
    PhaseVcf,
    #[value(
        name = "phased-vcf-to-pia",
        help = "Convert one or more HaplotypeTools-phased VCFs to PIA format"
    )]
    PhasedVcfToPia,
    #[value(name = "pia-to-fasta", help = "Convert PIA to FASTA format")]
    PiaToFasta,
    #[value(
        name = "haplotype-placer",
        help = "Place haplotypes on the reference genome"
    )]
    HaplotypePlacer,
}

pub struct SampleInput<'a> {
    pub vcf: &'a str,
    pub sample_name: String,
    pub bam: &'a str,
}

pub struct ValidatedInputs<'a> {
    pub phase: Option<PhaseInputs<'a>>,
    pub pia: Option<VcfInputs<'a>>,
    pub fasta: Option<VcfInputs<'a>>,
    pub pia_files: Vec<&'a Path>,
    pub placement: Option<PlacementInputs<'a>>,
}

pub struct PhaseInputs<'a> {
    pub vcf_list: &'a str,
    pub samples: Vec<SampleInput<'a>>,
}

#[derive(Clone, Copy)]
pub struct VcfInputs<'a> {
    pub reference: &'a Path,
    vcf_list: &'a str,
}

impl VcfInputs<'_> {
    pub fn paths<'a>(&'a self, phased_vcf: Option<&'a Path>) -> Vec<&'a Path> {
        if let Some(path) = phased_vcf {
            vec![path]
        } else {
            self.vcf_list.split(',').map(Path::new).collect()
        }
    }
}

pub struct PlacementInputs<'a> {
    pub consensus: &'a Path,
    pub reference: Option<&'a Path>,
    pub standalone_pairs: Vec<HaplotypePair>,
}

pub fn validate_input_files<'a>(
    args: &'a Args,
    logger: &Logger,
) -> io::Result<ValidatedInputs<'a>> {
    use HaplotypeToolsStep::{HaplotypePlacer, PhaseVcf, PhasedVcfToPia, PiaToFasta};

    let steps = &args.haplotypetools_step;
    let run_phase = steps.contains(&PhaseVcf);
    let run_pia = steps.contains(&PhasedVcfToPia);
    let run_fasta = steps.contains(&PiaToFasta);
    let reference = args.reference_sequence.as_deref().map(Path::new);
    let missing = |message| io::Error::new(io::ErrorKind::InvalidInput, message);

    let pia_files = if run_fasta && !run_pia {
        if args.pia_files.is_empty() {
            return Err(missing(
                "--pia-files (-l) is required for pia-to-fasta without phased-vcf-to-pia",
            ));
        }
        args.pia_files.iter().map(Path::new).collect()
    } else {
        Vec::new()
    };

    let placement = if steps.contains(&HaplotypePlacer) {
        let standalone_pairs = if run_fasta {
            Vec::new()
        } else {
            if args.haplotype_1.is_empty() || args.haplotype_1.len() != args.haplotype_2.len() {
                return Err(missing(
                    "Standalone haplotype-placer requires matching --haplotype-1 and --haplotype-2 FASTA lists",
                ));
            }
            args.haplotype_1
                .iter()
                .cloned()
                .zip(args.haplotype_2.iter().cloned())
                .map(|(first, second)| HaplotypePair { first, second })
                .collect()
        };
        let consensus = args
            .consensus_genomes
            .as_deref()
            .ok_or_else(|| missing("--consensus-genomes (-n) is required for haplotype-placer"))?;
        if args.placer_window_size.is_some() && reference.is_none() {
            return Err(missing(
                "--reference_fasta (-r) is required with --placer-window-size",
            ));
        }
        Some(PlacementInputs {
            consensus,
            reference,
            standalone_pairs,
        })
    } else {
        None
    };

    let sequence_inputs = if run_phase || run_pia || run_fasta {
        let vcf_list = args
            .vcf
            .as_deref()
            .ok_or_else(|| missing("--vcf (-v) is required for the selected steps"))?;
        let reference = reference
            .ok_or_else(|| missing("--reference_fasta (-r) is required for the selected steps"))?;
        Some(VcfInputs {
            vcf_list,
            reference,
        })
    } else {
        None
    };
    let phase = sequence_inputs
        .filter(|_| run_phase)
        .map(|input| PhaseInputs {
            vcf_list: input.vcf_list,
            samples: validate_phase_inputs(args, input.vcf_list, logger),
        });

    Ok(ValidatedInputs {
        phase,
        pia: sequence_inputs.filter(|_| run_pia),
        fasta: sequence_inputs.filter(|_| run_fasta),
        pia_files,
        placement,
    })
}

/// Validate phasing paths and pair each VCF sample with one BAM in input order.
fn validate_phase_inputs<'a>(
    args: &'a Args,
    vcf_list: &'a str,
    logger: &Logger,
) -> Vec<SampleInput<'a>> {
    let Some(bam) = args.bam.as_deref() else {
        logger.error("Error: --bam is required when phase-vcf is selected.");
        std::process::exit(1);
    };
    let mut vcf_samples = Vec::new();
    for vcf in vcf_list.split(',') {
        if !Path::new(vcf).exists() {
            logger.error(&format!("Error: VCF file '{}' does not exist.", vcf));
            std::process::exit(1);
        }

        let names = sample_names_from_vcf_header(vcf).unwrap_or_else(|error| {
            logger.error(&format!("Error reading VCF file '{}': {}", vcf, error));
            std::process::exit(1);
        });
        if names.is_empty() {
            logger.error(&format!(
                "Error: No sample names found in VCF file '{}'.",
                vcf
            ));
            std::process::exit(1);
        }
        vcf_samples.extend(names.into_iter().map(|name| (vcf, name)));
    }

    let bam_paths: Vec<_> = bam.split(',').collect();
    for bam in &bam_paths {
        if !Path::new(bam).exists() {
            logger.error(&format!("Error: BAM file '{}' does not exist.", bam));
            std::process::exit(1);
        }
    }

    if vcf_samples.len() != bam_paths.len() {
        logger.error(&format!(
            "Error: Found {} VCF sample(s) and {} BAM file(s). Provide one BAM per VCF sample in VCF file and header order.",
            vcf_samples.len(),
            bam_paths.len(),
        ));
        std::process::exit(1);
    }

    vcf_samples
        .into_iter()
        .zip(bam_paths)
        .map(|((vcf, sample_name), bam)| SampleInput {
            vcf,
            sample_name,
            bam,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn consensus_manifest_enables_placement_for_default_steps() {
        use HaplotypeToolsStep::*;

        let args = Args::try_parse_from(["HaplotypeTools", "-n", "consensus.tsv"]).unwrap();
        assert_eq!(
            args.haplotypetools_step,
            [PhaseVcf, PhasedVcfToPia, PiaToFasta, HaplotypePlacer]
        );

        let args = Args::try_parse_from(["HaplotypeTools", "-v", "calls.vcf"]).unwrap();
        assert_eq!(
            args.haplotypetools_step,
            [PhaseVcf, PhasedVcfToPia, PiaToFasta]
        );

        let args =
            Args::try_parse_from(["HaplotypeTools", "-n", "consensus.tsv", "-s", "phase-vcf"])
                .unwrap();
        assert_eq!(args.haplotypetools_step, [PhaseVcf]);
    }
}
