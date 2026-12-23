use crate::Logger;
use crate::pia_fasta::HaplotypePair;
use crate::read_vcf::sample_names_from_vcf_header;

use clap::{Parser, Subcommand, ValueEnum};
use std::io;
use std::num::{NonZeroU64, NonZeroUsize};
use std::path::{Path, PathBuf};

const DEFAULT_CUTOFF: u8 = 90;
const DEFAULT_DEPTH: u8 = 4;
const DEFAULT_WINDOW_SIZE: NonZeroU64 = NonZeroU64::new(100_000).unwrap();
const DEFAULT_THREADS: NonZeroUsize = NonZeroUsize::MIN;
const DEFAULT_PIA_LENGTH: u64 = 10;
const DEFAULT_FASTA_LENGTH: usize = 10;
const DEFAULT_PLACER_LENGTH: usize = 100;
const DEFAULT_PLACER_SCALE: NonZeroUsize = NonZeroUsize::new(7000).unwrap();

#[derive(Parser, Debug)]
#[command(
    name = "HaplotypeTools",
    version = "2.0",
    about = "A toolkit for identifying recombination and recombinant genotypes",
    arg_required_else_help = true,
    disable_help_subcommand = true,
    override_usage = "HaplotypeTools <COMMAND> [OPTIONS]",
    after_help = "Run HaplotypeTools <COMMAND> --help for command-specific options and examples."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,

    /// Output directory for this run. Existing names get a numeric suffix.
    #[arg(
        short = 'o',
        long = "output_dir",
        global = true,
        default_value = "haplotypetools_output"
    )]
    output_dir: PathBuf,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Run the whole pipeline.
    #[command(
        arg_required_else_help = true,
        after_help = "Placement runs with -n. Crossover analysis runs with at least two VCF samples.\n\nExample:\n  HaplotypeTools all -v calls.vcf -b reads.bam -r reference.fasta -n consensus.tsv"
    )]
    All {
        #[command(flatten)]
        inputs: PhaseFiles,
        #[command(flatten)]
        phase: PhaseOptions,
        #[command(flatten)]
        pia: PiaOptions,
        #[command(flatten)]
        fasta: FastaOptions,
        /// Consensus genome manifest for optional placement.
        #[arg(short = 'n', long = "consensus-genomes")]
        consensus_genomes: Option<PathBuf>,
        #[command(flatten)]
        placer: PlacerOptions,
    },

    /// Phase VCF samples using aligned reads.
    #[command(
        name = "phase",
        alias = "phase-vcf",
        arg_required_else_help = true,
        after_help = "Example:\n  HaplotypeTools phase -v calls.vcf -b reads.bam -r reference.fasta"
    )]
    PhaseVcf {
        #[command(flatten)]
        inputs: PhaseFiles,
        #[command(flatten)]
        phase: PhaseOptions,
    },

    /// Make Phased in Any and Phased in All tables from phased VCFs.
    #[command(
        name = "vcf2pia",
        alias = "phased-vcf-to-pia",
        arg_required_else_help = true,
        after_help = "Example:\n  HaplotypeTools vcf2pia -v phased.vcf -r reference.fasta"
    )]
    PhasedVcfToPia {
        #[command(flatten)]
        inputs: VcfAndReference,
        #[command(flatten)]
        pia: PiaOptions,
    },

    /// Make haplotype FASTAs from phased VCFs and PIA tables.
    #[command(
        name = "pia2fa",
        alias = "pia-to-fasta",
        arg_required_else_help = true,
        after_help = "Example:\n  HaplotypeTools pia2fa -v phased.vcf -r reference.fasta -l phased-in-any.tab,phased-in-all.tab"
    )]
    PiaToFasta {
        #[command(flatten)]
        inputs: VcfAndReference,
        /// Comma-separated PIA tables.
        #[arg(short = 'l', long, required = true, value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
        pia_files: Vec<String>,
        #[command(flatten)]
        fasta: FastaOptions,
        #[command(flatten)]
        pia_selection: PiaSelection,
    },

    /// Place paired haplotype FASTAs against consensus genomes.
    #[command(
        name = "hp",
        alias = "haplotype-placer",
        arg_required_else_help = true,
        after_help = "Placement requires FastTree on PATH or supplied with --fasttree.\n\nExample:\n  HaplotypeTools hp -n consensus.tsv -a sample_1.fasta --haplotype-2 sample_2.fasta"
    )]
    HaplotypePlacer {
        /// First FASTA in each haplotype pair, in comma-separated order.
        #[arg(
            short = 'a',
            long = "haplotype-1",
            required = true,
            value_delimiter = ','
        )]
        haplotype_1: Vec<PathBuf>,
        /// Second FASTA in each haplotype pair, in the same order.
        #[arg(long = "haplotype-2", required = true, value_delimiter = ',')]
        haplotype_2: Vec<PathBuf>,
        /// Consensus genome manifest with name, FASTA type, and path columns.
        #[arg(short = 'n', long = "consensus-genomes")]
        consensus_genomes: PathBuf,
        /// Reference FASTA for placement window reports and plots.
        #[arg(short = 'r', long = "reference_fasta", value_name = "FASTA")]
        reference_sequence: Option<PathBuf>,
        #[command(flatten)]
        placer: PlacerOptions,
    },

    /// Identify candidate crossovers in every pair of VCF samples.
    #[command(
        name = "xo",
        alias = "identify-crossovers",
        arg_required_else_help = true,
        after_help = "Provide at least two samples across one or more HaplotypeTools-phased VCFs.\n\nExamples:\n  HaplotypeTools xo -v first.vcf,second.vcf\n  HaplotypeTools xo -v multisample.vcf"
    )]
    IdentifyCrossovers {
        /// One or more comma-separated HaplotypeTools-phased VCFs.
        #[arg(short = 'v', long, value_name = "VCF")]
        vcf: String,
    },

    /// Make one consensus FASTA per VCF sample using a reference FASTA.
    #[command(
        name = "vcf2fa",
        disable_help_flag = true,
        arg_required_else_help = true,
        after_help = "Example:\n  HaplotypeTools vcf2fa -v first.vcf,second.vcf -r reference.fasta"
    )]
    VcfToFasta {
        #[command(flatten)]
        inputs: ConsensusInputs,
        /// Print help.
        #[arg(long, action = clap::ArgAction::Help)]
        help: Option<bool>,
    },
}

#[derive(clap::Args, Debug)]
pub struct ConsensusInputs {
    /// One or more comma-separated VCFs with sample genotypes.
    #[arg(
        short = 'v',
        long = "vcf",
        value_name = "VCF",
        value_delimiter = ',',
        required = true
    )]
    pub vcfs: Vec<PathBuf>,
    /// Reference FASTA matching the VCF coordinates.
    #[arg(short = 'r', long = "reference_fasta", value_name = "FASTA")]
    pub reference: PathBuf,
    /// Include homozygous indels.
    #[arg(short = 'i', long, action = clap::ArgAction::Set, value_parser = parse_yes_no, default_value = "n", value_name = "y|n")]
    pub include_indels: bool,
    /// Include heterozygous calls where neither allele is the reference.
    #[arg(short = 'h', long, action = clap::ArgAction::Set, value_parser = parse_yes_no, default_value = "y", value_name = "y|n")]
    pub include_alt_hets: bool,
    /// Use IUPAC ambiguity codes (a) or the first called allele (f).
    #[arg(short = 'a', long, value_enum, default_value = "f")]
    pub heterozygotes: Heterozygotes,
    /// Character for missing or ambiguous calls.
    #[arg(short = 'n', long, value_parser = parse_ambiguous_base, default_value = "N", value_name = "BASE")]
    pub ambiguous_base: u8,
    /// Restrict output to this reference contig.
    #[arg(short = 's', long)]
    pub contig: Option<String>,
    /// Restrict output to this sample across the input VCFs.
    #[arg(short = 't', short_alias = 'u', long)]
    pub sample: Option<String>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum Heterozygotes {
    #[value(name = "f")]
    First,
    #[value(name = "a")]
    Ambiguity,
}

fn parse_yes_no(value: &str) -> Result<bool, String> {
    match value {
        "y" => Ok(true),
        "n" => Ok(false),
        _ => Err("expected y or n".to_owned()),
    }
}

fn parse_ambiguous_base(value: &str) -> Result<u8, String> {
    match *value.as_bytes() {
        [base] if base.is_ascii_alphabetic() || matches!(base, b'?' | b'-' | b'.') => Ok(base),
        _ => Err("expected a single ASCII letter, ?, -, or .".to_owned()),
    }
}

#[derive(clap::Args, Debug)]
struct VcfAndReference {
    /// One or more comma-separated VCF files.
    #[arg(short = 'v', long, value_name = "VCF")]
    vcf: String,
    /// Reference FASTA.
    #[arg(short = 'r', long = "reference_fasta", value_name = "FASTA")]
    reference_sequence: PathBuf,
}

#[derive(clap::Args, Debug)]
struct PhaseFiles {
    #[command(flatten)]
    vcf_and_reference: VcfAndReference,
    /// Comma-separated coordinate-sorted, indexed BAMs, in VCF sample order.
    #[arg(short = 'b', long, value_name = "BAM")]
    bam: String,
}

#[derive(clap::Args, Debug)]
pub struct PhaseOptions {
    /// Minimum percentage of read evidence supporting either called allele at a site.
    #[arg(short = 'c', long = "cutoff_percent", value_parser = clap::value_parser!(u8).range(0..=100), default_value_t = DEFAULT_CUTOFF)]
    pub cutoff_percent: u8,

    /// Minimum number of supporting reads per called allele at a site.
    #[arg(short = 'm', long = "min_read_depth", default_value_t = DEFAULT_DEPTH)]
    pub min_read_depth: u8,

    /// Length in bases of each non-overlapping phasing window.
    #[arg(
        short = 'w',
        long = "window_size",
        visible_alias = "window-size",
        default_value_t = DEFAULT_WINDOW_SIZE
    )]
    pub window_size: NonZeroU64,

    /// Worker threads for BAM extraction and phasing across windows.
    #[arg(short = 't', long = "threads", default_value_t = DEFAULT_THREADS)]
    pub threads: NonZeroUsize,

    /// Keep intermediate phasing files after a successful run.
    #[arg(
        short = 'k',
        long = "keep-intermediates",
        visible_alias = "keep_intermediates"
    )]
    pub keep_intermediates: bool,
}

#[derive(clap::Args, Debug)]
pub struct PiaOptions {
    /// Minimum length in bases of an emitted PIA region.
    #[arg(long = "pia-min-length", default_value_t = DEFAULT_PIA_LENGTH)]
    pub pia_min_length: u64,
    #[command(flatten)]
    pub selection: PiaSelection,
}

#[derive(clap::Args, Debug, Default)]
pub struct PiaSelection {
    /// Comma-separated sample names for PIA and the default FASTA sample selection.
    #[arg(long = "pia-samples", value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
    pub pia_samples: Vec<String>,
}

#[derive(clap::Args, Debug)]
pub struct FastaOptions {
    /// Comma-separated sample names for FASTA conversion. Defaults to the PIA selection or all samples.
    #[arg(long = "fasta-samples", value_delimiter = ',', value_parser = clap::builder::NonEmptyStringValueParser::new())]
    pub fasta_samples: Vec<String>,

    /// Minimum length of both haplotype sequences in an emitted FASTA pair.
    #[arg(long = "fasta-min-length", default_value_t = DEFAULT_FASTA_LENGTH)]
    pub fasta_min_length: usize,

    /// Include phased insertions and deletions in FASTA sequences.
    #[arg(long = "fasta-include-indels")]
    pub fasta_include_indels: bool,

    /// Omit FASTA pairs whose sequences are identical.
    #[arg(long = "fasta-exclude-identical")]
    pub fasta_exclude_identical: bool,
}

#[derive(clap::Args, Debug)]
pub struct PlacerOptions {
    /// FastTree executable for placement (searched on PATH by default).
    #[arg(long = "fasttree")]
    pub fasttree: Option<PathBuf>,

    /// Minimum reference interval length for placement.
    #[arg(long = "placer-min-length", default_value_t = DEFAULT_PLACER_LENGTH)]
    pub placer_min_length: usize,

    /// Optional two-column consensus name and clade table.
    #[arg(long = "placer-clades")]
    pub placer_clades: Option<PathBuf>,

    /// Placement window size with a reference FASTA (default: 10000 bases).
    #[arg(long = "placer-window-size", requires = "reference_sequence")]
    pub placer_window_size: Option<NonZeroUsize>,

    /// Width scale for the placement plot. Larger values make a narrower figure.
    #[arg(long = "placer-plot-scale", default_value_t = DEFAULT_PLACER_SCALE)]
    pub placer_plot_scale: NonZeroUsize,
}

impl Default for PhaseOptions {
    fn default() -> Self {
        Self {
            cutoff_percent: DEFAULT_CUTOFF,
            min_read_depth: DEFAULT_DEPTH,
            window_size: DEFAULT_WINDOW_SIZE,
            threads: DEFAULT_THREADS,
            keep_intermediates: false,
        }
    }
}

impl Default for PiaOptions {
    fn default() -> Self {
        Self {
            pia_min_length: DEFAULT_PIA_LENGTH,
            selection: PiaSelection::default(),
        }
    }
}

impl Default for FastaOptions {
    fn default() -> Self {
        Self {
            fasta_samples: Vec::new(),
            fasta_min_length: DEFAULT_FASTA_LENGTH,
            fasta_include_indels: false,
            fasta_exclude_identical: false,
        }
    }
}

impl Default for PlacerOptions {
    fn default() -> Self {
        Self {
            fasttree: None,
            placer_min_length: DEFAULT_PLACER_LENGTH,
            placer_clades: None,
            placer_window_size: None,
            placer_plot_scale: DEFAULT_PLACER_SCALE,
        }
    }
}

#[derive(Debug, Default)]
pub struct Args {
    step: Option<HaplotypeToolsStep>,
    vcf: Option<String>,
    reference_sequence: Option<PathBuf>,
    bam: Option<String>,
    pia_files: Vec<String>,
    haplotype_1: Vec<PathBuf>,
    haplotype_2: Vec<PathBuf>,
    consensus_genomes: Option<PathBuf>,
    output_dir: PathBuf,
    consensus_fasta: Option<ConsensusInputs>,
    pub phase: PhaseOptions,
    pub pia: PiaOptions,
    pub fasta: FastaOptions,
    pub placer: PlacerOptions,
}

impl Args {
    pub fn parse_cli() -> Self {
        Cli::parse().into()
    }

    fn requested_steps(&self) -> &[HaplotypeToolsStep] {
        use HaplotypeToolsStep::{HaplotypePlacer, PhaseVcf, PhasedVcfToPia, PiaToFasta};

        if let Some(step) = &self.step {
            return std::slice::from_ref(step);
        }
        if self.consensus_genomes.is_some() {
            &[PhaseVcf, PhasedVcfToPia, PiaToFasta, HaplotypePlacer]
        } else {
            &[PhaseVcf, PhasedVcfToPia, PiaToFasta]
        }
    }

    pub fn output_dir(&self) -> &Path {
        &self.output_dir
    }
}

impl From<Cli> for Args {
    fn from(cli: Cli) -> Self {
        use HaplotypeToolsStep::*;

        let mut args = Self {
            output_dir: cli.output_dir,
            ..Self::default()
        };
        match cli.command {
            Command::All {
                inputs,
                phase,
                pia,
                fasta,
                consensus_genomes,
                placer,
            } => {
                args.vcf = Some(inputs.vcf_and_reference.vcf);
                args.reference_sequence = Some(inputs.vcf_and_reference.reference_sequence);
                args.bam = Some(inputs.bam);
                args.phase = phase;
                args.pia = pia;
                args.fasta = fasta;
                args.consensus_genomes = consensus_genomes;
                args.placer = placer;
            }
            Command::PhaseVcf { inputs, phase } => {
                args.step = Some(PhaseVcf);
                args.vcf = Some(inputs.vcf_and_reference.vcf);
                args.reference_sequence = Some(inputs.vcf_and_reference.reference_sequence);
                args.bam = Some(inputs.bam);
                args.phase = phase;
            }
            Command::PhasedVcfToPia { inputs, pia } => {
                args.step = Some(PhasedVcfToPia);
                args.vcf = Some(inputs.vcf);
                args.reference_sequence = Some(inputs.reference_sequence);
                args.pia = pia;
            }
            Command::PiaToFasta {
                inputs,
                pia_files,
                fasta,
                pia_selection,
            } => {
                args.step = Some(PiaToFasta);
                args.vcf = Some(inputs.vcf);
                args.reference_sequence = Some(inputs.reference_sequence);
                args.pia_files = pia_files;
                args.fasta = fasta;
                args.pia.selection = pia_selection;
            }
            Command::HaplotypePlacer {
                haplotype_1,
                haplotype_2,
                consensus_genomes,
                reference_sequence,
                placer,
            } => {
                args.step = Some(HaplotypePlacer);
                args.haplotype_1 = haplotype_1;
                args.haplotype_2 = haplotype_2;
                args.consensus_genomes = Some(consensus_genomes);
                args.reference_sequence = reference_sequence;
                args.placer = placer;
            }
            Command::IdentifyCrossovers { vcf } => {
                args.step = Some(IdentifyCrossovers);
                args.vcf = Some(vcf);
            }
            Command::VcfToFasta { inputs, .. } => {
                args.step = Some(VcfToFasta);
                args.consensus_fasta = Some(inputs);
            }
        }
        args
    }
}

/// Steps of the HaplotypeTools pipeline, in execution order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HaplotypeToolsStep {
    PhaseVcf,
    PhasedVcfToPia,
    PiaToFasta,
    HaplotypePlacer,
    IdentifyCrossovers,
    VcfToFasta,
}

impl HaplotypeToolsStep {
    pub fn output_dir(self, run_dir: &Path) -> PathBuf {
        let folder = match self {
            HaplotypeToolsStep::PhaseVcf => "haplotypetools-phase",
            HaplotypeToolsStep::PhasedVcfToPia => "haplotypetools-vcf2pia",
            HaplotypeToolsStep::PiaToFasta => "haplotypetools-pia2fa",
            HaplotypeToolsStep::HaplotypePlacer => "haplotypetools-hp",
            HaplotypeToolsStep::IdentifyCrossovers => "haplotypetools-xo",
            HaplotypeToolsStep::VcfToFasta => "haplotypetools-vcf2fa",
        };
        run_dir.join(folder)
    }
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
    pub crossovers: Option<&'a str>,
    pub consensus_fasta: Option<&'a ConsensusInputs>,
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
        phased_vcf_paths(self.vcf_list, phased_vcf)
    }
}

pub fn phased_vcf_paths<'a>(vcf_list: &'a str, phased_vcf: Option<&'a Path>) -> Vec<&'a Path> {
    if let Some(path) = phased_vcf {
        vec![path]
    } else {
        vcf_list.split(',').map(Path::new).collect()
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
    use HaplotypeToolsStep::{
        HaplotypePlacer, IdentifyCrossovers, PhaseVcf, PhasedVcfToPia, PiaToFasta,
    };

    let default_pipeline = args.step.is_none();
    let steps = args.requested_steps();
    let run_phase = steps.contains(&PhaseVcf);
    let run_pia = steps.contains(&PhasedVcfToPia);
    let run_fasta = steps.contains(&PiaToFasta);
    let run_crossovers = steps.contains(&IdentifyCrossovers);
    let reference = args.reference_sequence.as_deref();
    let missing = |message| io::Error::new(io::ErrorKind::InvalidInput, message);

    let pia_files = if run_fasta && !run_pia {
        args.pia_files.iter().map(Path::new).collect()
    } else {
        Vec::new()
    };

    let placement = if steps.contains(&HaplotypePlacer) {
        let standalone_pairs = if run_fasta {
            Vec::new()
        } else {
            if args.haplotype_1.len() != args.haplotype_2.len() {
                return Err(missing(
                    "hp requires matching --haplotype-1 and --haplotype-2 FASTA lists",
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
            .ok_or_else(|| missing("--consensus-genomes (-n) is required for hp"))?;
        Some(PlacementInputs {
            consensus,
            reference,
            standalone_pairs,
        })
    } else {
        None
    };

    let require_vcfs = || {
        args.vcf
            .as_deref()
            .ok_or_else(|| missing("--vcf (-v) is required for the selected steps"))
    };
    let sequence_inputs = if run_phase || run_pia || run_fasta {
        let vcf_list = require_vcfs()?;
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

    let crossovers = if run_crossovers {
        Some(require_vcfs()?)
    } else {
        phase
            .as_ref()
            .filter(|phase| default_pipeline && phase.samples.len() >= 2)
            .map(|phase| phase.vcf_list)
    };

    Ok(ValidatedInputs {
        phase,
        pia: sequence_inputs.filter(|_| run_pia),
        fasta: sequence_inputs.filter(|_| run_fasta),
        pia_files,
        placement,
        crossovers,
        consensus_fasta: args.consensus_fasta.as_ref(),
    })
}

/// Validate phasing paths and pair each VCF sample with one BAM in input order.
fn validate_phase_inputs<'a>(
    args: &'a Args,
    vcf_list: &'a str,
    logger: &Logger,
) -> Vec<SampleInput<'a>> {
    let Some(bam) = args.bam.as_deref() else {
        logger.error("Error: --bam is required for phasing.");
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
    use clap::error::ErrorKind;

    #[test]
    fn all_enables_placement_with_a_consensus_manifest() {
        use HaplotypeToolsStep::*;

        let all = [
            "HaplotypeTools",
            "all",
            "-v",
            "calls.vcf",
            "-b",
            "reads.bam",
            "-r",
            "reference.fasta",
        ];
        let args = Args::from(Cli::try_parse_from(all).unwrap());
        assert_eq!(
            args.requested_steps(),
            [PhaseVcf, PhasedVcfToPia, PiaToFasta]
        );

        let args = Args::from(
            Cli::try_parse_from(all.into_iter().chain(["-n", "consensus.tsv"])).unwrap(),
        );
        assert_eq!(
            args.requested_steps(),
            [PhaseVcf, PhasedVcfToPia, PiaToFasta, HaplotypePlacer]
        );
    }

    #[test]
    fn standalone_commands_have_distinct_required_inputs() {
        let args = Args::from(
            Cli::try_parse_from(["HaplotypeTools", "xo", "-v", "first.vcf,second.vcf"]).unwrap(),
        );
        assert_eq!(
            args.requested_steps(),
            [HaplotypeToolsStep::IdentifyCrossovers]
        );

        let error = Cli::try_parse_from([
            "HaplotypeTools",
            "xo",
            "-v",
            "phased.vcf",
            "-b",
            "reads.bam",
        ])
        .unwrap_err();
        assert_eq!(error.kind(), ErrorKind::UnknownArgument);

        let error = Cli::try_parse_from([
            "HaplotypeTools",
            "pia2fa",
            "-v",
            "phased.vcf",
            "-r",
            "reference.fasta",
        ])
        .unwrap_err();
        assert_eq!(error.kind(), ErrorKind::MissingRequiredArgument);
    }
}
