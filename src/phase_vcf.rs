use crate::args::{Args, HaplotypeToolsStep, SampleInput};
use crate::assign_reads;
use crate::logger::Logger;
use crate::merge_vcf;
use crate::output_files::{create_work_dir, publish_outputs};
use crate::phase_summary::{AgreementTally, RunSummary, write_agreement_tally};
use crate::read_bam;
use crate::read_vcf::{PID_HEADER, sample_names_from_vcf_header};
use crate::validate_phase::{self, Thresholds};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::collections::{BTreeMap, HashSet};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroU64;
use std::path::{Path, PathBuf};

struct PreparedInput<'a> {
    vcf: &'a str,
    directory: PathBuf,
    windows: Vec<VcfWindow>,
    first_sample: usize,
    samples: &'a [SampleInput<'a>],
}

pub fn run(
    args: &Args,
    vcf_list: &str,
    samples: &[SampleInput<'_>],
    logger: &Logger,
) -> io::Result<PathBuf> {
    let output_dir = args.step_output_dir(HaplotypeToolsStep::PhaseVcf);
    let thresholds = Thresholds {
        minimum_depth: args.min_read_depth,
        cutoff_percent: args.cutoff_percent,
    };
    let inputs: Vec<_> = vcf_list.split(',').collect();
    let work_dir = create_work_dir(&output_dir).map_err(|error| {
        io::Error::new(
            error.kind(),
            format!(
                "Cannot create phasing temporary directory in '{}': {error}",
                output_dir.display()
            ),
        )
    })?;
    let mut prepared = Vec::new();
    let mut first_sample = 0;

    for (index, &vcf) in inputs.iter().enumerate() {
        let directory = if inputs.len() == 1 {
            work_dir.clone()
        } else {
            work_dir.join((index + 1).to_string())
        };
        let sample_count = sample_names_from_vcf_header(vcf)?.len();
        let end_sample = first_sample + sample_count;
        let input_samples = samples.get(first_sample..end_sample).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "VCF sample count changed during preparation",
            )
        })?;

        fs::create_dir_all(&directory)?;
        let windows =
            split_vcf(Path::new(vcf), &directory, args.window_size.get()).map_err(|error| {
                io::Error::new(
                    error.kind(),
                    format!(
                        "Cannot split '{}' into '{}': {error}",
                        vcf,
                        directory.display()
                    ),
                )
            })?;
        logger.information(&format!(
            "Wrote {} VCF window(s) from {vcf} to {}",
            windows.len(),
            directory.display()
        ));

        prepared.push(PreparedInput {
            vcf,
            directory,
            windows,
            first_sample,
            samples: input_samples,
        });
        first_sample = end_sample;
    }

    let window_count = prepared
        .iter()
        .flat_map(|input| {
            input
                .windows
                .iter()
                .map(|window| (&window.contig, window.start))
        })
        .collect::<HashSet<_>>()
        .len();
    let workers = args.threads.get().min(window_count);
    let pool = (workers > 1)
        .then(|| ThreadPoolBuilder::new().num_threads(workers).build())
        .transpose()
        .map_err(|error| io::Error::other(format!("Cannot start window workers: {error}")))?;

    for input in &prepared {
        for (sample_index, sample) in input.samples.iter().enumerate() {
            let alignments = input
                .directory
                .join("alignments")
                .join((sample_index + 1).to_string());
            read_bam::split_bam(
                Path::new(sample.bam),
                &alignments,
                &input.windows,
                pool.as_ref(),
            )
            .map_err(|error| {
                io::Error::new(
                    error.kind(),
                    format!(
                        "Cannot split BAM '{}' for sample '{}': {error}",
                        sample.bam, sample.sample_name
                    ),
                )
            })?;
            logger.information(&format!(
                "Wrote {} alignment window(s) for {} from {} to {} with {} worker(s)",
                input.windows.len(),
                sample.sample_name,
                sample.bam,
                alignments.display(),
                workers.max(1).min(input.windows.len()),
            ));
        }
    }

    let basename = Path::new(inputs[0])
        .file_name()
        .unwrap_or_default()
        .to_string_lossy();
    let merged_suffix = if inputs.len() > 1 { "-merged" } else { "" };
    let stem = format!(
        "{basename}{merged_suffix}-HT-c-{}-m-{}-w-{}",
        args.cutoff_percent, args.min_read_depth, args.window_size
    );
    let temporary_path = work_dir.join("phased.vcf.tmp");
    let temporary_report = work_dir.join("phase-summary.tmp");
    let temporary_tally = work_dir.join("phase-agreement.tmp");
    let mut writer = BufWriter::new(File::create_new(&temporary_path)?);
    let result: io::Result<RunSummary> = (|| {
        let (summary, agreement) = merge_windows(
            &mut writer,
            &prepared,
            samples,
            thresholds,
            pool.as_ref(),
            logger,
        )?;
        writer.flush()?;

        let mut report = BufWriter::new(File::create_new(&temporary_report)?);
        summary.write_report(&mut report)?;
        report.flush()?;
        let mut tally = BufWriter::new(File::create_new(&temporary_tally)?);
        write_agreement_tally(&mut tally, &agreement)?;
        tally.flush()?;
        Ok(summary)
    })();
    drop(writer);
    let summary = result.inspect_err(|_| {
        for path in [&temporary_path, &temporary_report, &temporary_tally] {
            let _ = fs::remove_file(path);
        }
    })?;
    let staged_outputs = [
        (temporary_report.as_path(), ".summary"),
        (temporary_tally.as_path(), "-Tally-agree-disagree.tab"),
        (temporary_path.as_path(), ".vcf"),
    ];
    let [report_path, tally_path, final_path] = publish_outputs(&output_dir, &stem, staged_outputs)
        .map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "Cannot publish phasing outputs in '{}': {error}",
                    output_dir.display()
                ),
            )
        })?;

    if args.keep_intermediates {
        for (path, _) in staged_outputs {
            if let Err(error) = fs::remove_file(path) {
                logger.warning(&format!(
                    "Could not remove staged file '{}': {error}",
                    path.display()
                ));
            }
        }
        logger.information(&format!(
            "Kept phasing intermediates in {}",
            work_dir.display()
        ));
    } else if let Err(error) = fs::remove_dir_all(&work_dir) {
        logger.warning(&format!(
            "Could not remove phasing intermediates in '{}': {error}",
            work_dir.display()
        ));
    }

    logger.information(&format!("Wrote phased VCF to {}", final_path.display()));
    logger.information(&format!("Wrote summary to {}", report_path.display()));
    logger.information(&format!(
        "Wrote combined agreement tally to {}",
        tally_path.display()
    ));
    logger.information(&summary.terminal_report());
    Ok(final_path)
}

fn merge_windows(
    writer: &mut impl Write,
    inputs: &[PreparedInput<'_>],
    samples: &[SampleInput<'_>],
    thresholds: Thresholds,
    pool: Option<&ThreadPool>,
    logger: &Logger,
) -> io::Result<(RunSummary, AgreementTally)> {
    let header_paths = inputs.iter().map(|input| {
        let basename = Path::new(input.vcf)
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        input.directory.join(format!("{basename}-header"))
    });
    let contigs = inputs
        .iter()
        .flat_map(|input| input.windows.iter().map(|window| window.contig.clone()));
    let contig_order = merge_vcf::write_header(writer, header_paths, contigs, samples)?;
    let mut window_groups = BTreeMap::<_, Vec<_>>::new();
    for input in inputs {
        for window in &input.windows {
            let rank = contig_order
                .get(&window.contig)
                .copied()
                .unwrap_or(usize::MAX);
            window_groups
                .entry((rank, window.contig.as_str(), window.start))
                .or_default()
                .push((input, window));
        }
    }

    let window_groups: Vec<_> = window_groups.into_values().collect();
    let workers = pool.map_or(1, ThreadPool::current_num_threads);
    logger.information(&format!(
        "Phasing {} window group(s) with {workers} worker(s)",
        window_groups.len()
    ));

    let mut summary = RunSummary::default();
    let mut agreement = AgreementTally::new();
    let phase_group = |group: &Vec<(&PreparedInput<'_>, &VcfWindow)>| {
        let mut fragments = Vec::new();
        let mut agreement = AgreementTally::new();
        for &(input, window) in group {
            let records = phase_window(input, window, thresholds, &mut agreement)?;
            fragments.push((input.first_sample, records));
        }
        Ok::<_, io::Error>((fragments, agreement))
    };

    // Limit the number of processed windows held in memory, and write their
    // results in genomic order regardless of the order the workers finish.
    for batch in window_groups.chunks(workers) {
        let phased = if let Some(pool) = pool {
            pool.install(|| batch.par_iter().map(phase_group).collect::<Vec<_>>())
        } else {
            batch.iter().map(phase_group).collect()
        };
        for result in phased {
            let (fragments, tally) = result?;
            for (percent, count) in tally {
                *agreement.entry(percent).or_default() += count;
            }
            let window_summary = merge_vcf::write_window(writer, fragments, samples.len())?;
            summary.add_window(window_summary);
        }
    }
    Ok((summary, agreement))
}

fn phase_window(
    input: &PreparedInput<'_>,
    window: &VcfWindow,
    thresholds: Thresholds,
    agreement: &mut AgreementTally,
) -> io::Result<Vec<merge_vcf::WindowRecord>> {
    let filename = window.vcf_filename(Path::new(input.vcf));
    let vcf_window = input.directory.join(&filename);
    let mut records = merge_vcf::read_window(&vcf_window, input.samples.len())?;
    for (index, sample) in input.samples.iter().enumerate() {
        let sample_dir = (index + 1).to_string();
        let alignments = input.directory.join("alignments").join(&sample_dir);
        let alignment =
            read_bam::alignment_path(Path::new(sample.bam), &alignments, &window.file_label());
        let phased_dir = input.directory.join("phased").join(sample_dir);
        fs::create_dir_all(&phased_dir)?;
        let stem = format!("{filename}-phased-{index}");
        let phased = phased_dir.join(&stem);
        let assigned = phased_dir.join(format!("{stem}-and-assigned.tab"));
        let tally = phased_dir.join(format!(
            "{stem}-Tally-agree-disagree-{}-MD-{}-pc_cutoff.tab",
            thresholds.minimum_depth,
            f64::from(thresholds.cutoff_percent) / 100.0,
        ));
        let result =
            assign_reads::assign_window(&vcf_window, &alignment, &phased, index).and_then(|()| {
                validate_phase::validate_window(
                    &phased,
                    &assigned,
                    &tally,
                    index,
                    window.start,
                    thresholds,
                )
            });
        let (assignments, tally) = result.map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "Cannot phase sample '{}' in '{}': {error}",
                    sample.sample_name,
                    vcf_window.display()
                ),
            )
        })?;
        for (percent, count) in tally {
            *agreement.entry(percent).or_default() += count;
        }
        merge_vcf::apply_assignments(
            &mut records,
            assignments,
            index,
            input.first_sample + index,
            window.start,
        )?;
    }
    Ok(records)
}

pub struct VcfWindow {
    pub contig: String,
    pub start: u64,
    pub stop: u128,
}

impl VcfWindow {
    fn vcf_filename(&self, vcf: &Path) -> String {
        let basename = vcf.file_name().unwrap_or_default().to_string_lossy();
        format!("{basename}-{}", self.file_label())
    }

    pub fn file_label(&self) -> String {
        let contig = self
            .contig
            .replace('%', "%25")
            .replace('/', "%2F")
            .replace('\\', "%5C");
        format!("{contig}-{}-{}", self.start, self.stop)
    }
}

struct OpenWindow {
    contig: String,
    start: u64,
    writer: BufWriter<File>,
}

fn split_vcf(input: &Path, output_dir: &Path, window_size: u64) -> io::Result<Vec<VcfWindow>> {
    let source = BufReader::new(File::open(input)?);
    let basename = input.file_name().unwrap_or_default().to_string_lossy();
    let mut header = BufWriter::new(File::create_new(
        output_dir.join(format!("{basename}-header")),
    )?);
    let mut column_count = None;
    let mut window: Option<OpenWindow> = None;
    let mut windows = Vec::new();
    let mut written_windows = HashSet::new();

    for (index, line) in source.lines().enumerate() {
        let line = line?;
        let invalid = |message| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {}: {message}", index + 1),
            )
        };

        if line.is_empty() {
            continue;
        }

        let Some(expected_columns) = column_count else {
            if line.starts_with("#CHROM\t") {
                column_count = Some(line.split('\t').count());
                writeln!(header, "{PID_HEADER}\n{line}")?;
            } else if let Some(metadata) = line.strip_prefix("##") {
                if !is_old_phase_header(metadata) {
                    writeln!(header, "{line}")?;
                }
            } else {
                return Err(invalid("expected VCF header before the first record"));
            }
            continue;
        };

        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != expected_columns || fields.len() < 10 || fields[0].is_empty() {
            return Err(invalid("record does not match the VCF header"));
        }
        let contig = fields[0];
        let position = fields[1]
            .parse::<NonZeroU64>()
            .map_err(|_| invalid("POS must be a positive integer"))?
            .get();

        // VCF positions are one-based. The window label 0-N covers positions 1 through N.
        let start = ((position - 1) / window_size) * window_size;
        if !window
            .as_ref()
            .is_some_and(|current| current.contig == contig && current.start == start)
        {
            if let Some(mut previous) = window.take() {
                previous.writer.flush()?;
            }

            let bounds = VcfWindow {
                contig: contig.to_owned(),
                start,
                stop: u128::from(start) + u128::from(window_size),
            };
            let path = output_dir.join(bounds.vcf_filename(input));
            let file = if written_windows.insert(path.clone()) {
                windows.push(bounds);
                File::create_new(path)?
            } else {
                OpenOptions::new().append(true).open(path)?
            };
            window = Some(OpenWindow {
                contig: contig.to_owned(),
                start,
                writer: BufWriter::new(file),
            });
        }

        let writer = &mut window
            .as_mut()
            .expect("window opened for this record")
            .writer;
        write_record(writer, &fields).map_err(|error| {
            io::Error::new(error.kind(), format!("line {}: {error}", index + 1))
        })?;
    }

    if column_count.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing #CHROM header",
        ));
    }
    header.flush()?;
    if let Some(mut last) = window {
        last.writer.flush()?;
    }
    Ok(windows)
}

fn is_old_phase_header(metadata: &str) -> bool {
    metadata.starts_with("FORMAT=<ID=PID,") || metadata.starts_with("FORMAT=<ID=PGT,")
}

fn write_record(writer: &mut impl Write, fields: &[&str]) -> io::Result<()> {
    write!(
        writer,
        "{}\t{}\t{}\t{}\t",
        fields[0],
        fields[1],
        fields[2],
        fields[3..8].join("\t")
    )?;

    let format_fields: Vec<_> = fields[8].split(':').collect();
    let retained: Vec<_> = format_fields
        .iter()
        .enumerate()
        .filter(|(_, field)| !matches!(**field, "PID" | "PGT"))
        .map(|(index, _)| index)
        .collect();
    let format = retained
        .iter()
        .map(|&index| format_fields[index])
        .collect::<Vec<_>>()
        .join(":");
    write!(writer, "{format}")?;

    for sample in &fields[9..] {
        let values: Vec<_> = sample.split(':').collect();
        if values.len() > format_fields.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "sample has more fields than FORMAT",
            ));
        }
        let value = if values.len() < format_fields.len() {
            // Perl represents a short sample as explicitly missing at each retained field.
            vec!["."; retained.len()].join(":")
        } else {
            retained
                .iter()
                .map(|&index| values[index])
                .collect::<Vec<_>>()
                .join(":")
                .replace('|', "/")
        };
        write!(writer, "\t{value}")?;
    }
    writeln!(writer)
}
