use crate::args::SampleInput;
use crate::logger::Logger;
use crate::output_files::{create_numbered_dir, sample_labels};
use crate::read_vcf::{PhasedCall, PhasedInput, is_sequence};
use std::collections::{BTreeMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

const CONVERSION_DISTANCE: u64 = 1_000;
const FLANK_DISTANCE: u64 = 10_000;
const MIN_FLANK_MARKERS: usize = 3;

const COUNTS_HEADER: &str = "Overlapping_Groups\tShared_Phased_Hets\tInformative_Hets\tPhase_Switches\tLikely_Gene_Conversion\tMeiosis_Candidates\tUnresolved";

#[derive(PartialEq, Eq)]
struct Site {
    pid: String,
    reference: String,
    alleles: [String; 2],
}

struct Sample<'a> {
    name: String,
    source: &'a Path,
    original_source: &'a Path,
    // None marks a position with conflicting phased heterozygous calls.
    contigs: BTreeMap<String, BTreeMap<u64, Option<Site>>>,
}

impl Sample<'_> {
    fn add_call(&mut self, call: PhasedCall<'_>) -> io::Result<()> {
        if call.genotype[0] == call.genotype[1] {
            return Ok(());
        }

        let mut alleles = [String::new(), String::new()];
        for (allele, index) in alleles.iter_mut().zip(call.genotype) {
            let sequence = if index == 0 {
                Some(call.reference)
            } else {
                call.alternates.split(',').nth(index - 1)
            };
            *allele = sequence
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "'{}' sample '{}' has an invalid allele index at {}:{}",
                            self.source.display(),
                            self.name,
                            call.contig,
                            call.position,
                        ),
                    )
                })?
                .to_ascii_uppercase();
        }
        let reference = call.reference.to_ascii_uppercase();
        if alleles[0] == alleles[1]
            || !is_sequence(reference.as_bytes())
            || !alleles.iter().all(|allele| is_sequence(allele.as_bytes()))
        {
            return Ok(());
        }

        let site = Site {
            pid: call.pid.to_owned(),
            reference,
            alleles,
        };
        self.contigs
            .entry(call.contig.to_owned())
            .or_default()
            .entry(call.position)
            .and_modify(|existing| {
                if existing.as_ref() != Some(&site) {
                    *existing = None;
                }
            })
            .or_insert(Some(site));
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Orientation {
    Same,
    Reversed,
}

impl Orientation {
    fn between(first: &Site, second: &Site) -> Option<Self> {
        if first.reference != second.reference {
            return None;
        }
        if first.alleles == second.alleles {
            return Some(Self::Same);
        }
        if first.alleles[0] == second.alleles[1] && first.alleles[1] == second.alleles[0] {
            return Some(Self::Reversed);
        }
        None
    }

    fn label(self) -> &'static str {
        match self {
            Self::Same => "Same",
            Self::Reversed => "Reversed",
        }
    }
}

struct SharedSite<'a> {
    position: u64,
    first: &'a Site,
    second: &'a Site,
}

#[derive(Default)]
struct Counts {
    groups: usize,
    shared: usize,
    informative: usize,
    switches: usize,
    conversion: usize,
    meiosis: usize,
    unresolved: usize,
}

impl std::fmt::Display for Counts {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            formatter,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.groups,
            self.shared,
            self.informative,
            self.switches,
            self.conversion,
            self.meiosis,
            self.unresolved
        )
    }
}

pub fn run(
    output_dir: &Path,
    paths: &[&Path],
    original_samples: Option<&[SampleInput<'_>]>,
    logger: &Logger,
) -> io::Result<()> {
    let mut seen = HashSet::new();
    let mut inputs = Vec::new();
    for path in paths {
        let input = PhasedInput::open(path)?;
        if !seen.insert(path.canonicalize()?) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Phased VCF '{}' was supplied more than once",
                    path.display()
                ),
            ));
        }
        inputs.push(input);
    }
    let sample_count: usize = inputs.iter().map(|input| input.samples.len()).sum();
    if sample_count < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "xo requires at least two phased VCF samples",
        ));
    }

    if original_samples.is_some_and(|samples| samples.len() != sample_count) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Phased VCF sample count differs from the phasing inputs",
        ));
    }

    let names: Vec<_> = match original_samples {
        Some(samples) => samples
            .iter()
            .map(|sample| sample.sample_name.as_str())
            .collect(),
        None => inputs
            .iter()
            .flat_map(|input| input.samples.iter().map(String::as_str))
            .collect(),
    };
    let mut labels = sample_labels(&names).into_iter();

    let mut samples = Vec::with_capacity(sample_count);
    for input in inputs {
        let start = samples.len();
        let selected = vec![true; input.samples.len()];
        samples.extend(
            labels
                .by_ref()
                .take(selected.len())
                .enumerate()
                .map(|(index, name)| Sample {
                    name,
                    source: input.path,
                    original_source: original_samples
                        .map_or(input.path, |samples| Path::new(samples[start + index].vcf)),
                    contigs: BTreeMap::new(),
                }),
        );
        input.visit_calls(&selected, |index, call| {
            samples[start + index].add_call(call)
        })?;
    }

    let run_dir = create_numbered_dir(output_dir, "crossovers")?;
    if let Err(error) = write_pairs(&samples, &run_dir, logger) {
        if let Err(cleanup) = fs::remove_dir_all(&run_dir) {
            logger.warning(&format!(
                "Could not remove '{}': {cleanup}",
                run_dir.display()
            ));
        }
        return Err(error);
    }
    Ok(())
}

fn tsv_path(path: &Path) -> String {
    path.display()
        .to_string()
        .replace('\\', "\\\\")
        .replace('\t', "\\t")
        .replace('\r', "\\r")
        .replace('\n', "\\n")
}

fn write_pairs(samples: &[Sample<'_>], run_dir: &Path, logger: &Logger) -> io::Result<()> {
    let samples_path = run_dir.join("samples.txt");
    let mut sample_map = BufWriter::new(File::create(&samples_path)?);
    writeln!(sample_map, "Sample\tVCF")?;
    for sample in samples {
        writeln!(
            sample_map,
            "{}\t{}",
            sample.name,
            tsv_path(sample.original_source)
        )?;
    }
    sample_map.flush()?;

    let summary_path = run_dir.join("Pairwise-Summary.tab");
    let mut summary = BufWriter::new(File::create(&summary_path)?);
    let header = format!("Pair\tSample_1\tSample_2\tVCF_1\tVCF_2\t{COUNTS_HEADER}");
    writeln!(summary, "{header}")?;

    let pairs = samples.len() * (samples.len() - 1) / 2;
    logger.information(&format!(
        "Comparing {} samples in {pairs} pairs",
        samples.len()
    ));
    for (i, first) in samples.iter().enumerate() {
        for second in &samples[i + 1..] {
            let pair = format!("{}_vs_{}", first.name, second.name);
            let pair_dir = create_numbered_dir(run_dir, &pair)?;
            let pair = pair_dir
                .file_name()
                .expect("pair directory has a name")
                .to_string_lossy();
            let counts = compare_pair(first, second, &pair_dir)?;
            let row = format!(
                "{pair}\t{}\t{}\t{}\t{}\t{counts}",
                first.name,
                second.name,
                tsv_path(first.source),
                tsv_path(second.source),
            );
            writeln!(summary, "{row}")?;
            fs::write(
                pair_dir.join("Phase-Summary.tab"),
                format!("{header}\n{row}\n"),
            )?;
            logger.information(&format!(
                "{} vs {}: {} phase switches ({} meiosis candidates, {} likely gene conversion, {} unresolved)",
                first.name, second.name, counts.switches, counts.meiosis, counts.conversion, counts.unresolved,
            ));
        }
    }
    summary.flush()?;
    logger.information(&format!(
        "Wrote crossover summary to {}",
        summary_path.display()
    ));
    Ok(())
}

fn compare_pair(first: &Sample<'_>, second: &Sample<'_>, pair_dir: &Path) -> io::Result<Counts> {
    let mut overlaps = BufWriter::new(File::create(pair_dir.join("Phase-Overlaps.tab"))?);
    let mut positions = BufWriter::new(File::create(pair_dir.join("Phase-Positions.tab"))?);
    let mut refined = BufWriter::new(File::create(pair_dir.join("Phase-Positions-Refined.tab"))?);
    writeln!(
        overlaps,
        "Contig\tPosition\tPID_1\tPID_2\tAlleles_1\tAlleles_2\tOrientation"
    )?;
    let switch_header =
        "Contig\tLeft_Position\tRight_Position\tPID_1\tPID_2\tLeft_Orientation\tRight_Orientation";
    writeln!(positions, "{switch_header}")?;
    writeln!(
        refined,
        "{switch_header}\tClassification\tLeft_Support\tRight_Support\tNearest_Switch_Distance"
    )?;

    let mut counts = Counts::default();
    for (contig, first_sites) in &first.contigs {
        let Some(second_sites) = second.contigs.get(contig) else {
            continue;
        };
        let mut groups = BTreeMap::<_, Vec<_>>::new();
        for (&position, first_site) in first_sites {
            if let (Some(first), Some(Some(second))) = (first_site, second_sites.get(&position)) {
                groups
                    .entry((first.pid.as_str(), second.pid.as_str()))
                    .or_default()
                    .push(SharedSite {
                        position,
                        first,
                        second,
                    });
            }
        }
        let mut groups: Vec<_> = groups
            .into_iter()
            .filter(|(_, sites)| sites.len() >= 2)
            .collect();
        groups.sort_unstable_by_key(|(_, sites)| sites[0].position);
        for ((pid_1, pid_2), sites) in groups {
            counts.groups += 1;
            counts.shared += sites.len();
            let mut informative = Vec::new();
            for site in sites {
                let orientation = Orientation::between(site.first, site.second);
                writeln!(
                    overlaps,
                    "{contig}\t{}\t{pid_1}\t{pid_2}\t{}|{}\t{}|{}\t{}",
                    site.position,
                    site.first.alleles[0],
                    site.first.alleles[1],
                    site.second.alleles[0],
                    site.second.alleles[1],
                    orientation.map_or("Different_Alleles", Orientation::label),
                )?;
                if let Some(orientation) = orientation {
                    informative.push((site.position, orientation));
                }
            }
            counts.informative += informative.len();
            let switches: Vec<_> = informative
                .windows(2)
                .enumerate()
                .filter_map(|(index, markers)| (markers[0].1 != markers[1].1).then_some(index + 1))
                .collect();
            counts.switches += switches.len();

            for (index, &right_index) in switches.iter().enumerate() {
                let (left_position, left_orientation) = informative[right_index - 1];
                let (right_position, right_orientation) = informative[right_index];
                let nearest = switches[..index]
                    .last()
                    .map(|&other| right_position - informative[other].0)
                    .into_iter()
                    .chain(
                        switches
                            .get(index + 1)
                            .map(|&other| informative[other].0 - right_position),
                    )
                    .min();
                let left_bound = right_position.saturating_sub(FLANK_DISTANCE);
                let right_bound = right_position.saturating_add(FLANK_DISTANCE);
                let left_support = right_index
                    - informative.partition_point(|&(position, _)| position < left_bound);
                let right_support = informative
                    .partition_point(|&(position, _)| position <= right_bound)
                    - right_index
                    - 1;
                let class = if nearest.is_some_and(|distance| distance < CONVERSION_DISTANCE) {
                    counts.conversion += 1;
                    "Crossover_likely_gene_conversion"
                } else if left_support >= MIN_FLANK_MARKERS && right_support >= MIN_FLANK_MARKERS {
                    counts.meiosis += 1;
                    "Crossover_meiosis_candidate"
                } else {
                    counts.unresolved += 1;
                    "Cross-over_unresolved"
                };
                let row = format!(
                    "{contig}\t{left_position}\t{right_position}\t{pid_1}\t{pid_2}\t{}\t{}",
                    left_orientation.label(),
                    right_orientation.label(),
                );
                writeln!(positions, "{row}")?;
                let nearest =
                    nearest.map_or_else(|| ".".to_owned(), |distance| distance.to_string());
                writeln!(
                    refined,
                    "{row}\t{class}\t{left_support}\t{right_support}\t{nearest}"
                )?;
            }
        }
    }
    overlaps.flush()?;
    positions.flush()?;
    refined.flush()?;
    Ok(counts)
}
