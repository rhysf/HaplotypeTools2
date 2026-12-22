use crate::args::{Args, HaplotypeToolsStep};
use crate::logger::Logger;
use crate::output_files::{create_work_dir, publish_outputs};
use crate::read_fasta::read_fasta;
use crate::read_vcf::{PhasedInput, is_sequence};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

type Span = (usize, usize);
type SampleBlocks = HashMap<String, HashMap<String, PhaseBlock>>;

struct PiaTable<'a> {
    path: &'a Path,
    spans: BTreeMap<String, Vec<Span>>,
}

struct PhaseBlock {
    start: usize,
    end: usize,
    edits: Vec<Edit>,
}

struct Edit {
    position: usize,
    reference: Vec<u8>,
    alleles: [Vec<u8>; 2],
}

struct Sample {
    name: String,
    blocks: HashMap<String, Vec<PhaseBlock>>,
}

pub struct HaplotypePair {
    pub first: PathBuf,
    pub second: PathBuf,
}

pub fn run(
    args: &Args,
    reference_path: &Path,
    vcfs: &[&Path],
    tables: &[&Path],
    logger: &Logger,
) -> io::Result<Vec<HaplotypePair>> {
    let tables = tables
        .iter()
        .map(|path| PiaTable::read(path))
        .collect::<io::Result<Vec<_>>>()?;
    let contigs: HashSet<_> = tables
        .iter()
        .flat_map(|table| table.spans.keys().map(String::as_str))
        .collect();
    let reference = read_fasta(reference_path, |name| contigs.contains(name)).map_err(|error| {
        io::Error::new(
            error.kind(),
            format!("Cannot read FASTA '{}': {error}", reference_path.display()),
        )
    })?;
    for table in &tables {
        table.validate_spans(&reference)?;
    }

    let selection = if args.fasta_samples.is_empty() {
        &args.pia_samples
    } else {
        &args.fasta_samples
    };
    let samples = read_samples(vcfs, selection, &reference, args.fasta_include_indels)?;
    let output_dir = args.step_output_dir(HaplotypeToolsStep::PiaToFasta);
    let work_dir = create_work_dir(&output_dir)?;
    let result = (|| {
        let mut pairs = Vec::new();
        for (sample_index, sample) in samples.iter().enumerate() {
            for table in &tables {
                let first = work_dir.join("haplotype-1.fasta");
                let second = work_dir.join("haplotype-2.fasta");
                let count = write_pairs(table, sample, &reference, [&first, &second], args)?;
                let basename = table.path.file_name().unwrap_or_default().to_string_lossy();
                let stem = if samples.len() == 1 {
                    basename.into_owned()
                } else {
                    let name = sample
                        .name
                        .replace('%', "%25")
                        .replace('/', "%2F")
                        .replace('\\', "%5C");
                    format!("{basename}-sample-{}-{name}", sample_index + 1)
                };
                let [first_out, second_out] = publish_outputs(
                    &output_dir,
                    &stem,
                    [(&first, "_1.fasta"), (&second, "_2.fasta")],
                )?;
                fs::remove_file(first)?;
                fs::remove_file(second)?;
                logger.information(&format!(
                    "Wrote {count} haplotype pair(s) for {} to {} and {}",
                    sample.name,
                    first_out.display(),
                    second_out.display()
                ));
                pairs.push(HaplotypePair {
                    first: first_out,
                    second: second_out,
                });
            }
        }
        Ok(pairs)
    })();
    if let Err(error) = fs::remove_dir_all(&work_dir) {
        logger.warning(&format!(
            "Could not remove FASTA staging directory '{}': {error}",
            work_dir.display()
        ));
    }
    result
}

impl<'a> PiaTable<'a> {
    fn read(path: &'a Path) -> io::Result<Self> {
        let file = File::open(path).map_err(|error| {
            io::Error::new(
                error.kind(),
                format!("Cannot open PIA table '{}': {error}", path.display()),
            )
        })?;
        let mut spans = BTreeMap::<String, Vec<Span>>::new();
        for (index, line) in BufReader::new(file).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let invalid_row = || {
                invalid(format!(
                    "'{}' line {} must contain contig, start, end in one-based inclusive coordinates",
                    path.display(),
                    index + 1
                ))
            };
            let fields: Vec<_> = line.split('\t').collect();
            let &[contig, start, end] = fields.as_slice() else {
                return Err(invalid_row());
            };
            let start = start.parse::<usize>().map_err(|_| invalid_row())?;
            let end = end.parse::<usize>().map_err(|_| invalid_row())?;
            if contig.is_empty() || start == 0 || end < start {
                return Err(invalid_row());
            }
            spans
                .entry(contig.to_owned())
                .or_default()
                .push((start, end));
        }
        for spans in spans.values_mut() {
            spans.sort_unstable();
            spans.dedup();
        }
        Ok(Self { path, spans })
    }

    fn validate_spans(&self, reference: &HashMap<String, Vec<u8>>) -> io::Result<()> {
        for (contig, spans) in &self.spans {
            let Some(sequence) = reference.get(contig) else {
                return Err(invalid(format!(
                    "PIA contig '{contig}' in '{}' is absent from the reference",
                    self.path.display()
                )));
            };
            for &(start, end) in spans {
                if end > sequence.len() {
                    return Err(invalid(format!(
                        "PIA interval {contig}:{start}-{end} in '{}' exceeds the reference length {}",
                        self.path.display(),
                        sequence.len()
                    )));
                }
            }
        }
        Ok(())
    }
}

fn read_samples(
    paths: &[&Path],
    selection: &[String],
    reference: &HashMap<String, Vec<u8>>,
    include_indels: bool,
) -> io::Result<Vec<Sample>> {
    let inputs = paths
        .iter()
        .map(|path| PhasedInput::open(path))
        .collect::<io::Result<Vec<_>>>()?;
    let available: HashSet<_> = inputs.iter().flat_map(|input| &input.samples).collect();
    for name in selection {
        if !available.contains(name) {
            return Err(invalid(format!(
                "FASTA sample '{name}' is absent from the phased VCF headers"
            )));
        }
    }

    let mut samples = Vec::new();
    for input in inputs {
        let names = input.samples.clone();
        let selected: Vec<_> = names
            .iter()
            .map(|name| selection.is_empty() || selection.contains(name))
            .collect();
        let mut sample_blocks: Vec<_> = (0..names.len()).map(|_| SampleBlocks::new()).collect();
        input.visit_calls(&selected, |index, call| {
            let Some(sequence) = reference.get(call.contig) else {
                return Ok(());
            };
            let context = || {
                format!(
                    "{}:{} for sample '{}'",
                    call.contig, call.position, names[index]
                )
            };
            let position = usize::try_from(call.position)
                .ok()
                .filter(|pos| *pos <= sequence.len())
                .ok_or_else(|| {
                    invalid(format!(
                        "Phased position {} is outside the reference",
                        context()
                    ))
                })?;
            let block = sample_blocks[index]
                .entry(call.contig.to_owned())
                .or_default()
                .entry(call.pid.to_owned())
                .or_insert_with(|| PhaseBlock {
                    start: position,
                    end: position,
                    edits: Vec::new(),
                });
            block.start = block.start.min(position);
            block.end = block.end.max(position);

            let alleles: Vec<_> = std::iter::once(call.reference)
                .chain(call.alternates.split(','))
                .collect();
            let [a, b] = call.genotype;
            let [Some(a), Some(b)] = [alleles.get(a), alleles.get(b)] else {
                return Err(invalid(format!(
                    "Phased allele index at {} is outside REF and ALT",
                    context()
                )));
            };
            let reference = call.reference.as_bytes().to_ascii_uppercase();
            let alternates = [
                a.as_bytes().to_ascii_uppercase(),
                b.as_bytes().to_ascii_uppercase(),
            ];
            if !is_sequence(&reference) || alternates.iter().any(|allele| !is_sequence(allele)) {
                return Ok(());
            }
            if !include_indels
                && alternates
                    .iter()
                    .any(|allele| allele.len() != reference.len())
            {
                return Ok(());
            }
            let offset = position - 1;
            if !sequence
                .get(offset..offset + reference.len())
                .is_some_and(|bases| bases.eq_ignore_ascii_case(&reference))
            {
                return Err(invalid(format!(
                    "VCF REF at {} does not match the reference FASTA",
                    context()
                )));
            }
            block.edits.push(Edit {
                position,
                reference,
                alleles: alternates,
            });
            Ok(())
        })?;

        for ((name, blocks), selected) in names.into_iter().zip(sample_blocks).zip(selected) {
            if selected {
                let blocks = blocks
                    .into_iter()
                    .map(|(contig, by_pid)| {
                        let mut blocks: Vec<_> = by_pid.into_iter().collect();
                        blocks.sort_unstable_by(|(a_pid, a), (b_pid, b)| {
                            (a.start, a.end, a_pid).cmp(&(b.start, b.end, b_pid))
                        });
                        for (_, block) in &mut blocks {
                            block.edits.sort_by_key(|edit| edit.position);
                        }
                        (contig, blocks.into_iter().map(|(_, block)| block).collect())
                    })
                    .collect();
                samples.push(Sample { name, blocks });
            }
        }
    }
    Ok(samples)
}

fn write_pairs(
    table: &PiaTable<'_>,
    sample: &Sample,
    reference: &HashMap<String, Vec<u8>>,
    paths: [&Path; 2],
    args: &Args,
) -> io::Result<usize> {
    let mut first = BufWriter::new(File::create_new(paths[0])?);
    let mut second = BufWriter::new(File::create_new(paths[1])?);
    let mut count = 0;

    for (contig, spans) in &table.spans {
        let Some(blocks) = sample.blocks.get(contig) else {
            continue;
        };
        let mut remaining = blocks.iter().peekable();
        let mut active = Vec::new();
        let mut seen = HashMap::new();
        for &(pia_start, pia_end) in spans {
            active.retain(|block: &&PhaseBlock| block.end >= pia_start);
            while remaining.peek().is_some_and(|block| block.start <= pia_end) {
                let block = remaining.next().expect("block was just peeked");
                if block.end >= pia_start {
                    active.push(block);
                }
            }
            for block in &active {
                let start = pia_start.max(block.start);
                let end = pia_end.min(block.end);
                if start > end {
                    continue;
                }
                let [hap1, hap2] = build_pair(&reference[contig], (start, end), &block.edits)
                    .map_err(|error| {
                        invalid(format!(
                            "Sample '{}' at {contig}:{start}-{end}: {error}",
                            sample.name
                        ))
                    })?;
                if hap1.len().min(hap2.len()) < args.fasta_min_length
                    || (args.fasta_exclude_identical && hap1 == hap2)
                {
                    continue;
                }

                let occurrence = seen.entry((start, end)).or_insert(0);
                *occurrence += 1;
                let mut id = format!("{contig}_{start}_{end}");
                if *occurrence > 1 {
                    id.push_str(&format!("_block{occurrence}"));
                }
                write_sequence(&mut first, &id, &hap1)?;
                write_sequence(&mut second, &id, &hap2)?;
                count += 1;
            }
        }
    }
    first.flush()?;
    second.flush()?;
    Ok(count)
}

fn build_pair(reference: &[u8], (start, end): Span, edits: &[Edit]) -> io::Result<[Vec<u8>; 2]> {
    let offset = start - 1;
    let mut sequences = [Vec::new(), Vec::new()];
    let mut cursor = [offset; 2];
    let mut previous: [Option<&Edit>; 2] = [None; 2];
    let first = edits.partition_point(|edit| edit.position < start);
    for edit in edits[first..]
        .iter()
        .take_while(|edit| edit.position <= end)
    {
        let edit_start = edit.position - 1;
        let edit_end = edit_start + edit.reference.len();
        if edit_end > end {
            continue;
        }
        for haplotype in 0..2 {
            let allele = &edit.alleles[haplotype];
            if *allele == edit.reference {
                continue;
            }
            if edit_start < cursor[haplotype] {
                if previous[haplotype].is_some_and(|prior| {
                    prior.position == edit.position
                        && prior.reference == edit.reference
                        && prior.alleles[haplotype] == *allele
                }) {
                    continue;
                }
                return Err(invalid(format!(
                    "overlapping phased alleles at position {}",
                    edit.position
                )));
            }
            sequences[haplotype].extend_from_slice(&reference[cursor[haplotype]..edit_start]);
            sequences[haplotype].extend_from_slice(allele);
            cursor[haplotype] = edit_end;
            previous[haplotype] = Some(edit);
        }
    }
    for (sequence, cursor) in sequences.iter_mut().zip(cursor) {
        sequence.extend_from_slice(&reference[cursor..end]);
    }
    Ok(sequences)
}

fn write_sequence(writer: &mut impl Write, id: &str, sequence: &[u8]) -> io::Result<()> {
    writeln!(writer, ">{id}")?;
    for line in sequence.chunks(60) {
        writer.write_all(line)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn applies_insertions_and_deletions_in_reference_coordinates() {
        let edits = [
            Edit {
                position: 2,
                reference: b"A".to_vec(),
                alleles: [b"AT".to_vec(), b"A".to_vec()],
            },
            Edit {
                position: 4,
                reference: b"AA".to_vec(),
                alleles: [b"AA".to_vec(), b"A".to_vec()],
            },
            Edit {
                position: 6,
                reference: b"A".to_vec(),
                alleles: [b"C".to_vec(), b"G".to_vec()],
            },
        ];
        let [one, two] = build_pair(b"AAAAAAA", (1, 7), &edits).unwrap();
        assert_eq!(one, b"AATAAACA");
        assert_eq!(two, b"AAAAGA");
    }
}
