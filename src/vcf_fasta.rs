use crate::args::{ConsensusInputs, Heterozygotes};
use crate::logger::Logger;
use crate::output_files::{create_work_dir, folder_label, publish_outputs, sample_labels};
use crate::read_fasta::read_fasta;
use crate::read_vcf::is_sequence;
use rust_htslib::bcf::{Read, Reader};
use rust_htslib::errors::Error as HtsError;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

struct InputVcf<'a> {
    path: &'a Path,
    samples: Vec<Sample>,
}

const MANIFEST_NAME: &str = "Name_Type_Location_consensus_genomes.tab";

#[derive(PartialEq, Eq)]
enum Allele {
    Mask,
    Sequence(Vec<u8>),
}

#[derive(PartialEq, Eq)]
struct Edit {
    start: usize,
    end: usize,
    allele: Allele,
}

struct Sample {
    column: usize,
    name: String,
    edits: HashMap<String, Vec<Edit>>,
}

pub fn run(inputs: &ConsensusInputs, output_dir: &Path, logger: &Logger) -> io::Result<()> {
    let reference: BTreeMap<_, _> = read_fasta(&inputs.reference, |contig| {
        inputs
            .contig
            .as_deref()
            .is_none_or(|selected| contig == selected)
    })
    .map_err(|error| input_error(&inputs.reference, error))?
    .into_iter()
    .collect();
    if reference.is_empty() {
        return Err(invalid(format!(
            "Contig '{}' is absent from '{}'",
            inputs.contig.as_deref().unwrap_or_default(),
            inputs.reference.display()
        )));
    }

    let mut seen = HashSet::new();
    let mut vcfs = Vec::new();
    for path in &inputs.vcfs {
        if !seen.insert(
            path.canonicalize()
                .map_err(|error| input_error(path, error))?,
        ) {
            return Err(invalid(format!(
                "VCF '{}' was supplied more than once",
                path.display()
            )));
        }
        let samples = read_samples(path, inputs.sample.as_deref())?;
        if !samples.is_empty() {
            vcfs.push(InputVcf { path, samples });
        }
    }
    if vcfs.is_empty() {
        return Err(invalid(format!(
            "Sample '{}' is absent from all input VCFs",
            inputs.sample.as_deref().unwrap_or_default()
        )));
    }
    write_consensus(inputs, output_dir, &reference, vcfs, logger)
}

fn read_samples(path: &Path, selected: Option<&str>) -> io::Result<Vec<Sample>> {
    let reader = Reader::from_path(path).map_err(|error| input_error(path, error))?;
    let names = reader.header().samples();
    if names.is_empty() {
        return Err(invalid(format!(
            "No sample columns in '{}'",
            path.display()
        )));
    }

    let mut samples = Vec::new();
    for (column, name) in names.into_iter().enumerate() {
        let name = std::str::from_utf8(name).map_err(|error| input_error(path, error))?;
        if selected.is_none_or(|selected| selected == name) {
            samples.push(Sample {
                column,
                name: name.to_owned(),
                edits: HashMap::new(),
            });
        }
    }
    if let Some(name) = selected
        && samples.len() > 1
    {
        return Err(invalid(format!(
            "Sample '{name}' occurs more than once in '{}'",
            path.display()
        )));
    }
    Ok(samples)
}

fn read_edits(
    inputs: &ConsensusInputs,
    source: &mut InputVcf<'_>,
    reference: &BTreeMap<String, Vec<u8>>,
) -> io::Result<()> {
    let path = source.path;
    let mut reader = Reader::from_path(path).map_err(|error| input_error(path, error))?;
    let names = reader.header().samples();
    if source
        .samples
        .iter()
        .any(|sample| names.get(sample.column).copied() != Some(sample.name.as_bytes()))
    {
        return Err(invalid(format!(
            "Sample columns changed in '{}'",
            path.display()
        )));
    }

    for record in reader.records() {
        let record = record.map_err(|error| input_error(path, error))?;
        let rid = record
            .rid()
            .ok_or_else(|| invalid("VCF record has no contig"))?;
        let contig = record
            .header()
            .rid2name(rid)
            .map_err(|error| input_error(path, error))?;
        let contig = std::str::from_utf8(contig).map_err(|error| input_error(path, error))?;
        if inputs
            .contig
            .as_deref()
            .is_some_and(|selected| selected != contig)
        {
            continue;
        }

        let bases = reference.get(contig).ok_or_else(|| {
            invalid(format!(
                "VCF contig '{contig}' is absent from the reference FASTA"
            ))
        })?;
        let start = usize::try_from(record.pos())
            .map_err(|_| invalid(format!("Invalid VCF coordinate on {contig}")))?;
        let alleles = record.alleles();
        let ref_allele = alleles
            .first()
            .ok_or_else(|| invalid("VCF record has no REF allele"))?;
        let end = start.saturating_add(ref_allele.len());
        if !bases
            .get(start..end)
            .is_some_and(|bases| bases.eq_ignore_ascii_case(ref_allele))
        {
            return Err(invalid(format!(
                "REF at {contig}:{} in '{}' does not match the reference FASTA",
                start + 1,
                path.display()
            )));
        }

        let genotypes = match record.genotypes() {
            Ok(genotypes) => Some(genotypes),
            Err(HtsError::BcfMissingTag { .. } | HtsError::BcfUndefinedTag { .. }) => None,
            Err(error) => return Err(input_error(path, error)),
        };
        for sample in &mut source.samples {
            let genotype = genotypes
                .as_ref()
                .map(|genotypes| genotypes.get(sample.column));
            let mut indices = [None; 2];
            if let Some(genotype) = genotype {
                if genotype.len() > indices.len() {
                    return Err(invalid(format!(
                        "Sample '{}' has more than two alleles at {contig}:{}",
                        sample.name,
                        start + 1,
                    )));
                }
                for (index, allele) in indices.iter_mut().zip(genotype.iter()) {
                    *index = allele.index().map(|index| index as usize);
                }
                if genotype.len() == 1 {
                    indices[1] = indices[0];
                }
            }
            if let Some(allele) = consensus_allele(inputs, &alleles, indices).map_err(|error| {
                invalid(format!(
                    "Sample '{}' at {contig}:{}: {error}",
                    sample.name,
                    start + 1
                ))
            })? {
                sample
                    .edits
                    .entry(contig.to_owned())
                    .or_default()
                    .push(Edit { start, end, allele });
            }
        }
    }

    Ok(())
}

fn consensus_allele(
    inputs: &ConsensusInputs,
    alleles: &[&[u8]],
    indices: [Option<usize>; 2],
) -> io::Result<Option<Allele>> {
    let reference = alleles[0];
    let [Some(first), Some(second)] = indices else {
        return Ok(Some(Allele::Mask));
    };
    if first == 0 && second == 0 {
        return Ok(None);
    }
    let (Some(first), Some(second)) = (alleles.get(first), alleles.get(second)) else {
        return Err(invalid("genotype allele index is out of range"));
    };
    // A spanning deletion refers to an upstream record, so it contributes no edit here.
    if *first == b"*" || *second == b"*" {
        return Ok(None);
    }
    let first = first.to_ascii_uppercase();
    let second = second.to_ascii_uppercase();
    if !is_sequence(&first) || !is_sequence(&second) {
        return Ok(Some(Allele::Mask));
    }
    if first.eq_ignore_ascii_case(reference) && first == second {
        return Ok(None);
    }
    if first == second {
        return Ok((first.len() == reference.len() || inputs.include_indels)
            .then_some(Allele::Sequence(first)));
    }

    if first.len() != reference.len()
        || second.len() != reference.len()
        || (!inputs.include_alt_hets
            && !first.eq_ignore_ascii_case(reference)
            && !second.eq_ignore_ascii_case(reference))
    {
        return Ok(None);
    }
    let allele = match inputs.heterozygotes {
        Heterozygotes::First => first,
        Heterozygotes::Ambiguity => first
            .iter()
            .zip(&second)
            .map(|(&a, &b)| ambiguity(a, b))
            .collect(),
    };
    Ok((!allele.eq_ignore_ascii_case(reference)).then_some(Allele::Sequence(allele)))
}

fn ambiguity(a: u8, b: u8) -> u8 {
    match (a.min(b), a.max(b)) {
        (b'A', b'C') => b'M',
        (b'A', b'G') => b'R',
        (b'A', b'T') => b'W',
        (b'C', b'G') => b'S',
        (b'C', b'T') => b'Y',
        (b'G', b'T') => b'K',
        _ => a,
    }
}

fn write_consensus(
    inputs: &ConsensusInputs,
    output_dir: &Path,
    reference: &BTreeMap<String, Vec<u8>>,
    vcfs: Vec<InputVcf<'_>>,
    logger: &Logger,
) -> io::Result<()> {
    let work_dir = create_work_dir(output_dir)?;
    let result = (|| {
        let names: Vec<_> = vcfs
            .iter()
            .flat_map(|vcf| vcf.samples.iter().map(|sample| sample.name.as_str()))
            .collect();
        let mut labels = sample_labels(&names).into_iter();
        let mut staged = Vec::new();
        for mut source in vcfs {
            read_edits(inputs, &mut source, reference)?;
            let vcf = folder_label(
                &source
                    .path
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy(),
            );
            for (mut sample, label) in source.samples.into_iter().zip(labels.by_ref()) {
                let path = work_dir.join(format!("{}.fasta", staged.len() + 1));
                write_sample(&path, &mut sample, reference, inputs.ambiguous_base)?;
                staged.push((path, format!("{vcf}-{label}"), label));
            }
        }
        let staged_manifest = work_dir.join(MANIFEST_NAME);
        let mut manifest = BufWriter::new(File::create_new(&staged_manifest)?);
        writeln!(manifest, "Name\tType\tLocation")?;
        for (path, stem, label) in staged {
            let [final_path] = publish_outputs(output_dir, &stem, [(&path, "-consensus.fasta")])?;
            let filename = final_path
                .file_name()
                .expect("consensus output has a filename");
            writeln!(manifest, "{label}\tFASTA\t{}", filename.to_string_lossy())?;
            logger.information(&format!(
                "Wrote consensus FASTA to {}",
                final_path.display()
            ));
        }
        manifest.flush()?;
        let manifest_path = output_dir.join(MANIFEST_NAME);
        fs::hard_link(staged_manifest, &manifest_path)?;
        logger.information(&format!(
            "Wrote consensus manifest to {}",
            manifest_path.display()
        ));
        Ok(())
    })();
    if let Err(error) = fs::remove_dir_all(&work_dir) {
        logger.warning(&format!(
            "Could not remove '{}': {error}",
            work_dir.display()
        ));
    }
    if result.is_err() {
        let _ = fs::remove_dir(output_dir);
    }
    result
}

fn write_sample(
    path: &Path,
    sample: &mut Sample,
    reference: &BTreeMap<String, Vec<u8>>,
    ambiguous_base: u8,
) -> io::Result<()> {
    let mut writer = BufWriter::new(File::create_new(path)?);
    for (contig, bases) in reference {
        let sequence = match sample.edits.get_mut(contig) {
            Some(edits) => {
                Cow::Owned(apply_edits(bases, edits, ambiguous_base).map_err(|error| {
                    invalid(format!(
                        "Sample '{}' on contig '{contig}': {error}",
                        sample.name
                    ))
                })?)
            }
            None => Cow::Borrowed(bases.as_slice()),
        };
        writeln!(writer, ">{contig}")?;
        for line in sequence.chunks(60) {
            writer.write_all(line)?;
            writer.write_all(b"\n")?;
        }
    }
    writer.flush()
}

fn apply_edits(reference: &[u8], edits: &mut Vec<Edit>, ambiguous_base: u8) -> io::Result<Vec<u8>> {
    // Missing calls can cover the same bases. Mask those intervals first so a
    // called allele in an overlapping record can still supply its sequence.
    let mut masked_reference = Cow::Borrowed(reference);
    for edit in edits.iter().filter(|edit| edit.allele == Allele::Mask) {
        masked_reference.to_mut()[edit.start..edit.end].fill(ambiguous_base);
    }
    edits.retain(|edit| edit.allele != Allele::Mask);
    if edits.is_empty() {
        return Ok(masked_reference.into_owned());
    }

    edits.sort_unstable_by_key(|edit| (edit.start, edit.end));
    edits.dedup();
    let mut sequence = Vec::with_capacity(reference.len());
    let mut cursor = 0;
    for edit in edits {
        if edit.start < cursor {
            return Err(invalid(format!(
                "overlapping consensus edits at position {}",
                edit.start + 1
            )));
        }
        if let Allele::Sequence(allele) = &edit.allele {
            sequence.extend_from_slice(&masked_reference[cursor..edit.start]);
            sequence.extend_from_slice(allele);
            cursor = edit.end;
        }
    }
    sequence.extend_from_slice(&masked_reference[cursor..]);
    Ok(sequence)
}

fn input_error(path: &Path, error: impl std::fmt::Display) -> io::Error {
    invalid(format!("Cannot read '{}': {error}", path.display()))
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlapping_missing_calls_share_a_mask_and_called_bases_take_precedence() {
        let mut edits = vec![
            Edit {
                start: 1,
                end: 4,
                allele: Allele::Mask,
            },
            Edit {
                start: 2,
                end: 3,
                allele: Allele::Sequence(b"G".to_vec()),
            },
            Edit {
                start: 3,
                end: 5,
                allele: Allele::Mask,
            },
        ];
        assert_eq!(apply_edits(b"AAAAAA", &mut edits, b'N').unwrap(), b"ANGNNA");
    }
}
