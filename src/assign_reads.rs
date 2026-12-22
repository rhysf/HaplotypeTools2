use crate::read_vcf::{heterozygous_call, is_sequence};
use rust_htslib::bam::record::{Cigar, CigarString};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

struct Variant {
    position: u64,
    line: String,
    site: Option<Site>,
    evidence: String,
}

struct Site {
    // The reference is allele zero, followed by the alternate alleles in VCF order.
    alleles: Vec<Vec<u8>>,
    has_indel: bool,
}

impl Site {
    fn for_sample(fields: &[&str], sample_index: usize) -> Option<Self> {
        let alleles = heterozygous_call(fields, sample_index)?.alleles;
        let has_indel = alleles
            .iter()
            .any(|allele| is_sequence(allele) && allele.len() != alleles[0].len());
        Some(Self { alleles, has_indel })
    }
}

pub fn assign_window(
    vcf_window: &Path,
    alignment_window: &Path,
    output: &Path,
    sample_index: usize,
) -> io::Result<()> {
    let mut variants = read_variants(vcf_window, sample_index)?;
    if variants.iter().any(|variant| variant.site.is_some()) {
        assign_alignments(alignment_window, &mut variants)?;
    }

    let mut writer = BufWriter::new(File::create_new(output)?);
    for variant in variants {
        let mut fields = variant.line.splitn(4, '\t');
        let contig = fields.next().unwrap_or_default();
        let pos = fields.next().unwrap_or_default();
        let _id = fields.next();
        let other = fields.next().unwrap_or_default();
        writeln!(writer, "{contig}\t{pos}\t{}\t{other}", variant.evidence)?;
    }
    writer.flush()
}

fn read_variants(path: &Path, sample_index: usize) -> io::Result<Vec<Variant>> {
    let reader = BufReader::new(File::open(path)?);
    let mut variants = Vec::new();
    for (index, line) in reader.lines().enumerate() {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() <= 9 + sample_index {
            return Err(invalid_line(path, index, "missing VCF sample column"));
        }
        let position = fields[1]
            .parse::<u64>()
            .map_err(|_| invalid_line(path, index, "invalid VCF position"))?;
        let site = Site::for_sample(&fields, sample_index);
        variants.push(Variant {
            position,
            line,
            site,
            evidence: String::new(),
        });
    }
    // Keep separate VCF records at the same position in their original order.
    variants.sort_by_key(|variant| variant.position);
    Ok(variants)
}

fn assign_alignments(path: &Path, variants: &mut [Variant]) -> io::Result<()> {
    let reader = BufReader::new(File::open(path)?);
    let mut read_number = 0;
    let mut observed = Vec::new();

    for (index, line) in reader.lines().enumerate() {
        let line = line?;
        let mut fields = line.split('\t');
        let [
            Some(start),
            Some(end),
            Some(sequence),
            Some(_),
            Some(_),
            Some(cigar),
        ] = std::array::from_fn(|_| fields.next())
        else {
            return Err(invalid_line(path, index, "expected six alignment columns"));
        };
        let start = start
            .parse::<u64>()
            .map_err(|_| invalid_line(path, index, "invalid alignment start"))?;
        let end = end
            .parse::<u64>()
            .map_err(|_| invalid_line(path, index, "invalid alignment end"))?;

        let first = variants.partition_point(|variant| variant.position < start);
        let last = variants.partition_point(|variant| variant.position <= end);
        // Perl numbers only reads spanning at least two distinct VCF positions.
        if last <= first || variants[first].position == variants[last - 1].position {
            continue;
        }

        if !cigar.is_empty() && cigar != "*" {
            let cigar =
                CigarString::try_from(cigar).map_err(|error| invalid_line(path, index, error))?;

            for variant in &mut variants[first..last] {
                let Some(site) = &variant.site else { continue };
                if project_allele(
                    &cigar,
                    sequence.as_bytes(),
                    start,
                    variant.position,
                    site,
                    &mut observed,
                )
                .is_some()
                {
                    let allele = site.alleles.iter().position(|allele| *allele == observed);
                    if let Some(allele) = allele {
                        write!(variant.evidence, "{read_number}-PP-{allele};").unwrap();
                    } else {
                        let bases = std::str::from_utf8(&observed)
                            .map_err(|error| invalid_line(path, index, error))?;
                        write!(variant.evidence, "{read_number}-NT-{bases};").unwrap();
                    }
                }
            }
        }
        read_number += 1;
    }

    Ok(())
}

fn invalid_line(path: &Path, index: usize, message: impl std::fmt::Display) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("'{}' line {}: {message}", path.display(), index + 1),
    )
}

// Extract the read sequence across the full VCF reference allele, including any
// insertions anchored within it. A reference skip supplies no evidence.
fn project_allele(
    cigar: &CigarString,
    sequence: &[u8],
    read_start: u64,
    position: u64,
    site: &Site,
    observed: &mut Vec<u8>,
) -> Option<()> {
    let reference_allele = &site.alleles[0];
    let stop = position.checked_add(reference_allele.len() as u64)?;
    let mut reference = read_start;
    let mut query = 0;
    observed.clear();

    for op in cigar {
        let len = u64::from(op.len());
        match op {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                let overlap_start = position.max(reference);
                let overlap_end = stop.min(reference + len);
                if overlap_start < overlap_end {
                    let offset = query + (overlap_start - reference) as usize;
                    let width = (overlap_end - overlap_start) as usize;
                    let reference_offset = (overlap_start - position) as usize;
                    for (base, reference_base) in sequence
                        .get(offset..offset + width)?
                        .iter()
                        .zip(&reference_allele[reference_offset..reference_offset + width])
                    {
                        observed.push(if *base == b'=' {
                            *reference_base
                        } else {
                            base.to_ascii_uppercase()
                        });
                    }
                }
                reference += len;
                query += len as usize;
            }
            Cigar::Ins(_) => {
                // An insertion at the beginning of a contig can use the following base as its anchor.
                let right_anchored = site.has_indel && position == 1 && reference == position;
                let left_anchored = position < reference
                    && (reference < stop || (site.has_indel && reference == stop));
                if right_anchored || left_anchored {
                    observed.extend(
                        sequence
                            .get(query..query + len as usize)?
                            .iter()
                            .map(u8::to_ascii_uppercase),
                    );
                }
                query += len as usize;
            }
            Cigar::Del(_) => reference += len,
            Cigar::RefSkip(_) => {
                if reference < stop && reference + len > position {
                    return None;
                }
                reference += len;
            }
            Cigar::SoftClip(_) => query += len as usize,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
        if reference > stop {
            break;
        }
    }
    (read_start <= position && reference >= stop && !observed.is_empty()).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projects_alleles_across_clipping_insertions_deletions_and_skips() {
        let cigar = CigarString::try_from("1H2S3M2I2M1D1M2N1M").unwrap();
        let sequence = b"TTAAGTTCATA";
        let mut observed = Vec::new();
        for (position, reference, alternate, expected) in [
            (3, "G", "GTT", Some("GTT")),
            (4, "A", "C", Some("C")),
            (5, "AC", "A", Some("A")),
            (7, "A", "T", Some("T")),
            (8, "A", "C", None),
            (10, "AA", "A", None),
        ] {
            let site = Site {
                alleles: vec![reference.as_bytes().to_vec(), alternate.as_bytes().to_vec()],
                has_indel: reference.len() != alternate.len(),
            };
            let result = project_allele(&cigar, sequence, 1, position, &site, &mut observed)
                .map(|()| observed.as_slice());
            assert_eq!(result, expected.map(str::as_bytes), "position {position}");
        }
    }

    #[test]
    fn projects_an_insertion_before_the_first_reference_base() {
        let cigar = CigarString::try_from("1I2M").unwrap();
        let site = Site {
            alleles: vec![b"A".to_vec(), b"CA".to_vec()],
            has_indel: true,
        };
        let mut observed = Vec::new();
        assert_eq!(
            project_allele(&cigar, b"CAG", 1, 1, &site, &mut observed),
            Some(())
        );
        assert_eq!(observed, b"CA");
    }
}
