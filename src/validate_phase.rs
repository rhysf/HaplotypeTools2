use crate::phase_summary::{AgreementTally, write_agreement_tally};
use crate::read_vcf::{HeterozygousCall, heterozygous_call};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

#[derive(Clone, Copy)]
pub struct Thresholds {
    pub minimum_depth: u8,
    pub cutoff_percent: u8,
}

struct Evidence {
    // Read ID to slot in the called genotype. Other observations count toward total depth.
    reads: HashMap<u64, Option<usize>>,
    depth: [usize; 2],
}

impl Evidence {
    fn parse(tags: &str, call: &HeterozygousCall) -> Result<Self, &'static str> {
        let mut reads = HashMap::new();
        let mut depth = [0; 2];
        for tag in tags.split_terminator(';') {
            let mut parts = tag.splitn(3, '-');
            let read = parts
                .next()
                .and_then(|id| id.parse().ok())
                .ok_or("invalid read ID")?;
            let slot = match (parts.next(), parts.next()) {
                (Some("PP"), Some(value)) => {
                    let allele = value
                        .parse::<usize>()
                        .map_err(|_| "invalid PP allele index")?;
                    if allele >= call.alleles.len() {
                        return Err("PP allele index is outside the VCF allele list");
                    }
                    call.genotype.iter().position(|&called| called == allele)
                }
                (Some("NT"), Some(bases)) if !bases.is_empty() => None,
                _ => return Err("invalid read evidence tag"),
            };

            if reads.insert(read, slot).is_some() {
                return Err("repeated read ID at one VCF record");
            }
            if let Some(slot) = slot {
                depth[slot] += 1;
            }
        }
        Ok(Self { reads, depth })
    }

    fn strongest_links(&self, next: &Self) -> Option<[usize; 2]> {
        let mut overlap = [[0; 2]; 2];
        for (read, slot) in &self.reads {
            if let (Some(from), Some(Some(to))) = (slot, next.reads.get(read)) {
                overlap[*from][*to] += 1;
            }
        }

        // Both called alleles must have a unique strongest link to different alleles.
        let [[aa, ab], [ba, bb]] = overlap;
        if aa > ab && bb > ba {
            Some([0, 1])
        } else if ab > aa && ba > bb {
            Some([1, 0])
        } else {
            None
        }
    }
}

struct PassingSite {
    record_index: usize,
    contig: String,
    position: u64,
    sample: String,
    tags: String,
    call: HeterozygousCall,
    evidence: Evidence,
    order: [usize; 2],
    assigned: bool,
}

pub struct RecordAssignment {
    pub record_index: usize,
    pub status: PhaseStatus,
}

pub enum PhaseStatus {
    Phased { sample: String, group: usize },
    LowDepth,
    LowAgreement,
}

impl PhaseStatus {
    pub fn tag(&self, sample_index: usize) -> String {
        match self {
            Self::Phased { .. } => format!("sample-{sample_index}-phased"),
            Self::LowDepth => format!("phase_info=sample{sample_index}-haplotype_DP_below_cutoff"),
            Self::LowAgreement => format!("phase_info=sample{sample_index}-base_below_cutoff"),
        }
    }
}

pub fn validate_window(
    phased: &Path,
    assigned: &Path,
    tally: &Path,
    sample_index: usize,
    window_start: u64,
    thresholds: Thresholds,
) -> io::Result<(Vec<RecordAssignment>, AgreementTally)> {
    let reader = BufReader::new(File::open(phased)?);
    let mut writer = BufWriter::new(File::create_new(assigned)?);
    let mut tallies = AgreementTally::new();
    let mut assignments = Vec::new();
    let mut block = 0;
    let mut previous: Option<PassingSite> = None;

    for (line_index, line) in reader.lines().enumerate() {
        let line = line?;
        let invalid = |reason| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {}: {reason}", line_index + 1),
            )
        };
        let fields: Vec<_> = line.split('\t').collect();
        let sample = *fields
            .get(9 + sample_index)
            .ok_or_else(|| invalid("missing sample column"))?;
        let Some(call) = heterozygous_call(&fields, sample_index) else {
            continue;
        };
        let [a, b] = call.genotype;
        // Perl's validator considers equal-length heterozygous alleles.
        if call.alleles[a].len() != call.alleles[b].len() {
            continue;
        }

        let position = fields[1]
            .parse()
            .map_err(|_| invalid("invalid VCF position"))?;
        let evidence = Evidence::parse(fields[2], &call).map_err(invalid)?;
        let mut rejection = None;
        let min_depth = usize::from(thresholds.minimum_depth).max(1);
        if evidence.depth.iter().any(|&depth| depth < min_depth) {
            rejection = Some(PhaseStatus::LowDepth);
        } else {
            let supported = evidence.depth.iter().sum::<usize>() as u128;
            let total = evidence.reads.len() as u128;
            let percent_hundredths = (supported * 10_000 + total / 2) / total;
            *tallies.entry(percent_hundredths).or_insert(0usize) += 1;
            if supported * 100 < total * u128::from(thresholds.cutoff_percent) {
                rejection = Some(PhaseStatus::LowAgreement);
            }
        }

        if let Some(status) = rejection {
            writeln!(
                writer,
                "{}\t{}\t{};\t{sample}",
                fields[0],
                fields[1],
                status.tag(sample_index)
            )?;
            assignments.push(RecordAssignment {
                record_index: line_index,
                status,
            });
            previous = None;
            block += 1;
            continue;
        }

        let mut current = PassingSite {
            record_index: line_index,
            contig: fields[0].to_owned(),
            position,
            sample: sample.to_owned(),
            tags: fields[2].to_owned(),
            call,
            evidence,
            order: [0, 1],
            assigned: false,
        };

        if let Some(prior) = previous.as_ref()
            && prior.contig == current.contig
            && prior.position < current.position
            && let Some(links) = prior.evidence.strongest_links(&current.evidence)
        {
            let pid = phase_id(&current.contig, sample_index, window_start, block);
            if !prior.assigned {
                assignments.push(write_assignment(
                    &mut writer,
                    prior,
                    sample_index,
                    &pid,
                    block,
                )?);
            }

            current.order = prior.order.map(|slot| links[slot]);
            current.assigned = true;
            assignments.push(write_assignment(
                &mut writer,
                &current,
                sample_index,
                &pid,
                block,
            )?);
        } else {
            // The current site can still seed a group with the next passing site.
            block += 1;
        }
        previous = Some(current);
    }
    writer.flush()?;

    let mut writer = BufWriter::new(File::create_new(tally)?);
    write_agreement_tally(&mut writer, &tallies)?;
    writer.flush()?;
    Ok((assignments, tallies))
}

pub fn phase_id(contig: &str, sample_index: usize, window_start: u64, group: usize) -> String {
    let contig = contig.replace('%', "%25").replace(':', "%3A");
    format!("{contig}-{sample_index}-{window_start}-{group}")
}

fn write_assignment(
    writer: &mut impl Write,
    site: &PassingSite,
    sample_index: usize,
    pid: &str,
    group: usize,
) -> io::Result<RecordAssignment> {
    let [first, second] = site.order.map(|slot| site.call.genotype[slot]);
    let genotype = format!("{first}|{second}");
    let mut sample_fields: Vec<_> = site.sample.split(':').collect();
    sample_fields[site.call.gt_index] = &genotype;
    let tags = if site.assigned {
        site.tags.as_str()
    } else {
        ""
    };
    let sample = sample_fields.join(":");
    let status = PhaseStatus::Phased {
        sample: sample.clone(),
        group,
    };
    writeln!(
        writer,
        "{}\t{}\t{tags}{};\t{sample}:{pid}",
        site.contig,
        site.position,
        status.tag(sample_index)
    )?;
    Ok(RecordAssignment {
        record_index: site.record_index,
        status,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call() -> HeterozygousCall {
        HeterozygousCall {
            gt_index: 0,
            genotype: [0, 2],
            alleles: vec![b"A".to_vec(), b"C".to_vec(), b"T".to_vec()],
        }
    }

    #[test]
    fn only_called_alleles_provide_depth() {
        let evidence = Evidence::parse("0-PP-0;1-PP-2;2-PP-1;3-NT-G;", &call()).unwrap();
        assert_eq!(evidence.depth, [1, 1]);
        assert_eq!(evidence.reads.len(), 4);
        assert!(Evidence::parse("0-PP-0;0-PP-2;", &call()).is_err());
    }

    #[test]
    fn links_require_a_unique_strongest_match_for_each_allele() {
        let prior = Evidence::parse("0-PP-0;1-PP-0;2-PP-2;3-PP-2;", &call()).unwrap();
        let swapped = Evidence::parse("0-PP-2;1-PP-2;2-PP-0;3-PP-0;", &call()).unwrap();
        let tied = Evidence::parse("0-PP-2;1-PP-0;2-PP-0;3-PP-0;", &call()).unwrap();
        let same = Evidence::parse("0-PP-2;1-PP-2;2-PP-2;3-PP-2;", &call()).unwrap();

        assert_eq!(prior.strongest_links(&swapped), Some([1, 0]));
        assert_eq!(prior.strongest_links(&tied), None);
        assert_eq!(prior.strongest_links(&same), None);
    }
}
