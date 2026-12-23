use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

pub const PID_HEADER: &str = "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information from HaplotypeTools, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">";
pub const LEGACY_PID_HEADER: &str = "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">";

pub fn sample_names_from_vcf_header(vcf_file: &str) -> io::Result<Vec<String>> {
    let reader = BufReader::new(File::open(vcf_file)?);

    for line in reader.lines() {
        let line = line?;
        if line.starts_with("#CHROM\t") {
            return Ok(line.split('\t').skip(9).map(str::to_owned).collect());
        }
        if !line.starts_with('#') {
            break;
        }
    }

    Ok(Vec::new())
}

pub struct HeterozygousCall {
    pub gt_index: usize,
    pub genotype: [usize; 2],
    // Reference allele followed by alternate alleles in VCF order.
    pub alleles: Vec<Vec<u8>>,
}

pub fn heterozygous_call(fields: &[&str], sample_index: usize) -> Option<HeterozygousCall> {
    let gt_index = fields[8].split(':').position(|key| key == "GT")?;
    let gt = fields.get(9 + sample_index)?.split(':').nth(gt_index)?;
    let (first, second) = gt.split_once(['/', '|'])?;
    let (first, second) = (first.parse::<usize>().ok()?, second.parse::<usize>().ok()?);
    if first == second {
        return None;
    }

    let alleles: Vec<_> = std::iter::once(fields[3])
        .chain(fields[4].split(','))
        .map(|allele| allele.as_bytes().to_ascii_uppercase())
        .collect();
    if !is_sequence(&alleles[0])
        || !is_sequence(alleles.get(first)?)
        || !is_sequence(alleles.get(second)?)
    {
        return None;
    }
    Some(HeterozygousCall {
        gt_index,
        genotype: [first, second],
        alleles,
    })
}

pub fn is_sequence(allele: &[u8]) -> bool {
    !allele.is_empty()
        && allele
            .iter()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

pub struct PhasedCall<'a> {
    pub contig: &'a str,
    pub position: u64,
    pub pid: &'a str,
    pub genotype: [usize; 2],
    pub reference: &'a str,
    pub alternates: &'a str,
}

pub struct PhasedInput<'a> {
    pub path: &'a Path,
    records: BufReader<File>,
    pub samples: Vec<String>,
    legacy: bool,
}

impl<'a> PhasedInput<'a> {
    pub fn open(path: &'a Path) -> io::Result<Self> {
        let mut records = BufReader::new(File::open(path).map_err(|error| {
            io::Error::new(
                error.kind(),
                format!("Cannot open phased VCF '{}': {error}", path.display()),
            )
        })?);
        let mut branded = false;
        let mut legacy = false;
        let mut line = String::new();
        while records.read_line(&mut line)? != 0 {
            let header = line.trim_end_matches(['\r', '\n']);
            branded |= header == PID_HEADER;
            legacy |= header == LEGACY_PID_HEADER;
            if header.starts_with("#CHROM\t") {
                if !branded && !legacy {
                    return Err(unphased(path));
                }
                let samples: Vec<_> = header.split('\t').skip(9).map(str::to_owned).collect();
                if samples.is_empty() || samples.iter().any(String::is_empty) {
                    return Err(invalid(format!(
                        "No valid VCF sample columns in '{}'",
                        path.display()
                    )));
                }
                return Ok(Self {
                    path,
                    records,
                    samples,
                    legacy: !branded,
                });
            }
            if !header.starts_with("##") {
                break;
            }
            line.clear();
        }
        Err(invalid(format!(
            "Missing #CHROM header in '{}'",
            path.display()
        )))
    }

    pub fn visit_calls(
        self,
        selected: &[bool],
        mut visit: impl FnMut(usize, PhasedCall<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut proven = !self.legacy;
        for (row, line) in self.records.lines().enumerate() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len() != 9 + selected.len() {
                return Err(invalid(format!(
                    "'{}' VCF record {} has the wrong number of columns",
                    self.path.display(),
                    row + 1
                )));
            }
            if !proven {
                proven = fields[2].split(';').any(legacy_status);
            }

            let format: Vec<_> = fields[8].split(':').collect();
            let Some(pid_index) = format.iter().position(|&key| key == "PID") else {
                continue;
            };
            let Some(gt_index) = format.iter().position(|&key| key == "GT") else {
                continue;
            };
            let contig = fields[0];
            for (index, sample) in fields[9..].iter().enumerate() {
                if !selected[index] && proven {
                    continue;
                }
                let values: Vec<_> = sample.split(':').collect();
                let Some(&pid) = values
                    .get(pid_index)
                    .filter(|&&id| !id.is_empty() && id != ".")
                else {
                    continue;
                };
                let Some(genotype) = values.get(gt_index).and_then(|gt| phased_genotype(gt)) else {
                    continue;
                };
                if self.legacy && !legacy_pid(pid, contig) {
                    continue;
                }
                proven = true;
                if !selected[index] {
                    continue;
                }

                let position = fields[1]
                    .parse::<u64>()
                    .ok()
                    .filter(|&pos| pos > 0)
                    .ok_or_else(|| {
                        invalid(format!(
                            "Invalid phased position {contig}:{} in '{}'",
                            fields[1],
                            self.path.display()
                        ))
                    })?;
                visit(
                    index,
                    PhasedCall {
                        contig,
                        position,
                        pid,
                        genotype,
                        reference: fields[3],
                        alternates: fields[4],
                    },
                )?;
            }
        }

        if !proven {
            return Err(unphased(self.path));
        }
        Ok(())
    }
}

fn phased_genotype(gt: &str) -> Option<[usize; 2]> {
    let (a, b) = gt.split_once('|')?;
    Some([a.parse().ok()?, b.parse().ok()?])
}

fn legacy_status(tag: &str) -> bool {
    let phased = tag
        .strip_prefix("sample-")
        .and_then(|id| id.strip_suffix("-phased"));
    let filtered = tag
        .strip_prefix("phase_info=sample")
        .and_then(|value| value.split_once('-'))
        .map(|(sample, _)| sample);
    phased
        .or(filtered)
        .is_some_and(|sample| sample.parse::<usize>().is_ok())
}

fn legacy_pid(pid: &str, contig: &str) -> bool {
    let mut parts = pid.rsplitn(4, '-');
    let [group, start, sample, name] = std::array::from_fn(|_| parts.next());
    group.is_some_and(|value| value.parse::<u64>().is_ok())
        && start.is_some_and(|value| value.parse::<u64>().is_ok())
        && sample.is_some_and(|value| value.parse::<usize>().is_ok())
        && name.is_some_and(|value| {
            value == contig || value == contig.replace('%', "%25").replace(':', "%3A")
        })
}

fn unphased(path: &Path) -> io::Error {
    invalid(format!(
        "'{}' is not a HaplotypeTools-phased VCF. Run HaplotypeTools phase first or supply its final phased VCF.",
        path.display()
    ))
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}
