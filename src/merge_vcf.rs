use crate::args::SampleInput;
use crate::phase_summary::WindowSummary;
use crate::validate_phase::{PhaseStatus, RecordAssignment, phase_id};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

pub fn write_header(
    writer: &mut impl Write,
    paths: impl Iterator<Item = PathBuf>,
    observed_contigs: impl Iterator<Item = String>,
    samples: &[SampleInput<'_>],
) -> io::Result<HashMap<String, usize>> {
    let mut version = None;
    let mut metadata = Vec::new();
    let mut seen_lines = HashSet::new();
    let mut definitions = HashMap::new();
    let mut contigs = HashMap::new();

    for path in paths {
        for line in BufReader::new(File::open(&path)?).lines() {
            let line = line?;
            if line.starts_with("#CHROM\t") {
                break;
            }
            if let Some(value) = line.strip_prefix("##fileformat=VCFv") {
                let numbers: Vec<_> = value
                    .split('.')
                    .map(|part| part.parse::<u32>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| {
                        invalid_data(format!("Invalid VCF version in '{}'", path.display()))
                    })?;
                if version
                    .as_ref()
                    .is_none_or(|(current, _)| numbers > *current)
                {
                    version = Some((numbers, line));
                }
                continue;
            }
            if !seen_lines.insert(line.clone()) {
                continue;
            }
            if let Some((kind, attributes)) = header_attributes(&line)
                && let Some(id) = attributes.get("ID")
            {
                let key = (kind.to_owned(), (*id).to_owned());
                let schema = ["Number", "Type", "length"]
                    .map(|key| attributes.get(key).map(|s| (*s).to_owned()));
                if let Some(existing) = definitions.get(&key) {
                    let existing: &[Option<String>; 3] = existing;
                    if existing
                        .iter()
                        .zip(&schema)
                        .any(|(a, b)| matches!((a, b), (Some(a), Some(b)) if a != b))
                    {
                        return Err(invalid_data(format!(
                            "Conflicting {kind} definition for {id} in '{}'",
                            path.display()
                        )));
                    }
                    continue;
                }
                definitions.insert(key, schema);
                if kind == "contig" {
                    contigs.insert((*id).to_owned(), contigs.len());
                }
            }
            metadata.push(line);
        }
    }

    writeln!(
        writer,
        "{}",
        version
            .as_ref()
            .map_or("##fileformat=VCFv4.2", |(_, line)| line.as_str())
    )?;
    for line in metadata {
        writeln!(writer, "{line}")?;
    }
    let mut undeclared: Vec<_> = observed_contigs
        .filter(|contig| !contigs.contains_key(contig))
        .collect();
    undeclared.sort();
    undeclared.dedup();
    for contig in undeclared {
        writeln!(writer, "##contig=<ID={contig}>")?;
        contigs.insert(contig, contigs.len());
    }
    write!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    )?;

    let reserved: HashSet<_> = samples
        .iter()
        .map(|sample| sample.sample_name.as_str())
        .collect();
    let mut used = HashSet::new();
    for sample in samples {
        let name = &sample.sample_name;
        let mut unique_name = name.clone();
        let mut suffix = 2;
        while !used.insert(unique_name.clone()) {
            loop {
                unique_name = format!("{name}_{suffix}");
                suffix += 1;
                if !reserved.contains(unique_name.as_str()) {
                    break;
                }
            }
        }
        write!(writer, "\t{unique_name}")?;
    }
    writeln!(writer)?;
    Ok(contigs)
}

// Split structured metadata on commas outside quoted values.
fn header_attributes(line: &str) -> Option<(&str, HashMap<&str, &str>)> {
    let (kind, body) = line.strip_prefix("##")?.split_once("=<")?;
    if !matches!(kind, "contig" | "INFO" | "FORMAT" | "FILTER" | "ALT") {
        return None;
    }
    let body = body.strip_suffix('>')?;
    let mut quoted = false;
    let mut escaped = false;
    let attributes = body.split(|c| {
        if escaped {
            escaped = false;
            return false;
        }
        match c {
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => return true,
            _ => {}
        }
        false
    });
    Some((
        kind,
        attributes
            .filter_map(|attr| attr.split_once('='))
            .map(|(key, value)| (key.trim(), value.trim()))
            .collect(),
    ))
}

pub struct WindowRecord {
    position: u64,
    fixed: [String; 8],
    format: Vec<String>,
    samples: Vec<SampleCall>,
    tags: Vec<String>,
}

struct SampleCall {
    fields: String,
    phase_group: Option<usize>,
}

pub fn read_window(path: &Path, sample_count: usize) -> io::Result<Vec<WindowRecord>> {
    let mut records = Vec::new();
    for (index, line) in BufReader::new(File::open(path)?).lines().enumerate() {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 9 + sample_count {
            return Err(invalid_data(format!(
                "'{}' line {} has an unexpected column count",
                path.display(),
                index + 1
            )));
        }
        let position = fields[1].parse::<u64>().map_err(|_| {
            invalid_data(format!(
                "'{}' line {} has an invalid POS",
                path.display(),
                index + 1
            ))
        })?;
        records.push(WindowRecord {
            position,
            fixed: std::array::from_fn(|index| fields[index].to_owned()),
            format: fields[8]
                .split(':')
                .filter(|&key| !key.is_empty() && key != ".")
                .map(str::to_owned)
                .collect(),
            samples: fields[9..]
                .iter()
                .map(|&fields| SampleCall {
                    fields: fields.to_owned(),
                    phase_group: None,
                })
                .collect(),
            tags: Vec::new(),
        });
    }
    // Evidence files use this same stable sort, so equal-POS rows have distinct ordinals.
    records.sort_by_key(|record| record.position);
    Ok(records)
}

pub fn apply_assignments(
    records: &mut [WindowRecord],
    assignments: Vec<RecordAssignment>,
    local_sample: usize,
    global_sample: usize,
    window_start: u64,
) -> io::Result<()> {
    for assignment in assignments {
        let record = records
            .get_mut(assignment.record_index)
            .ok_or_else(|| invalid_data("A phase assignment points outside its VCF window"))?;
        record.tags.push(assignment.status.tag(global_sample));
        if let PhaseStatus::Phased { sample, group } = assignment.status {
            let pid = phase_id(&record.fixed[0], global_sample, window_start, group);
            record.samples[local_sample] = SampleCall {
                fields: format!("{sample}:{pid}"),
                phase_group: Some(group),
            };
        }
    }
    Ok(())
}

pub fn write_window(
    writer: &mut impl Write,
    fragments: Vec<(usize, Vec<WindowRecord>)>,
    sample_count: usize,
) -> io::Result<WindowSummary> {
    let mut positions = BTreeMap::<u64, Vec<Vec<(usize, WindowRecord)>>>::new();
    for (first_sample, records) in fragments {
        for record in records {
            let rows = positions.entry(record.position).or_default();
            // Pair identical site records across inputs. Keep repeated rows from
            // the same input and rows with different site-level annotations.
            if let Some(row) = rows.iter_mut().find(|row| {
                row[0].1.fixed[3..] == record.fixed[3..]
                    && !row.iter().any(|(offset, _)| *offset == first_sample)
            }) {
                row.push((first_sample, record));
            } else {
                rows.push(vec![(first_sample, record)]);
            }
        }
    }

    let mut summary = WindowSummary::default();
    for (position, rows) in positions {
        for row in rows {
            write_record(writer, &row, sample_count)?;
            let groups = row.iter().flat_map(|(first_sample, record)| {
                record
                    .samples
                    .iter()
                    .enumerate()
                    .filter_map(move |(index, call)| {
                        call.phase_group.map(|group| (first_sample + index, group))
                    })
            });
            summary.record_site(position, groups);
        }
    }
    Ok(summary)
}

fn write_record(
    writer: &mut impl Write,
    parts: &[(usize, WindowRecord)],
    sample_count: usize,
) -> io::Result<()> {
    let fixed = &parts[0].1.fixed;
    let mut ids = Vec::new();
    let mut seen_ids = HashSet::new();
    let mut format = Vec::new();
    let mut seen_keys = HashSet::new();
    let mut has_pid = false;
    for (_, record) in parts {
        for id in record.fixed[2]
            .split(';')
            .chain(record.tags.iter().map(String::as_str))
        {
            if !id.is_empty() && id != "." && seen_ids.insert(id) {
                ids.push(id);
            }
        }
        for key in &record.format {
            if seen_keys.insert(key.as_str()) {
                format.push(key.as_str());
            }
        }
        has_pid |= record.samples.iter().any(|call| call.phase_group.is_some());
    }
    if let Some(gt) = format.iter().position(|key| *key == "GT") {
        format[..=gt].rotate_right(1);
    }
    if has_pid {
        format.push("PID");
    }

    let id = if ids.is_empty() {
        ".".to_owned()
    } else {
        ids.join(";")
    };
    let format_text = if format.is_empty() {
        ".".to_owned()
    } else {
        format.join(":")
    };
    write!(
        writer,
        "{}\t{}\t{id}\t{}\t{format_text}",
        fixed[0],
        fixed[1],
        fixed[3..].join("\t")
    )?;

    let mut calls = vec![".".to_owned(); sample_count];
    for (first_sample, record) in parts {
        let positions: Vec<_> = format
            .iter()
            .map(|&key| {
                if key == "PID" {
                    Some(record.format.len())
                } else {
                    record.format.iter().position(|candidate| candidate == key)
                }
            })
            .collect();
        for (index, call) in record.samples.iter().enumerate() {
            if format.is_empty() {
                continue;
            }
            let values: Vec<_> = call.fields.split(':').collect();
            calls[first_sample + index] = positions
                .iter()
                .map(|index| {
                    index
                        .and_then(|index| values.get(index))
                        .copied()
                        .filter(|s| !s.is_empty())
                        .unwrap_or(".")
                })
                .collect::<Vec<_>>()
                .join(":");
        }
    }
    for call in calls {
        write!(writer, "\t{call}")?;
    }
    writeln!(writer)
}

fn invalid_data(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phase_assignment_targets_one_record_at_a_repeated_position() {
        let record = |id: &str, alt: &str| WindowRecord {
            position: 5,
            fixed: ["chr1", "5", id, "A", alt, ".", "PASS", "."].map(str::to_owned),
            format: vec!["GT".to_owned()],
            samples: vec![
                SampleCall {
                    fields: "0/1".to_owned(),
                    phase_group: None,
                },
                SampleCall {
                    fields: "0/0".to_owned(),
                    phase_group: None,
                },
            ],
            tags: Vec::new(),
        };
        let mut records = vec![record("one", "C"), record("two", "G")];
        apply_assignments(
            &mut records,
            vec![RecordAssignment {
                record_index: 1,
                status: PhaseStatus::Phased {
                    sample: "1|0".to_owned(),
                    group: 2,
                },
            }],
            0,
            0,
            0,
        )
        .unwrap();

        let mut output = Vec::new();
        write_window(&mut output, vec![(0, records)], 2).unwrap();
        assert_eq!(
            String::from_utf8(output).unwrap(),
            concat!(
                "chr1\t5\tone\tA\tC\t.\tPASS\t.\tGT\t0/1\t0/0\n",
                "chr1\t5\ttwo;sample-0-phased\tA\tG\t.\tPASS\t.\tGT:PID\t1|0:chr1-0-0-2\t0/0:.\n",
            ),
        );
    }
}
