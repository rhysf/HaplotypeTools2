use crate::args::Args;
use crate::logger::Logger;
use crate::output_files::{create_work_dir, publish_outputs};
use crate::read_vcf::PhasedInput;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

type Span = (u64, u64);
type SampleBlocks = HashMap<String, HashMap<String, Span>>;
type Coverage = BTreeMap<String, BTreeMap<u128, i64>>;

pub fn run(
    args: &Args,
    output_dir: &Path,
    reference: &Path,
    paths: &[&Path],
    logger: &Logger,
) -> io::Result<[PathBuf; 2]> {
    let inputs = paths
        .iter()
        .map(|path| PhasedInput::open(path))
        .collect::<io::Result<Vec<_>>>()?;

    let requested: HashSet<_> = args
        .pia
        .selection
        .pia_samples
        .iter()
        .map(String::as_str)
        .collect();
    let available: HashSet<_> = inputs
        .iter()
        .flat_map(|input| input.samples.iter().map(String::as_str))
        .collect();
    for sample in &args.pia.selection.pia_samples {
        if !available.contains(sample.as_str()) {
            return Err(invalid(format!(
                "PIA sample '{sample}' is absent from the input VCF headers"
            )));
        }
    }

    let lengths = reference_lengths(reference).map_err(|error| {
        io::Error::new(
            error.kind(),
            format!(
                "Cannot read reference FASTA '{}': {error}",
                reference.display()
            ),
        )
    })?;
    let mut coverage = Coverage::new();
    let mut sample_count = 0;
    for input in inputs {
        sample_count += add_coverage(input, &requested, &lengths, &mut coverage)?;
    }
    let basename = paths[0].file_name().unwrap_or_default().to_string_lossy();
    let multiple = if paths.len() > 1 {
        "-plus_other_VCFs"
    } else {
        ""
    };
    let selection = if requested.is_empty() {
        "all"
    } else {
        "selected"
    };
    let stem = format!("{basename}{multiple}-PIA");
    let min_length = args.pia.pia_min_length;
    let settings = format!("-c-{min_length}-s-{selection}");

    let work_dir = create_work_dir(output_dir)?;
    let any_tab = work_dir.join("pia-any.tab");
    let any_summary = work_dir.join("pia-any.summary");
    let all_tab = work_dir.join("pia-all.tab");
    let all_summary = work_dir.join("pia-all.summary");

    let write_mode = |mode, needed, tab: &Path, summary: &Path| -> io::Result<String> {
        let mut included = (0u128, 0usize);
        let mut excluded = (0u128, 0usize);
        let mut writer = BufWriter::new(File::create_new(tab)?);
        for (contig, events) in &coverage {
            for (start, stop) in covered_regions(events, needed) {
                let length = stop - start + 1;
                if length >= min_length {
                    included.0 += u128::from(length);
                    included.1 += 1;
                    writeln!(writer, "{contig}\t{start}\t{stop}")?;
                } else {
                    excluded.0 += u128::from(length);
                    excluded.1 += 1;
                }
            }
        }
        writer.flush()?;

        let report = format!(
            "Setting: {mode} (1=phased in any, 2=phased in all)\n\
             Samples = {sample_count}\n\
             PIA (nt) = {}\n\
             Number of haplotypes = {}\n\n\
             PIA excluded (<{min_length} nt) = {}\n\
             Number of haplotypes excluded (<{min_length} nt) = {}\n",
            included.0, included.1, excluded.0, excluded.1
        );
        fs::write(summary, &report)?;
        Ok(report)
    };

    let result = (|| {
        let any_report = write_mode(1, 1, &any_tab, &any_summary)?;
        let all_report = write_mode(2, sample_count as i64, &all_tab, &all_summary)?;
        let [
            any_tab_path,
            any_summary_path,
            all_tab_path,
            all_summary_path,
        ] = publish_outputs(
            output_dir,
            &stem,
            [
                (&any_tab, &format!("-p-1{settings}.tab")),
                (&any_summary, &format!("-p-1{settings}.summary")),
                (&all_tab, &format!("-p-2{settings}.tab")),
                (&all_summary, &format!("-p-2{settings}.summary")),
            ],
        )?;
        logger.information(&format!("Phased in Any\n{}", any_report.trim_end()));
        logger.information(&format!("Wrote PIA table to {}", any_tab_path.display()));
        logger.information(&format!(
            "Wrote PIA summary to {}",
            any_summary_path.display()
        ));
        logger.information(&format!("Phased in All\n{}", all_report.trim_end()));
        logger.information(&format!("Wrote PIA table to {}", all_tab_path.display()));
        logger.information(&format!(
            "Wrote PIA summary to {}",
            all_summary_path.display()
        ));
        Ok([any_tab_path, all_tab_path])
    })();
    if let Err(error) = fs::remove_dir_all(&work_dir) {
        logger.warning(&format!(
            "Could not remove PIA staging directory '{}': {error}",
            work_dir.display()
        ));
    }
    result
}

fn add_coverage(
    input: PhasedInput<'_>,
    requested: &HashSet<&str>,
    lengths: &HashMap<String, u64>,
    coverage: &mut Coverage,
) -> io::Result<usize> {
    let selected: Vec<_> = input
        .samples
        .iter()
        .map(|name| requested.is_empty() || requested.contains(name.as_str()))
        .collect();
    let path = input.path;
    let mut blocks = vec![SampleBlocks::new(); selected.len()];
    input.visit_calls(&selected, |index, call| {
        let length = lengths.get(call.contig).ok_or_else(|| {
            invalid(format!(
                "'{}' contains phased contig '{}' absent from the reference",
                path.display(),
                call.contig
            ))
        })?;
        if call.position > *length {
            return Err(invalid(format!(
                "Invalid phased position {}:{} in '{}'",
                call.contig,
                call.position,
                path.display()
            )));
        }
        let (first, last) = blocks[index]
            .entry(call.contig.to_owned())
            .or_default()
            .entry(call.pid.to_owned())
            .or_insert((call.position, call.position));
        *first = call.position.min(*first);
        *last = call.position.max(*last);
        Ok(())
    })?;
    for sample in blocks {
        for (contig, blocks) in sample {
            add_sample_spans(
                blocks.into_values().collect(),
                coverage.entry(contig).or_default(),
            );
        }
    }
    Ok(selected.into_iter().filter(|selected| *selected).count())
}

// Union a sample's spans first so overlapping blocks cannot make one sample count twice.
fn add_sample_spans(mut spans: Vec<Span>, events: &mut BTreeMap<u128, i64>) {
    spans.sort_unstable();
    let mut merged: Option<Span> = None;
    for (start, stop) in spans {
        if let Some((first, last)) = merged {
            if start <= last.saturating_add(1) {
                merged = Some((first, last.max(stop)));
                continue;
            }
            add_span((first, last), events);
        }
        merged = Some((start, stop));
    }
    if let Some(span) = merged {
        add_span(span, events);
    }
}

fn add_span((start, stop): Span, events: &mut BTreeMap<u128, i64>) {
    *events.entry(u128::from(start)).or_default() += 1;
    *events.entry(u128::from(stop) + 1).or_default() -= 1;
}

fn covered_regions(events: &BTreeMap<u128, i64>, needed: i64) -> Vec<Span> {
    let mut depth = 0;
    let mut start = None;
    let mut regions = Vec::new();
    for (&position, &change) in events {
        let previous = depth;
        depth += change;
        if previous < needed && depth >= needed {
            start = Some(position as u64);
        } else if depth < needed
            && let Some(first) = start.take()
        {
            regions.push((first, (position - 1) as u64));
        }
    }
    regions
}

fn reference_lengths(path: &Path) -> io::Result<HashMap<String, u64>> {
    let mut lengths = HashMap::new();
    let mut current = None;
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            let name = header
                .split_whitespace()
                .next()
                .ok_or_else(|| invalid("empty FASTA sequence ID"))?;
            if lengths.insert(name.to_owned(), 0).is_some() {
                return Err(invalid(format!("duplicate FASTA sequence ID '{name}'")));
            }
            current = Some(name.to_owned());
        } else if !line.trim().is_empty() {
            let length = current
                .as_ref()
                .and_then(|name| lengths.get_mut(name))
                .ok_or_else(|| invalid("sequence data before the first FASTA header"))?;
            *length += line
                .bytes()
                .filter(|base| !base.is_ascii_whitespace())
                .count() as u64;
        }
    }
    if lengths.is_empty() {
        return Err(invalid("no sequences in the FASTA"));
    }
    Ok(lengths)
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combines_phased_spans_with_one_vote_per_sample() {
        let mut events = BTreeMap::new();
        add_sample_spans(vec![(2, 10), (8, 14), (20, 24)], &mut events);
        add_sample_spans(vec![(6, 7), (18, 22), (35, 40)], &mut events);

        assert_eq!(covered_regions(&events, 1), [(2, 14), (18, 24), (35, 40)]);
        assert_eq!(covered_regions(&events, 2), [(6, 7), (20, 22)]);
    }
}
