use crate::args::Args;
use crate::logger::Logger;
use crate::newick::Tree;
use crate::pia_fasta::HaplotypePair;
use crate::read_fasta::read_fasta;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

const DETAILS: &str = "HaplotypeTools_details.tab";
const RELATIVES_SUMMARY: &str = "HaplotypeTools_relatives_summary.tab";
const CLADE_SUMMARY: &str = "HaplotypeTools_clade_summary.tab";
const WINDOWS: &str = "HaplotypeTools_windows.tab";
const PLOT_SCRIPT: &str = "windows_plot-for-Haplotypes.R";
const PLOT_PDF: &str = "windows_plot-for-Haplotypes.pdf";

struct Region {
    id: String,
    contig: String,
    start: usize,
    end: usize,
    sequences: [Vec<u8>; 2],
}

impl Region {
    fn len(&self) -> usize {
        self.end - self.start + 1
    }
}

struct Consensus {
    name: String,
    label: String,
    path: PathBuf,
    sequences: HashMap<String, Vec<u8>>,
}

struct Placement<'a> {
    region: &'a Region,
    relatives: [&'a str; 2],
}

type Clades = BTreeMap<String, String>;

pub fn run(
    args: &Args,
    output_dir: &Path,
    pairs: &[HaplotypePair],
    manifest: &Path,
    reference: Option<&Path>,
    logger: &Logger,
) -> io::Result<()> {
    let jobs = pairs
        .iter()
        .map(|pair| read_regions(pair, args.placer.placer_min_length))
        .collect::<io::Result<Vec<_>>>()?;
    let needed: HashSet<_> = jobs
        .iter()
        .flatten()
        .map(|region| region.contig.as_str())
        .collect();
    let genomes = read_consensus(manifest, &needed)?;
    let clades = args
        .placer
        .placer_clades
        .as_deref()
        .map(read_clades)
        .transpose()?;
    for genome in &genomes {
        if clades
            .as_ref()
            .is_some_and(|clades| !clades.contains_key(&genome.name))
        {
            return Err(invalid(format!(
                "No clade defined for consensus genome '{}'",
                genome.name
            )));
        }
    }

    let window_size = args
        .placer
        .placer_window_size
        .map_or(10_000, std::num::NonZeroUsize::get);
    let window_lengths = if let Some(path) = reference {
        Some(
            read_fasta(path, |_| true)
                .map_err(|error| path_error(path, error))?
                .into_iter()
                .map(|(contig, sequence)| (contig, sequence.len()))
                .collect(),
        )
    } else {
        None
    };
    let fasttree = if needed.is_empty() {
        None
    } else {
        Some(fasttree_program(args.placer.fasttree.as_deref())?)
    };

    fs::create_dir_all(output_dir)?;
    for (pair, regions) in pairs.iter().zip(&jobs) {
        let basename = pair.first.file_name().unwrap_or_default().to_string_lossy();
        let stem = basename.strip_suffix("_1.fasta").unwrap_or(&basename);
        let (output, prefix) = create_output(output_dir, stem)?;
        let result = (|| {
            let mut placements = Vec::new();
            for region in regions {
                let program = fasttree
                    .as_deref()
                    .expect("FastTree resolved for nonempty placement jobs");
                placements.push(place(region, &genomes, program, &output)?);
            }
            let relatives = write_reports(&output, &placements, clades.as_ref())?;
            if let Some(lengths) = &window_lengths {
                write_windows(&output, &placements, clades.as_ref(), window_size, lengths)?;
                let final_script = output_dir.join(format!("{prefix}-{PLOT_SCRIPT}"));
                write_window_figure(
                    &output,
                    &final_script,
                    args.placer.placer_plot_scale.get(),
                    logger,
                )?;
            }
            publish_reports(&output, output_dir, &prefix, logger)?;
            Ok::<_, io::Error>(relatives)
        })();
        let relatives = result.inspect_err(|_| {
            if let Err(cleanup) = fs::remove_dir_all(&output) {
                logger.warning(&format!(
                    "Could not remove incomplete placement directory '{}': {cleanup}",
                    output.display()
                ));
            }
        })?;
        let pdf = output_dir.join(format!("{prefix}-{PLOT_PDF}"));
        if pdf.is_file() {
            logger.information(&format!("Wrote placement plot to {}", pdf.display()));
        }
        logger.information(&format!(
            "{}\n{}",
            output_dir
                .join(format!("{prefix}-{RELATIVES_SUMMARY}"))
                .display(),
            relatives.trim_end()
        ));
        logger.information(&format!(
            "Placed {} haplotype pair(s) from {} in {}",
            regions.len(),
            basename,
            output.display()
        ));
    }
    Ok(())
}

fn read_regions(pair: &HaplotypePair, minimum: usize) -> io::Result<Vec<Region>> {
    let read = |path: &Path| {
        let result = if fs::metadata(path)?.len() == 0 {
            Ok(HashMap::new())
        } else {
            read_fasta(path, |_| true)
        };
        result.map_err(|error| path_error(path, error))
    };
    let first = read(&pair.first)?;
    let mut second = read(&pair.second)?;
    let mut regions = Vec::new();
    let mut first: Vec<_> = first.into_iter().collect();
    first.sort_unstable_by(|(a, _), (b, _)| a.cmp(b));
    for (id, one) in first {
        let two = second.remove(&id).ok_or_else(|| {
            invalid(format!(
                "Haplotype '{id}' from '{}' is missing in '{}'",
                pair.first.display(),
                pair.second.display()
            ))
        })?;
        let (contig, start, end) = coordinates(&id)?;
        let region = Region {
            contig: contig.to_owned(),
            start,
            end,
            id,
            sequences: [one, two],
        };
        if region.len() >= minimum {
            if region
                .sequences
                .iter()
                .any(|sequence| sequence.len() != region.len())
            {
                return Err(invalid(format!(
                    "Haplotype '{}' spans {} reference bases; FastTree needs both sequences aligned to those coordinates",
                    region.id,
                    region.len()
                )));
            }
            regions.push(region);
        }
    }
    if let Some(id) = second.keys().min() {
        return Err(invalid(format!(
            "Haplotype '{id}' from '{}' is missing in '{}'",
            pair.second.display(),
            pair.first.display()
        )));
    }
    regions.sort_by(|a, b| {
        (&a.contig, a.start, a.end, &a.id).cmp(&(&b.contig, b.start, b.end, &b.id))
    });
    Ok(regions)
}

fn coordinates(id: &str) -> io::Result<(&str, usize, usize)> {
    let span = id
        .rsplit_once("_block")
        .filter(|(_, suffix)| suffix.parse::<usize>().is_ok())
        .map_or(id, |(span, _)| span);
    let mut fields = span.rsplitn(3, '_');
    let end = fields.next().and_then(|value| value.parse::<usize>().ok());
    let start = fields.next().and_then(|value| value.parse::<usize>().ok());
    match (fields.next(), start, end) {
        (Some(contig), Some(start), Some(end))
            if !contig.is_empty() && start > 0 && end >= start =>
        {
            Ok((contig, start, end))
        }
        _ => Err(invalid(format!(
            "Haplotype ID '{id}' needs contig_start_end with one-based inclusive coordinates"
        ))),
    }
}

fn read_consensus(path: &Path, needed: &HashSet<&str>) -> io::Result<Vec<Consensus>> {
    let mut entries = BTreeMap::new();
    let parent = path.parent().unwrap_or_else(|| Path::new("."));
    for (index, line) in BufReader::new(File::open(path).map_err(|error| path_error(path, error))?)
        .lines()
        .enumerate()
    {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').map(str::trim).collect();
        if fields == ["Name", "Type", "Location"] {
            continue;
        }
        let [name, "FASTA", location] = fields.as_slice() else {
            return Err(invalid(format!(
                "'{}' line {} needs name, FASTA, and location columns",
                path.display(),
                index + 1
            )));
        };
        if name.is_empty() || location.is_empty() {
            return Err(invalid(format!(
                "Empty consensus name or path in '{}' line {}",
                path.display(),
                index + 1
            )));
        }
        if entries
            .insert((*name).to_owned(), parent.join(location))
            .is_some()
        {
            return Err(invalid(format!(
                "Duplicate consensus genome '{name}' in '{}'",
                path.display()
            )));
        }
    }
    if entries.is_empty() {
        return Err(invalid(format!(
            "No consensus genomes listed in '{}'",
            path.display()
        )));
    }

    entries
        .into_iter()
        .map(|(name, path)| {
            let label = if matches!(name.as_str(), "haplotype1" | "haplotype2") {
                format!("%{name}")
            } else {
                safe_name(&name)
            };
            let sequences = if needed.is_empty() {
                HashMap::new()
            } else {
                read_fasta(&path, |contig| needed.contains(contig))
                    .map_err(|error| path_error(&path, error))?
            };
            Ok(Consensus {
                name,
                label,
                path,
                sequences,
            })
        })
        .collect()
}

fn read_clades(path: &Path) -> io::Result<Clades> {
    let mut clades = Clades::new();
    for (index, line) in BufReader::new(File::open(path).map_err(|error| path_error(path, error))?)
        .lines()
        .enumerate()
    {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').map(str::trim).collect();
        match fields.as_slice() {
            ["Name", "Clade"] => continue,
            [name, clade] if !name.is_empty() && !clade.is_empty() => {
                if clades
                    .insert((*name).to_owned(), (*clade).to_owned())
                    .is_some()
                {
                    return Err(invalid(format!(
                        "Duplicate clade entry for '{name}' in '{}'",
                        path.display()
                    )));
                }
            }
            _ => {
                return Err(invalid(format!(
                    "'{}' line {} needs name and clade columns",
                    path.display(),
                    index + 1
                )));
            }
        }
    }
    Ok(clades)
}

fn fasttree_program(explicit: Option<&Path>) -> io::Result<PathBuf> {
    if let Some(program) = explicit {
        return Ok(program.to_owned());
    }
    if let Some(path) = std::env::var_os("PATH") {
        for folder in std::env::split_paths(&path) {
            for name in ["FastTree", "fasttree", "FastTreeMP"] {
                let program = folder.join(name);
                if program.is_file() {
                    return Ok(program);
                }
            }
        }
    }
    Err(io::Error::new(
        io::ErrorKind::NotFound,
        "FastTree was not found on PATH. Install FastTree or provide --fasttree /path/to/FastTree.",
    ))
}

fn place<'a>(
    region: &'a Region,
    genomes: &'a [Consensus],
    program: &Path,
    output: &Path,
) -> io::Result<Placement<'a>> {
    let safe_id = safe_name(&region.id);
    let alignment = output.join(format!("{safe_id}.fasta"));
    let mut writer = BufWriter::new(File::create_new(&alignment)?);
    for (index, sequence) in region.sequences.iter().enumerate() {
        write_sequence(&mut writer, &format!("haplotype{}", index + 1), sequence)?;
    }
    for genome in genomes {
        let seq = genome
            .sequences
            .get(&region.contig)
            .and_then(|seq| seq.get(region.start - 1..region.end))
            .ok_or_else(|| {
                invalid(format!(
                    "Consensus '{}' in '{}' does not cover {}:{}-{}",
                    genome.name,
                    genome.path.display(),
                    region.contig,
                    region.start,
                    region.end
                ))
            })?;
        write_sequence(&mut writer, &genome.label, seq)?;
    }
    writer.flush()?;
    drop(writer);

    let result = Command::new(program)
        .args(["-nt", "-quiet"])
        .arg(&alignment)
        .output()
        .map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "Cannot run '{}' for '{}': {error}",
                    program.display(),
                    region.id
                ),
            )
        })?;
    if !result.status.success() {
        return Err(io::Error::other(format!(
            "FastTree failed for '{}' ({}): {}",
            region.id,
            result.status,
            String::from_utf8_lossy(&result.stderr).trim()
        )));
    }
    let newick = std::str::from_utf8(&result.stdout).map_err(|error| {
        invalid(format!(
            "FastTree emitted invalid text for '{}': {error}",
            region.id
        ))
    })?;
    let tree = Tree::parse(newick)
        .map_err(|error| invalid(format!("FastTree output for '{}': {error}", region.id)))?;
    fs::write(output.join(format!("{safe_id}.tree")), newick)?;

    let closest = |haplotype| {
        let distances = tree.distances(haplotype)?;
        let mut best = None;
        for genome in genomes {
            let distance = *distances.get(genome.label.as_str()).ok_or_else(|| {
                invalid(format!(
                    "Tree for '{}' is missing '{}'",
                    region.id, genome.label
                ))
            })?;
            if best.is_none_or(|(_, closest)| distance < closest) {
                best = Some((genome.name.as_str(), distance));
            }
        }
        best.map(|(name, _)| name)
            .ok_or_else(|| invalid("No consensus leaves in tree"))
    };
    Ok(Placement {
        region,
        relatives: [closest("haplotype1")?, closest("haplotype2")?],
    })
}

fn write_sequence(writer: &mut impl Write, label: &str, sequence: &[u8]) -> io::Result<()> {
    writeln!(writer, ">{label}")?;
    for line in sequence.chunks(60) {
        writer.write_all(line)?;
        writeln!(writer)?;
    }
    Ok(())
}

fn write_reports(
    output: &Path,
    placements: &[Placement<'_>],
    clades: Option<&Clades>,
) -> io::Result<String> {
    let mut details = BufWriter::new(File::create_new(output.join(DETAILS))?);
    write!(
        details,
        "HaplotypeName\tContig\tStart\tStop\tHap1_relative\tHap2_relative"
    )?;
    if clades.is_some() {
        write!(details, "\tHap1_clade_or_other\tHap2_clade_or_other")?;
    }
    writeln!(details)?;
    let mut by_relative = BTreeMap::<&str, u128>::new();
    let mut by_clade = BTreeMap::<&str, u128>::new();
    for placement in placements {
        let region = placement.region;
        let [a, b] = placement.relatives;
        write!(
            details,
            "{}.tree\t{}\t{}\t{}\t{a}\t{b}",
            safe_name(&region.id),
            region.contig,
            region.start,
            region.end
        )?;
        if let Some(clades) = clades {
            write!(details, "\t{}\t{}", clades[a], clades[b])?;
        }
        writeln!(details)?;
        for relative in [a, b] {
            *by_relative.entry(relative).or_default() += region.len() as u128;
            if let Some(clades) = clades {
                *by_clade.entry(&clades[relative]).or_default() += region.len() as u128;
            }
        }
    }
    details.flush()?;

    let total: u128 = by_relative.values().sum();
    let percent = |count| count as f64 * 100.0 / total as f64;
    let mut relatives = String::from(
        "Haplotype relative\tClade\tTotal nt\thaplotype relatives (nt)\thaplotype relatives (%)\n",
    );
    for (relative, bases) in by_relative {
        let clade = clades.map_or("NA", |clades| clades[relative].as_str());
        relatives.push_str(&format!(
            "{relative}\t{clade}\t{total}\t{bases}\t{:.2}\n",
            percent(bases)
        ));
    }
    fs::write(output.join(RELATIVES_SUMMARY), &relatives)?;

    if clades.is_some() {
        let mut summary = BufWriter::new(File::create_new(output.join(CLADE_SUMMARY))?);
        writeln!(
            summary,
            "Clade\tTotal nt\thaplotype clades (nt)\thaplotype clades (%)"
        )?;
        for (clade, bases) in by_clade {
            writeln!(summary, "{clade}\t{total}\t{bases}\t{:.2}", percent(bases))?;
        }
        summary.flush()?;
    }
    Ok(relatives)
}

fn write_windows(
    output: &Path,
    placements: &[Placement<'_>],
    clades: Option<&Clades>,
    size: usize,
    lengths: &BTreeMap<String, usize>,
) -> io::Result<()> {
    let mut support = HashMap::<(&str, usize), [BTreeMap<&str, u128>; 2]>::new();
    for placement in placements {
        let region = placement.region;
        if lengths
            .get(&region.contig)
            .is_none_or(|&length| region.end > length)
        {
            return Err(invalid(format!(
                "Placement interval '{}' is outside the window reference",
                region.id
            )));
        }
        for index in (region.start - 1) / size..=(region.end - 1) / size {
            let start = index * size + 1;
            let end = start.saturating_add(size - 1);
            let overlap = region.end.min(end) - region.start.max(start) + 1;
            let votes = support.entry((&region.contig, index)).or_default();
            for (tally, relative) in votes.iter_mut().zip(placement.relatives) {
                let label = clades.map_or(relative, |clades| clades[relative].as_str());
                *tally.entry(label).or_default() += overlap as u128;
            }
        }
    }

    let mut writer = BufWriter::new(File::create_new(output.join(WINDOWS))?);
    writeln!(
        writer,
        "Contig\tWindow_Start\tWindow_Stop\tRunning_Position\tHap1\tHap2"
    )?;
    let mut cumulative = 0u128;
    for (contig, &length) in lengths {
        for (index, offset) in (0..length).step_by(size).enumerate() {
            let start = offset + 1;
            let end = offset.saturating_add(size).min(length);
            cumulative += (end - offset) as u128;
            let [a, b] = support
                .get(&(contig.as_str(), index))
                .map_or(["NA", "NA"], |votes| {
                    [top_label(&votes[0]), top_label(&votes[1])]
                });
            writeln!(writer, "{contig}\t{start}\t{end}\t{cumulative}\t{a}\t{b}")?;
        }
    }
    writer.flush()
}

fn write_window_figure(
    output: &Path,
    final_script: &Path,
    scale: usize,
    logger: &Logger,
) -> io::Result<()> {
    let script = output.join(PLOT_SCRIPT);
    let pdf = output.join(PLOT_PDF);
    let mut file = File::create_new(&script)?;
    writeln!(file, "width_scale <- {scale}")?;
    file.write_all(include_bytes!("placement_plot.R"))?;
    drop(file);

    let render = Command::new("Rscript")
        .arg("--vanilla")
        .arg(PLOT_SCRIPT)
        .current_dir(output)
        .output();
    match render {
        Ok(result) if result.status.success() && pdf.is_file() => {}
        Ok(result) => {
            let _ = fs::remove_file(&pdf);
            logger.warning(&format!(
                "Rscript did not produce the placement plot ({}). Saved script in '{}'. {}",
                result.status,
                final_script.display(),
                String::from_utf8_lossy(&result.stderr).trim()
            ));
        }
        Err(error) => {
            logger.warning(&format!(
                "Could not run Rscript ({error}). Saved placement plot script in '{}'.",
                final_script.display()
            ));
        }
    }
    Ok(())
}

fn top_label<'a>(votes: &BTreeMap<&'a str, u128>) -> &'a str {
    votes
        .iter()
        .max_by_key(|&(&name, &bases)| (bases, std::cmp::Reverse(name)))
        .map_or("NA", |(&name, _)| name)
}

fn create_output(root: &Path, stem: &str) -> io::Result<(PathBuf, String)> {
    // The summary suffix needs the most space in a filesystem filename.
    const MAX_PREFIX_BYTES: usize = 255 - RELATIVES_SUMMARY.len() - 1;
    let mut attempt = 1;
    loop {
        let suffix = if attempt == 1 {
            String::new()
        } else {
            format!("-{attempt}")
        };
        let limit = stem.len().min(MAX_PREFIX_BYTES - suffix.len());
        let mut end = limit;
        while !stem.is_char_boundary(end) {
            end -= 1;
        }
        let prefix = format!("{}{suffix}", &stem[..end]);
        let path = root.join(format!("{prefix}-placement"));
        match fs::create_dir(&path) {
            Ok(()) => return Ok((path, prefix)),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => attempt += 1,
            Err(error) => return Err(error),
        }
    }
}

fn publish_reports(source: &Path, output: &Path, prefix: &str, logger: &Logger) -> io::Result<()> {
    let mut published = Vec::new();
    let result = (|| {
        for name in [
            DETAILS,
            RELATIVES_SUMMARY,
            CLADE_SUMMARY,
            WINDOWS,
            PLOT_SCRIPT,
            PLOT_PDF,
        ] {
            let staged = source.join(name);
            if staged.try_exists()? {
                let path = output.join(format!("{prefix}-{name}"));
                fs::hard_link(&staged, &path)?;
                published.push(path);
                fs::remove_file(staged)?;
            }
        }
        Ok(())
    })();
    if result.is_err() {
        for path in published {
            if let Err(error) = fs::remove_file(&path) {
                logger.warning(&format!("Could not remove '{}': {error}", path.display()));
            }
        }
    }
    result
}

fn safe_name(name: &str) -> String {
    use std::fmt::Write as _;

    let mut safe = String::new();
    for byte in name.bytes() {
        if byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.' | b'-') {
            safe.push(char::from(byte));
        } else {
            write!(safe, "%{byte:02X}").unwrap();
        }
    }
    safe
}

fn path_error(path: &Path, error: io::Error) -> io::Error {
    io::Error::new(
        error.kind(),
        format!("Cannot read '{}': {error}", path.display()),
    )
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}
