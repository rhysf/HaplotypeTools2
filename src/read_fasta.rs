use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

pub fn read_fasta(
    path: &Path,
    needed: impl Fn(&str) -> bool,
) -> io::Result<HashMap<String, Vec<u8>>> {
    let mut sequences = HashMap::new();
    let mut current = None;
    let mut seen_header = false;
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            seen_header = true;
            let name = header
                .split_whitespace()
                .next()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty FASTA ID"))?;
            current = needed(name).then(|| name.to_owned());
            if let Some(ref name) = current
                && sequences.insert(name.clone(), Vec::new()).is_some()
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate FASTA sequence ID '{name}'"),
                ));
            }
        } else if let Some(sequence) = current.as_deref().and_then(|name| sequences.get_mut(name)) {
            sequence.extend(line.bytes().filter(|byte| !byte.is_ascii_whitespace()));
        } else if !seen_header && !line.trim().is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "data before first FASTA header",
            ));
        }
    }
    if !seen_header {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no sequences in FASTA",
        ));
    }
    Ok(sequences)
}
