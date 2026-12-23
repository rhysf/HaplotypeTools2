use std::collections::{HashMap, HashSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

pub fn publish_outputs<const N: usize>(
    output_dir: &Path,
    stem: &str,
    staged: [(&Path, &str); N],
) -> io::Result<[PathBuf; N]> {
    let mut attempt = 1;
    loop {
        let stem = if attempt == 1 {
            stem.to_owned()
        } else {
            format!("{stem}-{attempt}")
        };
        let outputs = staged.map(|(_, suffix)| output_dir.join(format!("{stem}{suffix}")));

        // Publish complete files in the supplied order without replacing earlier outputs.
        let mut published = Vec::new();
        let result = staged
            .iter()
            .zip(&outputs)
            .try_for_each(|((source, _), destination)| {
                fs::hard_link(source, destination)?;
                published.push(destination);
                Ok::<(), io::Error>(())
            });
        match result {
            Ok(()) => return Ok(outputs),
            Err(error) => {
                for path in published {
                    fs::remove_file(path)?;
                }
                if error.kind() != io::ErrorKind::AlreadyExists {
                    return Err(error);
                }
                attempt += 1;
            }
        }
    }
}

pub fn create_work_dir(output_dir: &Path) -> io::Result<PathBuf> {
    create_numbered_dir(output_dir, "tmp")
}

pub fn create_numbered_dir(output_dir: &Path, name: &str) -> io::Result<PathBuf> {
    create_available_dir(output_dir, OsStr::new(name), "-")
}

pub fn create_run_dir(requested: &Path) -> io::Result<PathBuf> {
    let name = requested.file_name().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "The output path must name a directory",
        )
    })?;
    let parent = requested.parent().unwrap_or(Path::new(""));
    create_available_dir(parent, name, "").map_err(|error| {
        io::Error::new(
            error.kind(),
            format!(
                "Cannot reserve output directory '{}': {error}",
                requested.display()
            ),
        )
    })
}

fn create_available_dir(parent: &Path, name: &OsStr, separator: &str) -> io::Result<PathBuf> {
    fs::create_dir_all(parent)?;
    let mut attempt = 1;
    loop {
        let mut candidate = name.to_os_string();
        if attempt > 1 {
            candidate.push(format!("{separator}{attempt}"));
        }
        let path = parent.join(candidate);
        match fs::create_dir(&path) {
            Ok(()) => return Ok(path),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => attempt += 1,
            Err(error) => return Err(error),
        }
    }
}

// Leave room for two labels, the pair separator, and collision suffixes.
const MAX_LABEL_BYTES: usize = 100;

pub fn sample_labels(names: &[&str]) -> Vec<String> {
    let bases: Vec<_> = names.iter().map(|name| folder_label(name)).collect();
    let mut counts = HashMap::new();
    for base in &bases {
        *counts.entry(base.to_ascii_lowercase()).or_insert(0) += 1;
    }

    let mut next_suffix = HashMap::new();
    let mut used = HashSet::new();
    bases
        .into_iter()
        .map(|base| {
            let key = base.to_ascii_lowercase();
            if counts[&key] == 1 {
                return base;
            }

            let suffix = next_suffix.entry(key).or_insert(1);
            loop {
                let name = format!("{base}-{suffix}");
                *suffix += 1;
                let candidate = name.to_ascii_lowercase();
                if !counts.contains_key(&candidate) && used.insert(candidate) {
                    return name;
                }
            }
        })
        .collect()
}

pub fn folder_label(name: &str) -> String {
    let mut label = String::new();
    let bytes = name.as_bytes();
    for (index, &byte) in bytes.iter().enumerate() {
        if label.len() >= MAX_LABEL_BYTES {
            break;
        }
        let interior_dot = byte == b'.' && index > 0 && index + 1 < bytes.len();
        if byte.is_ascii_alphanumeric() || byte == b'-' || byte == b'_' || interior_dot {
            label.push(char::from(byte));
        } else {
            write!(label, "%{byte:02X}").expect("writing to a String cannot fail");
        }
    }
    label
}
