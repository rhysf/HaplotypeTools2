use std::ffi::OsStr;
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
