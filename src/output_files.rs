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
    fs::create_dir_all(output_dir)?;
    let mut attempt = 1;
    loop {
        let path = if attempt == 1 {
            output_dir.join("tmp")
        } else {
            output_dir.join(format!("tmp-{attempt}"))
        };

        match fs::create_dir(&path) {
            Ok(()) => return Ok(path),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => attempt += 1,
            Err(error) => return Err(error),
        }
    }
}
