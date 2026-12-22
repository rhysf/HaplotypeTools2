use crate::phase_vcf::VcfWindow;
use rayon::{ThreadPool, prelude::*};
use rust_htslib::bam::record::{Cigar, CigarStringView};
use rust_htslib::bam::{IndexedReader, Read, Record};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

pub fn split_bam(
    path: &Path,
    output_dir: &Path,
    windows: &[VcfWindow],
    pool: Option<&ThreadPool>,
) -> io::Result<()> {
    fs::create_dir_all(output_dir)?;
    if windows.is_empty() {
        return Ok(());
    }

    let Some(pool) = pool.filter(|_| windows.len() > 1) else {
        return split_batch(path, output_dir, windows);
    };

    let workers = pool.current_num_threads().min(windows.len());
    let batch_size = windows.len() / workers;
    let remainder = windows.len() % workers;
    pool.install(|| {
        (0..workers).into_par_iter().try_for_each(|index| {
            // Each batch reuses its own indexed reader across consecutive windows.
            let start = index * batch_size + index.min(remainder);
            let end = start + batch_size + usize::from(index < remainder);
            split_batch(path, output_dir, &windows[start..end])
        })
    })
}

fn split_batch(path: &Path, output_dir: &Path, windows: &[VcfWindow]) -> io::Result<()> {
    let mut bam = IndexedReader::from_path(path).map_err(|error| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("could not open the indexed BAM ({error}). Use a coordinate-sorted BAM with a BAI or CSI index"),
        )
    })?;
    let mut record = Record::new();

    for window in windows {
        let label = window.file_label();
        let region_error = |message: &str| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("window {label}: {message}"),
            )
        };

        let tid = bam
            .header()
            .tid(window.contig.as_bytes())
            .ok_or_else(|| region_error("VCF contig is absent from the BAM header"))?;
        let contig_len = bam
            .header()
            .target_len(tid)
            .ok_or_else(|| region_error("missing BAM contig length"))?;
        if window.start >= contig_len {
            return Err(region_error("VCF window starts beyond the BAM contig"));
        }

        // The same start and stop labels are zero-based, half-open fetch coordinates.
        let start =
            i64::try_from(window.start).map_err(|_| region_error("start is out of range"))?;
        let end = i64::try_from(window.stop.min(u128::from(contig_len)))
            .map_err(|_| region_error("end is out of range"))?;
        bam.fetch((tid, start, end))
            .map_err(|error| region_error(&error.to_string()))?;

        let file = File::create_new(alignment_path(path, output_dir, &label))?;
        let mut writer = BufWriter::new(file);
        while let Some(result) = bam.read(&mut record) {
            result.map_err(|error| region_error(&error.to_string()))?;
            if !record.is_unmapped() {
                write_alignment(&mut writer, &record)?;
            }
        }
        writer.flush()?;
    }

    Ok(())
}

pub fn alignment_path(bam: &Path, output_dir: &Path, window_label: &str) -> PathBuf {
    let basename = bam.file_name().unwrap_or_default().to_string_lossy();
    output_dir.join(format!("{basename}-{window_label}.tsv"))
}

fn write_alignment(writer: &mut impl Write, record: &Record) -> io::Result<()> {
    let cigar = record.cigar();
    let (query_start, query_end) = query_bounds(&cigar);
    let mut sequence = record.seq().as_bytes();
    if sequence.is_empty() {
        // Bio::DB::HTS uses Ns when the BAM record omits SEQ.
        sequence.resize((query_end - query_start + 1).max(0) as usize, b'N');
    }

    // BAM stores the sequence in reference orientation, including for reverse alignments.
    write!(writer, "{}\t{}\t", record.pos() + 1, cigar.end_pos())?;
    writer.write_all(&sequence)?;
    writeln!(writer, "\t{query_start}\t{query_end}\t{cigar}")
}

fn query_bounds(cigar: &CigarStringView) -> (i64, i64) {
    let query_length = cigar
        .iter()
        .filter_map(|op| match op {
            Cigar::Match(len)
            | Cigar::Ins(len)
            | Cigar::SoftClip(len)
            | Cigar::Equal(len)
            | Cigar::Diff(len) => Some(i64::from(*len)),
            _ => None,
        })
        .sum::<i64>();

    // Match the legacy Bio::DB::HTS Query coordinates at either end of the CIGAR.
    let terminal_skip = |op: &Cigar| {
        matches!(
            op,
            Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::RefSkip(_)
        )
    };
    let skip_len = |op: &Cigar| match op {
        Cigar::SoftClip(len) | Cigar::RefSkip(len) => i64::from(*len),
        _ => 0,
    };
    let leading = cigar
        .iter()
        .take_while(|op| terminal_skip(op))
        .map(skip_len)
        .sum::<i64>();
    let trailing = cigar
        .iter()
        .rev()
        .take_while(|op| terminal_skip(op))
        .map(skip_len)
        .sum::<i64>();
    (leading + 1, query_length - trailing)
}
