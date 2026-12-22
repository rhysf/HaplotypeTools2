use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::io::{self, Write};

pub type AgreementTally = BTreeMap<u128, usize>;

pub fn write_agreement_tally(writer: &mut impl Write, tally: &AgreementTally) -> io::Result<()> {
    writeln!(writer, "Percent Agree\tTally")?;
    for (percent, count) in tally {
        writeln!(writer, "{}.{:02}\t{count}", percent / 100, percent % 100)?;
    }
    Ok(())
}

#[derive(Default)]
pub struct WindowSummary {
    sites: usize,
    phased_sites: usize,
    // Phase groups are local to one window and sample. Store their first and last positions.
    bounds: HashMap<(usize, usize), (u64, u64)>,
}

impl WindowSummary {
    pub fn record_site(&mut self, position: u64, groups: impl Iterator<Item = (usize, usize)>) {
        self.sites += 1;
        let mut phased = false;
        for group in groups {
            let (first, last) = self.bounds.entry(group).or_insert((position, position));
            *first = position.min(*first);
            *last = position.max(*last);
            phased = true;
        }
        self.phased_sites += usize::from(phased);
    }
}

#[derive(Default)]
pub struct RunSummary {
    sites: usize,
    phased_sites: usize,
    phase_groups: usize,
    haplotype_lengths: BTreeMap<u64, usize>,
}

impl RunSummary {
    pub fn add_window(&mut self, window: WindowSummary) {
        self.sites += window.sites;
        self.phased_sites += window.phased_sites;
        self.phase_groups += window.bounds.len();
        for (first, last) in window.bounds.into_values() {
            let length = last - first + 1;
            // One diploid phase group represents two haplotypes with the same observed span.
            *self.haplotype_lengths.entry(length).or_default() += 2;
        }
    }

    fn metrics(&self) -> [(&'static str, usize); 4] {
        [
            ("Number of sites in the VCF", self.sites),
            ("Number of phased sites in the VCF", self.phased_sites),
            ("Number of phase groups", self.phase_groups),
            ("Number of haplotypes made", self.phase_groups * 2),
        ]
    }

    pub fn write_report(&self, writer: &mut impl Write) -> io::Result<()> {
        writeln!(writer, "Metric\tCount")?;
        for (label, count) in self.metrics() {
            writeln!(writer, "{label}\t{count}")?;
        }
        writeln!(writer, "\nHaplotype length (bp)\tNumber of haplotypes")?;
        for (length, count) in &self.haplotype_lengths {
            writeln!(writer, "{length}\t{count}")?;
        }
        Ok(())
    }

    pub fn terminal_report(&self) -> String {
        let mut report = String::new();
        for (label, count) in self.metrics() {
            writeln!(report, "{label}\t{count}").unwrap();
        }

        report.push_str("\nHaplotype length histogram (bp)\n");
        let (Some((&shortest, _)), Some((&longest, _))) = (
            self.haplotype_lengths.first_key_value(),
            self.haplotype_lengths.last_key_value(),
        ) else {
            report.push_str("No phased haplotypes");
            return report;
        };

        const MAX_BINS: u64 = 10;
        const BAR_WIDTH: u128 = 36;
        let span = longest - shortest + 1;
        let width = span.div_ceil(MAX_BINS);
        let mut bins = vec![0; span.div_ceil(width) as usize];
        for (&length, &count) in &self.haplotype_lengths {
            bins[((length - shortest) / width) as usize] += count;
        }

        let peak = bins.iter().max().copied().unwrap_or(1);
        let label_width = longest.to_string().len();
        for (index, count) in bins.into_iter().enumerate() {
            let start = shortest + index as u64 * width;
            let end = start + (width - 1).min(longest - start);
            let bar = "#".repeat((count as u128 * BAR_WIDTH).div_ceil(peak as u128) as usize);
            writeln!(
                report,
                "{start:>label_width$}-{end:<label_width$} | {bar} {count}"
            )
            .unwrap();
        }
        report.trim_end().to_owned()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_each_site_once_and_groups_separately_by_sample_and_window() {
        let mut first = WindowSummary::default();
        first.record_site(2, [(0, 1), (1, 1)].into_iter());
        first.record_site(5, [(0, 1)].into_iter());
        first.record_site(8, [(1, 1)].into_iter());
        first.record_site(9, std::iter::empty());
        let mut second = WindowSummary::default();
        second.record_site(12, [(0, 1)].into_iter());
        second.record_site(15, [(0, 1)].into_iter());

        let mut summary = RunSummary::default();
        summary.add_window(first);
        summary.add_window(second);
        assert_eq!(
            (summary.sites, summary.phased_sites, summary.phase_groups),
            (6, 5, 3)
        );
        assert_eq!(summary.haplotype_lengths, BTreeMap::from([(4, 4), (7, 2)]));
        assert!(
            summary
                .terminal_report()
                .contains("Number of haplotypes made\t6")
        );
    }

    #[test]
    fn empty_summary_contains_zero_counts_and_no_histogram_rows() {
        let summary = RunSummary::default();
        let mut report = Vec::new();
        summary.write_report(&mut report).unwrap();
        let report = String::from_utf8(report).unwrap();
        assert!(report.contains("Number of haplotypes made\t0"));
        assert!(report.ends_with("Haplotype length (bp)\tNumber of haplotypes\n"));
        assert!(summary.terminal_report().ends_with("No phased haplotypes"));
    }
}
