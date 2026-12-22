# HaplotypeTools2

HaplotypeTools2 phases variants using aligned reads, finds regions phased across
samples, writes haplotype FASTAs, and identifies their nearest consensus genomes.

## Quick start

On macOS or Linux, build with Rust, a C toolchain, and libclang.

```bash
git clone https://github.com/rhysf/HaplotypeTools2.git
cd HaplotypeTools2
cargo install --path . --locked
```

Put `FastTree` on your PATH for placement and `Rscript` for PDF plots.
You can also supply the FastTree executable with `--fasttree`.

From the repository root, run all four steps on the bundled example.

```bash
HaplotypeTools \
  -r examples/Hybrid-SA.vcf-chr1.fasta \
  -v examples/Hybrid-SA.vcf-chr1.vcf \
  -b examples/Hybrid-SA.vcf-chr1.bam \
  -n examples/Name_Type_Location_consensus_genomes.tab
```

The default pipeline produces haplotype FASTAs. Adding `-n` runs placement
on both PIA FASTA sets. Use `-s` with a comma-separated list to choose
specific steps. Run `HaplotypeTools --help`
for the full option list.

## Outputs

`--output_dir` sets the parent directory (default `haplotypetools_output`).
Each step uses the files produced earlier in the same run.

| Folder | Files |
| --- | --- |
| `haplotypetools_step1-phase-vcf` | Phased VCF, site and haplotype summary, and combined agreement tally |
| `haplotypetools_step2-phased-vcf-to-pia` | Region tables and summaries for Phased in Any (`-p-1`) and Phased in All (`-p-2`) |
| `haplotypetools_step3-pia-to-fasta` | Paired `_1.fasta` and `_2.fasta` files for each sample and PIA table |
| `haplotypetools_step4-haplotype-placer` | Alignments, Newick trees, and placement reports in a folder per FASTA pair. With `-r`, also a window table, R script, and PDF when `Rscript` is available |

The terminal prints the phasing summary and length histogram, both PIA
summaries, and each nearest-relatives summary. Use `-k` to retain phasing
intermediates in the Step 1 folder's `tmp/` directory.

## Run a step on its own

```bash
# Phase variants using a coordinate-sorted BAM with a BAI or CSI index
HaplotypeTools -s phase-vcf -v calls.vcf -b reads.bam -r reference.fasta

# Make both PIA tables from an existing HaplotypeTools-phased VCF
HaplotypeTools -s phased-vcf-to-pia -v phased.vcf -r reference.fasta

# Convert existing PIA tables and phased calls to haplotype FASTAs
HaplotypeTools -s pia-to-fasta -v phased.vcf -r reference.fasta \
  -l phased-in-any.tab,phased-in-all.tab

# Place existing paired haplotype FASTAs against consensus genomes
HaplotypeTools -s haplotype-placer -n consensus.tsv \
  --haplotype-1 sample_1.fasta --haplotype-2 sample_2.fasta
```

- **Phasing.** Supply one BAM per VCF sample in VCF file and header order.
  `-m` sets the minimum read depth per allele (default 4), `-c` the minimum
  agreement (90%), and `-w` the window size (100,000 bp). Use `-t` for parallel
  BAM extraction and phasing. Phase groups stay within windows. Agreement
  tallies include sites that pass depth filtering, including those below the
  agreement cutoff.
- **PIA and FASTA.** Both steps accept comma-separated phased VCFs and
  multi-sample VCFs. PIA expects HaplotypeTools-phased VCFs. The
  `--pia-samples` and `--fasta-samples` options select samples. PIA coordinates
  are one-based and inclusive. FASTA records are split at each sample's phase
  block boundaries. Use `--pia-min-length` and `--fasta-min-length` to change
  the 10-base defaults, and `--fasta-include-indels` to include phased indels.
- **Placement.** The consensus manifest has three tab-separated columns for
  genome name, the literal `FASTA`, and path relative to the manifest or
  absolute. Paired FASTAs use matching `contig_start_end` record IDs and share
  reference coordinates with the consensus genomes. Use `--placer-min-length`
  to change the 100-base minimum. Add `-r reference.fasta` for window reports
  and plots. `--placer-window-size` sets the bin width (10,000 bp), and
  `--placer-plot-scale` sets the figure width scale (7000). A two-column
  name-and-clade table passed with `--placer-clades` enables clade summaries.
