<p align="center">
<img src="https://github.com/rhysf/HaplotypeTools/blob/main/resources/logo.png?raw=true" width="400" height="400" />
</p>

HaplotypeTools2 phases variants using aligned reads, finds regions phased across
samples, writes haplotype FASTAs, identifies their nearest consensus genomes, and
compares phased samples for candidate crossovers. It is a rewrite of HaplotypeTools 
in Rust, resulting in much faster run times, as well as combining individual scripts 
into a single tool.

## Quick start

On macOS or Linux, build with Rust, a C toolchain, and libclang.

```bash
git clone https://github.com/rhysf/HaplotypeTools2.git
cd HaplotypeTools2
cargo install --path . --locked
```

Put `FastTree` on your PATH for placement and `Rscript` for PDF plots.
You can also supply the FastTree executable with `--fasttree`.

From the repository root, run phasing through placement on the bundled
single-sample example.

```bash
HaplotypeTools all \
  -r examples/Hybrid-SA.vcf-chr1.fasta \
  -v examples/Hybrid-SA.vcf-chr1.vcf \
  -b examples/Hybrid-SA.vcf-chr1.bam \
  -n examples/Name_Type_Location_consensus_genomes.tab
```

`HaplotypeTools all` phases variants and produces haplotype FASTAs. Adding
`-n` runs placement on both PIA FASTA sets. With two or more samples, the pipeline finishes with
pairwise crossover analysis. The bundled example has one sample and skips
Step 5. Run `HaplotypeTools` to list commands or
`HaplotypeTools <command> --help` for command-specific options.

## Outputs

`--output_dir` sets the output directory for the run (default
`haplotypetools_output`). If that name already exists, the run uses the next
available name, such as `haplotypetools_output2` or `haplotypetools_output3`.
The command folders and filenames follow the same naming rules in each run.

| Folder | Files |
| --- | --- |
| `haplotypetools-phase` | Phased VCF, site and haplotype summary, and combined agreement tally |
| `haplotypetools-vcf2pia` | Region tables and summaries for Phased in Any (`-p-1`) and Phased in All (`-p-2`) |
| `haplotypetools-pia2fa` | Paired `_1.fasta` and `_2.fasta` files for each sample and PIA table |
| `haplotypetools-hp` | Placement reports prefixed with the FASTA pair name. Alignments and Newick trees stay in a subfolder per pair. With `-r`, also a window table, R script, and PDF when `Rscript` is available |
| `haplotypetools-xo` | Pairwise summary, shared markers, and candidate crossover intervals and classifications |
| `haplotypetools-vcf2fa` | One reference-based consensus FASTA per VCF sample and a placement manifest |

The terminal prints the phasing summary and length histogram, both PIA
summaries, and each nearest-relatives summary. Use `-k` to retain phasing
intermediates in the `haplotypetools-phase/tmp/` directory.

## Run a step on its own

```bash
# Phase variants using a coordinate-sorted BAM with a BAI or CSI index
HaplotypeTools phase -v calls.vcf -b reads.bam -r reference.fasta

# Make both PIA tables from an existing HaplotypeTools-phased VCF
HaplotypeTools vcf2pia -v phased.vcf -r reference.fasta

# Convert existing PIA tables and phased calls to haplotype FASTAs
HaplotypeTools pia2fa -v phased.vcf -r reference.fasta \
  -l phased-in-any.tab,phased-in-all.tab

# Place existing paired haplotype FASTAs against consensus genomes
HaplotypeTools hp -n consensus.tsv \
  --haplotype-1 sample_1.fasta --haplotype-2 sample_2.fasta

# Make consensus genome assembly from VCF
HaplotypeTools vcf2fa -v calls.vcf -r reference.fasta

# Identify crossovers
HaplotypeTools xo -v sample1.phased.vcf,sample2.phased.vcf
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

## Identify crossovers

Step 5 compares every sample pair. To run it on its own, supply at least two
samples in one or more HaplotypeTools-phased VCFs. No BAM or reference FASTA
is needed for standalone runs.

```bash
HaplotypeTools xo -v sample1.phased.vcf,sample2.phased.vcf
HaplotypeTools xo -v multisample.phased.vcf
```

`HaplotypeTools all` uses the phased VCF produced in the same run. To run
just phasing and crossover analysis, run `phase` first, then pass its
output VCF to `xo`.

Pair folders use the sample names, for example `sampleA_vs_sampleB`.
Repeated names receive numbered suffixes in input order. `samples.txt` maps
the names used in the output to their input VCFs, including the original VCFs
when running `all`. `Pairwise-Summary.tab` reports counts for each pair.
Within each pair, `Phase-Positions-Refined.tab` reports
one-based intervals between markers where the relative allele orientation
switches inside overlapping phase groups. Switches less than 1,000 bp apart
in the same overlap are labelled likely gene conversion. Other switches
with at least three comparable markers on each side within 10,000 bp of
the right marker are labelled meiosis candidates. The rest are unresolved.

## Make consensus FASTAs from VCFs

`vcf2fa` accepts one or more comma-separated VCFs with haploid or diploid
genotypes and a shared matching reference FASTA. It writes one
`<vcf>-<sample>-consensus.fasta` per sample, with numbered suffixes on repeated
sample names. One combined `Name_Type_Location_consensus_genomes.tab` lists
the FASTAs for `hp -n`. Leave indels off for placement to retain reference
coordinates.

```bash
HaplotypeTools vcf2fa -v first.vcf,second.vcf -r reference.fasta
HaplotypeTools vcf2fa -v calls.vcf -r reference.fasta -i y -a a -t sampleA -s chr1
```

Use `-i y` to include homozygous indels, `-h n` to skip heterozygous calls
with two non-reference alleles, and `-a a` to use IUPAC ambiguity codes
instead of taking the first allele. Heterozygous indels retain the
reference. Spanning-deletion alleles (`*`) are handled by their upstream
record. `-n` sets the character for missing calls (default `N`).
Use `-s` for a single contig and `-t` to select a sample name across the VCFs.
Run `HaplotypeTools vcf2fa --help` for all options.
