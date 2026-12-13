# RustySpector

A fast, parallel Rust implementation of [**Inspector**](https://github.com/Maggi-Chen/Inspector) for evaluating and correcting long-read *de novo* genome assemblies.

RustySpector works on **any genome and long-read dataset** (PacBio HiFi, Oxford Nanopore, PacBio CLR) and supports:
- **Reference-free evaluation** (`rustyspector`) — contig continuity stats (N50), read-to-contig mapping summary, structural error detection (`>= 50 bp`), small-scale base error detection, and Phred-scaled QV scoring.
- **Reference-based evaluation** (`--ref`) — optional contig-to-reference alignment, reference depth coverage (0/1/2/>2), NA50, and contig-vs-reference structural/base-pair differences.
- **Small & fragmented genome preset** (`--small_genome` / `--fragmented`) — tunes contig-length cutoffs for microbial, viral, organellar, or draft assemblies.
- **Assembly error correction** (`rustyspector-correct`) — fixes base-level errors directly and resolves structural errors via local Flye reassembly.

## Why RustySpector?

- **Output-compatible with Inspector:** reproduces Inspector's `summary_statistics`, `structural_error.bed`, `small_scale_error.bed`, and reference-mode outputs.
- **Parallel & deterministic:** uses `rayon` across contigs while preserving input contig ordering in every output file.
- **More robust than Python Inspector:** eliminates Python `multiprocessing` worker crashes (e.g. `forkserver` silent contig drops on Python 3.12+/3.14) and ships with pure-Rust BAM parsing (`noodles`, no `pysam`/`scipy`/`statsmodels` needed).
- **Drop-in accelerated mapper support:** works with stock `minimap2` or faster forks such as `mm2-plus` via `--minimap2` or `INSPECTOR_MINIMAP2`.

## Dependencies

External tools required on `PATH` (or passed via CLI flags / environment variables):

| Tool | Needed for | Override flag / env var |
|---|---|---|
| [`minimap2`](https://github.com/lh3/minimap2) (>= 2.15) or `mm2-plus` | Read mapping, `--ref`, structural correction | `--minimap2` / `INSPECTOR_MINIMAP2` |
| [`samtools`](https://github.com/samtools/samtools) (>= 1.9) | BAM sort/index/faidx/mpileup | `--samtools` / `INSPECTOR_SAMTOOLS` |
| [`flye`](https://github.com/fenderglass/Flye) (>= 2.8.3) | `rustyspector-correct` structural correction only | `--flye` / `INSPECTOR_FLYE` |

## Installation

### From source (Cargo)

```sh
git clone https://github.com/blytrm/RustySpector.git
cd RustySpector
cargo build --release
# Binaries are at target/release/rustyspector and target/release/rustyspector-correct
```

Or install directly onto `~/.cargo/bin`:

```sh
cargo install --path .
```

### Docker

```sh
docker build -t rustyspector .
docker run --rm -v "$PWD":/data -w /data rustyspector \
    -c contigs.fa -r reads.fastq.gz -o out/ -d hifi -t 8
```

## Quick Start

### 1. Reference-free evaluation (any genome + reads)

```sh
# PacBio HiFi
rustyspector -c contigs.fa -r hifi_reads.fastq.gz -o eval_out/ -d hifi -t 16

# Oxford Nanopore
rustyspector -c contigs.fa -r ont_reads.fastq.gz -o eval_out/ -d nanopore -t 16

# PacBio CLR (multiple read files supported)
rustyspector -c contigs.fa -r reads_1.fq.gz reads_2.fq.gz -o eval_out/ -d clr -t 16

# Diploid / two-haplotype evaluation
rustyspector -c hap1.fa hap2.fa -r reads.fastq.gz -o eval_out/ -d hifi -t 16
```

### 2. Small or fragmented genomes (bacteria, viruses, draft assemblies)

By default (matching Inspector), structural errors are only checked on contigs `>= 1,000,000 bp` and contigs `< 10,000 bp` are filtered out. For small or fragmented genomes, pass `--small_genome` (sets `--min_contig_length 1000` and `--min_contig_length_assemblyerror 10000`) or set explicit thresholds:

```sh
rustyspector -c draft_contigs.fa -r reads.fastq.gz -o eval_out/ -d nanopore --small_genome -t 8
```

### 3. Reference-based evaluation (`--ref`)

```sh
# Combined reference-free + reference-based evaluation
rustyspector -c contigs.fa -r reads.fastq.gz --ref reference.fa -o eval_out/ -d hifi -t 16

# Reference-only evaluation (no reads required)
rustyspector -c contigs.fa --ref reference.fa -o eval_out/ -t 16
```

### 4. Assembly error correction (`rustyspector-correct`)

Run after `rustyspector` evaluation (requires `valid_contig.fa`, `read_to_contig.bam`, and the `.bed` files in `eval_out/`):

```sh
# Base + structural correction
rustyspector-correct -i eval_out/ --datatype pacbio-hifi -o corrected_out/ -t 16

# Base-only correction (does not require Flye)
rustyspector-correct -i eval_out/ --datatype pacbio-hifi --skip_structural -o corrected_out/ -t 8
```

`rustyspector-correct --datatype` uses Flye's read-type names: `pacbio-raw`, `pacbio-hifi`, `pacbio-corr`, `nano-raw`, `nano-corr`.

## CLI Reference (`rustyspector`)

| Option | Default | Description |
|---|---|---|
| `-c, --contig <FILE>...` | required | 1 assembly FASTA/FASTA.gz, or 2 haplotype files |
| `-r, --read <FILE>...` | optional w/ `--ref` | Sequencing reads (FASTA/FASTQ, optionally `.gz`) |
| `-d, --datatype <TYPE>` | `clr` | Read platform: `clr`, `hifi`, or `nanopore` |
| `--ref <FILE>` | none | Optional reference genome FASTA(.gz) for reference-based mode |
| `-o, --outpath <DIR>` | `./rustyspector_out/` | Output directory |
| `-t, --thread <N>` | `8` | Thread count for mapping and parallel analysis |
| `--small_genome` (`--fragmented`) | `false` | Preset for small/fragmented assemblies (`1000` / `10000` bp cutoffs) |
| `--min_contig_length <BP>` | `10000` (`1000`) | Minimum contig length evaluated |
| `--min_contig_length_assemblyerror <BP>` | `1000000` (`10000`) | Minimum contig length for structural error detection |
| `--min_assembly_error_size <BP>` | `50` | Minimum structural error size |
| `--max_assembly_error_size <BP>` | `4000000` | Maximum structural error size |
| `--min_depth <FLOAT>` | `20%` of mean depth | Minimum depth for a base to count toward valid bases in QV |
| `--pvalue <FLOAT>` | `0.01` HiFi / `0.05` other | Maximum binomial p-value for small-scale errors |
| `--skip_read_mapping` | `false` | Reuse existing `read_to_contig.bam` in `-o` |
| `--skip_structural_error` | `false` | Skip large structural error detection |
| `--skip_base_error` | `false` | Skip small-scale base error detection |
| `--minimap2 <BIN>` | `INSPECTOR_MINIMAP2` / `minimap2` | Custom minimap2 binary (e.g. `mm2-plus`) |
| `--samtools <BIN>` | `INSPECTOR_SAMTOOLS` / `samtools` | Custom samtools binary |

## Output Files

- `summary_statistics` — contig continuity stats, alignment summary, structural & small-scale error counts, QV score, and (if `--ref`) reference coverage, NA50, and contig-to-reference summary.
- `structural_error.bed` — reference-free large structural errors (`Expansion`, `Collapse`, `HaplotypeSwitch`, `Inversion`).
- `small_scale_error.bed` — reference-free base-level errors (`BaseSubstitution`, `SmallExpansion`, `SmallCollapse`) with binomial p-values.
- `valid_contig.fa`, `contig_length_info`, `read_to_contig.bam(.bai)` — filtered assembly and read alignments.
- `structural_errors_ref.bed`, `small_scale_error_ref.bed` — reference-mode outputs (when `--ref` is set).
- `contig_corrected.fa` — corrected assembly (from `rustyspector-correct`).

## Verification & Validation

Run the unit tests and portable end-to-end verification suite:

```sh
cargo test
./scripts/verify.sh
./scripts/verify_correct.sh
```

RustySpector has been validated against the original Python Inspector on three
large (~2 Gbp) long-read vertebrate assemblies spanning all three major
platforms. Evaluation output is concordant — byte-identical where alignment is
deterministic, QV deltas `< 0.001` elsewhere — at substantially lower wall time:

- **Nanopore (~60x):** byte-identical evaluation, QV exact.
- **PacBio HiFi:** evaluation and `rustyspector-correct` validated at
  1,717-contig scale. Also surfaced a latent concurrency fragility in the
  original Python correction driver (silent contig drops under newer Python)
  that RustySpector does not share.
- **PacBio CLR (74x):** concordant structural (100% within ±100 bp) and
  small-scale (Jaccard 99.97%, QV Δ `< 0.001`) results.

| Dataset           | Platform     | Stage      | Speedup vs Python        |
|-------------------|--------------|------------|--------------------------|
| ~60x, 2.0 Gbp     | Nanopore     | Analysis   | 3.2x (3.4x e2e, mm2-plus)|
| 1,717 ctg, 2.2 Gbp| PacBio HiFi  | End-to-end | 2.55x                    |
| 74x, 1.9 Gbp      | PacBio CLR   | Evaluation | 1.78x                    |

## Citation & License

Licensed under the MIT License ([`LICENSE`](LICENSE)).  
RustySpector is a Rust port of Inspector; please cite the original Inspector publication if you use this tool:

> Chen, Y., Zhang, Y., Wang, A.Y. *et al.* Accurate long-read de novo assembly evaluation with Inspector. *Genome Biology* **22**, 312 (2021). https://doi.org/10.1186/s13059-021-02527-4
