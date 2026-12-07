# TrackTx — Nascent RNA Analysis Pipeline

<div align="center">

**A Nextflow pipeline for PRO-seq and nascent RNA-seq analysis**

[![CI](https://github.com/SerhatAktay/TrackTx/actions/workflows/ci.yml/badge.svg)](https://github.com/SerhatAktay/TrackTx/actions/workflows/ci.yml)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A526.04.0-23aa62.svg)](https://www.nextflow.io/)
[![Docker](https://img.shields.io/badge/docker-supported-0db7ed.svg)](https://www.docker.com/)
[![Conda](https://img.shields.io/badge/conda-supported-green.svg)](https://conda.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Release](https://img.shields.io/badge/release-1.4.0-blue.svg)](https://github.com/serhataktay/tracktx/releases/tag/v1.4.0)

</div>

---

## Introduction

TrackTx analyzes nascent RNA sequencing data (PRO-seq, GRO-seq) to measure real-time transcription: where RNA polymerase is engaged, how it pauses, and where transcription initiates divergently.

**Pipeline summary:**

1. Trim and quality-filter reads ([cutadapt](https://cutadapt.readthedocs.io/), [umi_tools](https://umi-tools.readthedocs.io/))
2. Align to the reference and spike-in genome ([bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/))
3. Generate strand-specific coverage tracks ([bedtools](https://bedtools.readthedocs.io/), bedGraphToBigWig)
4. Normalize to CPM and spike-in CPM (optionally by gene-end signal)
5. Detect divergent transcription (Gaussian Mixture Model; see [Methods and limitations](#methods-and-limitations))
6. Assign signal to functional genomic regions and compute Pol II pausing indices
7. QC and report, per-sample and cohort-wide ([MultiQC](https://multiqc.info/), [deepTools](https://deeptools.readthedocs.io/))

```mermaid
graph LR
    A[FASTQ] --> B[cutadapt / umi_tools]
    B --> C[bowtie2 alignment]
    C --> D[bedtools coverage tracks]
    D --> E[CPM / spike-in normalization]
    E --> F[Divergent transcription + Pol II pausing]
    F --> G[MultiQC + HTML reports]
```

One command takes raw reads to publication-ready outputs. It handles single- and paired-end data, PRO-seq and GRO-seq, UMIs, barcodes, and spike-in normalization, and runs the same way on a laptop, a workstation, or an HPC cluster.

Every track set comes in two flavors: `main` (best alignment per read, for quantitative analysis) and `allMap` (every reported alignment, for spotting signal in repetitive regions), split by the `NH` tag.

This README describes the `main` branch. Features marked *unreleased* are newer than 1.4.0; see the [changelog](CHANGELOG.md).

---

## Contents

- [Quick Start](#quick-start)
- [Testing the Pipeline](#testing-the-pipeline)
- [Pipeline Modules](#pipeline-modules)
- [Installation](#installation)
- [Input Files](#input-files)
- [Outputs](#outputs)
- [Methods and limitations](#methods-and-limitations)
- [SRA Downloads](#sra-downloads)
- [Execution Profiles](#execution-profiles)
- [Resuming, Storage and Performance](#resuming-storage-and-performance)
- [Troubleshooting](#troubleshooting)
- [Documentation](#documentation)
- [Citation](#citation)
- [Credits](#credits)
- [License](#license)

---

## Quick Start

### Step 1: Generate Configuration (Interactive, Recommended)

Open the **TrackTx configuration generator** in your browser:

```bash
open TrackTx_config_generator.html   # macOS
# Or double-click the file on any system
```

- Fill in your study details
- For local FASTQ files: enter the **full path** to each file (copy from your file manager → right-click → Copy path)
- Click **Download ZIP** to save `params.yaml` and `samplesheet.csv`
- **Put both files in the same folder as the pipeline** (the tracktx directory where `main.nf` lives)

### Step 2: Run Pipeline (Automatic)

Use the **smart launcher** that auto-detects your environment:

```bash
./run_pipeline.sh
```

The script will:
- Auto-detect Docker, Conda, or local environment
- Load your `params.yaml` and `samplesheet.csv`
- Optimize resource allocation for your system
- Start the pipeline

**Advanced options:**
```bash
./run_pipeline.sh --help                 # See all options
./run_pipeline.sh -profile docker        # Force specific profile
./run_pipeline.sh --resume               # Resume previous run
./run_pipeline.sh --output_dir my_run    # Custom output directory
```

By default all files stay in the project directory. If the project is on an exFAT, USB or network drive, add `--external-drive` (see [docs/PERFORMANCE.md](docs/PERFORMANCE.md)).

### Step 3: Monitor Progress (Real-time)

```bash
python3 nfmon.py --from-start --tail 80
```

Live progress bar, per-task runtimes, and tailed module logs, read from the Nextflow trace. Full reference: [docs/MONITORING.md](docs/MONITORING.md)

---

## Testing the Pipeline

The bundled test setup (readymade samplesheets, params, and a download script for small test datasets) verifies the pipeline works before you run your own data.

### Step 1: Download test data (PE only)

Run the download script to fetch and subset public PRO-seq data (~10% of reads, ~100–200 MB for the test):

```bash
# Paired-end (1 sample, ~3 min)
./scripts/download_and_subset_test_data.sh
```

**With Docker** (same image as the pipeline; no local curl/gzip needed):

```bash
./scripts/download_and_subset_test_data.sh --docker
```

The script downloads from ENA, subsets to 10%, and removes the full files. Outputs go to `test_PE/test_data/`.

### Step 2: Run the pipeline with the readymade config

```bash
./run_pipeline.sh \
  --samplesheet test_PE/samplesheet_PE.csv \
  --params-file test_PE/params_PE.yaml \
  --output_dir ./results_test_PE
```

The config uses `sample_source: "local"` and points to the subset FASTQs. See `test_PE/README.md` for dataset details.

---

## Pipeline Modules

The workflow covers genome and annotation download, read preprocessing, alignment, coverage tracks, normalization, divergent transcription detection, functional region assignment, Pol II pausing metrics, QC, and per-sample and cohort reports. Independent steps run in parallel.

Description of each module: [docs/MODULES.md](docs/MODULES.md)

---

## Installation

You need **Nextflow** (≥26.04.0) plus **one** of Docker or Conda for the tools:

```bash
git clone https://github.com/serhataktay/tracktx.git
cd tracktx
./run_pipeline.sh
```

`run_pipeline.sh` auto-detects Docker, Conda, or a local toolchain and runs the pipeline. First run downloads the container image or builds the conda environment.

Full instructions (installing Nextflow, Windows/WSL, Docker/Conda/manual setup, system requirements) are in [docs/INSTALLATION.md](docs/INSTALLATION.md).

---

## Input Files

### Sample Sheet (`samplesheet.csv`)

Use the [config generator](TrackTx_config_generator.html) to create this, or format manually:

```csv
sample,condition,timepoint,replicate,file1,file2
ctrl_rep1,control,0,1,data/ctrl_R1.fastq,data/ctrl_R2.fastq
heat_rep1,treatment,30,1,data/heat_R1.fastq,data/heat_R2.fastq
```

**Single-end:** Use `file1` only; `file2` can be empty.

**Public data:** see [SRA Downloads](#sra-downloads).

**Local files:** Use absolute paths (e.g. `/Users/you/data/sample_R1.fastq.gz`) or paths relative to the project directory.

### Parameters (`params.yaml`)

**Generate this with the interactive generator** [`TrackTx_config_generator.html`](TrackTx_config_generator.html) — it writes a validated `params.yaml` with sensible, species-aware defaults for the dozens of advanced options (divergent calibration, functional-region windows, pausing geometry) so you don't have to hand-maintain them.

The generator is the single source of truth for the full schema. The handful of fields you're most likely to set are:

```yaml
# Core
sample_source:   local      # "local" for FASTQ paths, "srr" for SRA accessions
reference_genome: hs1        # hg38, hs1 (T2T), mm39, mm10, dm6, ...
spikein_genome:   dm6        # optional; enables siCPM normalization
paired_end:       true
library_type:     proseq     # proseq (RC R1, 3' signal) | groseq (no RC, 5' signal)
output_dir:       ./results

# Read structure (match your library prep)
barcode: { enabled: false }                          # inline barcode, stripped before alignment
umi:     { enabled: true, length: 7, location: 5 }   # UMI for duplicate removal

# Alignment / multimapping
align: { multimap_k: 4 }     # report up to N alignments/read for allMap tracks; 1 = single-best
```

If you don't know the barcode or UMI layout, set `detect_mode` inside `barcode` or `umi`: `auto` scans the raw reads and chooses the layout, `verify` stops the run if the reads don't match your settings, and `trust` (default) uses your settings as given.

#### Readthrough into the UMI or barcode (paired-end)

When the insert is shorter than the read, R2 runs through the insert, then through the reverse complement of the UMI or barcode at the 5' end of R1, and then into the adapter (and the same the other way round if the UMI is on R2). Trimming the plain adapter removes the adapter but leaves those UMI or barcode bases at the 3' end of the read, which can disturb alignment.

The fix needs no code change: put one `N` per UMI and barcode base in front of the adapter of the read that reads through, and set a per-adapter minimum overlap of that length plus 3.

```yaml
adapter_trimming:
  adapter1: "AGATCGGAAGAGCACACGTCTGAACTC"
  adapter2: "NNNNNNNGATCGTCGGACTGTAGAACTCTGAAC;min_overlap=10"   # 7-nt UMI on R1
```

- The overlap setting matters. Cutadapt counts the `N`s towards the minimum overlap, so with the default of 3 every read matches the `N`s alone and loses its last bases, adapter or not. With `min_overlap` = length + 3, a match needs at least 3 real adapter bases, the same evidence a plain adapter needs. On synthetic 60-nt reads with a 7-nt UMI, the plain adapter left the UMI on every readthrough read; `N`s with the default overlap trimmed 100% of reads including those with no adapter; `N`s with `min_overlap=10` trimmed the readthrough reads to the true insert and left 98% of adapter-free reads untouched, the same as the plain adapter.
- Use the length of everything at the 5' end of the opposite read: UMI plus barcode.
- Reads that end inside the UMI, or within 2 bases of the start of the adapter, cannot be recovered this way, because there is nothing to anchor the match.
- Check the cutadapt report (`cutadapt_report.txt`). "Reads with adapters" for the N-prefixed adapter should be close to what the plain adapter gives. A value near 100% means the overlap is too low.
- The [config generator](TrackTx_config_generator.html) fills in the adapter strings for you: in step 5, tick "Short inserts can read through into the opposite end's UMI/barcode". It is off by default and uses the UMI and barcode settings you entered.

For a complete worked example see [`test_PE/params_PE.yaml`](test_PE/params_PE.yaml). Every other key (`advanced.*` for divergent transcription, `functional_regions.*`, `pol.*` for pausing and differential contrasts, `qc.*`, `norm.*`, output toggles) has a documented default in `nextflow.config` and is filled in by the generator.

> **Differential pausing contrasts** are listed under `pol.contrasts` as `[condA, tpA, condB, tpB]`. The generator builds them from your sample table; check them before running.

---

## Outputs

```
results/
├── index.html                        # Landing page: start here
├── 00_references/ … 04_counts/       # References, trimmed reads, alignments, raw tracks, library sizes
├── 05_normalized_tracks/<sample>/    # CPM and siCPM bedGraph/BigWig (load in IGV/UCSC)
├── 06_divergent_tx/<sample>/         # divergent_transcription.bed, QC report
├── 07_functional_regions/<sample>/   # functional_regions.bed and summary
├── 08_pol_metrics/<sample>/          # pausing_index.tsv, pol_density.tsv
├── 08b_pol_metrics_per_replicate/    # Pol II metrics collected per replicate
├── 09_pol_aggregate/                 # Cohort-level pausing tables and contrasts
├── 10_qc/<sample>/                   # Alignment QC
├── 11_reports/                       # cohort/global_summary.html, samples/<sample>/
├── 12_cohort_qc/                     # MultiQC, PCA, correlation heatmap, IGV session, run-on table
├── pipeline_info/versions.yml        # Tool, pipeline and Nextflow versions
├── trace/                            # Nextflow report, timeline and trace
└── .store/                           # Saved stage outputs used to skip unchanged stages
```

**Where to look first**

1. `index.html`: links to everything below
2. `11_reports/cohort/global_summary.html`: QC, mapping uniqueness, divergent transcription, pausing, functional regions, normalization factors
3. `11_reports/samples/<sample>/<sample>.report.html`: per-sample detail
4. `05_normalized_tracks/`: BigWigs for a genome browser
5. `trace/report.html`: run time and resource use

**`main` vs `allMap` tracks:** every track set is emitted twice. `main` keeps the best alignment per read; use it for quantitative analysis. `allMap` keeps every reported alignment when `align.multimap_k > 1`; use it to inspect signal across repeat copies. With `multimap_k: 1` the two are identical.

---

## Methods and limitations

**Divergent transcription.** The threshold (`advanced.divergent_fdr`) ranks candidate calls. It is **not** a calibrated false discovery rate: in our tests, shuffled signal gave single-shuffle estimates of 0.58 to 0.79. Judge calls against independent data such as chromatin accessibility. Each run reports its own measurement in the QC report.

*Unreleased:* with `divergent_threshold: auto`, the default calibration (`divergent_calibration_method: target_peaks`) picks the smallest threshold that gives at most `divergent_target_peaks` (100,000) peaks per strand, and mitochondrial and plastid contigs are excluded (`divergent_exclude_contigs`). All three keys go under `advanced`. The config generator offers benchmarked mammal and plant presets built on these keys. Set the method to `percentile` for the 1.4.0 behaviour; `divergent_calibration_percentile` applies only then.

**Normalization.** CPM is always computed. siCPM needs a spike-in genome and a `control_label` that matches your baseline condition; otherwise it is disabled with a warning. *Unreleased:* gene-end normalization (`norm.gene_end_method`, including `long_gene` for 3′ ends of long genes), and a warning when spike-in reads fall below `norm.spike_min_fraction_pct` or differ more than 3-fold between replicates.

---

## SRA Downloads

Put the accession in `file1` and set `sample_source: srr`:

```csv
sample,condition,timepoint,replicate,file1,file2
sample1,control,0,1,SRR4454567,
sample2,treatment,30,1,SRR4454568,
```

```yaml
sample_source: srr
reference_genome: "hg38"
output_dir: "./results"
```

```bash
./run_pipeline.sh --samplesheet sra_samples.csv --params-file params.yaml
```

---

## Execution Profiles

The pipeline **auto-detects** your environment, but you can force a specific profile:

| Profile | Description | Use When |
|---------|-------------|----------|
| **docker** | Everything included (recommended) | Docker is available |
| **conda** | Auto environment setup | Docker not available |
| **conda_server** | For NFS/network storage | Conda has filesystem issues |
| **singularity** | HPC containers | On HPC clusters |
| **apptainer** | Apptainer containers | HPC clusters with Apptainer |
| **podman** | Rootless containers | Docker not permitted |
| **slurm** | SLURM scheduler | Combine with containers |
| **performance** | External drive optimizations | Use with docker/conda via `--external-drive` |
| **local** | System tools | Tools already installed |

**Examples:**
```bash
./run_pipeline.sh                          # Auto-detect
./run_pipeline.sh -profile docker          # Force Docker
./run_pipeline.sh -profile conda           # Force Conda
./run_pipeline.sh -profile slurm,singularity  # HPC with Singularity
./run_pipeline.sh --external-drive         # USB/exFAT: appends performance profile
```

---

## Resuming, Storage and Performance

*Unreleased:* stages from preprocessing (module 03) onward save their outputs in `<output_dir>/.store/`. A stage whose code, parameters and inputs are unchanged is skipped, even without `work/` or `-resume`. Put parameter changes in the params file, because undeclared `--key value` overrides are not tracked.

Details, disk footprint, external-drive mode and pruning old outputs: [docs/PERFORMANCE.md](docs/PERFORMANCE.md)

---

## Troubleshooting

A failed process prints a `TRACKTX ERROR` block naming the problem and the fix. Common problems (memory, exFAT/USB, conda, Docker) are covered in [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md). Otherwise [open a GitHub issue](https://github.com/serhataktay/tracktx/issues) and attach `.nextflow.log`.

---

## Documentation

| Document | Description |
|----------|-------------|
| [TrackTx_config_generator.html](TrackTx_config_generator.html) | Interactive config and samplesheet generator |
| [docs/INSTALLATION.md](docs/INSTALLATION.md) | Full install instructions (Docker, Conda, manual, Windows/WSL, system requirements) |
| [docs/MODULES.md](docs/MODULES.md) | What each pipeline module does |
| [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) | Errors, fixes, and where to look when something breaks |
| [docs/MONITORING.md](docs/MONITORING.md) | nfmon live-monitor reference (header fields, options) |
| [docs/PERFORMANCE.md](docs/PERFORMANCE.md) | Resuming, stage store, storage footprint, external drives |
| [CHANGELOG.md](CHANGELOG.md) | Changes by release |

---

## Citation

If TrackTx is useful for your research, please cite it using [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button).

### Key References
- **PRO-seq**: [Kwak et al., 2013](https://doi.org/10.1126/science.1229386) - Precision run-on sequencing
- **Nascent RNA-seq**: [Core et al., 2008](https://doi.org/10.1126/science.1162228) - Global nascent transcription
- **Nextflow**: [Di Tommaso et al., 2017](https://doi.org/10.1038/nbt.3820) - Scalable workflows

---

## Credits

TrackTx is developed and maintained by [Serhat Aktay](https://github.com/SerhatAktay).

Bug reports and feature requests: [GitHub Issues](https://github.com/serhataktay/tracktx/issues)

---

## License

TrackTx is released under the [MIT License](LICENSE).
