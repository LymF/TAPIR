<div align="center">

<img src="logo.png" alt="TAPIR logo" width="400"/>

**Transcriptome Assembly Pipeline for Identification of RNA viruses**

[![Python](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-2.0.0-green.svg)]()
[![Platform](https://img.shields.io/badge/platform-Linux-lightgrey.svg)]()

</div>

---

## Overview

**TAPIR** is an end-to-end, checkpoint-aware pipeline for the discovery and annotation of RNA viruses from metatranscriptomic data. It has two modes:

- **`--mode rna`** (default): paired-end long-RNA Illumina reads. Quality control, host decontamination, triple *de novo* assembly, per-sample dereplication and one ViralQuest run per sample, followed by a consolidated `viralquest-report`.
- **`--mode srna`**: single-end small-RNA libraries. Adapter trimming, host (and optional bacteria) removal, size selection, four assemblies, an MMseqs2 merge and one ViralQuest run per library, followed by a consolidated `viralquest-report`.

Taxonomic identification and annotation are done by [ViralQuest](https://github.com/gabrielvpina/viralquest) 3, which is installed separately (see [Installing ViralQuest 3](#installing-viralquest-3)).

---

## Pipeline overview

### Long-RNA mode (`--mode rna`)

Steps 1-6 run independently for each sample; samples are never pooled. `viralquest-report` runs once at the end and joins the per-sample ViralQuest results.

```
paired FASTQ
   |
   v
1 fastp -> 2 Bowtie2 host removal -+-> 3a rnaSPAdes ---+
                                   +-> 3b SPAdes --rnaviral --+--> 5 MMseqs2 dereplication (95%, per sample)
                                   +-> 4  MEGAHIT ------+                     |
                                                                              v
                                                  6 ViralQuest 3 (per sample)
                                                                              |
                                                                              v
                                                      viralquest-report (all samples)
```

| Step | Tool | Description |
|------|------|-------------|
| 1 | fastp | Adapter trimming, quality filtering, PE error correction |
| 2 | Bowtie2 | Host genome decontamination, retaining unmapped read pairs |
| 3a | rnaSPAdes | RNA-aware *de novo* assembly |
| 3b | SPAdes `--rnaviral` | RNA virus-optimised *de novo* assembly |
| 4 | MEGAHIT | Meta-sensitive *de novo* assembly |
| 5 | MMseqs2 | Pool all assemblers and dereplicate at 95% ANI (per sample) |
| 6 | ViralQuest 3 | BLAST, HMM, synteny, sequence quality and optional LLM scoring, run on each sample's merged contigs |
| - | `viralquest-report` | Consolidated report over the samples that succeeded (needs at least two) |

### Small-RNA mode (`--mode srna`)

Every step runs once per library (one single-end FASTQ per sample). `viralquest-report` runs once at the end.

```
single-end FASTQ
   |
   v
s01 fastp (3' adapter, 15-35 nt) -> s02 bowtie host removal -> s02b bacteria removal (optional)
   |
   v
s03 seqkit size selection: 15-35 nt reads and 20-23 nt (siRNA) reads
   |
   v
s04 four assemblies in parallel
      VelvetOptimiser (hash 13-19) | velvet (hash 15) | SPAdes 15-35 nt | SPAdes 20-23 nt
   |
   v
s05 MMseqs2 merge (contigs >= 200 bp, 95% identity, 90% coverage)
   |
   v
ViralQuest 3 (per library)  ->  viralquest-report (all libraries)
```

| Step | Tool | Description |
|------|------|-------------|
| s01 | fastp | Single-end adapter trimming; reads kept between `--srna-min` and `--srna-max` nt |
| s02 | bowtie (v1) | Host removal with `-v 1 -k 1`, keeping unaligned reads (only with `--host-genome`) |
| s02b | bowtie (v1) | Optional removal of reads matching `--bacteria-index` |
| s03 | seqkit | General reads (15-35 nt) and siRNA-sized reads (20-23 nt) |
| s04 | VelvetOptimiser, velvet, SPAdes | Four assemblies; a failed assembler is a warning, all failing is an error |
| s05 | MMseqs2 | Pool the four assemblies and remove redundancy |
| - | ViralQuest 3 | One run per library |
| - | `viralquest-report` | Consolidated report over the libraries that succeeded (needs at least two) |

---

## Requirements

### System
- Linux (x86_64)
- Python >= 3.11
- >= 64 GB RAM (128+ GB recommended for large datasets)
- >= 500 GB disk space (databases included)

### Software dependencies

| Tool | Mode | Purpose |
|---|---|---|
| [fastp](https://github.com/OpenGene/fastp) | both | QC and adapter trimming |
| [Bowtie2](https://github.com/BenLangmead/bowtie2) | rna | Host removal |
| [SAMtools](https://github.com/samtools/samtools) | rna | BAM processing |
| [SPAdes](https://github.com/ablab/spades) (rnaSPAdes, `--rnaviral`) | both | Assembly |
| [MEGAHIT](https://github.com/voutcn/megahit) | rna | Assembly |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | both | Dereplication and merging |
| [bowtie](https://github.com/BenLangmead/bowtie) (v1) | srna | Host and bacteria removal |
| [seqkit](https://github.com/shenwei356/seqkit) | srna | Size selection |
| [velvet](https://github.com/dzerbino/velvet) and [VelvetOptimiser](https://github.com/tseemann/VelvetOptimiser) | srna | Assembly |
| [ViralQuest](https://github.com/gabrielvpina/viralquest) >= 3 (`dev`, 3.1.0) | both | Viral identification; see [Installing ViralQuest 3](#installing-viralquest-3) |
| [Biopython](https://biopython.org/) >= 1.80 | both | FASTA utilities |

TAPIR checks at start that the tools required for the chosen mode are on `PATH`, and that ViralQuest reports version 3 or newer.

---

## Installation

### Quick install (recommended, Linux)

One conda environment with TAPIR, every external tool it calls and ViralQuest 3 (`dev` branch, 3.1.0):

```bash
git clone https://github.com/LymF/TAPIR.git && cd TAPIR
mamba env create -f environment.yml        # or: conda env create -f environment.yml
conda activate tapir

viralquest-download --db-dir ~/viral-dbs   # reference databases, once
tapir --version
viralquest -v                              # ViralQuest v3.1.0
```

`tapir` finds `viralquest` on the PATH of the active environment, so `--viralquest-bin` is not needed. Pass `--vq-db-dir ~/viral-dbs` (the folder you gave to `viralquest-download`) when you run TAPIR. The external tools that `viralquest-setup` would otherwise fetch with pixi (diamond, blast, salmon, minimap2, jellyfish) come from conda in this file, so `viralquest-setup` is not needed. Optional extras (NR, `core_nt`) are described in [Installing ViralQuest 3](#installing-viralquest-3).

The methods below install pieces separately.

All of them give a `tapir` command. Option A, B and C do **not** bundle ViralQuest 3; install it as described in [Installing ViralQuest 3](#installing-viralquest-3).

### Option A - conda

> *(bioconda submission pending; use the manual method below until the package is available)*

```bash
# Once published to bioconda:
conda install -c bioconda -c conda-forge tapir-pipeline
tapir --help
```

**Manual conda install:**

```bash
# 1. Clone the repository
git clone https://github.com/LymF/TAPIR.git
cd TAPIR

# 2. Create environment with all tools
mamba create -n tapir python=3.11 \
  -c bioconda -c conda-forge \
  fastp bowtie2 bowtie samtools seqkit velvet perl-velvetoptimiser \
  "spades>=3.15" megahit mmseqs2 biopython \
  --channel-priority flexible -y

conda activate tapir

# 3. Install the tapir command
pip install .

tapir --version
```

### Option B - Docker

> Image: `ghcr.io/lymf/tapir:latest`. The image contains the assembly tools but not ViralQuest 3.

```bash
docker pull ghcr.io/lymf/tapir:latest
docker run --rm -v /your/data:/data ghcr.io/lymf/tapir:latest \
    -i /data/reads -o /data/results \
    --host-genome /data/host.fa \
    -t 16 --ram 64 --skip-steps viralquest
```

With Singularity/Apptainer on shared servers:

```bash
singularity pull tapir.sif docker://ghcr.io/lymf/tapir:latest
singularity run tapir.sif \
    -i /data/reads -o /data/results \
    --host-genome /data/host.fa \
    -t 16 --ram 64 --skip-steps viralquest
```

### Option C - pip

> Installs the `tapir` command and Biopython. The external tools must be installed separately via conda.

```bash
pip install tapir-pipeline
tapir --help

# or from source:
git clone https://github.com/LymF/TAPIR.git && cd TAPIR && pip install .
```

If you use a conda environment with Python other than 3.11, install Biopython via conda first (`conda install -c bioconda biopython -y`) to avoid compilation errors.

### Verify installation

```bash
tapir --version
# TAPIR 2.0.0
```

---

## Installing ViralQuest 3

TAPIR 2 needs ViralQuest 3. Use the **`dev` branch (3.1.0)**: the `main` branch (3.0.15) has no `--host-genome`, which TAPIR uses for EVE screening. These steps follow the ViralQuest README.

**1. Create a conda environment**

```bash
conda create -n viralquest python
conda activate viralquest
```

**2. Clone the `dev` branch**

```bash
git clone -b dev https://github.com/gabrielvpina/viralquest.git
cd viralquest
```

**3. Install the package**

```bash
pip install -e .
```

This registers the entry points `viralquest`, `viralquest-report`, `viralquest-setup` and `viralquest-download`.

**4. Install the tools and reference databases**

```bash
viralquest-setup
```

Per the ViralQuest README, `viralquest-setup` installs pixi if needed, runs `pixi install` (Diamond, BLAST+, pyhmmer, Salmon, minimap2, samtools, jellyfish and others) and downloads the reference databases (HMM profiles and the viral Diamond filter database) from Zenodo into the clone's `data/` folder. To re-download the databases alone, use `viralquest-download` (add `--force` to replace existing files). TAPIR reads them from `data/` unless you pass a flat directory with `--vq-db-dir`.

> **Install on local disk when possible.** On a real cluster, `pixi install` took about 36 minutes on an NFS home directory.

**5. Verify**

```bash
viralquest -v     # ViralQuest v3.1.0
viralquest -h
```

**6. Optional: NR, ClusteredNR and core_nt**

NR and nt are not downloaded by `viralquest-setup`. Without `--nr-dmnd`, ViralQuest runs without the NR search. The compact ClusteredNR (for `--nr-dmnd`) and `core_nt` (for `--blastn-local`) are built with BLAST+ tools that `viralquest-setup` installs:

```bash
# ClusteredNR -> DIAMOND database
update_blastdb.pl --decompress clustered_nr
blastdbcmd -db clustered_nr -entry all -out clustered_nr.fasta
diamond makedb --in clustered_nr.fasta --db clustered_nr.dmnd

# core_nt: pass the database prefix to --blastn-local
update_blastdb.pl --decompress core_nt
```

> ClusteredNR downloads were slow in our hands and were retried after SSL EOF errors. The full NR is built from `https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz` with `diamond makedb --in nr --db nr.dmnd`.

**7. Tell TAPIR where ViralQuest is**

If `viralquest` is not on `PATH` in the environment where you run TAPIR, pass its full path. TAPIR derives the `viralquest-report` path from it (same folder, name plus `-report`): the report executable must be named `<viralquest-bin>-report`, so a wrapper called `viralquest3` needs a `viralquest3-report` next to it. In sRNA mode TAPIR checks that this executable exists at start (unless `report` or `viralquest` is in `--skip-steps`).

```bash
tapir ... --viralquest-bin /path/to/envs/viralquest/bin/viralquest
```

---

## Usage

### Long-RNA mode input

Place paired-end FASTQ files in the input directory. Default naming:

```
/data/reads/
├── sample1_R1.fastq.gz
├── sample1_R2.fastq.gz
├── sample2_R1.fastq.gz
└── sample2_R2.fastq.gz
```

Custom suffixes: `--r1-suffix` / `--r2-suffix`.

### Minimal long-RNA run

```bash
tapir \
    -i /data/reads \
    -o /results \
    --host-genome /refs/host_genome.fa \
    -t 32 --ram 128 \
    --email your@email.edu
```

`--email` is optional. Without `--email` and without `--blastn-local`, ViralQuest runs without BLASTn.

ViralQuest runs once per sample on that sample's merged contigs; `viralquest-report` (which must sit next to the ViralQuest executable) then joins the per-sample results into `final_results/viralquest_report/` when two or more samples succeeded. Use `--skip-steps report` to skip the joined report.

### Full long-RNA run with local databases and LLM scoring

```bash
tapir \
    -i /data/reads \
    -o /results \
    --host-genome /refs/host_genome.fa \
    -t 64 --ram 256 \
    --viralquest-bin /path/to/viralquest \
    --vq-db-dir  /dbs/viralquest \
    --nr-dmnd    /dbs/nr.dmnd \
    --blastn-local /dbs/nt/nt \
    --llm-type google --llm-model gemini-2.0-flash --llm-tokens low \
    --llm-api-key $GEMINI_KEY
```

### Small-RNA run

Input is one single-end FASTQ per library, named `<sample>.fastq.gz` (change with `--srna-suffix`). The 3' adapter is required; this example uses the TruSeq small RNA adapter:

```bash
tapir --mode srna \
    -i /data/srna_reads \
    -o /results_srna \
    --adapter TGGAATTCTCGGGTGCCAAGG \
    --host-genome /refs/host_genome.fa \
    -t 16 --ram 64 \
    --blastn-local /dbs/core_nt/core_nt
```

If the reads already have the adapter removed, use `--no-adapter-trim` instead of `--adapter`. To remove bacterial reads as well, pass the prefix of an existing bowtie (v1) index with `--bacteria-index`.

### Skip host removal (pre-cleaned reads)

```bash
tapir -i /data/reads -o /results --skip-host-removal -t 32 --ram 128
```

### Resume an interrupted run

TAPIR writes `.done_*` checkpoint files after each step. Re-run the same command to resume from the last successful step.

### Skip specific steps

```bash
tapir ... --skip-steps fastp host
```

Valid steps depend on the mode:

- `rna`: `fastp host rnaspades rnaviral megahit merge viralquest report`
- `srna`: `fastp host bacteria assembly merge viralquest report`

### Local LLM via Ollama

```bash
tapir ... --nr-dmnd /dbs/nr.dmnd --llm-type ollama --llm-model qwen3:8b --llm-tokens low
# No API key required. Minimum recommended model: qwen3:4b
```

`--llm-type`, `--llm-model` and `--llm-tokens` must be given together (TAPIR stops with an error otherwise). ViralQuest skips LLM scoring when no `--nr-dmnd` database is given; TAPIR logs a warning in that case.

### Small-RNA caveats

- **Adapter required.** fastp's adapter auto-detection failed on real sRNA data (0 of 24 M reads passed), so TAPIR requires `--adapter` or `--no-adapter-trim`.
- **The MMseqs2 merge does not extend contigs.** It only removes redundancy among the four assemblies.
- **No size profile yet.** TAPIR does not report the 21 nt versus 24-30 nt read profile per contig.
- **One library at a time.** Libraries are not pooled; each one gets its own ViralQuest run, and `viralquest-report` then consolidates them (it needs at least two successful libraries).
- **A failed library does not stop the batch.** The failure is logged, the remaining libraries are processed, and TAPIR exits with status 1 at the end if any library failed.

---

## Parameters reference

### Required

| Parameter | Description |
|---|---|
| `-i / --input-dir` | Directory containing the FASTQ files |
| `-o / --output-dir` | Output directory |
| `--host-genome FASTA` | Host reference genome; required unless `--skip-host-removal` (or `--skip-steps host`) is set |

### General

| Parameter | Default | Description |
|---|---|---|
| `--mode` | `rna` | `rna`: paired-end long RNA-seq; `srna`: single-end small-RNA-seq |
| `-t / --threads` | `8` | CPU threads |
| `--ram` | `64` | Maximum RAM in GB |
| `--r1-suffix` / `--r2-suffix` | `_R1.fastq.gz` / `_R2.fastq.gz` | Paired FASTQ suffixes (rna) |
| `--skip-host-removal` | `False` | Skip host decontamination |
| `--skip-steps` | none | Steps to skip (see [Usage](#skip-specific-steps)) |

### Assembly (rna mode)

| Parameter | Default | Description |
|---|---|---|
| `--mink` | `21` | Minimum k-mer size |
| `--maxk` | `141` | Maximum k-mer size |
| `--min-contig-len` | `500` | Minimum contig length after assembly |

### sRNA mode (`--mode srna`)

| Parameter | Default | Description |
|---|---|---|
| `--adapter SEQ` | none | 3' adapter sequence; required unless `--no-adapter-trim` |
| `--no-adapter-trim` | `False` | Reads already have the adapter removed |
| `--srna-suffix` | `.fastq.gz` | Single-end FASTQ filename suffix |
| `--srna-min` | `15` | Minimum read length kept by fastp |
| `--srna-max` | `35` | Maximum read length kept by fastp and used for general assembly reads |
| `--si-min` / `--si-max` | `20` / `23` | siRNA read length range |
| `--bacteria-index PREFIX` | none | Existing bowtie (v1) index of bacterial genomes to remove (optional) |
| `--srna-min-contig` | `200` | Minimum contig length kept after assembly |
| `--srna-merge-id` | `0.95` | MMseqs2 identity for merging assemblies |
| `--srna-merge-cov` | `0.9` | MMseqs2 coverage for merging assemblies |

`--adapter` and `--no-adapter-trim` are mutually exclusive and valid only in `--mode srna`.

### ViralQuest 3

Both modes share these options. The right column is the ViralQuest 3.1.0 option TAPIR passes.

| Parameter | Default | ViralQuest option | Description |
|---|---|---|---|
| `--viralquest-bin PATH` | `viralquest` | (executable) | ViralQuest executable; version 3 or newer, checked with `-v`. The report executable must be named `<PATH>-report` |
| `--vq-db-dir DIR` | ViralQuest `data/` | `--db-dir` | Directory with the five ViralQuest database files |
| `--nr-dmnd PATH` | none | `-nr` | DIAMOND-formatted NCBI nr (or ClusteredNR) database |
| `--nr-block-size N` | ViralQuest default | `--nr-block-size` | DIAMOND block size for the nr search (GB of RAM per pass) |
| `--nr-index-chunks N` | ViralQuest default | `--nr-index-chunks` | DIAMOND index chunks for the nr search |
| `--nr-tmpdir DIR` | none | `--nr-tmpdir` | Temporary directory for the nr search |
| `--blastn-local PATH` | none | `-n` | Local BLASTn database prefix; takes precedence over `--email` |
| `--email ADDRESS` | none | `--blastn-online` | Contact address for online NCBI BLASTn (optional) |
| `--blastn-db DB` | `nt` | `--blastn-online-db` | NCBI database for online BLASTn |
| `--blastn-batch N` | ViralQuest default | `--blastn-online-batch` | Sequences per online BLASTn search |
| `--blastn-timeout MIN` | ViralQuest default | `--blastn-online-timeout` | Minutes before a search is resubmitted |
| `--blastn-retries N` | ViralQuest default | `--blastn-online-retries` | Resubmissions of a timed-out search |
| `--host-genome FASTA` | none | `--host-genome` | EVE screening, with ViralQuest >= 3.1 |
| `--no-eve-screen` | `False` | (not passed) | Do not give the host genome to ViralQuest |
| `--no-synteny` | `False` | `--no-synteny` | Skip the synteny module |
| `--skip-seq-quality` | `False` | `--skip-seq-quality` | Skip the sequence-quality module |
| `--kmer K` | ViralQuest default | `--kmer` | k-mer size for the repetitiveness score |
| `--min-identity PCT` | ViralQuest default (90.0) | `--min-identity` | Intra-cluster BLASTn identity, in percent (not a detection filter) |
| `--min-coverage PCT` | ViralQuest default (50.0) | `--min-coverage` | Intra-cluster BLASTn coverage, in percent (not a detection filter) |
| `--force-viral` | `False` | `--force` | Export all sequences, ignoring ViralQuest's viral confirmation filters |

### LLM scoring (ViralQuest)

| Parameter | ViralQuest option | Description |
|---|---|---|
| `--llm-type` | `--model-type` | Provider: `ollama`, `openai`, `anthropic` or `google` |
| `--llm-model` | `--model-name` | Model name (e.g. `gemini-2.0-flash`, `qwen3:8b`) |
| `--llm-tokens` | `--llm-tokens` | `high` (all hits) or `low` (best hits only) |
| `--llm-api-key` | `--api-key` | API key for cloud providers |

---

## Output structure

### Long-RNA mode

Each sample gets its own ViralQuest run. `final_results/` holds the per-sample results and the consolidated report; the sample directories hold the intermediate outputs.

```
results/
├── tapir.log
├── final_results/
│   ├── fastp_reports/
│   │   ├── sample1_fastp.html          <- per-sample QC report
│   │   └── ...
│   ├── viralquest/
│   │   ├── sample1/                    <- ViralQuest 3 output for this sample
│   │   └── sample2/
│   ├── viralquest_report_input/        <- symlinks to the samples that succeeded
│   └── viralquest_report/              <- viralquest-report output (two or more samples)
├── host_index/                         <- shared Bowtie2 host index (built once)
├── sample1/
│   ├── 01_fastp/
│   ├── 02_host_removal/
│   ├── 03a_rnaspades/
│   ├── 03b_rnaviral/
│   ├── 04_megahit/
│   └── 05_merge/                       <- per-sample dereplication; sample1_merged_nr.fa goes to ViralQuest
└── sample2/  ...
```

A failed ViralQuest run does not stop the batch: the failure is logged, the other samples continue, the failed sample is left out of the report, and TAPIR exits with status 1 at the end. Failures in the assembly steps still stop the run.

Sequence headers carry provenance: `>{sample}|{assembler}__{original_contig_id}`. ViralQuest 3 keeps the input contig names.

### Small-RNA mode

```
results_srna/
├── tapir.log
├── host_index/                         <- bowtie index (built once, with --host-genome)
├── sample1/
│   ├── s01_fastp/
│   ├── s02_host/
│   ├── s02b_bacteria/                  <- only with --bacteria-index
│   ├── s03_size/
│   ├── s04_assembly/                   <- one folder per assembler
│   └── s05_merge/
│       └── sample1_contigs.fasta       <- merged contigs given to ViralQuest
├── sample2/  ...
└── final_results/
    ├── viralquest/
    │   ├── sample1/                    <- ViralQuest output for this library
    │   └── sample2/
    ├── viralquest_report_input/        <- symlinks to the libraries that succeeded
    └── viralquest_report/              <- viralquest-report output (two or more libraries)
```

---

## Hardware recommendations

| Dataset size | Reads | CPU | RAM |
|---|---|---|---|
| Small | < 50 M | 16 | 64 GB |
| Medium | 50–200 M | 32 | 128 GB |
| Large | > 200 M | 64+ | 256+ GB |

> rnaSPAdes is the most RAM-intensive step. Reduce `--ram` if memory is limiting; SPAdes will stay within the budget at some cost to assembly quality.

---

## Checkpoint system

TAPIR writes a hidden `.done_<step>` sentinel file inside each step's output directory after successful completion. On a re-run the pipeline detects these flags and skips completed steps automatically.

- **Resume** an interrupted run: re-run the same command.
- **Re-run a step**: delete its `.done_*` file (e.g. `rm results/sample1/05_merge/.done_merge`).
- **Re-run everything**: delete the output directory.

---

## Citation

If you use TAPIR in your research, please cite this repository and the tools it depends on:

**TAPIR pipeline**
> [Pending publication]

**ViralQuest**
> Rodrigues, G.V.P., Ferreira, L.Y.M. & Aguiar, E.R.G.R. ViralQuest: a user-friendly interactive pipeline for viral-sequences analysis and curation. BMC Bioinformatics 27, 64 (2026). https://doi.org/10.1186/s12859-026-06391-6 (see https://github.com/gabrielvpina/viralquest)

**SPAdes / rnaSPAdes**
> Prjibelski A. et al. Using SPAdes de novo assembler. *Curr Protoc Bioinformatics* (2020). https://doi.org/10.1002/cpbi.102

**MEGAHIT**
> Li D. et al. MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics* (2015). https://doi.org/10.1093/bioinformatics/btv033

**MMseqs2**
> Steinegger M., Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nat Biotechnol* (2017). https://doi.org/10.1038/nbt.3988

### Cite the tools you use

Other tools TAPIR runs (please look up the current reference of each): [fastp](https://github.com/OpenGene/fastp), [Bowtie2](https://github.com/BenLangmead/bowtie2) and [bowtie](https://github.com/BenLangmead/bowtie), [seqkit](https://github.com/shenwei356/seqkit), [velvet](https://github.com/dzerbino/velvet), [VelvetOptimiser](https://github.com/tseemann/VelvetOptimiser), [SAMtools](https://github.com/samtools/samtools).

---

## Contributing

Contributions are welcome. Please open an issue to discuss proposed changes before submitting a pull request.

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/my-improvement`)
3. Commit your changes (`git commit -am 'Add new feature'`)
4. Push to the branch (`git push origin feature/my-improvement`)
5. Open a Pull Request

---

## License

TAPIR is released under the [MIT License](LICENSE).

---

## Contact

For bug reports and feature requests, please use the [GitHub Issues](https://github.com/LymF/TAPIR/issues) page.

For general questions, contact: `lucasmelobiomed@gmail.com`
