# Changelog

All notable changes to TAPIR will be documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

---

## [2.0.0] — 2026-12-08

Breaking release: the command line, the step list and the output layout changed.

### Added
- **`--mode srna`**: small-RNA pipeline for single-end libraries (fastp with a required 3' adapter, bowtie host and optional bacteria removal, seqkit size selection, four assemblies with VelvetOptimiser, velvet and SPAdes, MMseqs2 merge, ViralQuest per library, then `viralquest-report`)
- sRNA options: `--adapter`, `--no-adapter-trim`, `--srna-suffix`, `--srna-min`, `--srna-max`, `--si-min`, `--si-max`, `--bacteria-index`, `--srna-min-contig`, `--srna-merge-id`, `--srna-merge-cov`
- ViralQuest 3 options: `--viralquest-bin`, `--vq-db-dir`, `--nr-block-size`, `--nr-index-chunks`, `--nr-tmpdir`, `--blastn-batch`, `--blastn-timeout`, `--blastn-retries`, `--no-eve-screen`, `--no-synteny`, `--skip-seq-quality`, `--kmer`, `--min-identity`, `--min-coverage`, `--force-viral`, `--llm-tokens`
- `--host-genome` is also passed to ViralQuest 3.1 for EVE screening
- The ViralQuest version is read with `-v` at start; versions below 3 are refused
- README section "Installing ViralQuest 3"
- `environment.yml`: one conda environment with TAPIR, all external tools and ViralQuest 3 (`dev` branch), so a single `conda env create` replaces the separate installs

### Changed
- ViralQuest interface rewritten for ViralQuest 3 (`dev` branch, 3.1.0); output layout follows its `fastas/` and `*_viralquest.{html,json,xlsx,sqlite}` files, and results are written per sample to `final_results/viralquest/<sample>/`
- In rna mode the host genome is now also passed to ViralQuest for EVE screening (needs ViralQuest >= 3.1; `--no-eve-screen` disables it; costs extra time)
- `--email` is optional: with neither `--blastn-local` nor `--email`, ViralQuest runs without BLASTn
- ViralQuest is no longer a Python dependency; install it separately
- Long-RNA step numbering: assembly merge is step 5, ViralQuest step 6
- rna mode now runs ViralQuest per sample on each sample's merged contigs and joins the results with `viralquest-report`, as `--mode srna` does; `report` is a new rna `--skip-steps` value and the `viralquest-report` executable is checked at start unless `viralquest` or `report` is skipped
- In rna mode a ViralQuest failure for one sample does not stop the batch; the run exits with status 1 if any sample failed
- In sRNA mode a failed library does not stop the batch; the run exits with status 1 if any library failed

### Removed
- The cross-sample consolidation step, the `--cross-sample-id` and `--cross-sample-cov` options and the `cross_sample` value of `--skip-steps` (samples are no longer pooled; the `09_cross_sample/` and `10_viralquest/` directories no longer exist)
- CAP3 (`--cap3`, `--no-cap3`)
- COBRA contig extension (`--cobra-*`, `cobra-meta` dependency)
- Read mapping and coverage steps (`mapping`, `coverage` in `--skip-steps`; `coverm` dependency)
- `--max-orfs`
- The five ViralQuest database flags (`--viral-dmnd`, `--rvdb-hmm`, `--eggnog-hmm`, `--vfam-hmm`, `--pfam-hmm`); use `--vq-db-dir` or ViralQuest's own `data/` folder

---

## [1.1.0] — 2026-05-22

### Added
- **Sample provenance in contig headers**: headers are now set as `{sample}|{assembler}__{contig_id}` starting at step 5 (per-sample MMseqs2), persisting through COBRA and into the consolidated FASTA
- **Header restoration after ViralQuest**: `_restore_contig_headers()` remaps ViralQuest's internal sequence IDs (e.g. `filename_seq11329`) back to the original `{sample}|assembler__{contig_id}` headers in `_viral.fa`, using sequence-content hashing

### Fixed
- ViralQuest output path mismatch: collect step was looking for `OUTPUT_{sample}/{sample}_viral.fa` but ViralQuest creates `{sample}/{contigs_name}_viral.fa`
- HMM and database paths resolved to absolute before passing to ViralQuest (subprocess runs in a different cwd)

### Changed
- BLAST output is now delivered as **TSV** (`all_samples_viral-BLAST.tsv`) instead of CSV, for easier analysis in R, Python, and spreadsheet tools
- fastp QC reports are now collected into `final_results/fastp_reports/` subfolder instead of the root `final_results/`
- Step 9 no longer adds a redundant `{sample}|` prefix to headers (sample name is already embedded at step 5)
- Usage examples updated from `python tapir.py` to `tapir` command

---

## [1.0.0] — 2026-05-22

### Added
- **Triple-assembler strategy**: SPAdes `--rnaviral` (step 3b) alongside rnaSPAdes and MEGAHIT, recovering more RNA virus contigs
- **Cross-sample consolidation** (step 9): per-sample COBRA outputs renamed `>SAMPLE|contigID`, merged and deduplicated with MMseqs2 `easy-linclust` (95% ANI, cov-mode 1) into a single multi-sample FASTA
- **Global ViralQuest** (step 10): single ViralQuest run over all samples combined; outputs in `10_viralquest/OUTPUT_all_samples/` and aggregated to `final_results/`
- `--cross-sample-id` and `--cross-sample-cov` CLI flags to tune cross-sample dereplication thresholds
- `rnaviral` and `cross_sample` added to `--skip-steps` choices
- TAPIR logo

### Fixed
- MMseqs2 clustering switched to `--cluster-mode 0` (set cover) to avoid off-by-one crash in parallel greedy mode
- Removed `--kmer-per-seq 80` from MMseqs2 calls (caused index overflow)
- `step_merge_assemblies` now skips missing or empty FASTA files gracefully
- Non-extended contigs no longer discarded: `merged_fa + cobra_fa` both forwarded to cross-sample consolidation

### Changed
- ViralQuest now runs once globally (post-consolidation) instead of per-sample
- Output directories renumbered: `09_cross_sample/`, `10_viralquest/`
- Installation documented with `--channel-priority flexible` for conda compatibility
- Source-compilation instructions added for servers without AVX2 (SPAdes, MEGAHIT, MMseqs2)

---

## [0.1.0] — 2025-01-01

### Added
- Initial release of TAPIR
- Full end-to-end pipeline: fastp → Bowtie2 (host) → rnaSPAdes → MEGAHIT
  → MMseqs2 → Bowtie2 (mapping) → CoverM → COBRA → ViralQuest
- Automatic paired-end FASTQ discovery from input directory
- Checkpoint-based resume system (`.done_*` sentinel files)
- `--skip-steps` flag for bypassing individual pipeline stages
- CoverM (primary) and jgi_summarize_bam_contig_depths (fallback) for coverage
- ViralQuest LLM annotation support (Ollama, OpenAI, Anthropic, Google)
- ANSI colour logging to stdout + plain-text log file
- Full docstrings on all pipeline functions for publication-quality code
