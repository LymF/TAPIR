# TAPIR 2.0 — design

Date: 2026-12-08. Approved in conversation by Lucas (approach A). Not committed.

## Intent

TAPIR 1.2.0 finds RNA viruses in paired-end long-RNA metatranscriptomes. Four changes:

1. Remove the CAP3 step that runs over all samples together.
2. Move from ViralQuest 2.6.x to ViralQuest 3 (`dev`, 3.1.0) and expose its new options.
3. Remove COBRA (it does not help for RNA viruses).
4. Add a small-RNA (sRNA) mode. The long-RNA mode is already tuned and keeps its behaviour.

Why: the sRNA virome work (Lasiodiplodia theobromae, PRJNA692304) needs the same
end-to-end tool, and the ViralQuest 2 interface no longer matches the current ViralQuest.

## Goals

- `tapir --mode rna` (default): same pipeline as 1.2.0 minus CAP3, COBRA, mapping, coverage.
- `tapir --mode srna`: single-end sRNA libraries to contigs to ViralQuest, one library at a time.
- ViralQuest call rewritten once, shared by both modes, exposing the v3 options.
- README with a tested install tutorial for ViralQuest and for both modes.

## Non-goals

- No sRNA size profile (21 nt vs 24-30 nt per contig). Decided with Lucas: later.
- No `--reads` / Salmon in the long-RNA global ViralQuest run: ViralQuest takes one read set per run and the global run mixes samples.
- No split of `tapir.py` into modules.
- No pooling of sRNA libraries; ViralQuest and `viralquest-report` handle many samples.

## Approaches considered

- **A (chosen): `--mode {rna,srna}` in `tapir.py`**, new step functions, one ViralQuest wrapper. Keeps the single-file package and conda recipe.
- B: split into a package. Cleaner, large refactor nobody asked for.
- C: separate `tapir-srna` command. Duplicates the interface.

## Changes to the long-RNA mode

Removed: `--cap3/--no-cap3`; steps 6 (mapping), 7 (coverage), 8 (COBRA) and
`--cobra-*`, `--skip-steps mapping coverage cobra`; `--max-orfs`; `cobra-meta` and
`coverm` dependencies. Mapping and coverage only fed COBRA. Cross-sample
consolidation takes `merged_fa` only. `--maxk` stays (assembly) with the COBRA
mention removed from its help.

## ViralQuest 3 wrapper

One pure function builds the command so it can be unit tested. Mapping:

| TAPIR | ViralQuest 3.1.0 |
|---|---|
| `--viralquest-bin PATH` (default `viralquest`) | executable; its version is read with `-v` and must be >= 3 |
| `--vq-db-dir DIR` (optional) | `--db-dir` (5 files); without it ViralQuest uses its own `data/` |
| `--nr-dmnd`, `--nr-block-size`, `--nr-index-chunks`, `--nr-tmpdir` | `-nr`, `--nr-block-size`, `--nr-index-chunks`, `--nr-tmpdir` |
| `--blastn-local` | `-n` |
| `--email`, `--blastn-db`, `--blastn-batch`, `--blastn-timeout`, `--blastn-retries` | `--blastn-online`, `--blastn-online-db`, `--blastn-online-batch`, `--blastn-online-timeout`, `--blastn-online-retries` |
| `--host-genome` (existing) | `--host-genome` (EVE screening) when ViralQuest >= 3.1; `--no-eve-screen` turns it off |
| `--no-synteny`, `--skip-seq-quality`, `--kmer`, `--min-identity`, `--min-coverage`, `--force` | same names |
| `--llm-type/--llm-model/--llm-api-key` + `--llm-tokens` | `--model-type/--model-name/--api-key/--llm-tokens` |

`--email` is no longer required: with neither `--blastn-local` nor `--email`, ViralQuest runs without BLASTn (a warning is logged).
`--cap3` is never passed.

Output collection follows the v3 layout: `fastas/<name>_viral_contigs.fasta`,
`<name>_viralquest.{html,json,xlsx,sqlite}`. ViralQuest 3 keeps the input contig
names, so `_restore_contig_headers` is dropped (checked on real output).

## sRNA mode

Input: single-end FASTQ files (`--srna-suffix`, default `.fastq.gz`), one sample per file.
Required: `--adapter SEQ` (fastp auto-detection failed on real sRNA data: 0 of 24 M reads passed)
or `--no-adapter-trim`.

Per sample, with checkpoints as today:

1. `s01_fastp`: fastp single-end, adapter trimming, `--length_required` 15, `--length_limit` 35.
2. `s02_host` (only with `--host-genome`): bowtie 1, `-v 1 -k 1`, keep unaligned. Optional `--bacteria-index`.
3. `s03_size`: reads 15-35 nt and 20-23 nt (seqkit).
4. `s04_assembly`: four assemblies in parallel: VelvetOptimiser (hash 13-19, step 2), velvet hash 15, SPAdes k 13,15,17,19 on 15-35 nt, SPAdes k 13,15,17,19 on 20-23 nt. SPAdes runs with `--only-assembler` (FASTA input). A failed assembler is a warning; all failing is an error. The step is only marked done when none failed.
5. `s05_merge`: contigs from the four assemblers, minimum length 200, `mmseqs easy-cluster` identity 0.95, coverage 0.9 of the contained contig, `--cov-mode 1 --cluster-mode 2`. No contig extension (MMseqs2 only removes redundancy).
6. ViralQuest on the library's contigs.

After all samples: `viralquest-report` over the per-sample ViralQuest directories.

Velvet workarounds learned on litrp3: the bioconda `perl-velvetoptimiser` installs its modules under a `site_perl` path the env's perl does not search, so the code adds the folder holding `VelvetOpt/Assembly.pm` to `PERL5LIB`; paths handed to VelvetOptimiser must be absolute and contain no `-`.

Required tools by mode are checked at start: rna = fastp bowtie2 spades.py megahit mmseqs; srna = fastp bowtie seqkit spades.py velveth velvetg VelvetOptimiser.pl mmseqs; both = the ViralQuest binary unless `viralquest` is skipped.

## Packaging and docs

- Version 2.0.0 (breaking CLI change); CHANGELOG entry.
- `pyproject.toml`: drop `cobra-meta`, `viralquest` from dependencies (ViralQuest 3 is installed separately).
- `conda/meta.yaml`, `Dockerfile`: drop cobra-meta, coverm; add bowtie, seqkit, velvet, perl-velvetoptimiser. ViralQuest is not bundled.
- README: new "Installing ViralQuest 3" tutorial (conda env, clone `dev`, `pip install -e .`, `viralquest-setup`, `viralquest-download`, verify, NR/ClusteredNR/core_nt options, the NFS caveat: `pixi install` took 36 min on NFS), parameter tables for both modes, updated output trees, removed COBRA text.

## Testing

- pytest unit tests for the ViralQuest command builder and the argument parser (no external tools).
- Smoke test of sRNA mode on litrp3 with one Lasiodiplodia library (`--skip-steps viralquest`), then the ViralQuest call on the UESC cluster where v3 is installed.
- Long-RNA mode: `--help`, a dry check of the command builder, and a small-subsample run if time allows. A full long-RNA run is not part of this change.

## Left to the builder

Exact argument names beyond the tables, log wording, internal helper structure.

## Open risks

- ViralQuest `dev` (3.1.0) is unreleased; flags may move. The version is checked at start.
- The sRNA contig merge does not extend contigs.
- `--reads` for the sRNA mode is untested (minimap2 on 15-35 nt reads) and is not exposed.
