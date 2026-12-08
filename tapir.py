#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║                                                                              ║
║   ████████╗ █████╗ ██████╗ ██╗██████╗                                       ║
║      ██╔══╝██╔══██╗██╔══██╗██║██╔══██╗                                      ║
║      ██║   ███████║██████╔╝██║██████╔╝                                      ║
║      ██║   ██╔══██║██╔═══╝ ██║██╔══██╗                                      ║
║      ██║   ██║  ██║██║     ██║██║  ██║                                      ║
║      ╚═╝   ╚═╝  ╚═╝╚═╝     ╚═╝╚═╝  ╚═╝                                      ║
║                                                                              ║
║   Transcriptome Assembly Pipeline for Identification of RNA viruses         ║
║   Version 2.0.0                                                              ║
║                                                                              ║
╚══════════════════════════════════════════════════════════════════════════════╝

TAPIR is a modular end-to-end pipeline for viral discovery from
metatranscriptomics data. It has two modes, selected with --mode.

--mode rna (default): paired-end long-RNA reads
-----------------------------------------------
Per sample:
  1.  fastp          - Adapter trimming, quality filtering, PE error correction
  2.  Bowtie2        - Host genome alignment; retain only unmapped read pairs
  3a. rnaSPAdes      - RNA-aware de novo assembly
  3b. SPAdes --rnaviral - RNA-virus-optimised de novo assembly
  4.  MEGAHIT        - Complementary de novo assembly (meta-sensitive)
  5.  MMseqs2        - Pool the assemblers and dereplicate (95% ANI)
After all samples:
  6.  Cross-sample   - Consolidation and dereplication of all samples
  7.  ViralQuest 3   - One annotation run on the consolidated FASTA; results
                       are collected into `final_results/`

--mode srna: single-end small-RNA libraries
-------------------------------------------
Per library (one at a time):
  s01 fastp (3' adapter) -> s02 bowtie host removal -> s02b optional bacteria
  removal -> s03 seqkit size selection (15-35 nt and 20-23 nt) -> s04 four
  assemblies (VelvetOptimiser, velvet, SPAdes on both read sets) -> s05
  MMseqs2 merge (redundancy removal only, contigs are not extended) ->
  ViralQuest 3.
After all libraries: viralquest-report consolidates the successful ones.

Dependencies (see README for version requirements)
---------------------------------------------------
  rna:  fastp, bowtie2, samtools, spades.py, megahit, mmseqs
  srna: fastp, bowtie, seqkit, spades.py, velveth, velvetg,
        VelvetOptimiser.pl, mmseqs
  both: viralquest (version 3 or newer), biopython

Python requirement: >= 3.11

License: MIT
Authors: [Lucas Melo] <lucasmelobiomed@gmail.com>
Repository: https://github.com/LymF/tapir
Citation: [Pending publication]
"""

# ── Standard library ──────────────────────────────────────────────────────────
import argparse
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

# ── Third-party ───────────────────────────────────────────────────────────────
try:
    from Bio import SeqIO
    from Bio.SeqRecord import SeqRecord
except ImportError:
    sys.exit(
        "[TAPIR ERROR] Biopython not found.\n"
        "Install with: pip install biopython"
    )

# ─── Version ──────────────────────────────────────────────────────────────────
__version__ = "2.0.0"
__author__  = "TAPIR developers"

# ─── ANSI terminal colours ────────────────────────────────────────────────────
# Used only when stdout is a TTY; silently ignored otherwise.
_USE_COLOR = sys.stdout.isatty()

def _c(code: str, text: str) -> str:
    return f"{code}{text}\033[0m" if _USE_COLOR else text

BOLD    = "\033[1m";    RESET   = "\033[0m"
RED     = "\033[91m";   GREEN   = "\033[92m"
YELLOW  = "\033[93m";   CYAN    = "\033[96m"
BLUE    = "\033[94m";   MAGENTA = "\033[95m"


def _banner() -> None:
    """Print the TAPIR ASCII banner and version string to stdout."""
    art = r"""
  ████████╗ █████╗ ██████╗ ██╗██████╗
     ██╔══╝██╔══██╗██╔══██╗██║██╔══██╗
     ██║   ███████║██████╔╝██║██████╔╝
     ██║   ██╔══██║██╔═══╝ ██║██╔══██╗
     ██║   ██║  ██║██║     ██║██║  ██║
     ╚═╝   ╚═╝  ╚═╝╚═╝     ╚═╝╚═╝  ╚═╝

  Transcriptome Assembly Pipeline for Identification of RNA viruses
  """
    border = "─" * 58
    if _USE_COLOR:
        print(f"\n{BOLD}{CYAN}{border}{RESET}")
        print(f"{BOLD}{CYAN}{art}{RESET}")
        print(f"  {BOLD}v{__version__}{RESET}\n")
        print(f"{BOLD}{CYAN}{border}{RESET}\n")
    else:
        print(f"\n{border}\n{art}\n  v{__version__}\n{border}\n")


# ─── Logging ──────────────────────────────────────────────────────────────────

def _setup_logging(log_path: Path) -> logging.Logger:
    """
    Configure a logger that writes simultaneously to stdout and to a file.

    The file handler always uses plain text (no ANSI codes).
    The stream handler respects the terminal colour flag.

    Parameters
    ----------
    log_path : Path
        Destination path for the log file. Parent directories are created
        automatically.

    Returns
    -------
    logging.Logger
        Configured logger instance named ``tapir``.
    """
    log_path.parent.mkdir(parents=True, exist_ok=True)
    fmt_plain = "%(asctime)s  [%(levelname)-8s]  %(message)s"
    fmt_color = (
        f"{CYAN}%(asctime)s{RESET}  "
        f"[%(levelname)-8s]  %(message)s"
    )

    logger = logging.getLogger("tapir")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    # Stream handler (stdout)
    sh = logging.StreamHandler(sys.stdout)
    sh.setLevel(logging.INFO)
    sh.setFormatter(logging.Formatter(fmt_color if _USE_COLOR else fmt_plain))
    logger.addHandler(sh)

    # File handler (plain text, DEBUG level for full traceability)
    fh = logging.FileHandler(log_path, mode="a")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(fmt_plain))
    logger.addHandler(fh)

    return logger


# Module-level logger; re-assigned in ``main()`` after output dir is known.
log: logging.Logger = logging.getLogger("tapir")


# ─── Shell execution helper ───────────────────────────────────────────────────

def _run(
    cmd: list[str] | str,
    step: str,
    cwd: Path | None = None,
    env: dict | None = None,
    shell: bool = False,
) -> None:
    """
    Execute an external command, log it verbosely, and abort on failure.

    Parameters
    ----------
    cmd : list[str] | str
        Command to execute. Pass a list for safer argument handling, or a
        string when ``shell=True`` is required (e.g. pipes).
    step : str
        Human-readable label used in log messages (e.g. ``"fastp"``).
    cwd : Path | None
        Working directory for the subprocess; defaults to the current dir.
    env : dict | None
        Additional environment variables merged into the current environment.
    shell : bool
        If True, execute ``cmd`` through the shell (needed for pipes).
        Avoid when not necessary to reduce injection risk.

    Raises
    ------
    SystemExit
        If the subprocess returns a non-zero exit code.
    """
    if isinstance(cmd, str):
        cmd_display = cmd
    else:
        shown = [str(c) for c in cmd]
        for i, tok in enumerate(shown[:-1]):
            if tok == "--api-key":
                shown[i + 1] = "***"  # keep secrets out of logs; argv is untouched
        cmd_display = " ".join(shown)
    log.info(_c(BOLD + BLUE, f"[{step}]") + f"  {cmd_display}")
    log.debug(f"  cwd={cwd}  shell={shell}")

    t0 = time.perf_counter()
    if not isinstance(cmd, str):
        cmd = [str(c) for c in cmd]
    elif shell:
        # Ensure any failure inside a pipeline propagates the exit code.
        cmd = "set -o pipefail; " + cmd
    result = subprocess.run(
        cmd,
        cwd=cwd,
        env={**os.environ, **(env or {})},
        shell=shell,
        executable="/bin/bash" if shell else None,
    )
    elapsed = time.perf_counter() - t0

    if result.returncode != 0:
        log.error(
            _c(RED, f"[FAIL]  [{step}] exited with code {result.returncode} "
                    f"after {elapsed:.1f}s")
        )
        sys.exit(result.returncode)

    log.info(_c(GREEN, f"[OK]  [{step}] completed in {elapsed:.1f}s"))


# ─── Checkpoint helpers ───────────────────────────────────────────────────────

def _checkpoint_exists(flag: Path) -> bool:
    """
    Return True if a step's completion flag exists on disk, indicating that
    the step has already run successfully and can be skipped.

    Each pipeline step writes a hidden ``.done_<step>`` sentinel file upon
    successful completion.  On a resumed run this function detects the flag
    and emits a skip notice to the log.
    """
    if flag.exists():
        log.info(_c(YELLOW, f">>  Checkpoint found - skipping: {flag.name}"))
        return True
    return False


def _mark_done(flag: Path) -> None:
    """Write a step-completion sentinel file."""
    flag.touch()


# ─── Tool availability check ──────────────────────────────────────────────────

RNA_REQUIRED_TOOLS: list[str] = [
    "fastp", "bowtie2", "bowtie2-build", "samtools",
    "spades.py", "megahit", "mmseqs",
]
SRNA_REQUIRED_TOOLS: list[str] = [
    "fastp", "bowtie", "bowtie-build", "seqkit",
    "spades.py", "velveth", "velvetg", "VelvetOptimiser.pl", "mmseqs",
]


def required_tools(
    mode: str,
    run_viralquest: bool,
    viralquest_bin: str,
    report_bin: str | None = None,
) -> list[str]:
    """Return the executables required for ``mode`` ("rna" or "srna").

    ``report_bin`` (the ``viralquest-report`` executable) is appended when given.
    """
    base = RNA_REQUIRED_TOOLS if mode == "rna" else SRNA_REQUIRED_TOOLS
    tools = list(base) + ([viralquest_bin] if run_viralquest else [])
    if report_bin:
        tools.append(report_bin)
    return tools


def _check_tools(tools: list[str]) -> None:
    """
    Verify that all required external tools are present on PATH.

    Parameters
    ----------
    tools : list[str]
        Names of executables to locate with ``shutil.which``.

    Raises
    ------
    SystemExit
        If any tool is absent, listing all missing names before exiting.
    """
    missing = [t for t in tools if not shutil.which(t)]
    if missing:
        log.error(
            _c(RED, "Missing required tools: " + ", ".join(missing)) + "\n"
            "Please install all dependencies - see README for instructions."
        )
        sys.exit(1)
    log.info(_c(GREEN, f"All {len(tools)} required tools found."))


# ─── FASTA utilities ──────────────────────────────────────────────────────────

def _count_sequences(fasta: Path) -> int:
    """Return the number of sequences in a FASTA file (counts ``>`` lines)."""
    with open(fasta) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def _filter_by_length(
    input_fasta: Path,
    output_fasta: Path,
    min_length: int,
) -> int:
    """
    Write only sequences with length >= ``min_length`` to ``output_fasta``.

    Parameters
    ----------
    input_fasta : Path
        Source FASTA file.
    output_fasta : Path
        Destination FASTA file; overwritten if it exists.
    min_length : int
        Minimum sequence length in base pairs (inclusive).

    Returns
    -------
    int
        Number of sequences written to ``output_fasta``.
    """
    kept = 0
    with open(output_fasta, "w") as fout:
        for rec in SeqIO.parse(input_fasta, "fasta"):
            if len(rec.seq) >= min_length:
                SeqIO.write(rec, fout, "fasta")
                kept += 1
    return kept


def _fastq_is_empty(path: Path) -> bool:
    """Return True if a (possibly gzip-compressed) FASTQ has no reads."""
    import gzip as _gzip
    try:
        opener = _gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as fh:
            return fh.read(1) == ""
    except (OSError, EOFError):
        return True


# ─── Input auto-detection ────────────────────────────────────────────────────

def _find_read_pairs(
    input_dir: Path,
    r1_suffix: str,
    r2_suffix: str,
) -> list[tuple[Path, Path]]:
    """
    Discover all paired FASTQ files in ``input_dir`` matching the given
    suffix patterns.

    Files are matched by replacing the R1 suffix with the R2 suffix.  Pairs
    where the R2 counterpart cannot be found are skipped with a warning.

    Parameters
    ----------
    input_dir : Path
        Directory to search (non-recursive).
    r1_suffix : str
        Filename suffix that identifies R1 files (e.g. ``"_R1.fastq.gz"``).
    r2_suffix : str
        Corresponding R2 suffix (e.g. ``"_R2.fastq.gz"``).

    Returns
    -------
    list[tuple[Path, Path]]
        Sorted list of (R1, R2) path pairs.

    Raises
    ------
    SystemExit
        If no R1 files matching the pattern are found.
    """
    r1_files = sorted(input_dir.glob(f"*{r1_suffix}"))
    if not r1_files:
        log.error(
            f"No R1 files found matching '*{r1_suffix}' in {input_dir}.\n"
            "Check --input-dir and --r1-suffix / --r2-suffix."
        )
        sys.exit(1)

    pairs: list[tuple[Path, Path]] = []
    for r1 in r1_files:
        r2 = r1.parent / r1.name.replace(r1_suffix, r2_suffix)
        if r2.exists():
            pairs.append((r1, r2))
        else:
            log.warning(f"R2 file not found for {r1.name} - pair skipped.")

    if not pairs:
        log.error("No complete read pairs found. Aborting.")
        sys.exit(1)

    return pairs


# ══════════════════════════════════════════════════════════════════════════════
# PIPELINE STEPS
# ══════════════════════════════════════════════════════════════════════════════

# ─── Step 1: Quality control (fastp) ─────────────────────────────────────────

def step_fastp(
    r1: Path,
    r2: Path,
    out_dir: Path,
    threads: int,
    sample: str,
) -> tuple[Path, Path]:
    """
    Perform adapter trimming and quality filtering with fastp.

    Key options applied:
      - Automatic adapter detection for PE data (``--detect_adapter_for_pe``)
      - Overlap-based base correction for PE reads (``--correction``)
      - Sliding-window quality trimming from both ends
      - Minimum read length of 50 bp after trimming
      - Minimum Phred quality score of 20

    Parameters
    ----------
    r1, r2 : Path
        Input paired-end FASTQ files (gzip-compressed accepted).
    out_dir : Path
        Directory for cleaned reads and QC reports.
    threads : int
        Number of CPU threads.
    sample : str
        Sample identifier used for output file naming.

    Returns
    -------
    tuple[Path, Path]
        Paths to the cleaned R1 and R2 FASTQ files.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done  = out_dir / ".done_fastp"
    r1_out = out_dir / f"{sample}_R1.fastp.fq.gz"
    r2_out = out_dir / f"{sample}_R2.fastp.fq.gz"

    if _checkpoint_exists(done):
        return r1_out, r2_out

    _run([
        "fastp",
        "-i", r1, "-I", r2,
        "-o", r1_out, "-O", r2_out,
        "--html",        out_dir / f"{sample}_fastp.html",
        "--json",        out_dir / f"{sample}_fastp.json",
        "--thread",      threads,
        "--detect_adapter_for_pe",
        "--correction",                   # overlap-based PE error correction
        "--length_required",     "50",
        "--qualified_quality_phred", "20",
        "--cut_front",                    # trim low-quality bases at 5' end
        "--cut_tail",                     # trim low-quality bases at 3' end
        "--overrepresentation_analysis",
    ], step="fastp")

    _mark_done(done)
    return r1_out, r2_out


# ─── Step 2: Host read removal ────────────────────────────────────────────────

def build_host_index(
    host_genome: Path,
    out_dir: Path,
    threads: int,
) -> Path:
    """
    Build (or reuse) the Bowtie2 index for the host genome.

    The index is shared across all samples and built only once per run.
    A ``.done_host_index`` sentinel in ``out_dir`` prevents rebuilding on
    resumed runs.

    Parameters
    ----------
    host_genome : Path
        Host reference genome FASTA.
    out_dir : Path
        Directory where the index files are stored.
    threads : int
        CPU threads for bowtie2-build.

    Returns
    -------
    Path
        Bowtie2 index prefix (pass directly to ``bowtie2 -x``).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    idx      = out_dir / "host_idx"
    idx_done = out_dir / ".done_host_index"
    if not _checkpoint_exists(idx_done):
        _run(
            ["bowtie2-build", "--threads", threads, host_genome, idx],
            step="bowtie2-build (host index)",
        )
        _mark_done(idx_done)
    return idx


def step_host_removal(
    r1: Path,
    r2: Path,
    host_idx: Path,
    out_dir: Path,
    threads: int,
    sample: str,
) -> tuple[Path, Path]:
    """
    Align reads to the host reference genome and retain only unmapped pairs.

    Alignment is performed with Bowtie2 in ``--very-sensitive`` mode.
    The SAM stream is piped through ``samtools view -f 12 -F 256`` to keep
    only pairs where both mates are unmapped, then converted directly to
    gzipped FASTQ — no temporary BAM or sort step required.

    The Bowtie2 index is built once before the sample loop and shared across
    all samples; this function receives the ready index prefix via ``host_idx``.

    Parameters
    ----------
    r1, r2 : Path
        Quality-trimmed paired-end reads.
    host_idx : Path
        Bowtie2 index prefix (output of ``build_host_index``).
    out_dir : Path
        Output directory for non-host reads and alignment statistics.
    threads : int
        Number of CPU threads for Bowtie2 and samtools.
    sample : str
        Sample identifier.

    Returns
    -------
    tuple[Path, Path]
        Paths to non-host R1 and R2 FASTQ files (gzip-compressed).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done    = out_dir / ".done_host_removal"
    r1_out = out_dir / f"{sample}_nonhost_R1.fq.gz"
    r2_out = out_dir / f"{sample}_nonhost_R2.fq.gz"

    if _checkpoint_exists(done):
        return r1_out, r2_out

    # bowtie2 outputs all reads (no --no-unal); samtools view -f 12 -F 256
    # keeps only pairs where both mates are unmapped; samtools fastq writes
    # directly to gzipped paired FASTQs — no temp BAM or sort step needed
    # because bowtie2 emits paired reads consecutively in the SAM stream.
    _run(
        f"bowtie2 -p {threads} -x {host_idx} -1 {r1} -2 {r2} "
        f"--very-sensitive "
        f"2> {out_dir / f'{sample}_host_align.log'} "
        f"| samtools view -bS -f 12 -F 256 -@ {threads} - "
        f"| samtools fastq -@ {threads} -1 {r1_out} -2 {r2_out} -0 /dev/null -s /dev/null -n -",
        step="bowtie2 (host removal)",
        shell=True,
    )
    _mark_done(done)
    return r1_out, r2_out


# ─── Step 3: rnaSPAdes assembly ───────────────────────────────────────────────

def step_rnaspades(
    r1: Path,
    r2: Path,
    out_dir: Path,
    threads: int,
    ram_gb: int,
    sample: str,
) -> Path:
    """
    Assemble reads with rnaSPAdes, the RNA-aware mode of SPAdes.

    rnaSPAdes builds a de Bruijn graph tailored for transcriptomic data,
    tolerating the extreme coverage variation inherent to RNA-seq.  It is
    the primary assembler in TAPIR because RNA viruses are often present as
    transcripts at varying abundances.

    The ``--cov-cutoff auto`` option lets SPAdes determine coverage thresholds
    adaptively, which improves sensitivity for low-abundance viral transcripts.

    Parameters
    ----------
    r1, r2 : Path
        Non-host, quality-trimmed reads.
    out_dir : Path
        SPAdes output directory.
    threads : int
        CPU threads.
    ram_gb : int
        Memory limit in GB passed to SPAdes via ``-m``.
    sample : str
        Sample identifier (used only for logging).

    Returns
    -------
    Path
        Path to the assembled transcripts FASTA (``transcripts.fasta``).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done        = out_dir / ".done_rnaspades"
    transcripts = out_dir / "transcripts.fasta"

    if _checkpoint_exists(done):
        return transcripts

    _run([
        "spades.py",
        "--rna",
        "-1", r1, "-2", r2,
        "-o", out_dir,
        "-t", threads,
        "-m", ram_gb,
        "--cov-cutoff", "auto",
    ], step="rnaSPAdes")

    # SPAdes may use alternative output names depending on the version.
    if not transcripts.exists():
        alt = out_dir / "soft_filtered_transcripts.fasta"
        if alt.exists():
            shutil.copy(alt, transcripts)
        else:
            log.error(
                f"rnaSPAdes output not found in {out_dir}.\n"
                "Expected 'transcripts.fasta' or 'soft_filtered_transcripts.fasta'."
            )
            sys.exit(1)

    n = _count_sequences(transcripts)
    log.info(f"  rnaSPAdes -> {n:,} assembled transcripts")
    _mark_done(done)
    return transcripts


# ─── Step 3b: SPAdes --rnaviral assembly ─────────────────────────────────────

def step_rnaviral(
    r1: Path,
    r2: Path,
    out_dir: Path,
    threads: int,
    ram_gb: int,
    sample: str,
) -> Path:
    """
    Assemble reads with SPAdes ``--rnaviral`` mode.

    The ``--rnaviral`` mode was designed specifically for RNA virus discovery
    in metatranscriptomic data.  Compared to ``--rna`` (rnaSPAdes), it uses
    lower coverage thresholds, less aggressive graph simplification, and does
    not assume splicing — all properties that benefit low-abundance RNA viruses.

    Parameters
    ----------
    r1, r2 : Path
        Non-host, quality-trimmed reads.
    out_dir : Path
        SPAdes output directory.
    threads : int
        CPU threads.
    ram_gb : int
        Memory limit in GB passed to SPAdes via ``-m``.
    sample : str
        Sample identifier (used only for logging).

    Returns
    -------
    Path
        Path to the assembled contigs FASTA (``contigs.fasta``).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done    = out_dir / ".done_rnaviral"
    contigs = out_dir / "contigs.fasta"

    if _checkpoint_exists(done):
        return contigs

    _run([
        "spades.py",
        "--rnaviral",
        "-1", r1, "-2", r2,
        "-o", out_dir,
        "-t", threads,
        "-m", ram_gb,
    ], step="SPAdes rnaviral")

    if not contigs.exists():
        log.warning(
            f"SPAdes --rnaviral produced no contigs for {sample}. "
            "This is normal for samples with very few viral reads."
        )
        contigs.touch()

    n = _count_sequences(contigs)
    log.info(f"  SPAdes rnaviral -> {n:,} assembled contigs")
    _mark_done(done)
    return contigs


# ─── Step 4: MEGAHIT assembly ─────────────────────────────────────────────────

def step_megahit(
    r1: Path,
    r2: Path,
    out_dir: Path,
    threads: int,
    ram_gb: int,
    sample: str,
    min_contig_len: int = 500,
    mink: int = 21,
    maxk: int = 141,
) -> Path:
    """
    Assemble reads with MEGAHIT using the ``meta-sensitive`` preset.

    Parameters
    ----------
    r1, r2 : Path
        Non-host, quality-trimmed reads.
    out_dir : Path
        MEGAHIT output directory (created fresh each run).
    threads : int
        CPU threads.
    ram_gb : int
        Maximum memory in GB.
    sample : str
        Sample identifier (used only for logging).

    Returns
    -------
    Path
        Path to the final contigs FASTA (``final.contigs.fa``).
    """
    done    = out_dir / ".done_megahit"
    contigs = out_dir / "final.contigs.fa"

    if _checkpoint_exists(done):
        return contigs

    # MEGAHIT exits non-zero if the output directory already exists.
    if out_dir.exists():
        shutil.rmtree(out_dir)

    _run([
        "megahit",
        "-1", r1, "-2", r2,
        "-o", out_dir,
        "-t", threads,
        "--memory",         f"{ram_gb}e9",
        "--presets",        "meta-sensitive",
        "--min-contig-len", min_contig_len,
        "--k-min",          mink,
        "--k-max",          maxk,
    ], step="MEGAHIT")

    n = _count_sequences(contigs)
    log.info(f"  MEGAHIT -> {n:,} assembled contigs")
    _mark_done(done)
    return contigs


# ─── Step 5: Cross-assembly dereplication (MMseqs2) ──────────────────────────

def step_merge_assemblies(
    contigs_list: list[Path],
    out_dir: Path,
    threads: int,
    sample: str,
    min_length: int = 500,
) -> Path:
    """
    Pool contigs from multiple assemblers and dereplicate with MMseqs2.

    Each input contig is renamed with a ``<assembler>__<original_id>`` prefix
    to preserve provenance information in downstream analyses.  After pooling,
    sequences shorter than ``min_length`` are discarded, and the remainder are
    clustered with ``mmseqs easy-linclust`` at:

      - 95% minimum nucleotide sequence identity (``--min-seq-id 0.95``)
      - 80% coverage of the shorter sequence (``-c 0.80 --cov-mode 1``)
      - Greedy set-cover clustering mode (``--cluster-mode 2``)

    Only the representative (longest) sequence from each cluster is retained,
    yielding a non-redundant set that captures the diversity of both assemblers
    without duplication.

    Parameters
    ----------
    contigs_list : list[Path]
        FASTA files to merge.  The parent directory name of each file is used
        as the assembler label in the renamed sequence IDs.
    out_dir : Path
        Output directory for intermediate and final files.
    threads : int
        CPU threads for MMseqs2.
    sample : str
        Sample identifier for output file naming.
    min_length : int
        Minimum contig length in bp; shorter sequences are discarded before
        clustering.  Default: 500 bp.

    Returns
    -------
    Path
        Path to the dereplicated representative FASTA.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done   = out_dir / ".done_merge"
    merged = out_dir / f"{sample}_merged_nr.fa"

    if _checkpoint_exists(done):
        return merged

    # ── Concatenate and rename sequences with assembler prefix ────────────────
    combined = out_dir / f"{sample}_combined_raw.fa"
    with open(combined, "w") as fout:
        for fasta in contigs_list:
            if not fasta.exists() or fasta.stat().st_size == 0:
                log.debug(f"  Skipping empty/missing assembly: {fasta.name}")
                continue
            assembler_label = fasta.parent.name  # e.g. "03a_rnaspades"
            with open(fasta) as fin:
                for line in fin:
                    if line.startswith(">"):
                        seq_id = line[1:].split()[0].strip()
                        fout.write(f">{sample}|{assembler_label}__{seq_id}\n")
                    else:
                        fout.write(line)
    log.info(
        f"  Combined {len(contigs_list)} assembly files -> {_count_sequences(combined):,} total contigs"
    )

    # ── Length filter ─────────────────────────────────────────────────────────
    filtered = out_dir / f"{sample}_combined_min{min_length}bp.fa"
    n_kept = _filter_by_length(combined, filtered, min_length)
    combined.unlink(missing_ok=True)
    log.info(f"  After length filter (>={min_length} bp): {n_kept:,} contigs")

    if n_kept == 0:
        log.warning(
            f"  No contigs >= {min_length} bp in combined assembly. "
            "Returning empty FASTA — downstream steps will be skipped."
        )
        merged.touch()
        _mark_done(done)
        return merged

    # ── MMseqs2 easy-linclust dereplication ───────────────────────────────────
    mmseqs_prefix = out_dir / f"{sample}_mmseqs"
    tmp_dir       = out_dir / "mmseqs_tmp"
    tmp_dir.mkdir(exist_ok=True)

    _run([
        "mmseqs", "easy-linclust",
        filtered,
        mmseqs_prefix,
        tmp_dir,
        "--threads",      threads,
        "--min-seq-id",   "0.95",   # 95% nucleotide identity
        "-c",             "0.80",   # 80% coverage of shorter sequence
        "--cov-mode",     "1",      # coverage of the shorter sequence
        "--cluster-mode", "0",      # set cover (more stable than greedy=2)
    ], step="MMseqs2 linclust (dereplication)")

    rep_seqs = Path(f"{mmseqs_prefix}_rep_seq.fasta")
    if not rep_seqs.exists():
        log.error(
            f"MMseqs2 representative sequence file not found: {rep_seqs}\n"
            "Check MMseqs2 installation and version."
        )
        sys.exit(1)

    shutil.copy(rep_seqs, merged)
    shutil.rmtree(tmp_dir, ignore_errors=True)

    n_out = _count_sequences(merged)
    n_removed = n_kept - n_out
    log.info(
        f"  After MMseqs2 dereplication: {n_out:,} representative contigs "
        f"({n_removed:,} redundant sequences removed)"
    )
    _mark_done(done)
    return merged


# ─── Step 7: Viral identification (ViralQuest 3) ─────────────────────────────

@dataclass
class VQOptions:
    """ViralQuest 3 settings gathered from the TAPIR command line."""
    bin:             str = "viralquest"
    db_dir:          Path | None = None
    nr_dmnd:         Path | None = None
    nr_block_size:   float | None = None
    nr_index_chunks: int | None = None
    nr_tmpdir:       Path | None = None
    blastn_local:    Path | None = None
    email:           str | None = None
    blastn_db:       str = "nt"
    blastn_batch:    int | None = None
    blastn_timeout:  float | None = None
    blastn_retries:  int | None = None
    host_genome:     Path | None = None
    no_synteny:      bool = False
    skip_seq_quality: bool = False
    kmer:            int | None = None
    min_identity:    float | None = None
    min_coverage:    float | None = None
    force:           bool = False
    llm_type:        str | None = None
    llm_model:       str | None = None
    llm_tokens:      str | None = None
    llm_api_key:     str | None = None

    @classmethod
    def from_args(cls, args: argparse.Namespace) -> "VQOptions":
        """Build options from parsed TAPIR arguments.

        ``--host-genome`` doubles as the EVE-screening genome unless
        ``--no-eve-screen`` is given.
        """
        binary = args.viralquest_bin
        found = shutil.which(binary)
        if found:
            binary = os.path.abspath(found)
        elif os.sep in binary:
            binary = os.path.abspath(binary)
        return cls(
            bin=binary,
            db_dir=args.vq_db_dir,
            nr_dmnd=args.nr_dmnd,
            nr_block_size=args.nr_block_size,
            nr_index_chunks=args.nr_index_chunks,
            nr_tmpdir=args.nr_tmpdir,
            blastn_local=args.blastn_local,
            email=args.email,
            blastn_db=args.blastn_db,
            blastn_batch=args.blastn_batch,
            blastn_timeout=args.blastn_timeout,
            blastn_retries=args.blastn_retries,
            host_genome=None if args.no_eve_screen else args.host_genome,
            no_synteny=args.no_synteny,
            skip_seq_quality=args.skip_seq_quality,
            kmer=args.kmer,
            min_identity=args.min_identity,
            min_coverage=args.min_coverage,
            force=args.force_viral,
            llm_type=args.llm_type,
            llm_model=args.llm_model,
            llm_tokens=args.llm_tokens,
            llm_api_key=args.llm_api_key,
        )


_VQ_INSTALL_HINT = "See the ViralQuest 3 installation section of the TAPIR README."


def get_viralquest_version(binary: str) -> tuple[int, int, int]:
    """Return the ViralQuest version as (major, minor, patch).

    Exits with a message pointing to the README install section if the binary
    cannot be run, prints an unparsable version, or is older than 3.0.
    """
    try:
        res = subprocess.run([binary, "-v"], capture_output=True, text=True)
    except OSError as exc:
        sys.exit(f"ViralQuest executable '{binary}' could not be run ({exc}). {_VQ_INSTALL_HINT}")
    m = re.search(r"v(\d+)\.(\d+)\.(\d+)", (res.stdout or "") + (res.stderr or ""))
    if not m:
        sys.exit(f"Could not read the ViralQuest version from '{binary} -v'. {_VQ_INSTALL_HINT}")
    version = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
    if version[0] < 3:
        sys.exit(
            f"TAPIR 2 needs ViralQuest >= 3.0 (found {'.'.join(map(str, version))}). "
            + _VQ_INSTALL_HINT
        )
    return version


def build_viralquest_cmd(
    opts: VQOptions,
    contigs: Path,
    outdir: Path,
    threads: int,
    version: tuple[int, int, int],
) -> list[str]:
    """Build the ViralQuest 3 command line (pure function, no side effects).

    A local BLASTn database wins over online BLASTn; with neither, ViralQuest
    runs without BLASTn.  ``--host-genome`` is passed only to ViralQuest >= 3.1.
    LLM flags are passed only when provider, model and token mode are all set.
    """
    cmd: list[str] = [
        opts.bin,
        "-in", str(contigs.resolve()),
        "-out", str(outdir.resolve()),
        "-cpu", str(threads),
    ]
    if opts.db_dir:
        cmd += ["--db-dir", str(opts.db_dir.resolve())]
    if opts.nr_dmnd:
        cmd += ["-nr", str(opts.nr_dmnd.resolve())]
    if opts.nr_block_size is not None:
        cmd += ["--nr-block-size", str(opts.nr_block_size)]
    if opts.nr_index_chunks is not None:
        cmd += ["--nr-index-chunks", str(opts.nr_index_chunks)]
    if opts.nr_tmpdir:
        cmd += ["--nr-tmpdir", str(opts.nr_tmpdir.resolve())]

    if opts.blastn_local:
        cmd += ["-n", str(opts.blastn_local.resolve())]
    elif opts.email:
        cmd += ["--blastn-online", opts.email, "--blastn-online-db", opts.blastn_db]
        if opts.blastn_batch is not None:
            cmd += ["--blastn-online-batch", str(opts.blastn_batch)]
        if opts.blastn_timeout is not None:
            cmd += ["--blastn-online-timeout", str(opts.blastn_timeout)]
        if opts.blastn_retries is not None:
            cmd += ["--blastn-online-retries", str(opts.blastn_retries)]

    if opts.host_genome:
        if version >= (3, 1, 0):
            cmd += ["--host-genome", str(opts.host_genome.resolve())]
        else:
            log.warning(
                "EVE screening is disabled: --host-genome is passed to "
                "ViralQuest only from version 3.1 (found "
                f"{'.'.join(map(str, version))}).")
    if opts.no_synteny:
        cmd.append("--no-synteny")
    if opts.skip_seq_quality:
        cmd.append("--skip-seq-quality")
    if opts.kmer is not None:
        cmd += ["--kmer", str(opts.kmer)]
    if opts.min_identity is not None:
        cmd += ["--min-identity", str(opts.min_identity)]
    if opts.min_coverage is not None:
        cmd += ["--min-coverage", str(opts.min_coverage)]
    if opts.force:
        cmd.append("--force")

    if opts.llm_type and opts.llm_model and opts.llm_tokens:
        cmd += ["--model-type", opts.llm_type, "--model-name", opts.llm_model,
                "--llm-tokens", opts.llm_tokens]
        if opts.llm_api_key:
            cmd += ["--api-key", opts.llm_api_key]
    return cmd


def step_viralquest(
    contigs: Path,
    out_dir: Path,
    threads: int,
    opts: VQOptions,
    version: tuple[int, int, int],
) -> Path:
    """
    Identify and annotate viral sequences with ViralQuest 3.

    ViralQuest runs BLASTn (local or online), DIAMOND BLASTx, profile HMM
    searches, and optional EVE screening and LLM scoring.  It keeps the input
    contig names.  Outputs land in ``out_dir``: ``fastas/<stem>_viral_contigs.fasta``
    and ``<stem>_viralquest.{html,json,xlsx,sqlite}``.

    Parameters
    ----------
    contigs : Path
        Input FASTA (consolidated assembly).
    out_dir : Path
        ViralQuest output directory (also the working directory).
    threads : int
        Number of CPU threads.
    opts : VQOptions
        ViralQuest settings.
    version : tuple[int, int, int]
        ViralQuest version, from :func:`get_viralquest_version`.

    Returns
    -------
    Path
        Path to the viral contigs FASTA written by ViralQuest.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done     = out_dir / ".done_viralquest"
    viral_fa = out_dir / "fastas" / f"{contigs.stem}_viral_contigs.fasta"

    if _checkpoint_exists(done):
        return viral_fa

    if not opts.blastn_local and not opts.email:
        log.warning("Neither --blastn-local nor --email given: ViralQuest runs without BLASTn.")
    if opts.llm_type and not opts.nr_dmnd:
        log.warning("LLM scoring options given without --nr-dmnd: ViralQuest "
                    "skips LLM scoring when no nr database is provided.")

    cmd = build_viralquest_cmd(opts, contigs, out_dir, threads, version)
    _run(cmd, step="ViralQuest", cwd=out_dir)
    _mark_done(done)

    if viral_fa.exists():
        n = _count_sequences(viral_fa)
        log.info(_c(GREEN + BOLD, f"  ViralQuest identified {n:,} viral sequences"))
    else:
        log.warning(
            f"ViralQuest output not found at expected path: {viral_fa}\n"
            "Check the ViralQuest log inside the output directory."
        )

    return viral_fa


# ─── Step 6: Cross-sample consolidation ─────────────────────────────────────

def step_cross_sample_consolidation(
    sample_data: list[tuple[str, Path]],
    out_dir: Path,
    threads: int,
    min_seq_id: float = 0.95,
    min_cov: float = 0.95,
) -> Path:
    """
    Consolidate assembly outputs from all samples into a single
    non-redundant FASTA for a single global ViralQuest annotation run.

    For each sample, ``merged_fa`` (all assembled contigs, from step 5) is
    written to a single pool.  Each sequence header already carries the sample
    name (added in step 5) for downstream provenance tracking.

    Cross-sample redundancy is then removed with MMseqs2 ``easy-linclust`` at
    ``min_seq_id`` identity and ``min_cov`` coverage of the shorter sequence
    (``--cov-mode 1``), so that viruses shared across libraries appear only once
    in the input to ViralQuest.

    Parameters
    ----------
    sample_data : list of (sample, merged_fa)
        Per-sample tuples produced by the main sample loop.
    out_dir : Path
        Output directory for this step.
    threads : int
        CPU threads for MMseqs2.
    min_seq_id : float
        Minimum nucleotide sequence identity for clustering  [default: 0.95].
    min_cov : float
        Minimum coverage of the shorter sequence  [default: 0.95].

    Returns
    -------
    Path
        Path to the consolidated, deduplicated FASTA ready for ViralQuest.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done         = out_dir / ".done_cross_sample_consolidation"
    consolidated = out_dir / "all_samples_consolidated.fasta"

    if _checkpoint_exists(done):
        return consolidated

    # ── Per-sample: pool merged_fa ────────────────────────────────────────────
    all_raw = out_dir / "all_samples_raw.fa"
    total_seqs = 0

    with open(all_raw, "w") as fout:
        for sample, merged_fa in sample_data:
            seen: set[str] = set()
            count = 0

            if merged_fa.exists() and merged_fa.stat().st_size > 0:
                with open(merged_fa) as fin:
                    header: str | None = None
                    seq_lines: list[str] = []
                    for line in fin:
                        if line.startswith(">"):
                            if header is not None and header not in seen:
                                fout.write(header + "\n")
                                fout.writelines(seq_lines)
                                seen.add(header)
                                count += 1
                            orig_id = line[1:].split()[0].strip()
                            header  = f">{orig_id}"  # sample name already embedded since step 5
                            seq_lines = []
                        else:
                            seq_lines.append(line)
                    # flush last record
                    if header is not None and header not in seen:
                        fout.write(header + "\n")
                        fout.writelines(seq_lines)
                        seen.add(header)
                        count += 1

            log.info(f"  {sample}: {count:,} sequences prepared")
            total_seqs += count

    log.info(f"  Total across all samples before dedup: {total_seqs:,} sequences")

    if total_seqs == 0:
        log.warning("No sequences to consolidate. Producing empty FASTA.")
        all_raw.unlink(missing_ok=True)
        consolidated.touch()
        _mark_done(done)
        return consolidated

    # ── Cross-sample MMseqs2 dereplication ────────────────────────────────────
    mmseqs_prefix = out_dir / "consolidated_mmseqs"
    tmp_dir       = out_dir / "mmseqs_tmp"
    tmp_dir.mkdir(exist_ok=True)

    _run([
        "mmseqs", "easy-linclust",
        all_raw,
        mmseqs_prefix,
        tmp_dir,
        "--threads",      threads,
        "--min-seq-id",   str(min_seq_id),
        "-c",             str(min_cov),
        "--cov-mode",     "1",
        "--cluster-mode", "0",      # set cover (greedy=2 has off-by-one bug in parallel)
    ], step="MMseqs2 linclust (cross-sample consolidation)")

    rep_seqs = Path(f"{mmseqs_prefix}_rep_seq.fasta")
    if not rep_seqs.exists():
        log.error(
            f"MMseqs2 representative FASTA not found: {rep_seqs}\n"
            "Check MMseqs2 installation and version."
        )
        sys.exit(1)

    shutil.copy(rep_seqs, consolidated)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    all_raw.unlink(missing_ok=True)

    n_out     = _count_sequences(consolidated)
    n_removed = total_seqs - n_out
    log.info(_c(GREEN + BOLD,
        f"  Cross-sample consolidation: {n_out:,} representative sequences "
        f"({n_removed:,} redundant removed from {len(sample_data)} sample(s))"
    ))

    _mark_done(done)
    return consolidated


# ══════════════════════════════════════════════════════════════════════════════
# sRNA MODE
# ══════════════════════════════════════════════════════════════════════════════

def fasta_is_empty(path: Path) -> bool:
    """Return True if ``path`` is missing, zero-byte, or has no FASTA records."""
    try:
        if not path.exists() or path.stat().st_size == 0:
            return True
        with open(path) as fh:
            for line in fh:
                if line.strip() and not line.startswith(">"):
                    return False
    except OSError:
        return True
    return True


def build_fastp_srna_cmd(
    reads: Path,
    out_fq: Path,
    report_prefix: Path,
    threads: int,
    adapter: str | None,
    min_len: int,
    max_len: int,
) -> list[str]:
    """Build the single-end fastp command for sRNA reads.

    ``adapter=None`` omits the adapter flag (fastp auto-detection is
    unreliable for sRNA libraries; the caller decides).
    """
    cmd: list[str] = [
        "fastp",
        "-i", str(reads),
        "-o", str(out_fq),
        "--json", f"{report_prefix}_fastp.json",
        "--html", f"{report_prefix}_fastp.html",
        "-w", str(min(threads, 16)),
        "--length_required", str(min_len),
        "--length_limit", str(max_len),
    ]
    if adapter is not None:
        cmd += ["--adapter_sequence", adapter]
    return cmd


def step_fastp_srna(
    reads: Path,
    out_dir: Path,
    threads: int,
    sample: str,
    adapter: str | None,
    min_len: int,
    max_len: int,
) -> Path:
    """Trim adapters / filter by length with fastp, then convert to FASTA.

    Returns ``out_dir/<sample>.clean.fa``. Checkpoint: ``.done_fastp``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done = out_dir / ".done_fastp"
    clean_fa = out_dir / f"{sample}.clean.fa"
    if _checkpoint_exists(done):
        return clean_fa

    clean_fq = out_dir / f"{sample}.clean.fq"
    _run(
        build_fastp_srna_cmd(reads, clean_fq, out_dir / sample, threads,
                             adapter, min_len, max_len),
        step="fastp (sRNA)",
    )
    _run(["seqkit", "fq2fa", clean_fq, "-o", clean_fa], step="seqkit fq2fa")
    log.info(f"  fastp (sRNA): {_count_sequences(clean_fa):,} reads retained")
    _mark_done(done)
    return clean_fa


def build_bowtie_index(genome: Path, out_dir: Path, threads: int) -> Path:
    """Build (or reuse) a bowtie v1 index; returns the index prefix."""
    out_dir.mkdir(parents=True, exist_ok=True)
    idx = out_dir / f"{genome.stem}_idx"
    done = out_dir / ".done_host_index"
    has_index = (Path(f"{idx}.1.ebwt").exists()
                 or Path(f"{idx}.1.ebwtl").exists())
    if has_index and _checkpoint_exists(done):
        log.info(_c(YELLOW, f">>  bowtie index found - skipping: {idx.name}"))
        return idx
    _run(["bowtie-build", "--threads", threads, genome, idx],
         step="bowtie-build")
    _mark_done(done)
    return idx


def step_remove_reference_srna(
    reads_fa: Path,
    index: Path,
    out_dir: Path,
    threads: int,
    sample: str,
    label: str,
) -> Path:
    """Remove reads matching a reference (host/bacteria) with bowtie v1.

    Keeps reads that fail to align (``--un``). Returns
    ``out_dir/<sample>.no<label>.fa``. Checkpoint: ``.done_<label>``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done = out_dir / f".done_{label}"
    out_fa = out_dir / f"{sample}.no{label}.fa"
    if _checkpoint_exists(done):
        return out_fa

    if fasta_is_empty(reads_fa):
        log.warning(f"  {label} removal: input is empty or missing - "
                    f"skipping bowtie")
        out_fa.touch()
        _mark_done(done)
        return out_fa

    n_before = _count_sequences(reads_fa)
    q = shlex.quote
    _run(
        f"bowtie -f -v 1 -k 1 -p {threads} --un {q(str(out_fa))} "
        f"{q(str(index))} {q(str(reads_fa))} > /dev/null",
        step=f"bowtie ({label} removal)",
        shell=True,
    )
    if not out_fa.exists():  # every read aligned: bowtie writes no --un file
        out_fa.touch()
    n_after = _count_sequences(out_fa)
    log.info(f"  {label} removal: {n_before:,} -> {n_after:,} reads")
    _mark_done(done)
    return out_fa


def step_size_select(
    reads_fa: Path,
    out_dir: Path,
    sample: str,
    general: tuple[int, int],
    sirna: tuple[int, int],
    threads: int,
) -> tuple[Path, Path]:
    """Select reads by length into a general and an siRNA FASTA.

    Returns ``(general_fa, sirna_fa)``. Checkpoint: ``.done_size``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done = out_dir / ".done_size"
    gen_fa = out_dir / f"{sample}.general.fa"
    sir_fa = out_dir / f"{sample}.sirna.fa"
    if _checkpoint_exists(done):
        return gen_fa, sir_fa

    if fasta_is_empty(reads_fa):
        log.warning("  size select: input is empty or missing - "
                    "writing empty outputs")
        gen_fa.touch()
        sir_fa.touch()
        _mark_done(done)
        return gen_fa, sir_fa

    for (lo, hi), out_fa, name in ((general, gen_fa, "general"),
                                   (sirna, sir_fa, "siRNA")):
        _run(
            ["seqkit", "seq", "-m", lo, "-M", hi, "-j", threads,
             reads_fa, "-o", out_fa],
            step=f"seqkit seq ({name} {lo}-{hi} nt)",
        )
        log.info(f"  size select {name} {lo}-{hi} nt: "
                 f"{_count_sequences(out_fa):,} reads")
    _mark_done(done)
    return gen_fa, sir_fa


SRNA_ASSEMBLERS: tuple[str, ...] = ("velvetopt", "velvet15", "spades", "spades2023")


def velvetopt_env() -> dict[str, str]:
    """Environment fixes needed to run VelvetOptimiser.pl from bioconda.

    The bioconda perl-velvetoptimiser installs ``VelvetOpt/*.pm`` under a
    ``site_perl/<version>`` directory that the env's perl does not search.
    The directory holding ``VelvetOpt/`` is prepended to ``PERL5LIB``;
    ``LC_ALL=C`` avoids locale warnings. Raises ``SystemExit`` when
    VelvetOptimiser.pl is not on PATH or its modules cannot be found.
    """
    exe = shutil.which("VelvetOptimiser.pl")
    if not exe:
        log.error(_c(RED, "VelvetOptimiser.pl not found on PATH "
                          "(activate the sRNA environment)."))
        sys.exit(1)
    prefix = Path(exe).parent.parent
    pm = next(iter(sorted((prefix / "lib" / "perl5").rglob("VelvetOpt/Assembly.pm"))),
              None)
    if pm is None:
        log.error(_c(RED, f"VelvetOpt perl modules (VelvetOpt/Assembly.pm) not "
                          f"found under {prefix / 'lib' / 'perl5'}."))
        sys.exit(1)
    perl5lib = str(pm.parent.parent)
    old = os.environ.get("PERL5LIB")
    return {"PERL5LIB": f"{perl5lib}:{old}" if old else perl5lib, "LC_ALL": "C"}


def build_assembly_cmds(workdir: Path, threads: int) -> dict[str, list[str]]:
    """Return the four sRNA assembly commands, keyed by assembler name.

    Each command runs with ``cwd`` = its own directory and refers only to the
    symlinks ``reads_general.fa`` / ``reads_sirna.fa`` there: VelvetOptimiser's
    ``-f`` string is split on ``-``, so file arguments must contain neither a
    hyphen nor a directory part. ``workdir`` is accepted for symmetry and is
    deliberately not used in any argument.

    ``velvet15`` needs two programs (velveth, then velvetg); it is a single
    ``["bash", "-c", "velveth ... && velvetg ..."]`` command.
    """
    t = str(threads)
    def spades(reads: str) -> list[str]:
        # reads are FASTA: --only-assembler skips error correction (needs FASTQ)
        return ["spades.py", "--only-assembler", "-s", reads,
                "-k", "13,15,17,19", "-t", t, "-o", "spades"]

    return {
        "velvetopt": ["VelvetOptimiser.pl", "-s", "13", "-e", "19", "-x", "2",
                      "-f", "-short -fasta reads_general.fa", "-t", t,
                      "-p", "vopt", "-d", "final"],
        "velvet15": ["bash", "-c",
                     "velveth v15 15 -short -fasta reads_general.fa && "
                     "velvetg v15 -exp_cov auto -cov_cutoff auto "
                     "-min_contig_lgth 50"],
        "spades": spades("reads_general.fa"),
        "spades2023": spades("reads_sirna.fa"),
    }


def _assembly_contigs_path(name: str, asm_dir: Path) -> Path | None:
    """Locate the contigs FASTA an assembler wrote.

    Returns None only when no contigs file exists; an existing but empty
    file (assembler ran, produced 0 contigs) is returned like any other.
    """
    if name == "velvetopt":
        cands = [asm_dir / "final" / "contigs.fa"]
    elif name == "velvet15":
        cands = [asm_dir / "v15" / "contigs.fa"]
    else:
        cands = [asm_dir / "spades" / "scaffolds.fasta",
                 asm_dir / "spades" / "contigs.fasta"]
    for c in cands:
        if c.is_file() and c.stat().st_size > 0:
            return c
    for c in cands:  # fall back to an empty file: success with 0 contigs
        if c.is_file():
            return c
    return None


_ASSEMBLER_TOOLS: dict[str, list[str]] = {
    "velvetopt": ["VelvetOptimiser.pl"],
    "velvet15": ["velveth", "velvetg"],
    "spades": ["spades.py"],
    "spades2023": ["spades.py"],
}
_ASSEMBLER_OUTDIR: dict[str, str] = {
    "velvetopt": "final", "velvet15": "v15",
    "spades": "spades", "spades2023": "spades",
}


def step_srna_assemblies(
    general: Path,
    sirna: Path,
    out_dir: Path,
    threads: int,
    sample: str,
) -> dict[str, Path]:
    """Run velvetopt, velvet15, spades and spades2023 concurrently.

    One directory per assembler under ``out_dir``; each holds absolute-path
    symlinks to the read FASTAs and the assembler's log
    (``<dir>/<assembler>.log``). Each assembler gets ``max(1, threads // 4)``
    threads. Returns ``{assembler: contigs_fasta}`` for those that succeeded.

    * empty ``general`` FASTA: warns and returns ``{}`` (caller skips the sample);
    * empty ``sirna`` FASTA: ``spades2023`` is skipped (not a failure);
    * failure = non-zero exit or no contigs file; an assembler that exits 0
      and writes an empty contigs file succeeded with 0 contigs and stays in
      the returned dict (the merge step copes with empty files);
    * some assemblers failed: warning naming the log; the successful results
      are returned but ``.done_assembly`` is NOT written, so a re-run retries
      (stale output dirs are removed first);
    * all failed: ``SystemExit`` naming every log;
    * missing assembler binaries: ``SystemExit`` before anything is launched.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done = out_dir / ".done_assembly"

    if fasta_is_empty(general):
        log.warning(f"  [{sample}] no general-size reads: assemblies skipped")
        return {}

    names = list(SRNA_ASSEMBLERS)
    if fasta_is_empty(sirna):
        log.info(f"  [{sample}] no siRNA-size reads: spades2023 skipped")
        names.remove("spades2023")

    if _checkpoint_exists(done):
        found = {n: _assembly_contigs_path(n, out_dir / n) for n in names}
        if all(found.values()):
            return found  # type: ignore[return-value]
        log.warning("  assembly checkpoint found but contigs are missing - rerunning")

    needed = sorted({t for n in names for t in _ASSEMBLER_TOOLS[n]})
    missing = [t for t in needed if not shutil.which(t)]
    if missing:
        sys.exit("Missing assembler tools on PATH: " + ", ".join(missing))

    per = max(1, threads // 4)
    cmds = build_assembly_cmds(out_dir, per)
    env = {**os.environ, **velvetopt_env()} if "velvetopt" in names else None
    log.info(_c(BOLD + BLUE, "[sRNA assemblies]") +
             f"  {', '.join(names)} ({per} threads each)")

    procs: dict[str, subprocess.Popen] = {}
    logs = {}
    try:
        for name in names:
            d = out_dir / name
            d.mkdir(exist_ok=True)
            # stale output from a failed earlier attempt: the tools refuse it
            shutil.rmtree(d / _ASSEMBLER_OUTDIR[name], ignore_errors=True)
            for link, target in (("reads_general.fa", general),
                                 ("reads_sirna.fa", sirna)):
                lp = d / link
                if lp.is_symlink() or lp.exists():
                    lp.unlink()
                lp.symlink_to(Path(target).resolve())
            logs[name] = open(d / f"{name}.log", "w")
            procs[name] = subprocess.Popen(
                cmds[name], cwd=d, env=env,
                stdout=logs[name], stderr=subprocess.STDOUT,
            )
    except OSError as exc:
        for proc in procs.values():
            proc.terminate()
        for proc in procs.values():
            proc.wait()
        for fh in logs.values():
            fh.close()
        sys.exit(f"Could not launch sRNA assembler ({exc}); "
                 "started assemblers were terminated.")

    results: dict[str, Path] = {}
    failed_logs: list[str] = []
    for name, proc in procs.items():
        rc = proc.wait()
        logs[name].close()
        contigs = _assembly_contigs_path(name, out_dir / name) if rc == 0 else None
        if contigs is None:
            logpath = out_dir / name / f"{name}.log"
            failed_logs.append(str(logpath))
            log.warning(_c(YELLOW, f"  {name} FAILED (exit {rc}"
                           f"{'' if rc else ', no contigs file written'}); "
                           f"see {logpath}"))
        else:
            results[name] = contigs
            n = _count_sequences(contigs)
            (log.info if n else log.warning)(
                f"  {name}: {n:,} contigs" + ("" if n else " (assembler ran, 0 contigs)"))
    failed = len(failed_logs)

    if not results:
        msg = (f"[{sample}] all sRNA assemblies failed - see "
               + ", ".join(failed_logs))
        log.error(_c(RED, msg))
        sys.exit(msg)
    if failed:
        log.warning(f"  {failed} assembly(ies) failed: step will rerun next time")
    else:
        _mark_done(done)
    return results


def step_srna_merge(
    contigs: dict[str, Path],
    out_dir: Path,
    threads: int,
    sample: str,
    min_len: int = 200,
    identity: float = 0.95,
    cov: float = 0.9,
) -> Path:
    """Pool sRNA assembly contigs and remove redundancy with MMseqs2.

    Headers become ``{sample}|{assembler}__{id}``; contigs shorter than
    ``min_len`` are dropped; ``mmseqs easy-cluster`` (``--cov-mode 1
    --cluster-mode 2``) keeps one representative per cluster. Returns
    ``out_dir/<sample>_contigs.fasta``, empty (with a warning, mmseqs not
    run) when nothing passes the filter. Checkpoint: ``.done_merge``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    done = out_dir / ".done_merge"
    final = out_dir / f"{sample}_contigs.fasta"
    if _checkpoint_exists(done):
        return final

    combined = out_dir / f"{sample}_pooled_raw.fa"
    with open(combined, "w") as fout:
        for assembler, fasta in contigs.items():
            if fasta_is_empty(fasta):
                log.warning(f"  no contigs from {assembler}")
                continue
            with open(fasta) as fin:
                for line in fin:
                    if line.startswith(">"):
                        seq_id = line[1:].split()[0]
                        fout.write(f">{sample}|{assembler}__{seq_id}\n")
                    else:
                        fout.write(line)

    filtered = out_dir / f"{sample}_pooled_min{min_len}.fa"
    n_kept = _filter_by_length(combined, filtered, min_len)
    combined.unlink(missing_ok=True)
    log.info(f"  sRNA contigs >= {min_len} nt: {n_kept:,}")
    if n_kept == 0:
        log.warning(f"  [{sample}] no contig >= {min_len} nt from any assembler - "
                    "writing an empty FASTA")
        final.write_text("")
        _mark_done(done)
        return final

    mm_dir = out_dir / "mm"
    shutil.rmtree(mm_dir, ignore_errors=True)
    mm_dir.mkdir()
    prefix = mm_dir / "clu"
    _run([
        "mmseqs", "easy-cluster", filtered, prefix, mm_dir / "tmp",
        "--min-seq-id", identity,
        "-c", cov,
        "--cov-mode", "1",
        "--cluster-mode", "2",
        "--threads", threads,
    ], step="MMseqs2 easy-cluster (sRNA contigs)")

    rep = Path(f"{prefix}_rep_seq.fasta")
    if not rep.exists():
        log.error(f"MMseqs2 representative sequence file not found: {rep}")
        sys.exit(1)
    shutil.copy(rep, final)
    log.info(f"  after MMseqs2: {_count_sequences(final):,} contigs "
             f"(from {n_kept:,})")
    _mark_done(done)
    return final


# ══════════════════════════════════════════════════════════════════════════════
# ARGUMENT PARSER
# ══════════════════════════════════════════════════════════════════════════════

RNA_STEPS: tuple[str, ...] = ("fastp", "host", "rnaspades", "rnaviral",
                              "megahit", "merge", "cross_sample", "viralquest")
SRNA_STEPS: tuple[str, ...] = ("fastp", "host", "bacteria", "assembly",
                               "merge", "viralquest", "report")
SKIP_STEP_CHOICES: list[str] = list(dict.fromkeys(RNA_STEPS + SRNA_STEPS))


def _build_parser() -> argparse.ArgumentParser:
    """Build and return the TAPIR command-line argument parser."""

    p = argparse.ArgumentParser(
        prog="tapir",
        description=(
            "TAPIR - Transcriptome Assembly Pipeline for Identification of RNA viruses\n"
            "End-to-end viral discovery from metatranscriptomics (--mode rna, "
            "paired-end reads) or small-RNA (--mode srna, single-end reads) data."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
━━━ Minimal run ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  tapir -i /data/reads -o /results \\
        --host-genome /refs/host.fa \\
        -t 32 --ram 128 --email me@uni.edu

━━━ Full run with local databases and LLM scoring ━━━━━━━━━━━━━
  tapir -i /data/reads -o /results \\
        --host-genome /refs/host.fa \\
        -t 64 --ram 256 \\
        --vq-db-dir  /dbs/viralquest \\
        --nr-dmnd    /dbs/nr.dmnd \\
        --blastn-local /dbs/nt/nt \\
        --llm-type google --llm-model gemini-2.0-flash --llm-tokens low \\
        --llm-api-key $GEMINI_KEY

━━━ Small-RNA run (--mode srna) ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  tapir --mode srna -i /data/srna -o /results \\
        --srna-suffix .fastq.gz --adapter TGGAATTCTCGGGTGCCAAGG \\
        --host-genome /refs/host.fa \\
        -t 32 --ram 128 --email you@example.org

━━━ Resume an interrupted run ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  Re-run the same command - checkpoints are automatic.

━━━ Skip specific steps ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  tapir ... --skip-steps fastp host
        """,
    )

    p.add_argument("--version", action="version", version=f"TAPIR {__version__}")

    # Input / output
    io = p.add_argument_group("Input / Output")
    io.add_argument("-i", "--input-dir",  required=True,  type=Path,
                    help="Directory with the FASTQ files: paired files "
                         "(--r1-suffix / --r2-suffix) in rna mode; single-end "
                         "files ending in --srna-suffix in srna mode")
    io.add_argument("-o", "--output-dir", required=True,  type=Path,
                    help="Output directory (created if absent)")
    io.add_argument("--r1-suffix", default="_R1.fastq.gz", metavar="SUFFIX",
                    help="R1 filename suffix  [%(default)s]")
    io.add_argument("--r2-suffix", default="_R2.fastq.gz", metavar="SUFFIX",
                    help="R2 filename suffix  [%(default)s]")

    # Host removal
    hr = p.add_argument_group("Host removal")
    hr.add_argument("--host-genome", type=Path, metavar="FASTA",
                    help="Host reference genome FASTA; indexed with bowtie2 in "
                         "rna mode and with bowtie (v1) in srna mode")
    hr.add_argument("--skip-host-removal", action="store_true",
                    help="Bypass host decontamination (reads assumed clean)")

    # Resources
    res = p.add_argument_group("Computational resources")
    res.add_argument("-t", "--threads", type=int, default=8, metavar="N",
                     help="CPU threads  [%(default)s]")
    res.add_argument("--ram", type=int, default=64, metavar="GB",
                     help="Maximum RAM in GB  [%(default)s]")

    # Assembly parameters
    asm = p.add_argument_group("Assembly")
    asm.add_argument("--mink", type=int, default=21, metavar="K",
                     help="Minimum k-mer size for assembly  [%(default)s]")
    asm.add_argument("--maxk", type=int, default=141, metavar="K",
                     help="Maximum k-mer size for assembly [%(default)s]")
    asm.add_argument("--min-contig-len", type=int, default=500, metavar="BP",
                     help="Minimum contig length after assembly  [%(default)s]")

    # ViralQuest 3
    vq = p.add_argument_group("ViralQuest 3 / Databases")
    vq.add_argument("--viralquest-bin", default="viralquest", metavar="PATH",
                    help="ViralQuest executable; version 3 or newer. In srna "
                         "mode the report executable must be named "
                         "<PATH>-report and sit next to it (a wrapper "
                         "'viralquest3' needs 'viralquest3-report')  "
                         "[%(default)s]")
    vq.add_argument("--vq-db-dir", type=Path, metavar="DIR",
                    help="Directory with the five ViralQuest database files "
                         "(default: ViralQuest's own data/ folder)")
    vq.add_argument("--nr-dmnd", type=Path, metavar="PATH",
                    help="DIAMOND-formatted NCBI nr database (.dmnd)")
    vq.add_argument("--nr-block-size", type=float, metavar="N",
                    help="DIAMOND --block-size for the nr search (GB of RAM per pass)")
    vq.add_argument("--nr-index-chunks", type=int, metavar="N",
                    help="DIAMOND --index-chunks for the nr search")
    vq.add_argument("--nr-tmpdir", type=Path, metavar="DIR",
                    help="Temporary directory for the DIAMOND nr search")
    vq.add_argument("--blastn-local", type=Path, metavar="PATH",
                    help="Local BLASTn database (takes precedence over --email)")
    vq.add_argument("--email", metavar="ADDRESS",
                    help="Contact address for NCBI online BLASTn (optional; with "
                         "neither --blastn-local nor --email, ViralQuest runs "
                         "without BLASTn)")
    vq.add_argument("--blastn-db", metavar="DB", default="nt",
                    help="NCBI nucleotide database for online BLASTn  [%(default)s]")
    vq.add_argument("--blastn-batch", type=int, metavar="N",
                    help="Sequences per online BLASTn search")
    vq.add_argument("--blastn-timeout", type=float, metavar="MIN",
                    help="Minutes one online BLASTn search may take before resubmission")
    vq.add_argument("--blastn-retries", type=int, metavar="N",
                    help="Resubmissions of a timed-out online BLASTn search")
    vq.add_argument("--no-eve-screen", action="store_true",
                    help="Do not pass --host-genome to ViralQuest for EVE screening")
    vq.add_argument("--no-synteny", action="store_true",
                    help="Skip the ViralQuest synteny module")
    vq.add_argument("--skip-seq-quality", action="store_true",
                    help="Skip the ViralQuest sequence-quality module")
    vq.add_argument("--kmer", type=int, metavar="K",
                    help="k-mer size for the ViralQuest repetitiveness score")
    vq.add_argument("--min-identity", type=float, metavar="PCT",
                    help="ViralQuest intra-cluster BLASTn identity, in percent "
                         "(ViralQuest default 90.0); not a detection filter")
    vq.add_argument("--min-coverage", type=float, metavar="PCT",
                    help="ViralQuest intra-cluster BLASTn coverage, in percent "
                         "(ViralQuest default 50.0); not a detection filter")
    vq.add_argument("--force-viral", action="store_true",
                    help="Pass --force to ViralQuest: export all sequences, "
                         "ignoring its viral confirmation filters")

    # LLM annotation
    llm = p.add_argument_group("LLM-assisted scoring (ViralQuest)")
    llm.add_argument("--llm-type",
                     choices=["ollama", "openai", "anthropic", "google"],
                     metavar="TYPE",
                     help="LLM provider: ollama | openai | anthropic | google")
    llm.add_argument("--llm-model", metavar="MODEL",
                     help="Model name (e.g. 'gemini-2.0-flash', 'qwen3:8b')")
    llm.add_argument("--llm-tokens", choices=["high", "low"],
                     help="Token usage: high (all hits) or low (best hits only)")
    llm.add_argument("--llm-api-key", metavar="KEY",
                     help="API key for cloud LLMs (openai / anthropic / google)")

    # Pipeline control
    ctrl = p.add_argument_group("Pipeline control")
    ctrl.add_argument(
        "--skip-steps",
        nargs="*",
        choices=SKIP_STEP_CHOICES,
        default=[],
        metavar="STEP",
        help="Space-separated list of steps to skip. "
             "rna mode: " + " ".join(RNA_STEPS) + ". "
             "srna mode: " + " ".join(SRNA_STEPS),
    )
    ctrl.add_argument(
        "--mode", choices=["rna", "srna"], default="rna",
        help="rna: paired-end long RNA-seq; srna: single-end small-RNA-seq  "
             "[%(default)s]",
    )

    # sRNA mode
    sr = p.add_argument_group("sRNA mode (--mode srna)")
    sr.add_argument("--adapter", metavar="SEQ",
                    help="3' adapter sequence (required in srna mode unless "
                         "--no-adapter-trim)")
    sr.add_argument("--no-adapter-trim", action="store_true",
                    help="Reads already have the adapter removed; do not trim")
    sr.add_argument("--srna-suffix", default=".fastq.gz", metavar="SUFFIX",
                    help="Single-end FASTQ filename suffix  [%(default)s]")
    sr.add_argument("--srna-min", type=int, default=15, metavar="NT",
                    help="Minimum read length kept by fastp  [%(default)s]")
    sr.add_argument("--srna-max", type=int, default=35, metavar="NT",
                    help="Maximum read length kept by fastp / general assembly "
                         "reads  [%(default)s]")
    sr.add_argument("--si-min", type=int, default=20, metavar="NT",
                    help="Minimum siRNA read length  [%(default)s]")
    sr.add_argument("--si-max", type=int, default=23, metavar="NT",
                    help="Maximum siRNA read length  [%(default)s]")
    sr.add_argument("--bacteria-index", metavar="PREFIX",
                    help="Existing bowtie (v1) index prefix of bacterial "
                         "genomes to remove reads against (optional)")
    sr.add_argument("--srna-min-contig", type=int, default=200, metavar="BP",
                    help="Minimum contig length kept after sRNA assembly  "
                         "[%(default)s]")
    sr.add_argument("--srna-merge-id", type=float, default=0.95, metavar="FLOAT",
                    help="MMseqs2 identity for merging sRNA assemblies  "
                         "[%(default)s]")
    sr.add_argument("--srna-merge-cov", type=float, default=0.9, metavar="FLOAT",
                    help="MMseqs2 coverage for merging sRNA assemblies  "
                         "[%(default)s]")

    # Cross-sample consolidation parameters
    cs = p.add_argument_group("Cross-sample consolidation (step 6)")
    cs.add_argument(
        "--cross-sample-id", type=float, default=0.95, metavar="FLOAT",
        help="Min nucleotide identity for cross-sample MMseqs2 dereplication  [%(default)s]",
    )
    cs.add_argument(
        "--cross-sample-cov", type=float, default=0.95, metavar="FLOAT",
        help="Min coverage of the shorter sequence for cross-sample clustering  [%(default)s]",
    )

    return p


# ─── Step 8: Collect key results ────────────────────────────────────────────

def step_collect_results(
    sample: str,
    sample_out_dir: Path,
    global_results_dir: Path,
) -> Path:
    """
    Copy per-sample QC reports into the shared results directory.

    ViralQuest now runs once on the consolidated multi-sample FASTA (step 7),
    so only the fastp HTML report is collected here.  ViralQuest outputs are
    collected separately after the global ViralQuest step.

    Parameters
    ----------
    sample : str
        Sample identifier.
    sample_out_dir : Path
        Root output directory for this sample.
    global_results_dir : Path
        Flat destination directory shared across all samples.

    Returns
    -------
    Path
        Path to ``global_results_dir`` where files were written.
    """
    fastp_dir = global_results_dir / "fastp_reports"
    fastp_dir.mkdir(parents=True, exist_ok=True)

    targets: list[tuple[Path, Path]] = [
        (sample_out_dir / "01_fastp" / f"{sample}_fastp.html",
         fastp_dir / f"{sample}_fastp.html"),
    ]

    copied, missing_count = 0, 0
    for file_src, dst in targets:
        if file_src.exists():
            shutil.copy2(file_src, dst)
            log.debug(f"  Collected: {file_src.name} -> {dst}")
            copied += 1
        else:
            log.warning(f"  Result file not found, skipping: {file_src}")
            missing_count += 1

    log.info(
        _c(GREEN, f"  [OK]  QC results collected for {sample}: "
                  f"{copied} file(s) -> {fastp_dir}")
    )
    return global_results_dir


def collect_viralquest_outputs(
    vq_dir: Path,
    contigs_stem: str,
    name: str,
    dest: Path,
) -> int:
    """Copy ViralQuest 3 outputs into ``dest`` under a chosen name.

    Copies ``fastas/<stem>_viral_contigs.fasta`` as ``<name>_viral_contigs.fasta``
    and ``<stem>_viralquest.{html,json,xlsx,sqlite}`` as ``<name>_viralquest.<ext>``.
    Returns the number of files copied; missing files are logged as warnings.
    """
    dest.mkdir(parents=True, exist_ok=True)
    targets: list[tuple[Path, str]] = [
        (vq_dir / "fastas" / f"{contigs_stem}_viral_contigs.fasta",
         f"{name}_viral_contigs.fasta"),
    ] + [
        (vq_dir / f"{contigs_stem}_viralquest.{ext}", f"{name}_viralquest.{ext}")
        for ext in ("html", "json", "xlsx", "sqlite")
    ]

    copied, missing = 0, 0
    for src, dst_name in targets:
        if src.exists():
            shutil.copy2(src, dest / dst_name)
            log.debug(f"  Collected: {src.name} -> {dest / dst_name}")
            copied += 1
        else:
            log.warning(f"  ViralQuest result not found, skipping: {src}")
            missing += 1

    log.info(_c(GREEN, f"  [OK]  ViralQuest results collected: {copied} file(s) -> {dest}"))
    if missing:
        log.warning(
            f"  {missing} ViralQuest output file(s) missing. "
            "Check the ViralQuest step (step 7) log for errors."
        )
    return copied


# ══════════════════════════════════════════════════════════════════════════════
# MAIN ENTRY POINT
# ══════════════════════════════════════════════════════════════════════════════

def _init_run(args: argparse.Namespace) -> tuple[Path, Path]:
    """Create output directories, start logging; return (log_path, final_results)."""
    args.output_dir.mkdir(parents=True, exist_ok=True)
    log_path = args.output_dir / "tapir.log"
    global log
    log = _setup_logging(log_path)

    final_results_dir = args.output_dir / "final_results"
    final_results_dir.mkdir(parents=True, exist_ok=True)

    log.info(f"TAPIR v{__version__} - pipeline started ({args.mode} mode)")
    log.info(f"  Output directory : {args.output_dir}")
    log.info(f"  Final results    : {final_results_dir}")
    log.info(f"  Threads          : {args.threads}")
    log.info(f"  RAM              : {args.ram} GB")
    log.info(f"  Log file         : {log_path}")
    return log_path, final_results_dir


def validate_args(args: argparse.Namespace) -> None:
    """Check cross-argument rules; exit with a parser error on violations."""
    parser = _build_parser()
    if args.mode == "srna":
        if not args.adapter and not args.no_adapter_trim:
            parser.error("--mode srna needs --adapter SEQ (3' adapter) or "
                         "--no-adapter-trim if the reads are already trimmed")
        if args.adapter and args.no_adapter_trim:
            parser.error("--adapter and --no-adapter-trim are mutually exclusive")
        valid = SRNA_STEPS
    else:
        if args.adapter or args.no_adapter_trim:
            parser.error("--adapter / --no-adapter-trim only apply to --mode srna")
        valid = RNA_STEPS
    bad = [s for s in args.skip_steps if s not in valid]
    if bad:
        parser.error(f"--skip-steps {' '.join(bad)} not valid in {args.mode} "
                     f"mode (valid: {' '.join(valid)})")
    if (not args.host_genome and not args.skip_host_removal
            and "host" not in args.skip_steps):
        parser.error("--host-genome is required unless --skip-host-removal "
                     "is set")
    llm = {"--llm-type": args.llm_type, "--llm-model": args.llm_model,
           "--llm-tokens": args.llm_tokens}
    if any(llm.values()) and not all(llm.values()):
        missing = [f for f, v in llm.items() if not v]
        parser.error("LLM scoring needs --llm-type, --llm-model and "
                     f"--llm-tokens together (missing: {', '.join(missing)})")


def find_srna_reads(input_dir: Path, suffix: str) -> list[tuple[str, Path]]:
    """Return sorted ``(sample, path)`` for single-end files ending in ``suffix``."""
    found = sorted(
        (f.name[: -len(suffix)], f)
        for f in Path(input_dir).iterdir()
        if f.is_file() and f.name.endswith(suffix) and len(f.name) > len(suffix)
    )
    if not found:
        sys.exit(f"No files ending in '{suffix}' found in {input_dir}")
    return found


def viralquest_report_bin(vq_bin: str) -> str:
    """Derive the ``viralquest-report`` executable from the ViralQuest one.

    ``<dir>/viralquest`` becomes ``<dir>/viralquest-report``; a bare name
    stays bare.  The report executable must therefore be named
    ``<viralquest-bin>-report`` and sit next to the ViralQuest one.
    """
    return vq_bin + "-report"


def step_viralquest_report(
    results_dir: Path,
    out_dir: Path,
    name: str,
    opts: VQOptions,
    threads: int,
) -> None:
    """Consolidate per-sample ViralQuest results with ``viralquest-report``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        viralquest_report_bin(opts.bin),
        "-in", str(results_dir.resolve()),
        "-out", str(out_dir.resolve()),
        "-n", name,
        "-cpu", str(threads),
    ]
    if opts.email:
        cmd += ["--email", opts.email]
    _run(cmd, step="viralquest-report")


def run_rna(args: argparse.Namespace) -> None:
    """
    Orchestrate the full TAPIR pipeline for all sample pairs in the input
    directory.

    Per-sample steps (1–5):
      1. Quality control           (fastp)
      2. Host removal              (Bowtie2)
      3. rnaSPAdes assembly
      4. MEGAHIT assembly
      5. Cross-assembly dedup      (MMseqs2)

    Global steps (after all samples):
      6. Cross-sample consolidation (MMseqs2, header renaming)
      7. Viral annotation           (ViralQuest — one run on consolidated FASTA)

    Each step writes a ``.done_*`` sentinel file; re-running the same command
    resumes from the last completed step automatically.
    """
    log_path, final_results_dir = _init_run(args)

    # ── Tool availability check ───────────────────────────────────────────────
    run_vq = "viralquest" not in args.skip_steps
    _check_tools(required_tools("rna", run_vq, args.viralquest_bin))
    vq_opts = VQOptions.from_args(args)
    vq_version = get_viralquest_version(args.viralquest_bin) if run_vq else (0, 0, 0)

    # ── Build host index once (shared across all samples) ────────────────────
    host_idx: Path | None = None
    if not args.skip_host_removal and "host" not in args.skip_steps:
        if not args.host_genome:
            log.error("--host-genome is required unless --skip-host-removal is set.")
            sys.exit(1)
        host_idx = build_host_index(
            host_genome=args.host_genome,
            out_dir=args.output_dir / "host_index",
            threads=args.threads,
        )

    # ── Discover sample pairs ─────────────────────────────────────────────────
    pairs = _find_read_pairs(args.input_dir, args.r1_suffix, args.r2_suffix)
    log.info(f"  Samples detected : {len(pairs)}")

    # ── Per-sample loop (steps 1–5) ───────────────────────────────────────────
    # sample_data collects (sample, merged_fa) for cross-sample step.
    sample_data: list[tuple[str, Path]] = []

    for r1_raw, r2_raw in pairs:
        sample = r1_raw.name.replace(args.r1_suffix, "").rstrip("_")
        s_out  = args.output_dir / sample

        log.info("")
        log.info(_c(BOLD + MAGENTA, f"{'━'*58}"))
        log.info(_c(BOLD + MAGENTA, f"  Sample: {sample}"))
        log.info(_c(BOLD + MAGENTA, f"{'━'*58}"))

        # Step 1 - fastp
        if "fastp" not in args.skip_steps:
            r1_qc, r2_qc = step_fastp(
                r1_raw, r2_raw,
                out_dir=s_out / "01_fastp",
                threads=args.threads,
                sample=sample,
            )
        else:
            r1_qc, r2_qc = r1_raw, r2_raw
            log.info(">>  fastp skipped by user (--skip-steps fastp)")

        # Step 2 - Host removal
        if not args.skip_host_removal and "host" not in args.skip_steps:
            r1_nh, r2_nh = step_host_removal(
                r1_qc, r2_qc,
                host_idx=host_idx,
                out_dir=s_out / "02_host_removal",
                threads=args.threads,
                sample=sample,
            )
            if _fastq_is_empty(r1_nh):
                log.warning(
                    f"  [SKIP]  {sample}: 0 non-host reads after host removal "
                    "(100% host?). Skipping assembly steps."
                )
                continue
        else:
            r1_nh, r2_nh = r1_qc, r2_qc
            log.info(">>  Host removal skipped")

        # Step 3a - rnaSPAdes
        if "rnaspades" not in args.skip_steps:
            rnaspades_fa = step_rnaspades(
                r1_nh, r2_nh,
                out_dir=s_out / "03a_rnaspades",
                threads=args.threads,
                ram_gb=args.ram,
                sample=sample,
            )
        else:
            rnaspades_fa = s_out / "03a_rnaspades" / "transcripts.fasta"
            log.info(">>  rnaSPAdes skipped")

        # Step 3b - SPAdes rnaviral
        if "rnaviral" not in args.skip_steps:
            rnaviral_fa = step_rnaviral(
                r1_nh, r2_nh,
                out_dir=s_out / "03b_rnaviral",
                threads=args.threads,
                ram_gb=args.ram,
                sample=sample,
            )
        else:
            rnaviral_fa = s_out / "03b_rnaviral" / "contigs.fasta"
            log.info(">>  SPAdes rnaviral skipped")

        # Step 4 - MEGAHIT
        if "megahit" not in args.skip_steps:
            megahit_fa = step_megahit(
                r1_nh, r2_nh,
                out_dir=s_out / "04_megahit",
                threads=args.threads,
                ram_gb=args.ram,
                sample=sample,
                min_contig_len=args.min_contig_len,
                mink=args.mink,
                maxk=args.maxk,
            )
        else:
            megahit_fa = s_out / "04_megahit" / "final.contigs.fa"
            log.info(">>  MEGAHIT skipped")

        # Step 5 - Cross-assembly dereplication
        if "merge" not in args.skip_steps:
            merged_fa = step_merge_assemblies(
                contigs_list=[rnaspades_fa, rnaviral_fa, megahit_fa],
                out_dir=s_out / "05_merge",
                threads=args.threads,
                sample=sample,
                min_length=args.min_contig_len,
            )
        else:
            merged_fa = s_out / "05_merge" / f"{sample}_merged_nr.fa"
            log.info(">>  Assembly merge skipped")

        if not merged_fa.exists() or merged_fa.stat().st_size == 0:
            log.warning(
                f"  [SKIP]  {sample}: merged assembly is empty. "
                "Skipping this sample."
            )
            continue

        # Collect per-sample QC report into final_results/
        step_collect_results(
            sample=sample,
            sample_out_dir=s_out,
            global_results_dir=final_results_dir,
        )

        # ── Per-sample summary ────────────────────────────────────────────────
        log.info("")
        log.info(_c(GREEN + BOLD, f"  [OK]  {sample} - per-sample steps complete"))
        log.info(f"    Merged assembly : {merged_fa}")

        sample_data.append((sample, merged_fa))

    # ── Step 6: Cross-sample consolidation ───────────────────────────────────
    log.info("")
    log.info(_c(BOLD + CYAN, f"{'━'*58}"))
    log.info(_c(BOLD + CYAN, "  Step 6: Cross-sample consolidation"))
    log.info(_c(BOLD + CYAN, f"{'━'*58}"))

    if not sample_data:
        log.warning("No samples produced usable assemblies. Skipping steps 6–7.")
    else:
        if "cross_sample" not in args.skip_steps:
            consolidated_fa = step_cross_sample_consolidation(
                sample_data=sample_data,
                out_dir=args.output_dir / "09_cross_sample",
                threads=args.threads,
                min_seq_id=args.cross_sample_id,
                min_cov=args.cross_sample_cov,
            )
        else:
            consolidated_fa = args.output_dir / "09_cross_sample" / "all_samples_consolidated.fasta"
            log.info(">>  Cross-sample consolidation skipped by user (--skip-steps cross_sample)")

        # ── Step 7: ViralQuest (global) ─────────────────────────────────────
        log.info("")
        log.info(_c(BOLD + CYAN, f"{'━'*58}"))
        log.info(_c(BOLD + CYAN, "  Step 7: ViralQuest (global)"))
        log.info(_c(BOLD + CYAN, f"{'━'*58}"))

        vq_sample = "all_samples"
        vq_out_dir = args.output_dir / "10_viralquest"

        if "viralquest" not in args.skip_steps:
            if not consolidated_fa.exists() or consolidated_fa.stat().st_size == 0:
                log.warning(
                    "Consolidated FASTA is empty or missing — skipping ViralQuest."
                )
            else:
                viral_fa = step_viralquest(
                    contigs=consolidated_fa,
                    out_dir=vq_out_dir,
                    threads=args.threads,
                    opts=vq_opts,
                    version=vq_version,
                )
                collect_viralquest_outputs(
                    vq_dir=vq_out_dir,
                    contigs_stem=consolidated_fa.stem,
                    name=vq_sample,
                    dest=final_results_dir,
                )
                log.info(f"    Consolidated FASTA : {consolidated_fa}")
                if viral_fa.exists():
                    log.info(
                        f"    Viral sequences    : {viral_fa} "
                        f"({_count_sequences(viral_fa):,} sequences)"
                    )
        else:
            log.info(">>  ViralQuest skipped by user (--skip-steps viralquest)")

    # ── Pipeline summary ──────────────────────────────────────────────────────
    log.info("")
    log.info(_c(BOLD + CYAN, "═" * 58))
    log.info(_c(BOLD + CYAN, f"  TAPIR v{__version__} - pipeline finished"))
    log.info(_c(BOLD + CYAN, f"  {len(pairs)} sample(s) processed"))
    log.info(_c(BOLD + CYAN, "═" * 58))
    log.info(f"  Full log      : {log_path}")
    log.info(f"  Final results : {final_results_dir}")


def _srna_has_data(fa: Path, sample: str, what: str) -> bool:
    """Return False (with a skip warning) when ``fa`` has no records."""
    if fasta_is_empty(fa):
        log.warning(f"  [SKIP]  {sample}: nothing left after {what}. "
                    "Skipping this sample.")
        return False
    return True


def _report_name(output_dir: Path) -> str:
    """Dataset name for ``viralquest-report -n`` (1-64 chars, alnum first)."""
    name = re.sub(r"[^A-Za-z0-9._-]", "_", output_dir.resolve().name)
    return name.lstrip("._-")[:64] or "tapir"


def run_srna(args: argparse.Namespace) -> None:
    """Run the small-RNA pipeline on every single-end FASTQ in the input dir.

    Per sample: fastp -> host removal -> bacteria removal -> size selection ->
    four assemblies -> MMseqs2 merge -> ViralQuest.  A sample that runs out of
    reads or contigs is skipped with a warning.  With two or more ViralQuest
    results, ``viralquest-report`` builds a consolidated report.

    Error isolation: tool, version, index and argument errors before the
    sample loop abort immediately.  Inside the loop, an exception or
    ``SystemExit`` from any step (assemblers all failing, a bowtie or
    ViralQuest call exiting non-zero) is logged with the sample name and the
    loop continues.  After the report step the skipped and failed samples are
    summarised, and the run exits with status 1 if any sample failed.
    """
    log_path, final_results_dir = _init_run(args)

    run_vq = "viralquest" not in args.skip_steps
    vq_opts = VQOptions.from_args(args)
    need_report = run_vq and "report" not in args.skip_steps
    _check_tools(required_tools(
        "srna", run_vq, vq_opts.bin,
        viralquest_report_bin(vq_opts.bin) if need_report else None))
    vq_version = get_viralquest_version(vq_opts.bin) if run_vq else (0, 0, 0)

    use_host = not args.skip_host_removal and "host" not in args.skip_steps
    host_idx: Path | None = None
    if use_host:
        host_idx = build_bowtie_index(
            args.host_genome, args.output_dir / "host_index", args.threads)
    use_bact = bool(args.bacteria_index) and "bacteria" not in args.skip_steps
    adapter = None if args.no_adapter_trim else args.adapter

    samples = find_srna_reads(args.input_dir, args.srna_suffix)
    log.info(f"  Samples detected : {len(samples)}")
    vq_root = final_results_dir / "viralquest"

    current_step = ["start"]

    def process(sample: str, reads: Path) -> bool:
        """Run one sample; True if it reached the end, False if skipped."""
        current_step[0] = "fastp"
        s_out = args.output_dir / sample
        log.info("")
        log.info(_c(BOLD + MAGENTA, f"{'━'*58}"))
        log.info(_c(BOLD + MAGENTA, f"  Sample: {sample}"))
        log.info(_c(BOLD + MAGENTA, f"{'━'*58}"))

        if "fastp" not in args.skip_steps:
            cur = step_fastp_srna(
                reads, s_out / "s01_fastp", args.threads, sample,
                adapter, args.srna_min, args.srna_max)
        else:
            cur = s_out / "s01_fastp" / f"{sample}.clean.fa"
            log.info(">>  fastp skipped by user")
        if not _srna_has_data(cur, sample, "fastp"):
            return False

        if use_host:
            current_step[0] = "host removal"
            cur = step_remove_reference_srna(
                cur, host_idx, s_out / "s02_host", args.threads, sample, "host")
            if not _srna_has_data(cur, sample, "host removal"):
                return False
        else:
            log.info(">>  Host removal skipped")
        if use_bact:
            current_step[0] = "bacteria removal"
            cur = step_remove_reference_srna(
                cur, Path(args.bacteria_index), s_out / "s02b_bacteria",
                args.threads, sample, "bacteria")
            if not _srna_has_data(cur, sample, "bacteria removal"):
                return False

        current_step[0] = "size selection"
        general, sirna = step_size_select(
            cur, s_out / "s03_size", sample,
            (args.srna_min, args.srna_max), (args.si_min, args.si_max),
            args.threads)
        if not _srna_has_data(general, sample, "size selection"):
            return False

        current_step[0] = "assembly"
        asm_dir = s_out / "s04_assembly"
        if "assembly" not in args.skip_steps:
            contigs = step_srna_assemblies(
                general, sirna, asm_dir, args.threads, sample)
        else:
            log.info(">>  Assembly skipped by user")
            contigs = {n: c for n in SRNA_ASSEMBLERS
                       if (c := _assembly_contigs_path(n, asm_dir / n))}
        if not contigs:
            log.warning(f"  [SKIP]  {sample}: no assemblies available. "
                        "Skipping this sample.")
            return False

        current_step[0] = "merge"
        merge_dir = s_out / "s05_merge"
        if "merge" not in args.skip_steps:
            merged = step_srna_merge(
                contigs, merge_dir, args.threads, sample,
                args.srna_min_contig, args.srna_merge_id, args.srna_merge_cov)
        else:
            merged = merge_dir / f"{sample}_contigs.fasta"
            log.info(">>  Merge skipped by user")
        if not _srna_has_data(merged, sample, "assembly merge"):
            return False

        if run_vq:
            current_step[0] = "viralquest"
            step_viralquest(
                merged, vq_root / sample, args.threads, vq_opts, vq_version)
        else:
            log.info(">>  ViralQuest skipped by user")
        log.info(_c(GREEN + BOLD, f"  [OK]  {sample} - per-sample steps complete"))
        return True

    skipped: list[str] = []
    failed: list[str] = []
    succeeded: list[str] = []
    for sample, reads in samples:
        try:
            if process(sample, reads):
                succeeded.append(sample)
            else:
                skipped.append(sample)
        except (SystemExit, Exception) as exc:  # one bad library must not stop the batch
            if isinstance(exc, SystemExit) and not isinstance(exc.code, str):
                msg = f"exit code {exc.code}"
            else:
                msg = str(exc) or type(exc).__name__
            log.error(_c(RED, f"  [FAILED]  {sample} FAILED at "
                              f"{current_step[0]}: {msg}"))
            failed.append(sample)

    # Summary first, so it is never lost if the report step exits
    if skipped:
        log.warning(f"  Skipped (no data left): {', '.join(skipped)}")
    if failed:
        log.error(_c(RED, f"  Failed samples: {', '.join(failed)}"))

    # Consolidated report over the samples that succeeded in this run (those
    # with a ViralQuest JSON, including ones resumed from a checkpoint).  They
    # are symlinked into a staging dir so failed or stale directories in
    # ``vq_root`` are never ingested and nothing in ``vq_root`` is deleted.
    good = [s for s in succeeded
            if (vq_root / s).is_dir() and any((vq_root / s).glob("*_viralquest.json"))]
    if "report" in args.skip_steps:
        log.info(">>  viralquest-report skipped by user")
    elif len(good) >= 2:
        stage = final_results_dir / "viralquest_report_input"
        stage.mkdir(parents=True, exist_ok=True)
        for old in stage.iterdir():
            if old.is_symlink():
                old.unlink()
        if any(stage.iterdir()):  # real files: never delete, move the dir aside
            bak = stage.with_name(stage.name + ".bak")
            n = 1
            while bak.exists() or bak.is_symlink():
                n += 1
                bak = stage.with_name(f"{stage.name}.bak{n}")
            stage.rename(bak)
            log.warning(f"  {stage.name} held non-symlink entries; moved to {bak}")
            stage.mkdir()
        for s in good:
            (stage / s).symlink_to((vq_root / s).resolve())
        step_viralquest_report(
            stage, final_results_dir / "viralquest_report",
            _report_name(args.output_dir), vq_opts, args.threads)
    else:
        log.info(f"  {len(good)} successful ViralQuest result(s): the "
                 "consolidated report needs at least 2")

    log.info("")
    log.info(_c(BOLD + CYAN, "═" * 58))
    log.info(_c(BOLD + CYAN, f"  TAPIR v{__version__} - sRNA pipeline finished"))
    log.info(_c(BOLD + CYAN, "═" * 58))
    log.info(f"  Full log      : {log_path}")
    log.info(f"  Final results : {final_results_dir}")
    if failed:
        sys.exit(1)


def main() -> None:
    """Parse arguments, validate them and dispatch on ``--mode``."""
    _banner()
    args = _build_parser().parse_args()
    validate_args(args)
    (run_srna if args.mode == "srna" else run_rna)(args)


if __name__ == "__main__":
    main()