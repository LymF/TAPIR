"""Tests for the whole-branch review fixes (final fix wave)."""
import logging
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402
from tapir import VQOptions, build_viralquest_cmd  # noqa: E402


def parse(*extra, mode="rna"):
    base = ["-i", "in", "-o", "out", "--host-genome", "h.fa", "--mode", mode]
    if mode == "srna":
        base += ["--no-adapter-trim"]
    return tapir._build_parser().parse_args([*base, *extra])


def help_of(flag):
    return next(a for a in tapir._build_parser()._actions
                if flag in a.option_strings).help


# 1. LLM options all-or-nothing ------------------------------------------------

@pytest.mark.parametrize("extra,missing", [
    (["--llm-type", "ollama", "--llm-model", "qwen3:8b"], "--llm-tokens"),
    (["--llm-type", "ollama"], "--llm-model"),
    (["--llm-model", "m", "--llm-tokens", "low"], "--llm-type"),
    (["--llm-tokens", "low"], "--llm-type"),
])
def test_partial_llm_options_error(extra, missing, capsys):
    with pytest.raises(SystemExit) as exc:
        tapir.validate_args(parse(*extra))
    assert exc.value.code == 2
    assert missing in capsys.readouterr().err


def test_complete_or_absent_llm_options_ok():
    tapir.validate_args(parse())
    tapir.validate_args(parse("--llm-type", "ollama", "--llm-model", "q",
                              "--llm-tokens", "low"))


def test_llm_without_nr_warns(monkeypatch, tmp_path, caplog):
    monkeypatch.setattr(tapir, "_run", lambda *a, **k: None)
    opts = VQOptions(llm_type="ollama", llm_model="q", llm_tokens="low")
    with caplog.at_level(logging.WARNING, logger=tapir.log.name):
        tapir.step_viralquest(tmp_path / "c.fa", tmp_path / "o", 2, opts, (3, 1, 0))
    assert any("--nr-dmnd" in r.getMessage() and "LLM" in r.getMessage()
               for r in caplog.records)


def test_llm_with_nr_does_not_warn(monkeypatch, tmp_path, caplog):
    monkeypatch.setattr(tapir, "_run", lambda *a, **k: None)
    opts = VQOptions(llm_type="ollama", llm_model="q", llm_tokens="low",
                     nr_dmnd=Path("/d/nr.dmnd"))
    with caplog.at_level(logging.WARNING, logger=tapir.log.name):
        tapir.step_viralquest(tmp_path / "c.fa", tmp_path / "o", 2, opts, (3, 1, 0))
    assert not any("LLM" in r.getMessage() for r in caplog.records)


# 2. relative --viralquest-bin ---------------------------------------------------

def test_relative_viralquest_bin_made_absolute(tmp_path, monkeypatch):
    stub = tmp_path / "bin" / "vq"
    stub.parent.mkdir()
    stub.write_text("#!/bin/sh\n")
    stub.chmod(0o755)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PATH", "/nonexistent")
    args = parse("--viralquest-bin", "bin/vq")
    opts = VQOptions.from_args(args)
    assert os.path.isabs(opts.bin)
    assert Path(opts.bin) == stub.resolve() or Path(opts.bin) == stub
    cmd = build_viralquest_cmd(opts, Path("in.fa"), Path("out"), 2, (3, 1, 0))
    assert os.path.isabs(cmd[0])
    assert tapir.viralquest_report_bin(opts.bin).endswith("vq-report")


def test_bare_viralquest_bin_found_on_path_is_absolute(tmp_path, monkeypatch):
    stub = tmp_path / "viralquest"
    stub.write_text("#!/bin/sh\n")
    stub.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    opts = VQOptions.from_args(parse())
    assert os.path.isabs(opts.bin) and opts.bin.endswith("viralquest")


def test_bare_viralquest_bin_missing_kept(monkeypatch):
    monkeypatch.setenv("PATH", "/nonexistent")
    assert VQOptions.from_args(parse()).bin == "viralquest"


# 3. viralquest-report tool check -------------------------------------------------

def test_required_tools_srna_includes_report_bin():
    tools = tapir.required_tools("srna", True, "viralquest",
                                 report_bin="viralquest-report")
    assert tools[-2:] == ["viralquest", "viralquest-report"]
    assert "viralquest-report" not in tapir.required_tools("srna", True, "viralquest")


def test_run_srna_checks_report_bin(monkeypatch, tmp_path):
    import test_srna_cli as t
    indir, calls = t._setup_run(monkeypatch, tmp_path)
    tapir.run_srna(t._args(tmp_path, indir))
    tools = [c for c in calls if c[0] == "tools"][0][1]
    assert "viralquest-report" in tools


@pytest.mark.parametrize("skip", ["report", "viralquest"])
def test_run_srna_report_bin_not_checked_when_skipped(monkeypatch, tmp_path, skip):
    import test_srna_cli as t
    indir, calls = t._setup_run(monkeypatch, tmp_path)
    tapir.run_srna(t._args(tmp_path, indir, "--skip-steps", skip))
    tools = [c for c in calls if c[0] == "tools"][0][1]
    assert "viralquest-report" not in tools


def test_viralquest_bin_help_documents_report_name():
    assert "-report" in help_of("--viralquest-bin")


# 4. host genome with old ViralQuest -----------------------------------------------

def test_host_genome_old_viralquest_warns(caplog):
    opts = VQOptions(host_genome=Path("/g/host.fa"))
    with caplog.at_level(logging.WARNING, logger=tapir.log.name):
        cmd = build_viralquest_cmd(opts, Path("in.fa"), Path("out"), 2, (3, 0, 15))
    assert "--host-genome" not in cmd
    assert any("EVE" in r.getMessage() and "3.1" in r.getMessage()
               for r in caplog.records)


def test_host_genome_new_viralquest_no_warning(caplog):
    opts = VQOptions(host_genome=Path("/g/host.fa"))
    with caplog.at_level(logging.WARNING, logger=tapir.log.name):
        build_viralquest_cmd(opts, Path("in.fa"), Path("out"), 2, (3, 1, 0))
    assert not caplog.records


# 5. bowtie index ---------------------------------------------------------------------

def _patch_run(monkeypatch, calls):
    monkeypatch.setattr(tapir, "_run", lambda cmd, **kw: calls.append(cmd))


def test_large_index_suffix_skips_build(monkeypatch, tmp_path):
    calls = []
    _patch_run(monkeypatch, calls)
    (tmp_path / "genome_idx.1.ebwtl").touch()
    (tmp_path / ".done_host_index").touch()
    tapir.build_bowtie_index(tmp_path / "genome.fa", tmp_path, 2)
    assert calls == []


def test_partial_index_without_sentinel_rebuilt(monkeypatch, tmp_path):
    calls = []
    _patch_run(monkeypatch, calls)
    (tmp_path / "genome_idx.1.ebwt").touch()
    tapir.build_bowtie_index(tmp_path / "genome.fa", tmp_path, 2)
    assert len(calls) == 1


def test_sentinel_written_after_build(monkeypatch, tmp_path):
    calls = []
    _patch_run(monkeypatch, calls)
    tapir.build_bowtie_index(tmp_path / "genome.fa", tmp_path, 2)
    assert (tmp_path / ".done_host_index").exists()


def test_sentinel_not_written_if_build_fails(monkeypatch, tmp_path):
    def boom(cmd, **kw):
        raise SystemExit(1)
    monkeypatch.setattr(tapir, "_run", boom)
    with pytest.raises(SystemExit):
        tapir.build_bowtie_index(tmp_path / "genome.fa", tmp_path, 2)
    assert not (tmp_path / ".done_host_index").exists()


# 6. identity / coverage help --------------------------------------------------------

@pytest.mark.parametrize("flag", ["--min-identity", "--min-coverage"])
def test_identity_coverage_help_mentions_percent(flag):
    h = help_of(flag)
    assert "%" in h or "percent" in h.lower()


# 7. mode-aware help ----------------------------------------------------------------

def test_help_is_mode_aware():
    p = tapir._build_parser()
    text = p.format_help()
    assert "srna" in p.description.lower() or "small" in p.description.lower()
    assert "single-end" in help_of("-i")
    assert "paired" in help_of("-i")
    h = help_of("--host-genome")
    assert "bowtie2" in h.lower() and "bowtie " in h.lower() + " "
    assert "--mode srna" in text and "you@example.org" in text


# 10. failed sample names the step ------------------------------------------------------

def _patch_logs(monkeypatch):
    import test_srna_cli as t
    return t


def test_failed_sample_log_names_step(monkeypatch, tmp_path):
    import test_srna_cli as t
    indir, calls = t._setup_run(monkeypatch, tmp_path)
    lines = []

    class H(logging.Handler):
        def emit(self, record):
            lines.append(f"{record.levelname} {record.getMessage()}")
    lg = logging.getLogger("tapir.test2")
    lg.handlers = [H()]
    lg.setLevel(logging.DEBUG)
    lg.propagate = False
    monkeypatch.setattr(tapir, "_setup_logging", lambda p: lg)

    def asm(general, sirna, out_dir, threads, sample):
        raise SystemExit("boom")

    def host(reads_fa, index, out_dir, threads, sample, label):
        if label == "host" and sample == "B":
            raise SystemExit(3)
        out_dir.mkdir(parents=True, exist_ok=True)
        p = out_dir / f"{sample}.no{label}.fa"
        p.write_text(">r\nACGT\n")
        return p

    monkeypatch.setattr(tapir, "step_srna_assemblies", asm)
    monkeypatch.setattr(tapir, "step_remove_reference_srna", host)
    with pytest.raises(SystemExit):
        tapir.run_srna(t._args(tmp_path, indir))
    assert any("FAILED at assembly: boom" in l and "A" in l for l in lines)
    assert any("FAILED at host removal: exit code 3" in l and "B" in l for l in lines)
