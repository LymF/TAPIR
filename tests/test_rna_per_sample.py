"""rna mode: ViralQuest runs per sample and viralquest-report joins the results."""
import logging
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402


class _ListHandler(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.append(f"{record.levelname} {record.getMessage()}")


@pytest.fixture
def logs(monkeypatch):
    h = _ListHandler()
    lg = logging.getLogger("tapir.test.rna")
    lg.handlers = [h]
    lg.setLevel(logging.DEBUG)
    lg.propagate = False
    monkeypatch.setattr(tapir, "_setup_logging", lambda p: lg)
    return h.lines


def _fa(path, text=">c\nACGT\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _setup(monkeypatch, tmp_path, vq_fail=(), samples=("A", "B")):
    indir = tmp_path / "in"
    indir.mkdir()
    for s in samples:
        (indir / f"{s}_R1.fastq.gz").write_text("x")
        (indir / f"{s}_R2.fastq.gz").write_text("x")
    calls: list[tuple] = []
    staged: list[list[str]] = []

    monkeypatch.setattr(tapir, "_check_tools", lambda t: calls.append(("tools", tuple(t))))
    monkeypatch.setattr(tapir, "get_viralquest_version", lambda b: (3, 1, 0))
    monkeypatch.setattr(tapir, "build_host_index",
                        lambda **kw: calls.append(("index",)) or kw["out_dir"] / "idx")

    def fastp(r1, r2, out_dir, threads, sample):
        calls.append(("fastp", sample))
        return _fa(out_dir / "r1.fq", "@r\nA\n+\nI\n"), _fa(out_dir / "r2.fq")

    def host(r1, r2, host_idx, out_dir, threads, sample):
        calls.append(("host", sample))
        return _fa(out_dir / "r1.fq", "@r\nA\n+\nI\n"), _fa(out_dir / "r2.fq")

    def asm(name):
        def f(r1, r2, out_dir, threads, ram_gb, sample, **kw):
            calls.append((name, sample))
            return _fa(out_dir / "c.fa")
        return f

    def merge(contigs_list, out_dir, threads, sample, min_length):
        calls.append(("merge", sample))
        return _fa(out_dir / f"{sample}_merged_nr.fa")

    def vq(contigs, out_dir, threads, opts, version):
        sample = out_dir.name
        calls.append(("viralquest", sample, contigs.name))
        out_dir.mkdir(parents=True, exist_ok=True)
        if sample in vq_fail:
            raise SystemExit("vq died")
        (out_dir / f"{contigs.stem}_viralquest.json").write_text("{}")
        return out_dir / "x.fa"

    def report(i, o, n, opts, t):
        staged.append(sorted(p.name for p in i.iterdir()))
        calls.append(("report", i.name, o.name))

    monkeypatch.setattr(tapir, "step_fastp", fastp)
    monkeypatch.setattr(tapir, "step_host_removal", host)
    monkeypatch.setattr(tapir, "step_rnaspades", asm("rnaspades"))
    monkeypatch.setattr(tapir, "step_rnaviral", asm("rnaviral"))
    monkeypatch.setattr(tapir, "step_megahit", asm("megahit"))
    monkeypatch.setattr(tapir, "step_merge_assemblies", merge)
    monkeypatch.setattr(tapir, "step_collect_results", lambda **kw: None)
    monkeypatch.setattr(tapir, "step_viralquest", vq)
    monkeypatch.setattr(tapir, "step_viralquest_report", report)
    return indir, calls, staged


def _args(tmp_path, indir, *extra):
    return tapir._build_parser().parse_args(
        ["-i", str(indir), "-o", str(tmp_path / "out"),
         "--host-genome", "h.fa", *extra])


def test_run_rna_per_sample_order_and_single_report(monkeypatch, tmp_path):
    indir, calls, staged = _setup(monkeypatch, tmp_path)
    tapir.run_rna(_args(tmp_path, indir))
    steps = ("fastp", "host", "rnaspades", "rnaviral", "megahit", "merge",
             "viralquest", "report")
    order = [c[0] for c in calls if c[0] in steps]
    assert order == ["fastp", "host", "rnaspades", "rnaviral", "megahit",
                     "merge", "viralquest"] * 2 + ["report"]
    # ViralQuest gets each sample's own merged contigs, never a pool
    assert [c[1:] for c in calls if c[0] == "viralquest"] == [
        ("A", "A_merged_nr.fa"), ("B", "B_merged_nr.fa")]
    assert staged == [["A", "B"]]
    rep = [c for c in calls if c[0] == "report"]
    assert rep == [("report", "viralquest_report_input", "viralquest_report")]
    fr = tmp_path / "out" / "final_results"
    assert (fr / "viralquest" / "A").is_dir() and (fr / "viralquest" / "B").is_dir()
    assert not (tmp_path / "out" / "09_cross_sample").exists()
    assert not (tmp_path / "out" / "10_viralquest").exists()


def test_run_rna_checks_report_binary(monkeypatch, tmp_path):
    indir, calls, _ = _setup(monkeypatch, tmp_path)
    tapir.run_rna(_args(tmp_path, indir))
    tools = [c for c in calls if c[0] == "tools"][0][1]
    assert tools == tuple(tapir.required_tools(
        "rna", True, "viralquest", "viralquest-report"))


@pytest.mark.parametrize("skip", ["report", "viralquest"])
def test_run_rna_report_binary_not_required_when_skipped(monkeypatch, tmp_path, skip):
    indir, calls, _ = _setup(monkeypatch, tmp_path)
    tapir.run_rna(_args(tmp_path, indir, "--skip-steps", skip))
    tools = [c for c in calls if c[0] == "tools"][0][1]
    assert "viralquest-report" not in tools
    if skip == "report":
        assert "viralquest" in tools
        assert not [c for c in calls if c[0] == "report"]
    else:
        assert "viralquest" not in tools
        assert not [c for c in calls if c[0] == "viralquest"]


def test_required_tools_rna_report_bin():
    assert tapir.required_tools("rna", True, "viralquest", "viralquest-report") == (
        tapir.RNA_REQUIRED_TOOLS + ["viralquest", "viralquest-report"])
    assert "viralquest-report" not in tapir.required_tools("rna", True, "viralquest")


def test_run_rna_vq_failure_isolated(monkeypatch, tmp_path, logs):
    indir, calls, staged = _setup(monkeypatch, tmp_path, vq_fail=("A",),
                                  samples=("A", "B", "C"))
    with pytest.raises(SystemExit) as exc:
        tapir.run_rna(_args(tmp_path, indir))
    assert exc.value.code == 1
    assert [c[1] for c in calls if c[0] == "viralquest"] == ["A", "B", "C"]
    assert staged == [["B", "C"]]  # failed sample excluded from the staging dir
    assert any(l.startswith("ERROR") and "A FAILED at viralquest: vq died" in l
               for l in logs)
    assert any("Failed samples: A" in l for l in logs)


def test_run_rna_vq_failure_leaves_no_report_with_one_good_sample(monkeypatch, tmp_path, logs):
    indir, calls, staged = _setup(monkeypatch, tmp_path, vq_fail=("A",))
    with pytest.raises(SystemExit) as exc:
        tapir.run_rna(_args(tmp_path, indir))
    assert exc.value.code == 1
    assert not staged


def test_run_rna_no_failures_returns_normally(monkeypatch, tmp_path, logs):
    indir, _, _ = _setup(monkeypatch, tmp_path)
    assert tapir.run_rna(_args(tmp_path, indir)) is None


def test_rna_skip_steps_accepts_report_and_viralquest():
    a = tapir._build_parser().parse_args(
        ["-i", "in", "-o", "out", "--host-genome", "h.fa",
         "--skip-steps", "report", "viralquest"])
    tapir.validate_args(a)
    assert "report" in tapir.RNA_STEPS and "cross_sample" not in tapir.RNA_STEPS


def test_rna_skip_cross_sample_rejected(capsys):
    with pytest.raises(SystemExit) as exc:
        tapir._build_parser().parse_args(
            ["-i", "in", "-o", "out", "--skip-steps", "cross_sample"])
    assert exc.value.code == 2
    assert "cross_sample" in capsys.readouterr().err


@pytest.mark.parametrize("opt", ["--cross-sample-id", "--cross-sample-cov"])
def test_cross_sample_options_removed(opt, capsys):
    with pytest.raises(SystemExit) as exc:
        tapir._build_parser().parse_args(
            ["-i", "in", "-o", "out", opt, "0.9"])
    assert exc.value.code == 2
    assert opt in capsys.readouterr().err


def test_cross_sample_step_removed():
    assert not hasattr(tapir, "step_cross_sample_consolidation")
