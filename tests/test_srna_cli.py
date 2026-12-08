import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402


def parse(*extra, base=("-i", "in", "-o", "out", "--host-genome", "h.fa")):
    return tapir._build_parser().parse_args([*base, *extra])


def test_srna_requires_adapter_or_opt_out(capsys):
    args = parse("--mode", "srna")
    with pytest.raises(SystemExit) as exc:
        tapir.validate_args(args)
    assert exc.value.code == 2
    assert "--adapter" in capsys.readouterr().err


def test_srna_accepts_adapter_and_opt_out():
    tapir.validate_args(parse("--mode", "srna", "--adapter", "TGGAATTC"))
    tapir.validate_args(parse("--mode", "srna", "--no-adapter-trim"))


def test_srna_accepts_no_adapter_trim():
    a = parse("--mode", "srna", "--no-adapter-trim")
    assert tapir.validate_args(a) is None


def test_rna_mode_rejects_adapter(capsys):
    with pytest.raises(SystemExit):
        tapir.validate_args(parse("--adapter", "ACGT"))
    assert "--adapter" in capsys.readouterr().err


def test_validate_args_noop_for_valid_rna():
    assert tapir.validate_args(parse()) is None


def test_srna_defaults():
    a = parse()
    assert a.mode == "rna"
    assert (a.srna_suffix, a.srna_min, a.srna_max) == (".fastq.gz", 15, 35)
    assert (a.si_min, a.si_max, a.bacteria_index) == (20, 23, None)
    assert (a.srna_min_contig, a.srna_merge_id, a.srna_merge_cov) == (200, 0.95, 0.9)
    assert a.adapter is None and a.no_adapter_trim is False


def test_srna_skip_step_in_rna_mode_errors(capsys):
    with pytest.raises(SystemExit):
        tapir.validate_args(parse("--skip-steps", "bacteria"))
    assert "bacteria" in capsys.readouterr().err


def test_rna_skip_step_in_srna_mode_errors(capsys):
    a = parse("--mode", "srna", "--no-adapter-trim", "--skip-steps", "megahit")
    with pytest.raises(SystemExit):
        tapir.validate_args(a)
    assert "megahit" in capsys.readouterr().err


def test_shared_skip_steps_valid_in_both_modes():
    tapir.validate_args(parse("--skip-steps", "fastp", "host", "viralquest"))
    tapir.validate_args(parse("--mode", "srna", "--no-adapter-trim",
                              "--skip-steps", "fastp", "host", "viralquest", "report"))


def test_srna_requires_host_genome_unless_skipped(capsys):
    base = ("-i", "in", "-o", "out", "--mode", "srna", "--no-adapter-trim")
    with pytest.raises(SystemExit):
        tapir.validate_args(parse(base=base))
    tapir.validate_args(parse("--skip-host-removal", base=base))


def test_find_srna_reads(tmp_path):
    for n in ("B-1.fastq.gz", "A.fastq.gz", "notes.txt"):
        (tmp_path / n).write_text("x")
    assert tapir.find_srna_reads(tmp_path, ".fastq.gz") == [
        ("A", tmp_path / "A.fastq.gz"), ("B-1", tmp_path / "B-1.fastq.gz")]


def test_find_srna_reads_none_errors(tmp_path):
    with pytest.raises(SystemExit):
        tapir.find_srna_reads(tmp_path, ".fastq.gz")


def test_report_binary_derived():
    assert tapir.viralquest_report_bin("/opt/vq/bin/viralquest") == "/opt/vq/bin/viralquest-report"
    assert tapir.viralquest_report_bin("viralquest") == "viralquest-report"


def test_step_viralquest_report_cmd(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(tapir, "_run", lambda cmd, **kw: calls.append((cmd, kw)))
    opts = tapir.VQOptions(bin="/opt/vq/bin/viralquest")
    tapir.step_viralquest_report(tmp_path / "in", tmp_path / "out", "ds", opts, 6)
    cmd = calls[0][0]
    assert cmd[0] == "/opt/vq/bin/viralquest-report"
    assert cmd[cmd.index("-in") + 1] == str((tmp_path / "in").resolve())
    assert cmd[cmd.index("-out") + 1] == str((tmp_path / "out").resolve())
    assert cmd[cmd.index("-n") + 1] == "ds"
    assert cmd[cmd.index("-cpu") + 1] == "6"


# ── run_srna orchestration with every step monkeypatched ────────────────────

def _setup_run(monkeypatch, tmp_path, host_empty_for=()):
    indir = tmp_path / "in"
    indir.mkdir()
    for s in ("A", "B"):
        (indir / f"{s}.fastq.gz").write_text("x")
    calls: list[tuple] = []

    def fa(path, empty=False):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("" if empty else ">r\nACGT\n")
        return path

    def fastp(reads, out_dir, threads, sample, adapter, min_len, max_len):
        calls.append(("fastp", sample, adapter))
        return fa(out_dir / f"{sample}.clean.fa")

    def host(reads_fa, index, out_dir, threads, sample, label):
        calls.append((label, sample))
        return fa(out_dir / f"{sample}.no{label}.fa",
                  empty=(label == "host" and sample in host_empty_for))

    def size(reads_fa, out_dir, sample, general, sirna, threads):
        calls.append(("size", sample, general, sirna))
        return fa(out_dir / f"{sample}.g.fa"), fa(out_dir / f"{sample}.s.fa")

    def asm(general, sirna, out_dir, threads, sample):
        calls.append(("assembly", sample))
        return {"spades": fa(out_dir / sample / "c.fa")}

    def merge(contigs, out_dir, threads, sample, min_len, identity, cov):
        calls.append(("merge", sample, min_len))
        return fa(out_dir / f"{sample}_contigs.fasta")

    def vq(contigs, out_dir, threads, opts, version):
        calls.append(("viralquest", out_dir.name))
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / f"{contigs.stem}_viralquest.json").write_text("{}")
        return out_dir / "x.fa"

    monkeypatch.setattr(tapir, "_check_tools", lambda t: calls.append(("tools", tuple(t))))
    monkeypatch.setattr(tapir, "get_viralquest_version", lambda b: calls.append(("version",)) or (3, 1, 0))
    monkeypatch.setattr(tapir, "build_bowtie_index",
                        lambda g, d, t: calls.append(("index", g.name)) or d / "idx")
    monkeypatch.setattr(tapir, "step_fastp_srna", fastp)
    monkeypatch.setattr(tapir, "step_remove_reference_srna", host)
    monkeypatch.setattr(tapir, "step_size_select", size)
    monkeypatch.setattr(tapir, "step_srna_assemblies", asm)
    monkeypatch.setattr(tapir, "step_srna_merge", merge)
    monkeypatch.setattr(tapir, "step_viralquest", vq)
    monkeypatch.setattr(tapir, "step_viralquest_report",
                        lambda i, o, n, opts, t: calls.append(("report", i.name, o.name, n)))
    return indir, calls


def _args(tmp_path, indir, *extra):
    return tapir._build_parser().parse_args(
        ["-i", str(indir), "-o", str(tmp_path / "out"), "--mode", "srna",
         "--adapter", "TGGAATTC", "--host-genome", "h.fa",
         "--bacteria-index", "/idx/bact", *extra])


def test_run_srna_order_and_report_once(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    tapir.run_srna(_args(tmp_path, indir))
    names = [c[0] for c in calls]
    assert names[:3] == ["tools", "version", "index"]
    order = [c[0] for c in calls if c[0] in
             ("fastp", "host", "bacteria", "size", "assembly", "merge", "viralquest", "report")]
    assert order == (["fastp", "host", "bacteria", "size", "assembly", "merge", "viralquest"] * 2
                     + ["report"])
    assert [c for c in calls if c[0] == "fastp"][0][2] == "TGGAATTC"
    assert [c for c in calls if c[0] == "size"][0][2:] == ((15, 35), (20, 23))
    assert [c for c in calls if c[0] == "merge"][0][2] == 200
    assert [c[1] for c in calls if c[0] == "viralquest"] == ["A", "B"]
    rep = [c for c in calls if c[0] == "report"]
    assert len(rep) == 1 and rep[0][1] == "viralquest_report_input"
    assert (tmp_path / "out" / "final_results" / "viralquest" / "A").is_dir()
    assert (tmp_path / "out" / "A" / "s05_merge").is_dir()


def test_run_srna_skips_sample_with_empty_host_removed(monkeypatch, tmp_path, caplog):
    indir, calls = _setup_run(monkeypatch, tmp_path, host_empty_for=("A",))
    tapir.run_srna(_args(tmp_path, indir))
    a_steps = [c[0] for c in calls if len(c) > 1 and c[1] == "A"]
    assert a_steps == ["fastp", "host"]
    b_steps = [c[0] for c in calls if len(c) > 1 and c[1] == "B"]
    assert b_steps == ["fastp", "host", "bacteria", "size", "assembly", "merge", "viralquest"]
    assert not [c for c in calls if c[0] == "report"]  # only one sample has output


def test_run_srna_skip_host_and_bacteria(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    args = tapir._build_parser().parse_args(
        ["-i", str(indir), "-o", str(tmp_path / "out"), "--mode", "srna",
         "--no-adapter-trim", "--skip-host-removal", "--skip-steps", "report"])
    tapir.run_srna(args)
    assert not [c for c in calls if c[0] in ("index", "host", "bacteria", "report")]
    assert [c for c in calls if c[0] == "fastp"][0][2] is None
    assert [c for c in calls if c[0] == "tools"][0][1] == tuple(
        tapir.required_tools("srna", True, "viralquest"))


# ── review fixes: error isolation, dispatcher, skip paths ───────────────────

import logging  # noqa: E402


class _ListHandler(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.append(f"{record.levelname} {record.getMessage()}")


@pytest.fixture
def logs(monkeypatch):
    h = _ListHandler()
    lg = logging.getLogger("tapir.test")
    lg.handlers = [h]
    lg.setLevel(logging.DEBUG)
    lg.propagate = False
    monkeypatch.setattr(tapir, "_setup_logging", lambda p: lg)
    return h.lines


def test_run_srna_isolates_failing_sample(monkeypatch, tmp_path, logs):
    indir, calls = _setup_run(monkeypatch, tmp_path)

    def boom(general, sirna, out_dir, threads, sample):
        calls.append(("assembly", sample))
        if sample == "A":
            raise SystemExit("boom")
        return {"spades": out_dir / "c.fa"}

    def asm_ok(general, sirna, out_dir, threads, sample):
        return boom(general, sirna, out_dir, threads, sample)

    def merge(contigs, out_dir, threads, sample, min_len, identity, cov):
        calls.append(("merge", sample))
        out_dir.mkdir(parents=True, exist_ok=True)
        p = out_dir / f"{sample}_contigs.fasta"
        p.write_text(">c\nACGT\n")
        return p

    monkeypatch.setattr(tapir, "step_srna_assemblies", asm_ok)
    monkeypatch.setattr(tapir, "step_srna_merge", merge)
    with pytest.raises(SystemExit) as exc:
        tapir.run_srna(_args(tmp_path, indir))
    assert exc.value.code == 1
    b = [c[0] for c in calls if len(c) > 1 and c[1] == "B"]
    assert b == ["fastp", "host", "bacteria", "size", "assembly", "merge", "viralquest"]
    assert any(l.startswith("ERROR") and "A FAILED at assembly: boom" in l for l in logs)
    assert any("Failed samples: A" in l for l in logs)


def test_run_srna_no_failures_returns_normally(monkeypatch, tmp_path, logs):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    assert tapir.run_srna(_args(tmp_path, indir)) is None


def _main_routes(monkeypatch, argv):
    routed = []
    monkeypatch.setattr(tapir, "_banner", lambda: None)
    monkeypatch.setattr(tapir, "run_rna", lambda a: routed.append("rna"))
    monkeypatch.setattr(tapir, "run_srna", lambda a: routed.append("srna"))
    monkeypatch.setattr(sys, "argv", ["tapir", *argv])
    tapir.main()
    return routed


def test_main_dispatches_srna(monkeypatch):
    r = _main_routes(monkeypatch, ["-i", "in", "-o", "out", "--host-genome", "h.fa",
                                   "--mode", "srna", "--adapter", "X"])
    assert r == ["srna"]


def test_main_dispatches_rna_by_default(monkeypatch):
    r = _main_routes(monkeypatch, ["-i", "in", "-o", "out", "--host-genome", "h.fa"])
    assert r == ["rna"]


def test_run_srna_skip_viralquest_calls_no_vq(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    tapir.run_srna(_args(tmp_path, indir, "--skip-steps", "viralquest"))
    assert not [c for c in calls if c[0] in ("version", "viralquest", "report")]
    tools = [c for c in calls if c[0] == "tools"][0][1]
    assert "viralquest" not in tools
    assert tools == tuple(tapir.required_tools("srna", False, "viralquest"))


def test_run_srna_empty_merge_skips_viralquest(monkeypatch, tmp_path, logs):
    indir, calls = _setup_run(monkeypatch, tmp_path)

    def merge(contigs, out_dir, threads, sample, min_len, identity, cov):
        calls.append(("merge", sample))
        out_dir.mkdir(parents=True, exist_ok=True)
        p = out_dir / f"{sample}_contigs.fasta"
        p.write_text("" if sample == "A" else ">c\nACGT\n")
        return p

    monkeypatch.setattr(tapir, "step_srna_merge", merge)
    tapir.run_srna(_args(tmp_path, indir))
    assert [c[1] for c in calls if c[0] == "viralquest"] == ["B"]
    assert any(l.startswith("WARNING") and "[SKIP]  A: nothing left after assembly merge" in l for l in logs)


def test_run_srna_skipped_steps_read_from_disk(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    out = tmp_path / "out"
    (indir / "B.fastq.gz").unlink()
    clean = out / "A" / "s01_fastp" / "A.clean.fa"
    asm = out / "A" / "s04_assembly" / "spades" / "spades" / "scaffolds.fasta"
    merged = out / "A" / "s05_merge" / "A_contigs.fasta"
    for p in (clean, asm, merged):
        p.parent.mkdir(parents=True)
        p.write_text(">x\nACGT\n")
    seen = {}
    monkeypatch.setattr(tapir, "step_size_select",
                        lambda reads, od, s, g, si, t: seen.setdefault("size", reads)
                        and (clean, clean))
    monkeypatch.setattr(tapir, "step_viralquest",
                        lambda c, od, t, o, v: seen.setdefault("vq", c))
    tapir.run_srna(_args(tmp_path, indir, "--skip-host-removal",
                         "--skip-steps", "fastp", "bacteria", "assembly", "merge"))
    names = [c[0] for c in calls]
    assert "fastp" not in names and "assembly" not in names and "merge" not in names
    assert seen["size"] == clean
    assert seen["vq"] == merged


def test_adapter_and_no_adapter_trim_together_error(capsys):
    with pytest.raises(SystemExit):
        tapir.validate_args(parse("--mode", "srna", "--adapter", "X", "--no-adapter-trim"))
    assert "mutually exclusive" in capsys.readouterr().err


def test_run_srna_bacteria_step_runs_per_sample_with_prefix(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    seen = []
    orig = tapir.step_remove_reference_srna

    def host(reads_fa, index, out_dir, threads, sample, label):
        if label == "bacteria":
            seen.append((sample, index))
        return orig(reads_fa, index, out_dir, threads, sample, label)

    monkeypatch.setattr(tapir, "step_remove_reference_srna", host)
    tapir.run_srna(_args(tmp_path, indir))
    assert seen == [("A", Path("/idx/bact")), ("B", Path("/idx/bact"))]


def test_run_srna_bacteria_skipped_by_skip_steps(monkeypatch, tmp_path):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    tapir.run_srna(_args(tmp_path, indir, "--skip-steps", "bacteria"))
    assert not [c for c in calls if c[0] == "bacteria"]


@pytest.mark.parametrize("dirname", [".out", "_x", "-x", "x" * 100, "ok.name"])
def test_report_name_valid(tmp_path, dirname):
    import re
    n = tapir._report_name(tmp_path / dirname)
    assert re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", n), n


# ── report staging: only samples that succeeded in this run ────────────────

def _stage_setup(monkeypatch, tmp_path, samples, fail=(), partial_json=()):
    indir, calls = _setup_run(monkeypatch, tmp_path)
    for f in indir.iterdir():
        f.unlink()
    for s in samples:
        (indir / f"{s}.fastq.gz").write_text("x")

    def vq(contigs, out_dir, threads, opts, version):
        calls.append(("viralquest", out_dir.name))
        out_dir.mkdir(parents=True, exist_ok=True)
        sample = out_dir.name
        if sample in fail:
            if sample in partial_json:
                (out_dir / f"{sample}_contigs_viralquest.json").write_text("{}")
            raise SystemExit("vq died")
        (out_dir / f"{sample}_contigs_viralquest.json").write_text("{}")
        return out_dir / "x.fa"

    staged = []

    def report(i, o, n, opts, t):
        staged.append(sorted((p.name, p.is_symlink(), p.resolve()) for p in i.iterdir()))
        calls.append(("report", i.name))

    monkeypatch.setattr(tapir, "step_viralquest", vq)
    monkeypatch.setattr(tapir, "step_viralquest_report", report)
    return calls, staged


def test_report_not_run_when_only_one_sample_succeeded(monkeypatch, tmp_path, logs):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "B"],
                                 fail=("B",), partial_json=("B",))
    with pytest.raises(SystemExit) as exc:
        tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert exc.value.code == 1
    assert not [c for c in calls if c[0] == "report"]
    assert any("B FAILED at viralquest: vq died" in l for l in logs)


def test_report_input_has_only_successful_samples(monkeypatch, tmp_path, logs):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "B", "C"],
                                 fail=("B",), partial_json=("B",))
    with pytest.raises(SystemExit) as exc:
        tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert exc.value.code == 1
    assert [c for c in calls if c[0] == "report"] == [("report", "viralquest_report_input")]
    vq_root = (tmp_path / "out" / "final_results" / "viralquest").resolve()
    assert staged == [[("A", True, vq_root / "A"), ("C", True, vq_root / "C")]]
    # nothing deleted from the real results
    assert (vq_root / "B" / "B_contigs_viralquest.json").exists()
    # summary logged before the exit
    assert any("Failed samples: B" in l for l in logs)


def test_stale_staging_links_are_removed(monkeypatch, tmp_path):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "C"])
    stage = tmp_path / "out" / "final_results" / "viralquest_report_input"
    stage.mkdir(parents=True)
    (stage / "OLD").symlink_to(tmp_path)
    tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert [n for n, _, _ in staged[0]] == ["A", "C"]


def test_resumed_checkpointed_samples_count_as_successful(monkeypatch, tmp_path):
    real_vq = tapir.step_viralquest
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "B"])
    monkeypatch.setattr(tapir, "step_viralquest", real_vq)
    run_calls = []
    monkeypatch.setattr(tapir, "_run", lambda cmd, **kw: run_calls.append(cmd))
    vq_root = tmp_path / "out" / "final_results" / "viralquest"
    for s in ("A", "B"):
        d = vq_root / s
        d.mkdir(parents=True)
        (d / ".done_viralquest").write_text("")
        (d / f"{s}_contigs_viralquest.json").write_text("{}")
    tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert run_calls == []
    assert [n for n, _, _ in staged[0]] == ["A", "B"]


def _stage_dir(tmp_path):
    return tmp_path / "out" / "final_results" / "viralquest_report_input"


def test_real_stale_symlink_not_in_report_input(monkeypatch, tmp_path):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "C"])
    stage = _stage_dir(tmp_path)
    stage.mkdir(parents=True)
    (stage / "GHOST").symlink_to(tmp_path)  # sample that did not succeed
    tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert [n for n, _, _ in staged[0]] == ["A", "C"]


def test_real_files_in_staging_dir_moved_to_bak(monkeypatch, tmp_path, logs):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "C"])
    stage = _stage_dir(tmp_path)
    (stage / "A").mkdir(parents=True)
    (stage / "junk.txt").write_text("keep me")
    tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert [(n, link) for n, link, _ in staged[0]] == [("A", True), ("C", True)]
    bak = stage.with_name(stage.name + ".bak")
    assert (bak / "junk.txt").read_text() == "keep me"
    assert (bak / "A").is_dir()
    assert any(l.startswith("WARNING") and str(bak) in l for l in logs)


def test_second_bak_gets_numeric_suffix(monkeypatch, tmp_path):
    calls, staged = _stage_setup(monkeypatch, tmp_path, ["A", "C"])
    stage = _stage_dir(tmp_path)
    bak = stage.with_name(stage.name + ".bak")
    bak.mkdir(parents=True)
    (bak / "old.txt").write_text("first")
    stage.mkdir()
    (stage / "junk.txt").write_text("second")
    tapir.run_srna(_args(tmp_path, tmp_path / "in"))
    assert (bak / "old.txt").read_text() == "first"
    assert (stage.with_name(stage.name + ".bak2") / "junk.txt").read_text() == "second"
    assert [n for n, _, _ in staged[0]] == ["A", "C"]
