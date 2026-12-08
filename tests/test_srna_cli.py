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
    assert len(rep) == 1 and rep[0][1] == "viralquest"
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
