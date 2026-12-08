import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402
from tapir import VQOptions, build_viralquest_cmd, get_viralquest_version  # noqa: E402

V31 = (3, 1, 0)


def build(opts, version=V31):
    return build_viralquest_cmd(opts, Path("in.fa"), Path("out"), 8, version)


def test_cmd_has_no_removed_flags():
    cmd = build(VQOptions(nr_dmnd=Path("/d/nr.dmnd"), email="a@b.c"))
    assert "-nr" in cmd and "--blastn-online" in cmd
    assert cmd[cmd.index("-nr") + 1] == "/d/nr.dmnd"
    assert cmd[cmd.index("--blastn-online") + 1] == "a@b.c"
    for bad in ("--cap3", "--maxORFs", "--diamond_blastx", "-ref", "-rvdb"):
        assert bad not in cmd
    assert cmd[0] == "viralquest"
    assert cmd[cmd.index("-cpu") + 1] == "8"
    assert Path(cmd[cmd.index("-in") + 1]).is_absolute()
    assert Path(cmd[cmd.index("-out") + 1]).is_absolute()


def test_blastn_local_beats_email():
    cmd = build(VQOptions(blastn_local=Path("/db/nt"), email="a@b.c", blastn_batch=5))
    assert cmd[cmd.index("-n") + 1] == "/db/nt"
    assert "--blastn-online" not in cmd
    assert "--blastn-online-batch" not in cmd


def test_no_blastn_no_email_still_builds():
    cmd = build(VQOptions())
    assert isinstance(cmd, list)
    assert "-n" not in cmd and "--blastn-online" not in cmd


def test_online_tuning_flags():
    cmd = build(VQOptions(email="a@b.c", blastn_db="core_nt", blastn_batch=10,
                          blastn_timeout=30.0, blastn_retries=3))
    assert cmd[cmd.index("--blastn-online-db") + 1] == "core_nt"
    assert cmd[cmd.index("--blastn-online-batch") + 1] == "10"
    assert cmd[cmd.index("--blastn-online-timeout") + 1] == "30.0"
    assert cmd[cmd.index("--blastn-online-retries") + 1] == "3"


def test_host_genome_needs_31():
    opts = VQOptions(host_genome=Path("/g/host.fa"))
    assert "--host-genome" not in build(opts, (3, 0, 15))
    cmd = build(opts, (3, 1, 0))
    assert cmd[cmd.index("--host-genome") + 1] == "/g/host.fa"


def test_llm_flags_only_together():
    cmd = build(VQOptions(llm_type="google"))
    for f in ("--model-type", "--model-name", "--llm-tokens", "--api-key"):
        assert f not in cmd
    cmd = build(VQOptions(llm_type="google", llm_model="m", llm_tokens="low", llm_api_key="K"))
    assert cmd[cmd.index("--model-type") + 1] == "google"
    assert cmd[cmd.index("--model-name") + 1] == "m"
    assert cmd[cmd.index("--llm-tokens") + 1] == "low"
    assert cmd[cmd.index("--api-key") + 1] == "K"


def test_misc_flags():
    cmd = build(VQOptions(no_synteny=True, skip_seq_quality=True, force=True, kmer=17,
                          min_identity=0.9, min_coverage=0.8, db_dir=Path("/db"),
                          nr_block_size=6.0, nr_index_chunks=2, nr_tmpdir=Path("/dev/shm")))
    for f in ("--no-synteny", "--skip-seq-quality", "--force"):
        assert f in cmd
    assert cmd[cmd.index("--kmer") + 1] == "17"
    assert cmd[cmd.index("--min-identity") + 1] == "0.9"
    assert cmd[cmd.index("--min-coverage") + 1] == "0.8"
    assert cmd[cmd.index("--db-dir") + 1] == "/db"
    assert cmd[cmd.index("--nr-block-size") + 1] == "6.0"
    assert cmd[cmd.index("--nr-index-chunks") + 1] == "2"
    assert cmd[cmd.index("--nr-tmpdir") + 1] == "/dev/shm"
    assert "--force" not in build(VQOptions())


def _fake_run(stdout):
    def run(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 0, stdout=stdout, stderr="")
    return run


def test_version_parse(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_run("ViralQuest v3.1.0\n"))
    assert get_viralquest_version("viralquest") == (3, 1, 0)


def test_version_too_old(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_run("ViralQuest v2.6.22\n"))
    with pytest.raises(SystemExit) as e:
        get_viralquest_version("viralquest")
    assert "3" in str(e.value) and "README" in str(e.value)


def test_version_unparsable(monkeypatch):
    monkeypatch.setattr(subprocess, "run", _fake_run("garbage"))
    with pytest.raises(SystemExit):
        get_viralquest_version("viralquest")


def test_version_missing_binary(monkeypatch):
    def boom(*a, **k):
        raise FileNotFoundError("viralquest")
    monkeypatch.setattr(subprocess, "run", boom)
    with pytest.raises(SystemExit) as e:
        get_viralquest_version("nope")
    assert "nope" in str(e.value) and "README" in str(e.value)


def test_from_args_host_genome_and_no_eve():
    p = tapir._build_parser()
    base = ["-i", "in", "-o", "out", "--host-genome", "h.fa"]
    assert VQOptions.from_args(p.parse_args(base)).host_genome == Path("h.fa")
    assert VQOptions.from_args(p.parse_args(base + ["--no-eve-screen"])).host_genome is None
    a = p.parse_args(base + ["--blastn-local", "/db/nt", "--force-viral", "--llm-tokens", "high"])
    o = VQOptions.from_args(a)
    assert o.blastn_local == Path("/db/nt") and o.force and o.llm_tokens == "high"
    assert o.email is None and o.bin == "viralquest"


def test_email_optional_and_removed_flags():
    p = tapir._build_parser()
    p.parse_args(["-i", "in", "-o", "out", "--host-genome", "h.fa"])
    with pytest.raises(SystemExit):
        p.parse_args(["-i", "in", "-o", "out", "--host-genome", "h.fa", "--rvdb-hmm", "x"])


def test_step_viralquest_runs_and_checkpoints(tmp_path, monkeypatch):
    contigs = tmp_path / "all.fasta"
    contigs.write_text(">a\nACGT\n")
    out = tmp_path / "vq"
    calls = []
    monkeypatch.setattr(tapir, "_run", lambda cmd, step, cwd=None, **k: calls.append((cmd, cwd)))
    res = tapir.step_viralquest(contigs, out, 4, VQOptions(), V31)
    assert res == out / "fastas" / "all_viral_contigs.fasta"
    assert len(calls) == 1 and calls[0][1] == out
    assert (out / ".done_viralquest").exists()
    tapir.step_viralquest(contigs, out, 4, VQOptions(), V31)
    assert len(calls) == 1


def test_collect_outputs(tmp_path, capsys):
    vq = tmp_path / "vq"
    (vq / "fastas").mkdir(parents=True)
    (vq / "fastas" / "S_viral_contigs.fasta").write_text(">a\nACGT\n")
    for ext in ("html", "json", "xlsx", "sqlite"):
        (vq / f"S_viralquest.{ext}").write_text(ext)
    dest = tmp_path / "res"
    assert tapir.collect_viralquest_outputs(vq, "S", "all_samples", dest) == 5
    assert (dest / "all_samples_viral_contigs.fasta").read_text() == ">a\nACGT\n"
    for ext in ("html", "json", "xlsx", "sqlite"):
        assert (dest / f"all_samples_viralquest.{ext}").exists()


def _step(tmp_path, monkeypatch, opts):
    contigs = tmp_path / "all.fasta"
    contigs.write_text(">a\nACGT\n")
    monkeypatch.setattr(tapir, "_run", lambda *a, **k: None)
    tapir.step_viralquest(contigs, tmp_path / "vq", 2, opts, V31)


def test_warns_when_no_blastn_and_no_email(tmp_path, monkeypatch, caplog):
    with caplog.at_level("WARNING", logger="tapir"):
        _step(tmp_path, monkeypatch, VQOptions())
    assert "without BLASTn" in caplog.text


@pytest.mark.parametrize("opts", [VQOptions(email="a@b.c"), VQOptions(blastn_local=Path("/db/nt"))])
def test_no_blastn_warning_when_configured(tmp_path, monkeypatch, caplog, opts):
    with caplog.at_level("WARNING", logger="tapir"):
        _step(tmp_path, monkeypatch, opts)
    assert "without BLASTn" not in caplog.text


def test_run_redacts_api_key_in_log_only(monkeypatch, caplog):
    seen = {}

    def fake(cmd, **kw):
        seen["cmd"] = cmd
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", fake)
    cmd = ["viralquest", "--api-key", "SECRET123", "-cpu", "2"]
    with caplog.at_level("DEBUG", logger="tapir"):
        tapir._run(cmd, step="ViralQuest")
    assert "SECRET123" not in caplog.text
    assert "--api-key ***" in caplog.text
    assert "SECRET123" in seen["cmd"]
    assert cmd[2] == "SECRET123"


def test_collect_outputs_missing_warns(tmp_path, caplog):
    vq = tmp_path / "vq"
    vq.mkdir()
    (vq / "S_viralquest.html").write_text("x")
    with caplog.at_level("WARNING", logger="tapir"):
        n = tapir.collect_viralquest_outputs(vq, "S", "n", tmp_path / "d")
    assert n == 1
    assert "missing" in caplog.text.lower()
