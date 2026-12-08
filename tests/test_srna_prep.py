import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402
from tapir import (  # noqa: E402
    build_bowtie_index,
    build_fastp_srna_cmd,
    fasta_is_empty,
    step_fastp_srna,
    step_remove_reference_srna,
    step_size_select,
)

ADAPTER = "TGGAATTCTCGGGTGCCAAGG"


def _cmd(adapter=ADAPTER, threads=4):
    return build_fastp_srna_cmd(
        Path("r.fq"), Path("o.fq"), Path("rep/s"), threads, adapter, 15, 35
    )


def test_fastp_cmd_with_adapter():
    cmd = [str(c) for c in _cmd()]
    assert cmd[cmd.index("--adapter_sequence") + 1] == ADAPTER
    assert cmd[cmd.index("--length_required") + 1] == "15"
    assert cmd[cmd.index("--length_limit") + 1] == "35"
    assert cmd[cmd.index("-i") + 1] == "r.fq"
    assert cmd[cmd.index("-o") + 1] == "o.fq"
    assert "-I" not in cmd


def test_fastp_cmd_without_adapter_has_no_adapter_flag():
    assert "--adapter_sequence" not in [str(c) for c in _cmd(adapter=None)]


def test_fastp_threads_capped_at_16():
    assert str(_cmd(threads=64)[_cmd(threads=64).index("-w") + 1]) == "16"
    assert str(_cmd(threads=4)[_cmd(threads=4).index("-w") + 1]) == "4"


def test_fasta_is_empty(tmp_path):
    assert fasta_is_empty(tmp_path / "missing.fa")
    zero = tmp_path / "zero.fa"
    zero.write_bytes(b"")
    assert fasta_is_empty(zero)
    hdr = tmp_path / "hdr.fa"
    hdr.write_text(">a\n>b\n\n")
    assert fasta_is_empty(hdr)
    ok = tmp_path / "ok.fa"
    ok.write_text(">a\nACGT\n")
    assert not fasta_is_empty(ok)


# ── step functions with _run monkeypatched ───────────────────────────────────

def _patch(monkeypatch, calls):
    monkeypatch.setattr(tapir, "_run", lambda cmd, step, **kw: calls.append((cmd, kw)))
    monkeypatch.setattr(tapir, "_count_sequences", lambda p: 7)


def test_step_fastp_srna(monkeypatch, tmp_path):
    calls = []
    _patch(monkeypatch, calls)
    out = step_fastp_srna(Path("r.fq"), tmp_path, 4, "S1", ADAPTER, 15, 35)
    assert out == tmp_path / "S1.clean.fa"
    assert len(calls) == 2
    assert calls[0][0][0] == "fastp"
    c2 = [str(x) for x in calls[1][0]]
    assert c2[:2] == ["seqkit", "fq2fa"]
    assert c2[c2.index("-o") + 1] == str(out)
    assert (tmp_path / ".done_fastp").exists()
    assert step_fastp_srna(Path("r.fq"), tmp_path, 4, "S1", ADAPTER, 15, 35) == out
    assert len(calls) == 2


def test_build_bowtie_index(monkeypatch, tmp_path):
    calls = []
    _patch(monkeypatch, calls)
    g = tmp_path / "genome.fa"
    idx = build_bowtie_index(g, tmp_path, 4)
    assert idx == tmp_path / "genome_idx"
    assert [str(x) for x in calls[0][0]] == [
        "bowtie-build", "--threads", "4", str(g), str(idx)]
    (tmp_path / "genome_idx.1.ebwt").touch()
    assert build_bowtie_index(g, tmp_path, 4) == idx
    assert len(calls) == 1


def test_step_remove_reference_srna(monkeypatch, tmp_path):
    calls = []
    _patch(monkeypatch, calls)
    out = step_remove_reference_srna(
        Path("in.fa"), Path("idx"), tmp_path, 4, "S1", "host")
    assert out == tmp_path / "S1.nohost.fa"
    cmd = calls[0][0]
    assert isinstance(cmd, str) and calls[0][1].get("shell") is True
    assert cmd.startswith("bowtie -f -v 1 -k 1 -p 4 --un ")
    assert str(out) in cmd and cmd.endswith("> /dev/null")
    assert (tmp_path / ".done_host").exists()
    assert step_remove_reference_srna(
        Path("in.fa"), Path("idx"), tmp_path, 4, "S1", "host") == out
    assert len(calls) == 1


def test_step_size_select(monkeypatch, tmp_path):
    calls = []
    _patch(monkeypatch, calls)
    gen, sir = step_size_select(Path("in.fa"), tmp_path, "S1", (18, 30), (21, 22), 4)
    assert gen == tmp_path / "S1.general.fa"
    assert sir == tmp_path / "S1.sirna.fa"
    c = [[str(x) for x in cc[0]] for cc in calls]
    assert c[0][:5] == ["seqkit", "seq", "-m", "18", "-M"] and c[0][5] == "30"
    assert c[1][2:6] == ["-m", "21", "-M", "22"]
    assert c[0][-2:] == ["-o", str(gen)]
    assert (tmp_path / ".done_size").exists()
    assert step_size_select(Path("in.fa"), tmp_path, "S1", (18, 30), (21, 22), 4) == (gen, sir)
    assert len(calls) == 2
