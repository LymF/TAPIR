import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402
from tapir import (  # noqa: E402
    build_assembly_cmds,
    step_srna_assemblies,
    step_srna_merge,
    velvetopt_env,
)


def _fa_tokens(cmd):
    toks = []
    for arg in cmd:
        toks += [t for t in str(arg).split() if t.endswith(".fa")]
    return toks


def test_assembly_cmds_no_hyphen_in_file_arguments():
    cmds = build_assembly_cmds(Path("/x/out-dir/Lt-25"), 8)
    assert set(cmds) == {"velvetopt", "velvet15", "spades", "spades2023"}
    for name, cmd in cmds.items():
        assert all(isinstance(a, str) for a in cmd)
        toks = _fa_tokens(cmd)
        assert toks, name
        for t in toks:
            assert "-" not in t and "/" not in t, (name, t)
        assert "/x/out-dir" not in " ".join(cmd)


def test_assembly_cmds_values():
    cmds = build_assembly_cmds(Path("/x/o"), 8)
    vo = cmds["velvetopt"]
    assert vo[0] == "VelvetOptimiser.pl"
    assert vo[vo.index("-s") + 1] == "13"
    assert vo[vo.index("-e") + 1] == "19"
    assert vo[vo.index("-x") + 1] == "2"
    assert vo[vo.index("-t") + 1] == "8"
    assert vo[vo.index("-f") + 1] == "-short -fasta reads_general.fa"
    v15 = " ".join(cmds["velvet15"])
    assert "velveth v15 15 -short -fasta reads_general.fa" in v15
    assert "velvetg v15" in v15
    for name, reads in (("spades", "reads_general.fa"),
                        ("spades2023", "reads_sirna.fa")):
        c = cmds[name]
        assert "--only-assembler" in c
        assert c[c.index("-k") + 1] == "13,15,17,19"
        assert c[c.index("-s") + 1] == reads


def test_velvetopt_env(tmp_path, monkeypatch):
    prefix = tmp_path / "env"
    (prefix / "bin").mkdir(parents=True)
    exe = prefix / "bin" / "VelvetOptimiser.pl"
    exe.touch()
    site = prefix / "lib" / "perl5" / "site_perl" / "5.22.0"
    (site / "VelvetOpt").mkdir(parents=True)
    (site / "VelvetOpt" / "Assembly.pm").touch()
    monkeypatch.setattr(tapir.shutil, "which", lambda n: str(exe))
    monkeypatch.setenv("PERL5LIB", "/old")
    env = velvetopt_env()
    assert env["LC_ALL"] == "C"
    assert env["PERL5LIB"] == f"{site}:/old"
    monkeypatch.delenv("PERL5LIB")
    assert velvetopt_env()["PERL5LIB"] == str(site)


def test_velvetopt_env_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(tapir.shutil, "which", lambda n: None)
    with pytest.raises(SystemExit):
        velvetopt_env()
    (tmp_path / "bin").mkdir()
    exe = tmp_path / "bin" / "VelvetOptimiser.pl"
    exe.touch()
    monkeypatch.setattr(tapir.shutil, "which", lambda n: str(exe))
    with pytest.raises(SystemExit):
        velvetopt_env()


def _write(path, text):
    path.write_text(text)
    return path


def test_merge_empty_when_all_short(tmp_path, monkeypatch):
    short = _write(tmp_path / "a.fa", ">c1\n" + "A" * 100 + "\n")

    def boom(*a, **k):
        raise AssertionError("mmseqs must not run")

    monkeypatch.setattr(tapir, "_run", boom)
    out = step_srna_merge({"spades": short}, tmp_path / "m", 2, "S1", min_len=200)
    assert out == tmp_path / "m" / "S1_contigs.fasta"
    assert out.exists() and out.stat().st_size == 0
    assert (tmp_path / "m" / ".done_merge").exists()


def test_merge_empty_contigs_dict(tmp_path, monkeypatch):
    monkeypatch.setattr(tapir, "_run", lambda *a, **k: pytest.fail("no mmseqs"))
    out = step_srna_merge({}, tmp_path / "m", 2, "S1")
    assert out.exists() and out.stat().st_size == 0


def test_merge_renames_headers(tmp_path, monkeypatch):
    sp = _write(tmp_path / "s.fa", ">NODE_1 len\n" + "A" * 250 + "\n>tiny\nACGT\n")
    vo = _write(tmp_path / "v.fa", ">c2\n" + "C" * 300 + "\n")
    calls = []

    def fake_run(cmd, step, **kw):
        cmd = [str(c) for c in cmd]
        calls.append(cmd)
        assert cmd[:2] == ["mmseqs", "easy-cluster"]
        assert cmd[cmd.index("--min-seq-id") + 1] == "0.95"
        assert cmd[cmd.index("-c") + 1] == "0.9"
        assert cmd[cmd.index("--cov-mode") + 1] == "1"
        assert cmd[cmd.index("--cluster-mode") + 1] == "2"
        assert cmd[cmd.index("--threads") + 1] == "3"
        Path(cmd[2]).parent.mkdir(parents=True, exist_ok=True)
        Path(f"{cmd[3]}_rep_seq.fasta").write_text(Path(cmd[2]).read_text())

    monkeypatch.setattr(tapir, "_run", fake_run)
    out = step_srna_merge({"spades": sp, "velvetopt": vo}, tmp_path / "m", 3, "S1")
    heads = [l[1:] for l in out.read_text().splitlines() if l.startswith(">")]
    assert sorted(heads) == ["S1|spades__NODE_1", "S1|velvetopt__c2"]
    assert len(calls) == 1
    assert (tmp_path / "m" / ".done_merge").exists()


class _FakePopen:
    """Stands in for subprocess.Popen: creates the contigs file, exits rc."""
    fail = set()
    launched = []

    def __init__(self, cmd, cwd=None, env=None, stdout=None, stderr=None):
        cwd = Path(cwd)
        name = cwd.name
        _FakePopen.launched.append((name, cmd, cwd))
        self.rc = 1 if name in _FakePopen.fail else 0
        if self.rc == 0:
            target = {"velvetopt": "final/contigs.fa", "velvet15": "v15/contigs.fa",
                      "spades": "spades/scaffolds.fasta",
                      "spades2023": "spades/contigs.fasta"}[name]
            p = cwd / target
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(">x\nACGT\n")

    def wait(self):
        return self.rc


@pytest.fixture
def fake_popen(monkeypatch):
    _FakePopen.fail = set()
    _FakePopen.launched = []
    monkeypatch.setattr(tapir.subprocess, "Popen", _FakePopen)
    monkeypatch.setattr(tapir, "velvetopt_env", lambda: {"LC_ALL": "C"})
    return _FakePopen


def test_assemblies_partial_failure_no_checkpoint(tmp_path, fake_popen):
    gen = _write(tmp_path / "g.fa", ">r\nACGTACGTACGTACG\n")
    sir = _write(tmp_path / "s.fa", ">r\nACGTACGTACGTACGTACGT\n")
    fake_popen.fail = {"velvet15"}
    out = tmp_path / "asm"
    res = step_srna_assemblies(gen, sir, out, 8, "S1")
    assert set(res) == {"velvetopt", "spades", "spades2023"}
    assert res["velvetopt"] == out / "velvetopt" / "final" / "contigs.fa"
    assert res["spades2023"] == out / "spades2023" / "spades" / "contigs.fasta"
    assert not (out / ".done_assembly").exists()
    link = out / "spades" / "reads_general.fa"
    assert link.is_symlink() and link.resolve() == gen.resolve()
    assert (out / "spades2023" / "reads_sirna.fa").resolve() == sir.resolve()


def test_assemblies_all_ok_marks_checkpoint(tmp_path, fake_popen):
    gen = _write(tmp_path / "g.fa", ">r\nACGTACGTACGTACG\n")
    sir = _write(tmp_path / "s.fa", ">r\nACGTACGTACGTACGTACGT\n")
    res = step_srna_assemblies(gen, sir, tmp_path / "asm", 8, "S1")
    assert len(res) == 4
    assert (tmp_path / "asm" / ".done_assembly").exists()


def test_assemblies_skip_spades2023_when_sirna_empty(tmp_path, fake_popen):
    gen = _write(tmp_path / "g.fa", ">r\nACGTACGTACGTACG\n")
    sir = _write(tmp_path / "s.fa", "")
    res = step_srna_assemblies(gen, sir, tmp_path / "asm", 8, "S1")
    assert set(res) == {"velvetopt", "velvet15", "spades"}
    assert (tmp_path / "asm" / ".done_assembly").exists()


def test_assemblies_all_fail_exits(tmp_path, fake_popen):
    gen = _write(tmp_path / "g.fa", ">r\nACGTACGTACGTACG\n")
    fake_popen.fail = {"velvetopt", "velvet15", "spades"}
    with pytest.raises(SystemExit):
        step_srna_assemblies(gen, _write(tmp_path / "s.fa", ""), tmp_path / "asm", 8, "S1")


def test_assemblies_empty_general_returns_empty(tmp_path, fake_popen):
    gen = _write(tmp_path / "g.fa", "")
    sir = _write(tmp_path / "s.fa", ">r\nACGTACGTACGTACGTACGT\n")
    assert step_srna_assemblies(gen, sir, tmp_path / "asm", 8, "S1") == {}
    assert fake_popen.launched == []
