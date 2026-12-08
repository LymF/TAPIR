import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tapir  # noqa: E402


def parse(*extra):
    return tapir._build_parser().parse_args(
        ["-i", "in", "-o", "out", "--host-genome", "h.fa", "--email", "x@y.z", *extra]
    )


@pytest.mark.parametrize("flag", [["--cobra-min-len", "1"], ["--cap3"], ["--no-cap3"], ["--max-orfs", "3"]])
def test_cobra_and_cap3_flags_removed(flag, capsys):
    with pytest.raises(SystemExit):
        parse(*flag)


@pytest.mark.parametrize("step", ["cobra", "mapping", "coverage"])
def test_skip_steps_no_longer_accepts_removed(step, capsys):
    with pytest.raises(SystemExit):
        parse("--skip-steps", step)


def test_required_tools_rna():
    tools = tapir.required_tools("rna", True, "viralquest")
    assert tools == tapir.RNA_REQUIRED_TOOLS + ["viralquest"]
    assert "cobra-meta" not in tools and "coverm" not in tools
    assert "viralquest" not in tapir.required_tools("rna", False, "viralquest")


def test_force_viral_help_describes_confirmation_filters():
    action = next(a for a in tapir._build_parser()._actions
                  if "--force-viral" in a.option_strings)
    assert "confirmation" in action.help
    assert "cached" not in action.help
