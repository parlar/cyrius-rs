"""contract.py's own guards: the base build's commit, and the refusal of the flag (made-up records only)."""
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location("contract", Path(__file__).resolve().parent.parent / "contract.py")
contract = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(contract)


def rec(commit, flags):
    return {"S1": {"Genotype": "*1/*2", "Tool_commit": commit, "Flags": flags}}


def test_base_tool_commit_must_be_5671615():
    _, ok = contract.clean(rec("5671615", {"a": True}), False)
    assert ok == []
    _, ok_dirty = contract.clean(rec("5671615-dirty", {"a": True}), False)
    assert ok_dirty == []
    _, bad = contract.clean(rec("499b1d5", {"a": True}), False)
    assert bad == ["base Tool_commit = '499b1d5', not a 5671615 build"], bad
    _, missing = contract.clean({"S1": {"Flags": {}}}, False)
    assert missing == ["base Tool_commit = None, not a 5671615 build"], missing
    # HEAD's commit may be anything
    _, head = contract.clean(rec("499b1d5", {"a": True, "evidence_table": False}), True)
    assert head == []


def test_only_the_exact_flag_is_refused():
    with pytest.raises(SystemExit, match="refusing"):
        contract.refuse_flag(["bin", "-i", "x.bam", "--evidence-table"])
    contract.refuse_flag(["bin", "-o", "/tmp/out/evidence-table/--evidence-table-run"])  # no raise


def test_run_accepts_a_path_containing_the_flag_text(tmp_path):
    out = tmp_path / "experiments" / "evidence-table" / "out"
    assert contract.run("/bin/true", "made_up.bam", str(out), "S1") == 0
