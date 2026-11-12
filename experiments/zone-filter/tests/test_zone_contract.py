"""contract.py's own logic on made-up records only: base commit, allowed differences per mode, scope guard."""
import copy
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location("zf_contract", Path(__file__).resolve().parent.parent / "contract.py")
contract = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(contract)

LABEL = "Upstream_zone_misfit"


def ev(judged, status):
    return {"status": status, "rows": [{"name": "zone_D43", "judged": judged, "status": status, "measured": {}}]}


def rec(commit="abc1234", flags=None, filt="PASS", conf="0.90", label="High", evidence=None):
    r = {"Genotype": "*1/*2", "Filter": filt, "Confidence": conf, "Confidence_label": label, "Tool_commit": commit,
         "Flags": {"evidence_table": False, "zone_filter": False} if flags is None else flags}
    if evidence is not None:
        r["Evidence"] = evidence
    return {"S1": r}


def tsv(filt="PASS", conf="0.90"):
    return f"Sample\tGenotype\tFilter\tConfidence\tAS\tPheno\tP\tL\nS1\t*1/*2\t{filt}\t{conf}\t2.0\tNM\tF\tF\n".encode()


# ---- clean ----
def test_clean_accepts_and_rejects_base_commits():
    _, ok = contract.clean(rec("6a1400e", {"evidence_table": False}), False)
    assert ok == []
    _, ok = contract.clean(rec("6a1400e-dirty", {"evidence_table": False}), False)
    assert ok == []
    _, bad = contract.clean(rec("5671615", {"evidence_table": False}), False)
    assert bad == ["base Tool_commit = '5671615', not a 6a1400e build"], bad
    _, bad = contract.clean({"S1": {"Flags": {}}}, False)
    assert bad == ["base Tool_commit = None, not a 6a1400e build"], bad


def test_clean_head_needs_zone_filter_false_and_base_must_not_have_it():
    _, p = contract.clean(rec("x", {"evidence_table": False, "zone_filter": False}), True)
    assert p == []
    _, p = contract.clean(rec("x", {"evidence_table": False, "zone_filter": True}), True)
    assert p == ["head Flags.zone_filter = True, not false"], p
    _, p = contract.clean(rec("x", {"evidence_table": False}), True)
    assert p == ["head Flags.zone_filter missing"], p
    _, p = contract.clean(rec("6a1400e", {"evidence_table": False, "zone_filter": False}), False)
    assert p == ["base has Flags.zone_filter"], p


def test_compare_base_head_equal_and_extra_difference_caught():
    b = rec("6a1400e", {"evidence_table": False})
    h = rec("zzz", {"evidence_table": False, "zone_filter": False})
    assert contract.compare_base_head("S1", b, h, tsv(), tsv()) == []
    h2 = copy.deepcopy(h)
    h2["S1"]["Genotype"] = "*1/*3"
    d = contract.compare_base_head("S1", b, h2, tsv(), tsv())
    assert any("JSON differs" in x for x in d), d
    d = contract.compare_base_head("S1", b, h, tsv(), tsv(conf="0.80"))
    assert any("TSV differs" in x for x in d), d


# ---- fires ----
def test_fires_mirrors_the_rule():
    assert contract.fires(rec(evidence=ev(True, "does_not_fit"))["S1"])
    assert not contract.fires(rec(evidence=ev(True, "fits"))["S1"])
    assert not contract.fires(rec(evidence=ev(False, "does_not_fit"))["S1"])
    assert not contract.fires(rec(filt="Fuzzy_match", evidence=ev(True, "does_not_fit"))["S1"])
    assert not contract.fires(rec(filt=None, evidence=ev(True, "does_not_fit"))["S1"])
    assert not contract.fires(rec()["S1"])  # no Evidence at all


# ---- filter mode ----
F_A = {"evidence_table": True, "zone_filter": False}
F_B = {"evidence_table": False, "zone_filter": True}


def test_filter_mode_identical_apart_from_flags_is_ok():
    a = rec(flags=F_A, evidence=ev(True, "fits"))
    b = rec(flags=F_B, evidence=ev(True, "fits"))
    assert contract.compare_filter("S1", a, b, tsv(), tsv()) == ([], False)


def test_filter_mode_change_allowed_only_when_rule_fires():
    ea = ev(True, "does_not_fit")
    a = rec(flags=F_A, evidence=ea)
    b = rec(filt=LABEL, conf="0.50", label="Low", flags=F_B, evidence=ea)
    assert contract.compare_filter("S1", a, b, tsv(), tsv(LABEL, "0.50")) == ([], True)
    # same change but the rule does not fire on a's evidence: caught
    a2 = rec(flags=F_A, evidence=ev(True, "fits"))
    b2 = rec(filt=LABEL, conf="0.50", label="Low", flags=F_B, evidence=ev(True, "fits"))
    d, fired = contract.compare_filter("S1", a2, b2, tsv(), tsv(LABEL, "0.50"))
    assert d and not fired


def test_filter_mode_firing_sample_must_change_to_the_label_and_nothing_else():
    ea = ev(True, "does_not_fit")
    a = rec(flags=F_A, evidence=ea)
    # fires but head did not change the Filter
    d, fired = contract.compare_filter("S1", a, rec(flags=F_B, evidence=ea), tsv(), tsv())
    assert d and fired
    # fires, changes, but also changes the genotype
    b = rec(filt=LABEL, conf="0.50", label="Low", flags=F_B, evidence=ea)
    b["S1"]["Genotype"] = "*1/*3"
    d, _ = contract.compare_filter("S1", a, b, tsv(), tsv(LABEL, "0.50"))
    assert d
    # fires, changes, but the TSV changed another column
    b = rec(filt=LABEL, conf="0.50", label="Low", flags=F_B, evidence=ea)
    bad = tsv(LABEL, "0.50").replace(b"NM", b"PM")
    d, _ = contract.compare_filter("S1", a, b, tsv(), bad)
    assert d


def test_filter_mode_evidence_and_flag_differences_caught():
    ea = ev(True, "fits")
    a = rec(flags=F_A, evidence=ea)
    b = rec(flags=F_B, evidence=ev(True, "does_not_fit"))
    d, _ = contract.compare_filter("S1", a, b, tsv(), tsv())
    assert d
    b = rec(flags={"evidence_table": True, "zone_filter": True}, evidence=ea)
    d, _ = contract.compare_filter("S1", a, b, tsv(), tsv())
    assert d


# ---- scope guard ----
SPENT = {"HG00111", "HG00423"}


def test_scope_guard_refuses_a_flag_on_an_unspent_sample():
    for flag in ("--evidence-table", "--zone-filter"):
        with pytest.raises(SystemExit, match="refusing"):
            contract.scope_guard(["bin", "-i", "x.bam", flag], "NA12873", SPENT)
        contract.scope_guard(["bin", "-i", "x.bam", flag], "HG00423", SPENT)  # spent: no raise
    contract.scope_guard(["bin", "-i", "x.bam"], "NA12873", SPENT)  # no flag: no raise


def test_scope_guard_refuses_research_dir_with_a_flag_and_substring_paths_are_fine():
    with pytest.raises(SystemExit, match="refusing"):
        contract.scope_guard(["bin", "-i", "/home/parlar_ai/cyrius-research/a.bam", "--zone-filter"], "HG00111", SPENT)
    contract.scope_guard(["bin", "-o", "/tmp/--zone-filter-run", "-i", "x.bam"], "NA12873", SPENT)


def test_run_applies_the_guard_before_executing(tmp_path):
    with pytest.raises(SystemExit, match="refusing"):
        contract.run("/bin/true", "made_up.bam", str(tmp_path), "NA12873", ["--evidence-table"], SPENT)
    assert contract.run("/bin/true", "made_up.bam", str(tmp_path), "HG00111", ["--evidence-table"], SPENT) == 0


def test_spent_set_is_the_64_plus_hg00423():
    s = contract.load_spent()
    assert len(s) == 65 and "HG00423" in s and "NA12873" not in s
