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


# ---- gaps of the first review: each caught by a test of its own ----
def test_gap_non_firing_pair_differing_only_in_tsv_bytes_is_caught():
    a = rec(flags=F_A, evidence=ev(True, "fits"))
    b = rec(flags=F_B, evidence=ev(True, "fits"))
    d, fired = contract.compare_filter("S1", a, b, tsv(), tsv() + b"\n")
    assert not fired and any("TSV differs" in x for x in d), d
    # and in base/head
    bb = rec("6a1400e", {"evidence_table": False})
    hh = rec("zzz", {"evidence_table": False, "zone_filter": False})
    d = contract.compare_base_head("S1", bb, hh, tsv(), tsv() + b"\n")
    assert any("TSV differs" in x for x in d), d


def test_gap_base_head_pair_differing_only_in_evidence_is_caught():
    b = rec("6a1400e", {"evidence_table": True}, evidence=ev(True, "fits"))
    h = rec("zzz", {"evidence_table": True, "zone_filter": False}, evidence=ev(True, "does_not_fit"))
    d = contract.compare_base_head("S1", b, h, tsv(), tsv())
    assert any("JSON differs" in x for x in d), d


def test_gap_pair_differing_only_in_an_unrelated_flag_is_caught():
    # filter mode: Flags.other differs, everything else equal
    a = rec(flags={**F_A, "other": False}, evidence=ev(True, "fits"))
    b = rec(flags={**F_B, "other": True}, evidence=ev(True, "fits"))
    d, _ = contract.compare_filter("S1", a, b, tsv(), tsv())
    assert any("JSON differs" in x for x in d), d
    # base/head: Flags.other differs
    bb = rec("6a1400e", {"evidence_table": False, "other": False})
    hh = rec("zzz", {"evidence_table": False, "zone_filter": False, "other": True})
    d = contract.compare_base_head("S1", bb, hh, tsv(), tsv())
    assert any("JSON differs" in x for x in d), d


def test_gap_fires_reads_the_zone_d43_row_not_any_row():
    rows = [{"name": "zone_A", "judged": True, "status": "does_not_fit", "measured": {}},
            {"name": "zone_D43", "judged": True, "status": "fits", "measured": {}}]
    r = rec(evidence={"status": "ok", "rows": rows})["S1"]
    assert contract.fires(r) is False
    rows.reverse()
    assert contract.fires(rec(evidence={"status": "ok", "rows": rows})["S1"]) is False


# ---- new checks ----
def test_firing_branch_needs_a_different_json_confidence_and_a_tsv_column_equal_to_it():
    ea = ev(True, "does_not_fit")
    a = rec(flags=F_A, evidence=ea)
    ok = rec(filt=LABEL, conf="0.50", label="Low", flags=F_B, evidence=ea)
    assert contract.compare_filter("S1", a, ok, tsv(), tsv(LABEL, "0.50")) == ([], True)
    # JSON Confidence did not change although the Filter did
    same = rec(filt=LABEL, conf="0.90", label="Low", flags=F_B, evidence=ea)
    d, _ = contract.compare_filter("S1", a, same, tsv(), tsv(LABEL, "0.90"))
    assert any("Confidence" in x and "same" in x for x in d), d
    # TSV Confidence column differs from the JSON Confidence
    d, _ = contract.compare_filter("S1", a, ok, tsv(), tsv(LABEL, "0.60"))
    assert any("TSV Confidence" in x for x in d), d


def test_each_mode_refuses_an_out_dir_that_exists_and_is_not_empty(tmp_path):
    contract.require_fresh(str(tmp_path / "new"))  # does not exist: fine
    empty = tmp_path / "empty"
    empty.mkdir()
    contract.require_fresh(str(empty))  # exists, empty: fine
    full = tmp_path / "full"
    full.mkdir()
    (full / "x").write_text("old")
    with pytest.raises(SystemExit, match="not empty"):
        contract.require_fresh(str(full))


def test_parse_args_rejects_an_unknown_fifth_argument_and_bad_jobs():
    base = ["table", "b", "h", "o"]
    assert contract.parse_args(base)[4] == 8
    assert contract.parse_args(base + ["--jobs", "3"])[4] == 3
    for bad in (["--job", "3"], ["--jobs"], ["--jobs", "x"], ["--jobs", "0"], ["--jobs", "3", "extra"], ["junk"]):
        with pytest.raises(SystemExit):
            contract.parse_args(base + bad)
    with pytest.raises(SystemExit):  # --madeup-dir only with table
        contract.parse_args(["filter", "h", "h", "o", "--madeup-dir", "m"])
    assert contract.parse_args(base + ["--madeup-dir", "m"])[5] == "m"


# ---- contract 2, made-up half ----
def test_madeup_dir_writes_three_bams_and_refuses_a_used_dir(tmp_path):
    names = contract.make_madeup(str(tmp_path / "mu"))
    assert names == contract.MADEUP_SAMPLES and len(names) == 3
    for n in names:
        assert (tmp_path / "mu" / (n + "_pgx_regions.bam")).is_file()
        assert (tmp_path / "mu" / (n + "_pgx_regions.bam.bai")).is_file()
    with pytest.raises(SystemExit, match="not empty"):
        contract.make_madeup(str(tmp_path / "mu"))


def test_made_up_names_pass_the_guard_but_other_unspent_names_do_not():
    allowed = contract.load_spent() | set(contract.MADEUP_SAMPLES)
    contract.scope_guard(["bin", "--evidence-table"], contract.MADEUP_SAMPLES[0], allowed)
    with pytest.raises(SystemExit, match="refusing"):
        contract.scope_guard(["bin", "--evidence-table"], "NA12873", allowed)
    with pytest.raises(SystemExit, match="refusing"):
        contract.scope_guard(["bin", "-i", "/home/parlar_ai/cyrius-research/x.bam", "--evidence-table"],
                             contract.MADEUP_SAMPLES[0], allowed)


def test_madeup_scope_is_checked_before_anything_is_created_and_by_path_component(tmp_path, monkeypatch):
    # forbidden dirs: refused, and nothing is created there (checked on a fake BENCH/FORBIDDEN_DIR inside tmp_path)
    bench, forb = tmp_path / "benchmark", tmp_path / "cyrius-research"
    monkeypatch.setattr(contract, "BENCH", str(bench))
    monkeypatch.setattr(contract, "FORBIDDEN_DIR", str(forb))
    for d in (bench / "new", forb / "a" / "b", bench):
        with pytest.raises(SystemExit, match="refusing"):
            contract.make_madeup(str(d))
        assert not d.exists(), d
    # a symlink into a forbidden dir is refused too, and creates nothing
    forb.mkdir()
    (tmp_path / "link").symlink_to(forb)
    with pytest.raises(SystemExit, match="refusing"):
        contract.make_madeup(str(tmp_path / "link" / "sub"))
    assert not (forb / "sub").exists()
    # a sibling that only shares the prefix is allowed
    names = contract.make_madeup(str(tmp_path / "benchmark2"))
    assert len(names) == 3 and (tmp_path / "benchmark2").is_dir()
