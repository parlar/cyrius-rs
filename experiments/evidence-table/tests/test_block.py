"""The --evidence-table flag through the release binary, on made-up BAMs only.

Every made-up sample here no-calls (Genotype null); each test pins that, so the no-call branch is tested on purpose.
The called branch (a plain call that is judged) is not reached by any made-up BAM; the Rust unit tests of
`evidence::block` and `call_view` cover it.
"""
import json
import subprocess

import pytest

import madeup_cohort as mc
from helpers import CRATE_DIR, SITE_FILE

BED = CRATE_DIR / "data" / "CYP2D6_region_38.bed"
BIN = CRATE_DIR / "target" / "release" / "cyrius-rs"
ROW_KEYS = {"name", "sites", "measured", "predicted", "status", "judged", "reason"}
BASE = ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"]
K0_REASON = "no prediction outside the plain call (K0: a tag does not fix the zone copies)"


@pytest.fixture(scope="session")
def cyrius_bin():
    r = subprocess.run(["cargo", "build", "--release", "--bin", "cyrius-rs"], cwd=CRATE_DIR, capture_output=True, text=True)
    assert r.returncode == 0, f"cargo build failed ({r.returncode}):\n{r.stderr}"
    assert BIN.is_file()
    return BIN


def run(binary, bam, sample, out, flag):
    out.mkdir(parents=True, exist_ok=True)
    cmd = [str(binary), "-i", str(bam), "-o", str(out), "--id", sample] + BASE + (["--evidence-table"] if flag else [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, f"{cmd} failed ({r.returncode}):\n{r.stderr}"
    return json.loads((out / f"{sample}.json").read_text()), (out / f"{sample}.tsv").read_bytes()


def check_flag_changes_nothing(binary, bam, sample, tmp_path):
    """Run without and with the flag; assert the call is unchanged; return (record with flag, Evidence)."""
    j0, t0 = run(binary, bam, sample, tmp_path / "off", False)
    j1, t1 = run(binary, bam, sample, tmp_path / "on", True)
    r0, r1 = j0[sample], j1[sample]
    assert "Evidence" not in r0
    assert r0["Flags"]["evidence_table"] is False
    assert r1["Flags"]["evidence_table"] is True
    full = json.loads(json.dumps(r1))
    ev = r1.pop("Evidence")
    r1["Flags"].pop("evidence_table")
    r0["Flags"].pop("evidence_table")
    assert r0 == r1  # (a)
    assert list(r0) == list(r1)  # key order
    assert list(r0["Flags"]) == list(r1["Flags"])
    assert t0 == t1  # (c)
    return full, ev


@pytest.mark.parametrize("sample,seed,depth", [("EB1", 20261201, 30), ("EB2", 20261202, 40), ("EB3", 20261203, 20)])
def test_flag_adds_block_and_changes_nothing(cyrius_bin, tmp_path, sample, seed, depth):
    s = mc.write_sample(tmp_path, sample, site_file=SITE_FILE, bed=BED, seed=seed, depth=depth, site_depth=10)
    rec, ev = check_flag_changes_nothing(cyrius_bin, s["bam"], sample, tmp_path)
    assert rec["Genotype"] is None, f"{sample} was expected to no-call: {rec['Genotype']}"  # the branch taken, pinned
    assert ev.get("status") != "error", ev
    assert "rows" in ev and ev["rows"]
    for row in ev["rows"]:
        assert set(row) == ROW_KEYS, row  # (b)
    assert not any(row["judged"] for row in ev["rows"])


def test_predicate_wiring_no_call_with_passing_coverage(cyrius_bin, tmp_path):
    """A no-call (Genotype null, Spacer_CN 3) whose coverage passes: D43 is unjudged for the predicate alone.

    A hard-coded plain CallView in main.rs would judge this row, so this pins the wiring of the call's fields."""
    sample = "LP1"
    bam = mc.write_locus_sample(tmp_path, sample, layout=mc.locus_layout(SITE_FILE), seed=20261301, q=0.75,
                                control_bed=BED, control_depth=40)
    rec, ev = check_flag_changes_nothing(cyrius_bin, bam, sample, tmp_path)
    assert rec["Genotype"] is None and rec["Spacer_CN"] == 3, (rec["Genotype"], rec["Spacer_CN"])
    d43 = ev["rows"][0]
    assert d43["name"] == "zone_D43"
    m = d43["measured"]
    # coverage passes: n_gb inside 323..438, voter share >= 0.88 (control depth 40, every D43 site has reads)
    assert 323 <= m["n_gb"] <= 438 and m["n"] / m["n_gb"] >= 0.88, m
    assert d43["judged"] is False
    assert d43["status"] == "not_judged"
    assert d43["reason"] == f"spacer_cn; genotype; {K0_REASON}", d43["reason"]
    assert ev["status"] == "not_judged" and ev["judged_rows"] == 0


def test_unmeasured_control_depth_shows_rows(cyrius_bin, tmp_path):
    """No reads in 26 of the 50 norm rows: D = 0. The rows are counted at q = 1 and shown unjudged, not an error."""
    sample = "EB5"
    s = mc.write_sample(tmp_path, sample, site_file=SITE_FILE, bed=BED, seed=20261205, site_depth=10,
                        window_depths=[0] * 26 + [40] * 24)
    rec, ev = check_flag_changes_nothing(cyrius_bin, s["bam"], sample, tmp_path)
    assert ev["status"] == "not_judged", ev
    assert len(ev["rows"]) == 10
    d43 = ev["rows"][0]
    assert d43["judged"] is False
    # the predicate failures (a no-call) come first, then the coverage failures; D = 0 is named, not "depth 0 < 30"
    assert "; control depth not measured (D = 0); " in d43["reason"], d43["reason"]
    assert "depth 0 < 30" not in d43["reason"]
    assert d43["measured"]["n"] > 0, d43["measured"]  # counted, at q = 1
    assert not any(row["judged"] for row in ev["rows"])


def test_numbers_error_becomes_error_block(cyrius_bin, tmp_path):
    sample = "EB4"
    s = mc.write_sample(tmp_path, sample, site_file=SITE_FILE, bed=BED, seed=20261204, depth=30, site_depth=10,
                        drop_contigs=("chr22",))
    j0, t0 = run(cyrius_bin, s["bam"], sample, tmp_path / "off", False)
    j1, t1 = run(cyrius_bin, s["bam"], sample, tmp_path / "on", True)
    r0, r1 = j0[sample], j1[sample]
    ev = r1.pop("Evidence")
    assert ev["status"] == "error" and isinstance(ev["error"], str) and ev["error"], ev
    r1["Flags"].pop("evidence_table")
    r0["Flags"].pop("evidence_table")
    assert r0 == r1
    assert t0 == t1
