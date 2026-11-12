"""The --evidence-table flag through the release binary, on made-up BAMs only.

Made-up samples may no-call; then `Evidence` must still be present and no row judged.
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


OUTCOMES = {}  # sample -> True when the call is a no-call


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


@pytest.mark.parametrize("sample,seed,depth", [("EB1", 20261201, 30), ("EB2", 20261202, 40), ("EB3", 20261203, 20)])
def test_flag_adds_block_and_changes_nothing(cyrius_bin, tmp_path, sample, seed, depth):
    s = mc.write_sample(tmp_path, sample, site_file=SITE_FILE, bed=BED, seed=seed, depth=depth, site_depth=10)
    j0, t0 = run(cyrius_bin, s["bam"], sample, tmp_path / "off", False)
    j1, t1 = run(cyrius_bin, s["bam"], sample, tmp_path / "on", True)
    r0, r1 = j0[sample], j1[sample]
    OUTCOMES[sample] = r1["Genotype"] is None
    assert "Evidence" not in r0
    assert r0["Flags"]["evidence_table"] is False
    assert r1["Flags"]["evidence_table"] is True
    ev = r1.pop("Evidence")
    r1["Flags"].pop("evidence_table")
    r0["Flags"].pop("evidence_table")
    assert r0 == r1  # (a)
    assert list(r0) == list(r1)  # key order
    assert list(r0["Flags"]) == list(r1["Flags"])
    assert ev.get("status") != "error", ev
    assert "rows" in ev and ev["rows"]
    for row in ev["rows"]:
        assert set(row) == ROW_KEYS, row  # (b)
    if r1["Genotype"] is None:
        assert not any(row["judged"] for row in ev["rows"])
    assert t0 == t1  # (c)


def test_no_call_branch_is_explicit():
    """Runs after the parametrized test: the no-call branch must have been taken by at least one sample, and the
    called branch's row check is then not silently skipped either (a called sample would be reported here)."""
    assert len(OUTCOMES) == 3, OUTCOMES
    assert any(OUTCOMES.values()), f"no sample no-called, the no-call branch was never tested: {OUTCOMES}"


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
