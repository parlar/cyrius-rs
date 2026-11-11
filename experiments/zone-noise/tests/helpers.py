"""Shared helpers of the zone-noise instrument tests (made-up data only): path constants and program runners.

Paths are derived from this file's location: tests/ -> experiments/zone-noise -> repository root.
"""
import subprocess
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
ZN_DIR = TESTS_DIR.parent
REPO_DIR = ZN_DIR.parent.parent
CRATE_DIR = REPO_DIR / "cyrius-rs"
SITE_FILE = CRATE_DIR / "data" / "CYP2D6_SNP_38.txt"
CNV_HYBRID_RS = CRATE_DIR / "src" / "caller" / "cnv_hybrid.rs"
PLAN_WORK = ZN_DIR / "plan_work"  # read-only: tables are opened by path, nothing is run or imported from there

MADEUP_FILES = (
    "madeup.bam", "madeup.bam.bai", "expected.tsv", "expected_mutant_dup_counted.tsv",
    "expected_mutant_room_ge.tsv", "probe.bam", "probe.bam.bai", "probe.tsv",
)


def run_madeup(bin_path, out_dir):
    r = subprocess.run([str(bin_path), str(out_dir)], capture_output=True, text=True)
    assert r.returncode == 0, f"noise_madeup failed ({r.returncode}):\n{r.stderr}"
    return r


def run_counts(bin_path, bam, sample, out):
    return subprocess.run(
        [str(bin_path), "--bam", str(bam), "--sample", sample, "--out", str(out)],
        capture_output=True, text=True,
    )
