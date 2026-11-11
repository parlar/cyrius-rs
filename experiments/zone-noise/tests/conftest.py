"""Session fixtures of the zone-noise instrument tests (made-up data only).

Paths are derived from this file's location: tests/ -> experiments/zone-noise -> repository root.
"""
import subprocess
import sys
from pathlib import Path

import pytest

TESTS_DIR = Path(__file__).resolve().parent
ZN_DIR = TESTS_DIR.parent
REPO_DIR = ZN_DIR.parent.parent
CRATE_DIR = REPO_DIR / "cyrius-rs"
SITE_FILE = CRATE_DIR / "data" / "CYP2D6_SNP_38.txt"

# `import analysis` works when pytest runs from experiments/zone-noise (or anywhere else).
if str(ZN_DIR) not in sys.path:
    sys.path.insert(0, str(ZN_DIR))
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))


@pytest.fixture(scope="session")
def example_bins():
    """Build the two example programs; a build failure is a test failure, not a skip."""
    cmd = ["cargo", "build", "--release", "--example", "noise_counts", "--example", "noise_madeup"]
    r = subprocess.run(cmd, cwd=CRATE_DIR, capture_output=True, text=True)
    assert r.returncode == 0, f"cargo build failed ({r.returncode}):\n{r.stderr}"
    bins = {name: CRATE_DIR / "target" / "release" / "examples" / name for name in ("noise_counts", "noise_madeup")}
    for name, path in bins.items():
        assert path.is_file(), f"{name} binary missing after build: {path}"
    return bins


def run_madeup(bin_path, out_dir):
    r = subprocess.run([str(bin_path), str(out_dir)], capture_output=True, text=True)
    assert r.returncode == 0, f"noise_madeup failed ({r.returncode}):\n{r.stderr}"
    return r


def run_counts(bin_path, bam, sample, out):
    return subprocess.run(
        [str(bin_path), "--bam", str(bam), "--sample", sample, "--out", str(out)],
        capture_output=True, text=True,
    )


MADEUP_FILES = (
    "madeup.bam", "madeup.bam.bai", "expected.tsv", "expected_mutant_dup_counted.tsv",
    "expected_mutant_room_ge.tsv", "probe.bam", "probe.bam.bai", "probe.tsv",
)


@pytest.fixture(scope="session")
def madeup(example_bins, tmp_path_factory):
    """Run noise_madeup into a pytest temp dir; return the paths of its outputs and its stdout."""
    out_dir = tmp_path_factory.mktemp("madeup")
    r = run_madeup(example_bins["noise_madeup"], out_dir)
    paths = {name: out_dir / name for name in MADEUP_FILES}
    for name, path in paths.items():
        assert path.is_file(), f"noise_madeup did not write {name}"
    paths["dir"] = out_dir
    paths["stdout"] = r.stdout
    return paths


@pytest.fixture(scope="session")
def madeup_names(example_bins, madeup, tmp_path_factory):
    """Run noise_counts on madeup.bam; return the path of the names file."""
    out = tmp_path_factory.mktemp("names") / "madeup.names.json.gz"
    r = run_counts(example_bins["noise_counts"], madeup["madeup.bam"], "madeup", out)
    assert r.returncode == 0, f"noise_counts failed ({r.returncode}):\n{r.stderr}"
    assert out.is_file()
    return out
