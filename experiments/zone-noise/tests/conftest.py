"""Session fixtures of the zone-noise instrument tests (made-up data only).

The shared helpers and path constants live in `helpers.py` (tests import them from there).
"""
import subprocess
import sys
from pathlib import Path

import pytest

# `import helpers` and `import analysis` work when pytest runs from experiments/zone-noise (or anywhere else).
_TESTS = Path(__file__).resolve().parent
for _p in (_TESTS.parent, _TESTS):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from helpers import CRATE_DIR, MADEUP_FILES, run_counts, run_madeup  # noqa: E402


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
