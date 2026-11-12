"""Session fixtures of the evidence-table tests (made-up data only).

Puts `experiments/zone-noise` (gene_blind, analysis) and its `tests/` (madeup_cohort, helpers) on `sys.path`, and
builds the example programs once. A build failure is a test failure, never a skip.
"""
import subprocess
import sys
from pathlib import Path

import pytest

_HERE = Path(__file__).resolve().parent
ZN_DIR = _HERE.parent.parent / "zone-noise"
for _p in (ZN_DIR, ZN_DIR / "tests"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from helpers import CRATE_DIR  # noqa: E402

EXAMPLES = ("evidence_numbers", "noise_madeup", "noise_counts")


@pytest.fixture(scope="session")
def bins():
    """Build the example programs with `cargo build --release`; return {name: path}."""
    cmd = ["cargo", "build", "--release"] + [x for name in EXAMPLES for x in ("--example", name)]
    r = subprocess.run(cmd, cwd=CRATE_DIR, capture_output=True, text=True)
    assert r.returncode == 0, f"cargo build failed ({r.returncode}):\n{r.stderr}"
    out = {name: CRATE_DIR / "target" / "release" / "examples" / name for name in EXAMPLES}
    for name, path in out.items():
        assert path.is_file(), f"{name} binary missing after build: {path}"
    return out
