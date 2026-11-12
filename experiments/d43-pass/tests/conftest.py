"""Fixtures of the D43 PASS test tests (made-up data only; nothing here touches a real BAM)."""
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

_HERE = Path(__file__).resolve().parent
D43_DIR = _HERE.parent
ZN_TESTS = D43_DIR.parent / "zone-noise" / "tests"
for _p in (ZN_TESTS, ZN_TESTS.parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from helpers import CRATE_DIR  # noqa: E402


@pytest.fixture(scope="session")
def rm():
    """The run.py module (its directory name has a hyphen, so it is loaded by path)."""
    spec = importlib.util.spec_from_file_location("d43_run", D43_DIR / "run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["d43_run"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def bins():
    """Build cyrius-rs and evidence_numbers once; a build failure is a test failure."""
    cmd = ["cargo", "build", "--release", "--bin", "cyrius-rs", "--example", "evidence_numbers"]
    r = subprocess.run(cmd, cwd=CRATE_DIR, capture_output=True, text=True)
    assert r.returncode == 0, f"cargo build failed ({r.returncode}):\n{r.stderr}"
    out = {"cyrius": CRATE_DIR / "target" / "release" / "cyrius-rs",
           "numbers": CRATE_DIR / "target" / "release" / "examples" / "evidence_numbers"}
    for k, p in out.items():
        assert p.is_file(), f"{k} missing: {p}"
    return out
