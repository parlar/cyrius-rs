"""The frozen D43 constants of the evidence table against their source, `experiments/zone-noise/ref_results.json`."""
import hashlib
import json

from helpers import CRATE_DIR

FROZEN = CRATE_DIR / "data" / "evidence_frozen_d43.json"
REF = CRATE_DIR.parent / "experiments" / "zone-noise" / "ref_results.json"


def test_frozen_constants_equal_ref_results():
    frozen = json.loads(FROZEN.read_text())
    raw = REF.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == frozen["source_sha256"]
    d1 = json.loads(raw)["results"]["direction_1"]["directions"]["1"]
    d43 = d1["constants"]["D43"]
    # The frozen file stores floats as strings; parse them and compare exactly (no tolerance).
    assert float(frozen["b_ref"]) == d43["b_ref"]
    assert float(frozen["s_star"]) == d43["s_star"]
    assert float(frozen["cut"]) == d1["cut"]
    assert frozen["m_fit"] == d1["m_fit"]
    assert (frozen["cell"], frozen["direction"]) == ("D43", "1")
    print(f"b_ref {d43['b_ref']!r}, s_star {d43['s_star']!r}, cut {d1['cut']!r}: equal to {REF.name}")
