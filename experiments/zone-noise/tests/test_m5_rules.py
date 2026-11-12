"""Control M5 (plan section 8): the rules respond. n = the 77 REF rows of `pw/gb_plain147.tsv` (REF by `pw/plan_split.tsv`;
both opened by path) times 0.88, 0.90, 0.95, 1.00 (floats). Four runs of the real `analysis.m5_check`, 2,000 made-up cohorts per band.
Plus the dead-band anchors of plan section 2 (U_max from all 147 rows x 0.98, chi-square and tripwire factors).
"""
import numpy as np

import analysis
from helpers import gb_plain147, plan_halves

RATIOS = (0.88, 0.90, 0.95, 1.00)
RUN_SEEDS = {0.88: 5088, 0.90: 5090, 0.95: 5095, 1.00: 5100}
M5_CELLS = ("A", "B_T", "C_T", "B_P", "C_P", "BC", "D43", "D29")


def ref_table():
    rows = gb_plain147()
    halves = plan_halves()
    ref = [r for r in rows if halves[r["sample"]] == "REF"]
    assert len(ref) == 77, f"{len(ref)} REF rows, expected 77"
    return {c: np.array([float(r[c + "_30"]) for r in ref]) for c in M5_CELLS}


def band_name(row):
    return f"{row['cell']} s={row['s']} {row['kind']} {row['limit']}" + (" (3 shifted by 4 SD)" if row["shift3"] else "")


def test_m5_bands_as_data():
    assert len(analysis.M5_BANDS) == 11
    got = [(b["cell"], b["s"], b["kind"], b["limit"], b["shift3"]) for b in analysis.M5_BANDS]
    assert got == [
        ("C_P", 1.0, ">=", 0.97, False), ("C_P", 1.7, "<=", 0.03, False),
        ("B_P", 0.85, ">=", 0.60, False), ("B_P", 1.0, "<=", 0.20, False),
        ("A", 0.9, ">=", 0.80, False), ("A", 1.2, "<=", 0.05, False),
        ("BC", 1.5, ">=", 0.85, False), ("BC", 1.9, "<=", 0.12, False),
        ("D43", 1.2, ">=", 0.90, False), ("D43", 1.6, "<=", 0.05, False),
        ("D29", 1.0, "in", (0.40, 0.92), True),
    ]


def test_m5_alive_four_runs():
    base = ref_table()
    checked, inside = 0, 0
    for ratio in RATIOS:
        n_ref = {c: v * ratio for c, v in base.items()}
        out = analysis.m5_check(n_ref, cohorts=2000, seed=RUN_SEEDS[ratio])
        assert len(out) == 11
        for row in out:
            assert row["cohorts"] == 2000
            print(f"M5 ratio {ratio:.2f} {band_name(row)}: U_max {row['u_max']:.3f} P(hard) {row['p_hard']:.4f} inside {row['inside']}")
            checked += 1
            inside += bool(row["inside"])
    print(f"M5 band checks {checked}, inside {inside} (4 runs x 11 bands, 2000 cohorts each)")
    assert checked == 44
    assert inside == 44


def test_m5_mutant_rules_land_outside():
    base = ref_table()

    def always_hard(z, ref_mask, umax):
        return np.ones(z.shape[:-1], dtype=bool)

    def never_hard(z, ref_mask, umax):
        return np.zeros(z.shape[:-1], dtype=bool)

    out = analysis.m5_check(base, cohorts=2000, seed=5200, rule=always_hard)
    outside = sorted(band_name(r) for r in out if not r["inside"])
    print(f"M5 mutant always-hard: {len(outside)} of {len(out)} bands outside: {outside}")
    assert len(out) == 11
    assert outside == sorted(band_name(r) for r in out if r["kind"] in ("<=", "in"))
    assert len(outside) == 6
    out = analysis.m5_check(base, cohorts=2000, seed=5201, rule=never_hard)
    outside = sorted(band_name(r) for r in out if not r["inside"])
    print(f"M5 mutant never-hard: {len(outside)} of {len(out)} bands outside: {outside}")
    assert len(out) == 11
    assert outside == sorted(band_name(r) for r in out if r["kind"] in (">=", "in"))
    assert len(outside) == 6


def test_m5_dead_band_anchors():
    rows = gb_plain147()
    want = {"A": 1.179, "B_T": 1.237, "C_T": 1.551, "B_P": 1.068, "C_P": 1.622, "BC": 1.947, "D43": 1.587, "D29": 1.485}
    got = {c: round(float(analysis.u_max(np.array([float(r[c + "_30"]) for r in rows]) * 0.98)), 3) for c in want}
    print(f"M5 anchors U_max (all 147 rows x 0.98), cells {len(got)}: {got}")
    assert len(got) == 8
    assert got == want
    # chi-square factors at m = 147 through Q1 (chi-square only) on a made-up z with s exactly 1
    x = np.random.default_rng(5300).normal(size=147)
    z = (x - x.mean()) / x.std(ddof=1)
    d = analysis.q1_describe(z)
    assert (round(d["s_lo"], 3), round(d["s_hi"], 3)) == (0.897, 1.129)
    trip = {}
    for m in (77, 70, 147):
        x = np.random.default_rng(5300 + m).normal(size=m)
        trip[m] = round(float(analysis.lower_tripwire((x - x.mean()) / x.std(ddof=1))[0]), 3)
    print(f"M5 anchors chi-square factors at 147: {d['s_lo']:.3f} {d['s_hi']:.3f}; tripwire factors {trip}")
    assert trip == {77: 1.322, 70: 1.342, 147: 1.215}
