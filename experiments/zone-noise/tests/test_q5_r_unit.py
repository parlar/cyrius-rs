"""Unit tests of the Q5 cut and alarm count, baseline B0 and the arithmetic of controls R3, R5, R6, R7, R8, R10 and the
PASS gate (plan sections 2 Q5, 4 A4, 8, 9, amendment 1 H1). Made-up numbers only; the gene-blind count tables
`pw/gb_plain147.tsv`, `pw/gb_pos17.tsv` and `pw/plan_split.tsv` are opened by path (file counts, no allele data)."""
import itertools
import json

import numpy as np
import pytest

import analysis
from helpers import PLAN_WORK, gb_plain147, plan_halves, read_tsv

C4 = 3.354   # the k = 4 cut at m_fit = 77 used by the anchors of `pw/lock_r6.out` (plan literal)


def standardised(m, s, seed, mean=0.0):
    """m made-up values with sample mean exactly `mean` and SD (ddof 1) exactly `s`."""
    x = np.random.default_rng(seed).normal(size=m)
    return mean + s * (x - x.mean()) / x.std(ddof=1)


def gb_pos17():
    rows = read_tsv(PLAN_WORK / "gb_pos17.tsv")
    assert len(rows) == 17, f"gb_pos17.tsv has {len(rows)} rows, expected 17"
    return rows


# ---------------------------------------------------------------- cuts, bands, levels (anchors)

def test_c_k_anchors():
    want = {77: [2.792, 3.077, 3.240, 3.354], 61: [2.854, 3.157, 3.331, 3.453], 70: [2.815, 3.107, 3.274, 3.391]}
    checked = 0
    for m_fit, values in want.items():
        for k, v in zip((1, 2, 3, 4), values):
            assert round(analysis.c_k(m_fit, k), 3) == pytest.approx(v, abs=1e-9), (m_fit, k)
            checked += 1
    # the two-decimal values written in plan section 2, Q5
    assert [round(analysis.c_k(77, k), 2) for k in (1, 2, 3, 4)] == [2.79, 3.08, 3.24, 3.35]
    assert [round(analysis.c_k(61, k), 2) for k in (1, 2, 3, 4)] == [2.85, 3.16, 3.33, 3.45]
    # vectorised over m_fit
    np.testing.assert_allclose(analysis.c_k(np.array([77, 61]), 4), [analysis.c_k(77, 4), analysis.c_k(61, 4)])
    print(f"c_k anchors checked: {checked}")
    assert checked == 12


def test_c_k_refuses_degenerate():
    with pytest.raises(ValueError):
        analysis.c_k(1, 4)
    with pytest.raises(ValueError):
        analysis.c_k(77, 0)


def test_sidak_normal_cut_anchors():
    got = [round(analysis.sidak_normal_cut(k), 3) for k in (1, 2, 3, 4)]
    assert got == [2.576, 2.806, 2.934, 3.022]


def test_r5_band_anchors():
    for m, (lo, hi) in {77: (0.757, 1.256), 70: (0.745, 1.269), 147: (0.823, 1.184)}.items():
        got = analysis.r5_band(m)
        assert (round(got[0], 3), round(got[1], 3)) == (lo, hi), m


def test_band_level_anchors():
    assert round(analysis.band_level(4), 5) == 0.00427
    assert [round(analysis.band_level(r), 5) for r in (1, 2, 3)] == [0.01695, 0.00851, 0.00568]
    with pytest.raises(ValueError):
        analysis.band_level(0)


def test_r6_closed_form_anchor():
    rows = gb_plain147()
    want = {"C_P": (0.993, 0.939, 0.795), "C_T": (0.986, 0.905, 0.732),
            "D43": (0.990, 0.925, 0.768), "BC": (1.000, 0.995, 0.958)}
    checked = 0
    for cell, values in want.items():
        n = np.array([float(r[cell + "_30"]) for r in rows]) * 0.98
        assert n.size == 147
        for s, v in zip((1.0, 1.2, 1.4), values):
            pi = analysis.r6_pi(k=n / 2, n=n, b_ref=0.0, s_star=max(1.0, s), s_fit=s, cut=C4)
            assert pi.shape == (147,)
            assert round(float(pi.mean()), 3) == pytest.approx(v, abs=1e-9), (cell, s, float(pi.mean()))
            checked += 1
    print(f"R6 closed-form anchors checked: {checked} (147 rows each)")
    assert checked == 12


def test_r7_expected_misses_anchor():
    rows = gb_pos17()
    want = {1.0: {"A": 2.6, "B_T": 2.4, "C_T": 0.2, "D43": 0.2},
            1.2: {"A": 6.7, "B_T": 6.5, "C_T": 1.7, "D43": 1.5},
            1.4: {"A": 10.2, "B_T": 10.1, "C_T": 4.7, "D43": 4.3}}
    checked = 0
    for s, cells in want.items():
        for cell, v in cells.items():
            n = np.array([float(r[cell + "_30"]) for r in rows]) * 0.98
            pi = analysis.r7_pi(n=n, s_star=s, s_fit=s, cut=C4)
            assert pi.shape == (17,)
            assert round(float((1 - pi).sum()), 1) == pytest.approx(v, abs=1e-9), (cell, s)
            checked += 1
    print(f"R7 expected-miss anchors checked: {checked} (17 positives each)")
    assert checked == 12


def test_power_refuses_bad_variance():
    with pytest.raises(ValueError):            # 0.889 + s^2 - 1 < 0 for s below 0.334
        analysis.r7_pi(n=np.array([300.0]), s_star=1.0, s_fit=0.3, cut=C4)
    with pytest.raises(ValueError):            # n' = n - k/2 must be positive
        analysis.r6_pi(k=np.array([10.0]), n=np.array([0.0]), b_ref=0.0, s_star=1.0, s_fit=1.0, cut=C4)


# ---------------------------------------------------------------- the Poisson-binomial band

def brute_pmf(p):
    out = np.zeros(len(p) + 1)
    for bits in itertools.product((0, 1), repeat=len(p)):
        out[sum(bits)] += np.prod([x if b else 1 - x for x, b in zip(p, bits)])
    return out


def brute_band(p, level):
    cdf = np.cumsum(brute_pmf(p))
    lo = next(j for j in range(len(cdf)) if cdf[j] >= level / 2 - 1e-15)
    hi = next(j for j in range(len(cdf)) if cdf[j] >= 1 - level / 2 - 1e-15)
    return lo, hi


def test_poisson_binomial_against_brute_force():
    rng = np.random.default_rng(404)
    cases = 0
    for size in (1, 2, 3, 5, 8):
        for _ in range(4):
            p = rng.random(size)
            np.testing.assert_allclose(analysis.poisson_binomial_pmf(p), brute_pmf(p), atol=1e-14)
            for level in (0.00427, 0.05, 0.3):
                assert analysis.pb_band(p, level) == brute_band(p, level), (p, level)
            cases += 1
    print(f"Poisson-binomial cases against brute force: {cases}")
    assert cases == 20


def test_pb_band_ties_at_the_level():
    # p = 1/2, 1/2: cdf 0.25, 0.75, 1. level 0.5: level/2 = 0.25 is met at j = 0 (tie), 1 - 0.25 = 0.75 at j = 1 (tie)
    assert analysis.pb_band([0.5, 0.5], 0.5) == (0, 1)
    # p = 1/2 x 3: cdf 1/8, 4/8, 7/8, 1
    assert analysis.pb_band([0.5] * 3, 0.25) == (0, 2)     # ties: 0.125 at j = 0, 0.875 at j = 2
    assert analysis.pb_band([0.5] * 3, 0.26) == (1, 2)     # 0.13 not met at 0; 0.87 met at 2
    assert analysis.pb_band([0.5] * 3, 0.24) == (0, 3)     # 0.12 met at 0; 0.88 not met before 3
    # all p = 1: the count is n for sure
    assert analysis.pb_band([1.0] * 5, 0.00427) == (5, 5)
    assert analysis.pb_band([0.0] * 5, 0.00427) == (0, 0)


def test_pb_refuses_bad_p():
    with pytest.raises(ValueError):
        analysis.poisson_binomial_pmf([0.5, 1.2])
    with pytest.raises(ValueError):
        analysis.poisson_binomial_pmf([0.5, np.nan])


# ---------------------------------------------------------------- the cross-fit

def crossfit_case():
    """k = 2 rows, m = 12, REF = samples 0-5. Carriers: row 0 {1, 8}, row 1 {2, 3}. Huge values make alarms certain."""
    row0 = [0.1, 1e5, 0.3, 5000, -0.2, 0.5, 0.2, 5000, 1e5, -0.4, 0.6, -0.1]
    row1 = [0.2, -0.3, 1e5, 0.4, -5000, 0.1, -0.2, 0.3, 0.5, 0.0, -0.5, 0.7]
    z = np.array([row0, row1])
    ref = np.arange(12) < 6
    car = np.zeros((2, 12), dtype=bool)
    car[0, [1, 8]] = True
    car[1, [2, 3]] = True
    return z, ref, car


def test_crossfit_carriers_fit_sets_and_count():
    z, ref, car = crossfit_case()
    out = analysis.crossfit(z, ref, car)
    d1, d2 = out["directions"]
    assert (d1["direction"], d2["direction"]) == (1, 2)
    # fit sets: the fit half's non-carriers of the row's own cell
    fit_sets = {(1, 0): [0, 2, 3, 4, 5], (1, 1): [0, 1, 4, 5], (2, 0): [6, 7, 9, 10, 11], (2, 1): [6, 7, 8, 9, 10, 11]}
    for (d, r), idx in fit_sets.items():
        dd = out["directions"][d - 1]
        b, s_star = analysis.fit_robust(z[r, idx])
        assert dd["fit_sizes"][r] == len(idx)
        assert dd["b_ref"][r] == pytest.approx(float(b))
        assert dd["s_star"][r] == pytest.approx(float(s_star))
        assert dd["s_fit"][r] == pytest.approx(float(analysis.spread(z[r, idx])))
    # m_fit is the smallest fit set among the rows, per direction; the cut is c_k(m_fit, k)
    assert d1["m_fit"] == 4 and d2["m_fit"] == 5
    assert d1["cut"] == pytest.approx(analysis.c_k(4, 2))
    assert d2["cut"] == pytest.approx(analysis.c_k(5, 2))
    # alarms: direction 1 scores TEST (7 plain, 8 carrier); direction 2 scores REF (4 plain; 1, 2, 3 carriers)
    assert np.flatnonzero(d1["alarm"]).tolist() == [7, 8]
    assert np.flatnonzero(d2["alarm"]).tolist() == [1, 2, 3, 4]
    assert np.flatnonzero(out["in_A"]).tolist() == [0, 4, 5, 6, 7, 9, 10, 11]
    assert int(out["A"]) == 2                    # samples 7 and 4
    assert int(out["carrier_alarms"]) == 4       # 8, 1, 2, 3: listed apart, not in A
    # sample 3 is a carrier of row 1 only and alarms on row 0: still out of A
    assert not out["in_A"][3] and d2["alarm"][3]


def test_crossfit_leading_axes_match_single_runs():
    z, ref, car = crossfit_case()
    zz = np.stack([z, 2.0 * z + 1.0, -z])
    out = analysis.crossfit(zz, ref, car)
    assert out["A"].shape == (3,)
    for i in range(3):
        one = analysis.crossfit(zz[i], ref, car)
        assert int(out["A"][i]) == int(one["A"])
        for d in (0, 1):
            np.testing.assert_array_equal(out["directions"][d]["alarm"][i], one["directions"][d]["alarm"])
            np.testing.assert_allclose(out["directions"][d]["b_ref"][i], one["directions"][d]["b_ref"])


def test_crossfit_refuses_degenerate():
    z, ref, car = crossfit_case()
    bad = z.copy()
    bad[0, 3] = np.nan
    with pytest.raises(ValueError):
        analysis.crossfit(bad, ref, car)
    car2 = car.copy()
    car2[1, [0, 1, 4]] = True          # row 1 leaves 1 non-carrier in REF
    with pytest.raises(ValueError):
        analysis.crossfit(z, ref, car2)
    with pytest.raises(ValueError):
        analysis.crossfit(z, ref[:-1], car)


def test_crossfit_cut_function_is_pluggable():
    z, ref, car = crossfit_case()
    out = analysis.crossfit(z, ref, car, cut_fn=lambda m, k: analysis.sidak_normal_cut(k))
    assert out["directions"][0]["cut"] == pytest.approx(analysis.sidak_normal_cut(2))


# ---------------------------------------------------------------- K_ref

ROWS7 = ("A", "B_T", "C_T", "B_P", "C_P", "BC", "D43")


def kref_input(hard_cells):
    z = {c: standardised(77, 0.9 if c in hard_cells else 2.0, seed=300 + i) for i, c in enumerate(ROWS7)}
    z["D29"] = standardised(77, 5.0, seed=399)     # not a K_ref candidate: row D is D43
    return z, {c: 1.3 for c in list(ROWS7) + ["D29"]}


def test_k_ref_rows_each_cascade_step():
    cases = [
        (set(ROWS7), 1, ["A", "B_P", "C_P", "D43"]),
        (set(ROWS7) - {"B_P"}, 2, ["A", "B_T", "C_T", "D43"]),
        ({"BC", "D43", "C_T", "C_P"}, 3, ["BC", "D43"]),
        ({"A"}, 4, ["A"]),
        ({"D43", "B_T", "C_P"}, 4, ["D43"]),
    ]
    for hard, step, rows in cases:
        z, um = kref_input(hard)
        out = analysis.k_ref_rows(z, um)
        assert {c for c in ROWS7 if out["verdicts"][c]["verdict"] == "hard"} == hard
        assert out["layout"]["step"] == step
        assert out["rows"] == rows
        assert out["no_row"] is False
        assert "D29" not in out["verdicts"]
        json.dumps(out, sort_keys=True)
    print(f"K_ref cascade cases checked: {len(cases)}")
    assert len(cases) == 5


def test_k_ref_rows_empty_is_no_row():
    z, um = kref_input(set())
    out = analysis.k_ref_rows(z, um)
    assert out["rows"] == [] and out["no_row"] is True and out["layout"]["step"] == 4


def test_k_ref_rows_needs_every_row():
    z, um = kref_input(set(ROWS7))
    del z["BC"]
    with pytest.raises(ValueError):
        analysis.k_ref_rows(z, um)


# ---------------------------------------------------------------- Q5 decision, B0, cohort entry

def test_q5_decision():
    assert analysis.Q5_NOT_REFUTED_MAX == 4 and analysis.Q5_REFUTED_MIN == 5 and analysis.Q5_ENDS_MIN == 8
    got = {a: analysis.q5_decision(a)["decision"] for a in (0, 4, 5, 7, 8, 12)}
    assert got == {0: "not refuted", 4: "not refuted", 5: "the 1 % budget is refuted", 7: "the 1 % budget is refuted",
                   8: "the idea ends", 12: "the idea ends"}
    assert analysis.q5_decision(8)["refuted"] is True and analysis.q5_decision(7)["ends"] is False


def test_b0_alarms_hand_table():
    cut = analysis.sidak_normal_cut(2)                    # 2.806
    z = np.array([[2.9, 0.0, 0.0, 0.0, -3.0, 5.0, 0.0],
                  [0.0, 2.7, 0.0, 2.81, 0.0, 0.0, 0.0]])
    car = np.zeros((2, 7), dtype=bool)
    car[1, 5] = True                                      # sample 5 alarms but is a carrier: out
    out = analysis.b0_alarms(z, car)
    assert out["cut"] == pytest.approx(cut)
    assert np.flatnonzero(out["alarm"]).tolist() == [0, 3, 4]
    assert int(out["count"]) == 3
    # no fit: shifting every value does not move the cut or the constants
    out2 = analysis.b0_alarms(np.stack([z, z + 10.0]), car)
    assert out2["count"].tolist() == [3, 6]


def test_calibration_earns_its_place():
    assert analysis.calibration_earns_place(b0_count=7, a_count=3) is True
    assert analysis.calibration_earns_place(b0_count=6, a_count=3) is False


def test_q5_cohort_no_row_and_run():
    ids = [f"S{i:02d}" for i in range(12)]
    z, ref, car = crossfit_case()
    zc = {"A": z[0], "D43": z[1]}
    carriers = {"A": {"S01", "S08"}, "D43": {"S02", "S03"}}
    none = analysis.q5_cohort([], zc, ids, ref, carriers)
    assert none["status"] == "no row" and none["Q5"] == "no row" and none["B0"] == "no row"
    out = analysis.q5_cohort(["A", "D43"], zc, ids, ref, carriers)
    json.dumps(out, sort_keys=True)
    assert out["status"] == "run" and out["A"] == 2 and out["decision"]["decision"] == "not refuted"
    assert out["directions"]["1"]["alarms"] == ["S07"] and out["directions"]["1"]["carrier_alarms"] == ["S08"]
    assert out["directions"]["2"]["alarms"] == ["S04"]
    assert out["directions"]["2"]["carrier_alarms"] == ["S01", "S02", "S03"]
    assert out["directions"]["1"]["constants"]["D43"]["fit_size"] == 4 and out["directions"]["1"]["m_fit"] == 4
    assert out["m_in_A"] == 8
    # B0: one pass, b = 0, s = 1; every non-carrier of every K_ref cell
    assert out["B0"]["cut"] == pytest.approx(analysis.sidak_normal_cut(2))
    assert out["B0"]["alarms"] == ["S04", "S07"]
    assert out["calibration_earns_place"] is False
    with pytest.raises(ValueError):          # a K_ref cell without a carrier list is an error, not "no carriers"
        analysis.q5_cohort(["A", "D43"], zc, ids, ref, {"A": set()})


# ---------------------------------------------------------------- R3

def test_r3_check_clauses():
    n_gb = np.full(5, 200.0)
    ok = analysis.r3_check(np.array([190, 188, 192, 190, 190.0]), n_gb, np.zeros(5, bool))
    assert ok["alive"] and ok["median"] == pytest.approx(0.95) and ok["m_plain"] == 5
    # median below 0.88
    low = analysis.r3_check(np.array([170, 168, 172, 170, 170.0]), n_gb, np.zeros(5, bool))
    assert not low["alive"] and not low["median_in_range"] and low["above_1"] == [] and low["below_median"] == []
    # a plain ratio above 1.00
    up = analysis.r3_check(np.array([190, 188, 192, 190, 201.0]), n_gb, np.zeros(5, bool))
    assert not up["alive"] and up["above_1"] == [4] and up["median_in_range"]
    # a plain sample too far below: 0.75 < 0.95 - max(5*sqrt(0.95*0.05/200), 0.06) = 0.873
    far = analysis.r3_check(np.array([190, 188, 192, 190, 150.0]), n_gb, np.zeros(5, bool))
    assert not far["alive"] and far["below_median"] == [4] and far["above_1"] == []
    # positives: far below does not fail and does not enter the median; above 1.00 fails
    pos = np.array([False] * 5 + [True] * 6)
    nv = np.array([190, 188, 192, 190, 190] + [100.0] * 6)
    ng = np.full(11, 200.0)
    p_ok = analysis.r3_check(nv, ng, pos)
    assert p_ok["alive"] and p_ok["median"] == pytest.approx(0.95) and p_ok["m_positive"] == 6
    nv2 = nv.copy()
    nv2[7] = 202.0
    p_up = analysis.r3_check(nv2, ng, pos)
    assert not p_up["alive"] and p_up["above_1"] == [7] and p_up["below_median"] == []
    # the 0.06 floor binds near r = 1: 5*sqrt(0.99*0.01/200) = 0.035 < 0.06
    near = analysis.r3_check(np.array([198, 198, 198, 198, 188.0]), n_gb, np.zeros(5, bool))   # 0.05 below: inside floor
    assert near["alive"]
    near2 = analysis.r3_check(np.array([198, 198, 198, 198, 184.0]), n_gb, np.zeros(5, bool))  # 0.07 below
    assert not near2["alive"] and near2["below_median"] == [4]
    json.dumps(near2, sort_keys=True)


def test_r3_refuses_degenerate():
    with pytest.raises(ValueError):
        analysis.r3_check(np.array([1.0, 2.0]), np.array([0.0, 2.0]), np.zeros(2, bool))
    with pytest.raises(ValueError):
        analysis.r3_check(np.array([1.0, 2.0]), np.array([2.0, 2.0]), np.ones(2, bool))   # no plain sample


# ---------------------------------------------------------------- R5

def test_r5_stat_hand_numbers():
    z_w, sd = analysis.r5_stat(np.array([30, 25, 20]), np.array([50, 50, 50]),
                               np.array([20, 25, 30]), np.array([50, 50, 50]))
    np.testing.assert_allclose(z_w, [2.0, 0.0, -2.0])          # (0.6 - 0.4)/sqrt(0.25*0.04) = 2
    assert sd == pytest.approx(2.0)
    with pytest.raises(ValueError):
        analysis.r5_stat(np.array([1]), np.array([0]), np.array([1]), np.array([2]))


def test_r5_verdicts():
    lo, hi = analysis.r5_band(77)
    assert analysis.r5_verdict(lo - 0.01, 77)["verdict"] == "lower tripwire"
    assert analysis.r5_verdict(lo - 0.01, 77)["stop"] is True
    assert analysis.r5_verdict(hi + 0.01, 77)["verdict"] == "within-sample"
    assert analysis.r5_verdict(hi + 0.01, 77)["stop"] is False
    assert analysis.r5_verdict(1.0, 77)["verdict"] == "alive"
    with pytest.raises(ValueError):
        analysis.r5_verdict(float("nan"), 77)


# ---------------------------------------------------------------- R6 on a made-up cohort with the plant applied to the tables

def madeup_r6_cohort(seed, cell="C_P"):
    """147 made-up samples with n from `pw/gb_plain147.tsv` x 0.98 (rounded), halves from `pw/plan_split.tsv`, true s = 1
    (pure counting). Every voter is a made-up name of 16 hexadecimal characters; the table-level plant drops every D6
    voter with analysis.plant_drop(name) (the real hash), as S3/S4 do on the kept names."""
    rows = gb_plain147()
    halves = plan_halves()
    ids = [r["sample"] for r in rows]
    ref = np.array([halves[i] == "REF" for i in ids])
    n = np.round(np.array([float(r[cell + "_30"]) for r in rows]) * 0.98).astype(int)
    rng = np.random.default_rng(seed)
    k = rng.binomial(n, 0.5)
    k_plant = np.empty_like(k)
    for i in range(n.size):
        words = rng.integers(0, 2**63, size=k[i], dtype=np.int64)
        names = [f"{int(w):016x}" for w in words]
        k_plant[i] = k[i] - sum(1 for nm in names if analysis.plant_drop(nm))
    n_plant = n - (k - k_plant)
    return ids, ref, {"k": k, "n": n, "k_plant": k_plant, "n_plant": n_plant}


def test_r6_made_up_cohort_correct_inside_wrong_outside():
    alive_ok, alive_bad, checks = 0, 0, 0
    for seed in range(6100, 6110):
        ids, ref, t = madeup_r6_cohort(seed)
        assert len(ids) == 147 and int(ref.sum()) == 77
        q5 = analysis.q5_cohort(["C_P"], {"C_P": analysis.z_score(t["k"], t["n"])}, ids, ref, {"C_P": set()})
        good = analysis.r6_cohort(q5, {"C_P": t}, ids, ref)
        wrong = {"k": t["k"], "n": t["n"], "k_plant": t["k"], "n_plant": t["n"]}   # planted z computed without the plant
        bad = analysis.r6_cohort(q5, {"C_P": wrong}, ids, ref)
        json.dumps(good, sort_keys=True)
        assert good["level"] == pytest.approx(analysis.band_level(1))
        for d, scored in (("1", 70), ("2", 77)):
            g = good["rows"]["C_P"]["directions"][d]
            b = bad["rows"]["C_P"]["directions"][d]
            assert g["n_scored"] == scored and b["n_scored"] == scored
            assert g["lo"] == b["lo"] and g["hi"] == b["hi"]          # the band reads the unplanted k and n only
            alive_ok += g["alive"]
            alive_bad += b["alive"]
            assert b["flags"] < b["lo"]                               # the wrong pipeline lands below the band
            checks += 1
    print(f"R6 made-up cohorts: {checks} direction checks; correct pipeline alive {alive_ok}, "
          f"planted-z-without-plant alive {alive_bad}")
    assert checks == 20
    assert alive_ok >= 18
    assert alive_bad == 0


def test_r6_label_one_mean_reading():
    """Amendment 1 H1: the label is one mean of pi over all planted samples of the row; the one-direction means are
    printed only."""
    ids, ref, t = madeup_r6_cohort(6200)
    q5 = analysis.q5_cohort(["C_P"], {"C_P": analysis.z_score(t["k"], t["n"])}, ids, ref, {"C_P": set()})
    row = analysis.r6_cohort(q5, {"C_P": t}, ids, ref)["rows"]["C_P"]
    lab = row["label"]
    assert set(lab) == {"direction_1", "direction_2", "pooled", "reading", "labelled"}
    assert lab["reading"] == analysis.LABEL_READING == "one mean over all planted samples of the row"
    assert lab["labelled"] is lab["pooled"]["below_0_9"]
    assert analysis.LABEL_PI == 0.9 and lab["labelled"] is bool(lab["pooled"]["mean_pi"] < 0.9)
    p1 = np.array(row["directions"]["1"]["pi"])
    p2 = np.array(row["directions"]["2"]["pi"])
    assert lab["direction_1"]["mean_pi"] == pytest.approx(p1.mean())
    assert lab["direction_2"]["mean_pi"] == pytest.approx(p2.mean())
    assert lab["pooled"]["mean_pi"] == pytest.approx(np.concatenate([p1, p2]).mean())
    for key in ("direction_1", "direction_2", "pooled"):
        assert lab[key]["below_0_9"] == (lab[key]["mean_pi"] < 0.9)
    assert row["alive"] == (row["directions"]["1"]["alive"] and row["directions"]["2"]["alive"])


def test_r6_r7_cohort_no_row():
    none = analysis.q5_cohort([], {}, ["S0"], np.array([True]), {})
    assert analysis.r6_cohort(none, {}, ["S0"], np.array([True]))["status"] == "no row"
    assert analysis.r7_cohort(none, {}, [])["status"] == "no row"


# ---------------------------------------------------------------- R7

def r7_setup(n_fire):
    """A made-up plain cohort (147 normal z, s = 1, K_ref = [C_T]) and 17 positives with n = 300: k = 100 (f = 1/3,
    the right claim gives z_c = 0) except `n_fire` positives with k = 150 (z_c = 6.1)."""
    ids = [f"P{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    q5 = analysis.q5_cohort(["C_T"], {"C_T": standardised(147, 1.0, seed=777)}, ids, ref, {"C_T": set()})
    k = np.full(17, 100)
    k[:n_fire] = 150
    pos_ids = [f"Q{i:02d}" for i in range(17)]
    return q5, {"C_T": {"k": k, "n": np.full(17, 300)}}, pos_ids


def test_r7_right_claim_three_dead_two_alive():
    for n_fire, alive in ((2, True), (3, False)):
        q5, tab, pos_ids = r7_setup(n_fire)
        out = analysis.r7_cohort(q5, tab, pos_ids)
        json.dumps(out, sort_keys=True)
        assert out["right_claim"]["n_fire"] == n_fire
        assert out["right_claim"]["fired"] == pos_ids[:n_fire]
        assert out["right_claim"]["alive"] is alive


def test_r7_wrong_claim_numbers():
    q5, tab, pos_ids = r7_setup(2)
    out = analysis.r7_cohort(q5, tab, pos_ids)
    d1 = q5["directions"]["1"]
    b, s_star, cut = d1["constants"]["C_T"]["b_ref"], d1["constants"]["C_T"]["s_star"], d1["cut"]
    z = analysis.z_score(tab["C_T"]["k"], tab["C_T"]["n"])
    zp = (z - b) / s_star
    row = out["rows"]["C_T"]
    assert row["flags"] == int((np.abs(zp) > cut).sum()) == 15
    assert row["min_ratio"] == pytest.approx(float(np.min(np.abs(zp)) / cut))
    pi = analysis.r7_pi(n=tab["C_T"]["n"], s_star=s_star, s_fit=d1["constants"]["C_T"]["s_fit"], cut=cut)
    assert row["mean_pi"] == pytest.approx(float(pi.mean()))
    assert row["label_cannot_see_deletion"] == (row["mean_pi"] < 0.9)
    assert (row["lo"], row["hi"]) == analysis.pb_band(pi, analysis.band_level(1))
    assert row["alive"] == (row["lo"] <= row["flags"] <= row["hi"])
    assert out["n_flagged_any_row"] == 15


# ---------------------------------------------------------------- R8, R10

def test_r8_paired_jackknife_matches_definition():
    u = standardised(100, 1.0, seed=808)
    n30 = 100.0 + 40.0 * np.sin(np.arange(100.0))     # n varies by sample: the leave-one-out n_bar must move with i
    n30 = n30 * 100.0 / n30.mean()                    # mean exactly 100
    n_nat = 2.0 * n30                                 # mean 200
    # (1.5^2 - 1)/100 = 0.0125 = (s_nat^2 - 1)/200 at s_nat^2 = 3.5: d = 0, alive
    a = analysis.r8_check(1.5 * u, n30, np.sqrt(3.5) * u, n_nat)
    assert a["d"] == pytest.approx(0.0, abs=1e-15) and a["alive"] is True
    # s30 = 2, s_nat = 1: d = 0.03, far from 0 against its SE: dead
    z30, z_nat = 2.0 * u, standardised(100, 1.0, seed=809)
    b = analysis.r8_check(z30, n30, z_nat, n_nat)
    m = 100
    d_i = np.array([(np.delete(z30, i).var(ddof=1) - 1) / np.delete(n30, i).mean()
                    - (np.delete(z_nat, i).var(ddof=1) - 1) / np.delete(n_nat, i).mean() for i in range(m)])
    se = np.sqrt((m - 1) / m * np.sum((d_i - d_i.mean()) ** 2))
    assert b["d"] == pytest.approx(0.03)
    assert b["se_jk"] == pytest.approx(se, rel=1e-10)
    assert b["alive"] is False and abs(b["d"]) > 3 * b["se_jk"]
    with pytest.raises(ValueError):
        analysis.r8_check(z30[:5], n30[:4], z_nat[:5], n_nat[:5])


def test_r10_leave_out_hand_array():
    z = np.array([0, 1, -1, 0.5, -0.5, 10, -6, 4, 0.2, -0.2, 0.1, 3.0])
    carrier = np.zeros(12, bool)
    carrier[6] = True
    ids = [f"S{i}" for i in range(12)]
    out = analysis.r10_leave_out(z, carrier, ids)
    json.dumps(out, sort_keys=True)
    assert out["s_top1_out"] == pytest.approx(float(np.delete(z, [5]).std(ddof=1)))
    assert out["s_top3_out"] == pytest.approx(float(np.delete(z, [5, 6, 7]).std(ddof=1)))
    top = out["top10"]
    assert len(top) == 10
    dev = np.abs(z - z.mean())
    assert [t["index"] for t in top] == np.argsort(-dev, kind="stable")[:10].tolist()
    assert top[0]["id"] == "S5" and top[1]["carrier"] is True and top[0]["carrier"] is False
    share, _ = analysis.top3_share(z)
    assert out["top3_share"] == pytest.approx(float(share)) and out["top3_flag"] == bool(share > 0.21)
    assert out["top3_flag"] is True


# ---------------------------------------------------------------- the PASS gate

def expected_pass(row):
    """The plan's Q5 gate (section 2) with amendment 1 H1, read from the printed conditions."""
    c = row["conditions"]
    return bool(c["in_k_ref"] and c["hard_final"] and c["A_le_4"] and c["r6_band_alive_direction_1"]
                and c["r6_band_alive_direction_2"] and not c["r6_labelled_cannot_see_deletion"] and c["r7_i_band_alive"]
                and c["r7_ii_alive"] and not c["r7_label_cannot_see_deletion"] and not c["d_row_display_only"]
                and c["ref_layout_equals_pooled"] in (True, "not applicable"))


def test_pass_gate_on_a_made_up_cohort():
    ids, ref, t = madeup_r6_cohort(6300, cell="D43")
    z = {"D43": analysis.z_score(t["k"], t["n"])}
    q5 = analysis.q5_cohort(["D43"], z, ids, ref, {"D43": set()})
    r6 = analysis.r6_cohort(q5, {"D43": t}, ids, ref)
    pos = {"D43": {"k": np.full(17, 100), "n": np.full(17, 300)}}
    r7 = analysis.r7_cohort(q5, pos, [f"Q{i}" for i in range(17)])
    lay = layout_at_step(4)
    for q4 in ("D43", "D29"):
        gate = analysis.pass_gate(["D43"], {"D43": True}, q5, r6, r7, q4, lay, lay)
        json.dumps(gate, sort_keys=True)
        assert len(gate["rows"]) == 1
        row = gate["rows"][0]
        c = row["conditions"]
        assert row["may_touch_pass"] is expected_pass(row)
        assert (row["reason"] == analysis.GATE_HOLDS) is row["may_touch_pass"]
        if q4 == "D29":
            assert row["may_touch_pass"] is False and "d_row_display_only" in row["reason"]
        assert c["r6_labelled_cannot_see_deletion"] == r6["rows"]["D43"]["label"]["labelled"]
        assert c["in_k_ref"] is True and c["hard_final"] is True
        assert c["A_le_4"] == (q5["A"] <= 4)
        assert c["r6_band_alive_direction_1"] == r6["rows"]["D43"]["directions"]["1"]["alive"]
        assert c["r6_band_alive_direction_2"] == r6["rows"]["D43"]["directions"]["2"]["alive"]
        assert c["r7_i_band_alive"] == r7["rows"]["D43"]["alive"]
        assert c["r7_label_cannot_see_deletion"] == r7["rows"]["D43"]["label_cannot_see_deletion"]
        for key in ("direction_1", "direction_2", "pooled"):
            assert c[f"r6_label_{key}_below_0_9"] == r6["rows"]["D43"]["label"][key]["below_0_9"]
        assert c["d_row_display_only"] == (q4 == "D29")
    none = analysis.pass_gate([], {}, {"status": "no row"}, {"status": "no row"}, {"status": "no row"}, "D43", lay, lay)
    assert none["status"] == "no row" and none["rows"] == []


# ---------------------------------------------------------------- fixes after review 1

def layout_at_step(step):
    """The q2_cascade layout of a given step (hard cells chosen so that the walk stops there)."""
    hard = {1: set(ROWS7), 2: set(ROWS7) - {"B_P"}, 3: {"BC"}, 4: {"A", "D43"}}[step]
    lay = analysis.q2_cascade({c: c in hard for c in ROWS7})
    assert lay["step"] == step
    return lay


def gate_setup(cells, n_fire=0, seed=6400):
    """A made-up cohort with K_ref = cells (no carriers), its Q5, R6 and R7 (17 positives, n = 300, k = 100 except
    `n_fire` with k = 150 that fire on the right claim)."""
    tables, z = {}, {}
    for i, cell in enumerate(cells):
        ids, ref, t = madeup_r6_cohort(seed + i, cell=cell)
        tables[cell] = t
        z[cell] = analysis.z_score(t["k"], t["n"])
    q5 = analysis.q5_cohort(list(cells), z, ids, ref, {c: set() for c in cells})
    r6 = analysis.r6_cohort(q5, tables, ids, ref)
    k = np.full(17, 100)
    k[:n_fire] = 150
    pos = {c: {"k": k, "n": np.full(17, 300)} for c in cells}
    r7 = analysis.r7_cohort(q5, pos, [f"Q{i:02d}" for i in range(17)])
    return q5, r6, r7


def real_q4_results():
    """Real outputs of analysis.q4_decision on made-up cohorts: one that ends in D43 and one that ends in D29 (rule (a):
    one E outlier of 50 in TEST)."""
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z_E = standardised(147, 1.0, seed=4401)
    z43 = standardised(147, 1.0, seed=4402)
    z29 = standardised(147, 1.0, seed=4403)
    d43 = analysis.q4_decision(z_E, z43, z29, ref, 1.065, ids)
    z_E2 = z_E.copy()
    z_E2[100] = 50.0
    d29 = analysis.q4_decision(z_E2, z43, z29, ref, 1.065, ids)
    assert d43["decision"] == "D43" and d29["decision"] == "D29"
    return {"D43": d43, "D29": d29}


def test_pass_gate_takes_the_real_q4_decision_output():
    q5, r6, r7 = gate_setup(["D43"])
    lay = layout_at_step(4)
    checked = 0
    for word, q4 in real_q4_results().items():
        for given in (q4, word):                  # the dict of q4_decision, or its bare word
            gate = analysis.pass_gate(["D43"], {"D43": True}, q5, r6, r7, given, lay, lay)
            c = gate["rows"][0]["conditions"]
            assert c["d_row_display_only"] is (word == "D29")
            assert gate["rows"][0]["may_touch_pass"] is expected_pass(gate["rows"][0])
            if word == "D29":
                assert gate["rows"][0]["may_touch_pass"] is False
            checked += 1
    print(f"PASS gate with real q4_decision outputs: {checked} cases")
    assert checked == 4


def test_pass_gate_refuses_an_unknown_q4_result():
    q5, r6, r7 = gate_setup(["D43"])
    lay = layout_at_step(4)
    bad = ["d29", "E", "", None, 1, True, {"decision": "E"}, {}, {"rule_a": {}}]
    for b in bad:
        with pytest.raises(ValueError):
            analysis.pass_gate(["D43"], {"D43": True}, q5, r6, r7, b, lay, lay)
    with pytest.raises(ValueError):           # also when K_ref is empty
        analysis.pass_gate([], {}, {"status": "no row"}, {"status": "no row"}, {"status": "no row"}, None, lay, lay)
    print(f"PASS gate refusals of an unknown Q4 result: {len(bad) + 1}")


def test_pass_gate_lists_r7_right_claim_alive():
    lay = layout_at_step(4)
    for n_fire, alive in ((2, True), (3, False)):
        q5, r6, r7 = gate_setup(["D43"], n_fire=n_fire)
        assert r7["right_claim"]["n_fire"] == n_fire
        gate = analysis.pass_gate(["D43"], {"D43": True}, q5, r6, r7, "D43", lay, lay)
        assert gate["rows"][0]["conditions"]["r7_ii_alive"] is alive
        assert gate["rows"][0]["may_touch_pass"] is expected_pass(gate["rows"][0])
        if not alive:
            assert gate["rows"][0]["may_touch_pass"] is False and "r7_ii_alive" in gate["rows"][0]["reason"]


def test_pass_gate_lists_the_layout_condition():
    cells = ["A", "B_P", "C_P", "D43"]
    q5, r6, r7 = gate_setup(cells)
    hard = {c: True for c in cells}
    ref_lay = layout_at_step(1)
    checked = 0
    for pooled_step, same in ((1, True), (2, False), (3, False), (4, False)):
        gate = analysis.pass_gate(cells, hard, q5, r6, r7, "D43", ref_lay, layout_at_step(pooled_step))
        json.dumps(gate, sort_keys=True)
        got = {r["cell"]: r["conditions"]["ref_layout_equals_pooled"] for r in gate["rows"]}
        assert got == {"A": "not applicable", "B_P": same, "C_P": same, "D43": "not applicable"}
        assert all(r["may_touch_pass"] is expected_pass(r) for r in gate["rows"])
        if not same:
            assert all(r["may_touch_pass"] is False for r in gate["rows"] if r["cell"] in ("B_P", "C_P"))
        checked += 1
    print(f"PASS gate layout condition: {checked} pooled layouts against the step-1 reference layout")
    assert checked == 4
    with pytest.raises(ValueError):           # a layout that is not a q2_cascade result
        analysis.pass_gate(cells, hard, q5, r6, r7, "D43", ref_lay, {"step": 1})


def hand_gate_inputs(cells):
    """Hand-built Q5, R6 and R7 results in which every condition of the gate holds for every cell."""
    q5 = {"status": "run", "A": 0}
    r6 = {"status": "run", "rows": {c: {"alive": True, "directions": {"1": {"alive": True}, "2": {"alive": True}},
                                        "label": {"reading": analysis.LABEL_READING, "labelled": False,
                                                  "direction_1": {"below_0_9": False}, "direction_2": {"below_0_9": False},
                                                  "pooled": {"below_0_9": False}}} for c in cells}}
    r7 = {"status": "run", "rows": {c: {"alive": True, "label_cannot_see_deletion": False} for c in cells},
          "right_claim": {"alive": True}}
    return q5, r6, r7


def test_pass_gate_true_only_when_every_condition_holds():
    """Amendment 1 H1: may_touch_pass is True with every condition met, and each single failed condition turns it
    False and is named in the reason."""
    cells = ["A", "B_P", "D43"]
    lay = layout_at_step(1)
    q5, r6, r7 = hand_gate_inputs(cells)
    gate = analysis.pass_gate(cells, {c: True for c in cells}, q5, r6, r7, "D43", lay, lay)
    assert [r["may_touch_pass"] for r in gate["rows"]] == [True, True, True]
    assert all(r["reason"] == analysis.GATE_HOLDS for r in gate["rows"])
    flips = {
        "hard_final": lambda q5, r6, r7, h, q4, pl: h.update(B_P=False),
        "A_le_4": lambda q5, r6, r7, h, q4, pl: q5.update(A=5),
        "r6_band_alive_direction_1": lambda q5, r6, r7, h, q4, pl: r6["rows"]["B_P"]["directions"]["1"].update(alive=False),
        "r6_band_alive_direction_2": lambda q5, r6, r7, h, q4, pl: r6["rows"]["B_P"]["directions"]["2"].update(alive=False),
        "r6_labelled_cannot_see_deletion": lambda q5, r6, r7, h, q4, pl: r6["rows"]["B_P"]["label"].update(labelled=True),
        "r7_i_band_alive": lambda q5, r6, r7, h, q4, pl: r7["rows"]["B_P"].update(alive=False),
        "r7_ii_alive": lambda q5, r6, r7, h, q4, pl: r7["right_claim"].update(alive=False),
        "r7_label_cannot_see_deletion": lambda q5, r6, r7, h, q4, pl: r7["rows"]["B_P"].update(label_cannot_see_deletion=True),
        "d_row_display_only": lambda q5, r6, r7, h, q4, pl: q4.append("D29"),
        "ref_layout_equals_pooled": lambda q5, r6, r7, h, q4, pl: pl.append(layout_at_step(2)),
    }
    target = {"d_row_display_only": "D43"}
    checked = 0
    for name, flip in flips.items():
        q5, r6, r7 = hand_gate_inputs(cells)
        hard, q4, pl = {c: True for c in cells}, [], []
        flip(q5, r6, r7, hard, q4, pl)
        g = analysis.pass_gate(cells, hard, q5, r6, r7, q4[0] if q4 else "D43", lay, pl[0] if pl else lay)
        row = {r["cell"]: r for r in g["rows"]}[target.get(name, "B_P")]
        assert row["may_touch_pass"] is False, name
        assert name in row["reason"] and row["reason"].startswith("fails: "), (name, row["reason"])
        assert row["may_touch_pass"] is expected_pass(row)
        checked += 1
    # the R6 one-direction labels are report only: they do not move the gate
    q5, r6, r7 = hand_gate_inputs(cells)
    r6["rows"]["B_P"]["label"]["direction_1"]["below_0_9"] = True
    g = analysis.pass_gate(cells, {c: True for c in cells}, q5, r6, r7, "D43", lay, lay)
    assert {r["cell"]: r["may_touch_pass"] for r in g["rows"]}["B_P"] is True
    print(f"PASS gate: all conditions met -> True for {len(cells)} rows; single failed conditions checked {checked}, "
          f"each -> False and named; one-direction label alone -> still True")
    assert checked == 10


def test_gate_under_labels():
    cells = ["A", "D43"]
    lay = layout_at_step(4)
    q5, r6, r7 = hand_gate_inputs(cells)
    gate = analysis.pass_gate(cells, {c: True for c in cells}, q5, r6, r7, "D43", lay, lay)
    clean = {"exploratory": False, "exploratory_reason": "", "no_result": [], "verdict_withheld": []}
    assert analysis.gate_under_labels(gate, clean) == gate
    checked = 0
    for key, val in (("exploratory", True), ("no_result", ["R3 dead"]), ("verdict_withheld", ["tripwire"])):
        st = dict(clean, **{key: val})
        out = analysis.gate_under_labels(gate, st)
        assert all(r["may_touch_pass"] is False and key in r["reason"] for r in out["rows"])
        assert all(r["may_touch_pass"] is True for r in gate["rows"]), "the input gate is not changed"
        checked += 1
    print(f"PASS gate under run labels: {checked} labels, each turns every row False")
    assert checked == 3


def test_r5_band_refuses_m_below_2():
    for m in (1, 0, -3, float("nan")):
        with pytest.raises(ValueError):
            analysis.r5_band(m)
        with pytest.raises(ValueError):
            analysis.r5_verdict(1.0, m)       # the stop control never reads a NaN band as "alive"
    assert analysis.r5_band(2)[0] < analysis.r5_band(2)[1]


def test_r5_verdict_refuses_non_finite_sd():
    for sd in (float("nan"), float("inf"), -float("inf")):
        with pytest.raises(ValueError):
            analysis.r5_verdict(sd, 77)


def test_r5_stat_refuses_bad_k():
    n = np.array([50.0, 50.0, 50.0])
    k_ok = np.array([30.0, 25.0, 20.0])
    cases = 0
    for bad_val in (float("nan"), float("inf"), -1.0, 51.0):
        k_bad = k_ok.copy()
        k_bad[1] = bad_val
        with pytest.raises(ValueError):
            analysis.r5_stat(k_bad, n, k_ok, n)
        with pytest.raises(ValueError):
            analysis.r5_stat(k_ok, n, k_bad, n)
        cases += 2
    # the bounds 0 and n are allowed
    z_w, _ = analysis.r5_stat(np.array([0.0, 50.0, 25.0]), n, np.array([50.0, 0.0, 25.0]), n)
    assert np.all(np.isfinite(z_w))
    print(f"r5_stat refusals of a bad k: {cases}")
    assert cases == 8


def test_q5_cohort_reports_unmatched_carrier_ids():
    ids = [f"S{i:02d}" for i in range(12)]
    z, ref, car = crossfit_case()
    zc = {"A": z[0], "D43": z[1]}
    carriers = {"A": {"S01", "S08", "s01", "X99"}, "D43": {"S02", "S03"}}   # two IDs of A match no sample
    out = analysis.q5_cohort(["A", "D43"], zc, ids, ref, carriers)
    json.dumps(out, sort_keys=True)
    assert out["carriers_unmatched"] == {"A": 2, "D43": 0}
    assert out["A"] == 2                      # the unmatched IDs change nothing else
    mat, unmatched = analysis._carrier_matrix(["A", "D43"], ids, carriers)
    np.testing.assert_array_equal(mat, car)
    assert unmatched == {"A": 2, "D43": 0}
