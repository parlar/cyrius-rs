"""Unit tests of the estimators and the decision rules of Q1-Q4 (plan section 2, E7). Made-up numbers only."""
import inspect
import warnings

import numpy as np
import pytest
from scipy import stats as st

import analysis


def standardised(m, s, seed, mean=0.0):
    """m made-up values with sample mean exactly `mean` and SD (ddof 1) exactly `s`."""
    x = np.random.default_rng(seed).normal(size=m)
    return mean + s * (x - x.mean()) / x.std(ddof=1)


# ---------------------------------------------------------------- estimators

def test_z_score_spread_offset():
    k = np.array([60, 50, 40])
    n = np.array([100, 100, 100])
    z = analysis.z_score(k, n)
    np.testing.assert_allclose(z, [2.0, 0.0, -2.0])
    assert analysis.offset(z) == pytest.approx(0.0)
    assert analysis.spread(z) == pytest.approx(2.0)          # ddof 1: sqrt((4 + 0 + 4) / 2)
    zz = np.array([[1.0, 2.0, 3.0], [0.0, 0.0, 3.0]])           # leading axes are cohorts
    np.testing.assert_allclose(analysis.spread(zz), [1.0, np.sqrt(3.0)])
    np.testing.assert_allclose(analysis.offset(zz), [2.0, 1.0])


def test_jackknife_se_matches_definition():
    z = np.random.default_rng(11).normal(0, 1.3, 25)
    m = z.size
    l_i = np.array([np.log(np.delete(z, i).std(ddof=1)) for i in range(m)])
    want = np.sqrt((m - 1) / m * np.sum((l_i - l_i.mean()) ** 2))
    assert analysis.jackknife_se_ln_s(z) == pytest.approx(want, rel=1e-10)
    zz = np.stack([z, 2 * z + 3])                                # scale and shift leave SE of ln s unchanged
    np.testing.assert_allclose(analysis.jackknife_se_ln_s(zz), [want, want], rtol=1e-10)


def test_bounds_match_definition():
    for seed, m in ((12, 30), (13, 147)):
        z = np.random.default_rng(seed).standard_t(4, m)        # heavy tails: the jackknife side can win
        s = z.std(ddof=1)
        se = analysis.jackknife_se_ln_s(z)
        up = max(s * np.sqrt((m - 1) / st.chi2.ppf(0.025, m - 1)), np.exp(np.log(s) + 1.96 * se))
        lo = min(s * np.sqrt((m - 1) / st.chi2.ppf(0.975, m - 1)), np.exp(np.log(s) - 1.96 * se))
        assert analysis.upper_bound(z) == pytest.approx(up, rel=1e-12)
        assert analysis.lower_bound(z) == pytest.approx(lo, rel=1e-12)
        assert analysis.lower_bound(z) < s < analysis.upper_bound(z)


def test_u_max():
    assert analysis.u_max(np.full(50, 400.0)) == pytest.approx(20 / 12)   # equal n: the old s <= sqrt(n)/12
    n = np.arange(100.0, 200.0)
    want = np.sqrt(1 + n.mean() * (1 / 144 - 1 / np.percentile(n, 10)))
    assert analysis.u_max(n) == pytest.approx(want)


def test_fit_robust_floor_at_one():
    b, s_star = analysis.fit_robust(np.array([0.0, 0.1, 0.1, 0.2, 9.0]))
    assert b == pytest.approx(0.1)
    assert s_star == 1.0                                         # 1.4826 * MAD = 0.148 -> floor
    b, s_star = analysis.fit_robust(np.array([-4.0, -2.0, 0.0, 2.0, 4.0]))
    assert b == pytest.approx(0.0)
    assert s_star == pytest.approx(1.4826 * 2.0)


# ---------------------------------------------------------------- flips (E7)

def test_flips_reads_n_only():
    params = list(inspect.signature(analysis.flips).parameters)
    assert params == ["n_ref"], f"flips takes {params}; it must take the n table only"
    n29 = np.array([90.0, 80.0, 70.0, 99.0, 88.0])
    n43 = np.array([100.0, 100.0, 100.0, 100.0, 100.0])
    a = np.array([200.0, 210.0, 220.0, 230.0, 240.0])
    out = analysis.flips({"A": a, "D29": n29, "D43": n43})
    assert out["rho"] == pytest.approx(0.88)
    assert out["T4"] == pytest.approx(1 / np.sqrt(0.88))
    assert sorted(out["cells"]) == ["A", "D29", "D43"]
    assert out["cells"]["A"]["n_bar"] == pytest.approx(220.0)
    assert out["cells"]["A"]["n_q10"] == pytest.approx(np.percentile(a, 10))
    assert out["cells"]["A"]["u_max"] == pytest.approx(analysis.u_max(a))
    with pytest.raises(TypeError):
        analysis.flips({"D29": n29, "D43": n43}, k_ref={})


# ---------------------------------------------------------------- verdicts

def test_pooled_rule_and_one_half_rule():
    ref = np.arange(147) < 77
    # quiet REF half, noisy TEST half: pooled U small enough, but the TEST point estimate is above U_max
    z = np.concatenate([standardised(77, 0.5, 1), standardised(70, 1.3, 2)])
    U = analysis.upper_bound(z)
    umax = 1.25
    assert U <= umax - 0.03 and analysis.spread(z[~ref]) > umax
    assert not analysis.hard_mask(z, ref, umax)
    assert analysis.pooled_verdict(z, ref, umax)["verdict"] == "unresolved"
    # the one-half rule drops the "each half" clause
    assert analysis.hard_mask_one_half(z, umax)
    assert analysis.one_half_verdict(z, umax)["verdict"] == "hard"
    # edge of the 0.03 band (pooled, both halves at s = 1)
    z = np.concatenate([standardised(77, 1.0, 3), standardised(70, 1.0, 4)])
    U = analysis.upper_bound(z)
    assert analysis.hard_mask(z, ref, U + 0.03 + 1e-12)
    assert not analysis.hard_mask(z, ref, U + 0.0299)
    v = analysis.pooled_verdict(z, ref, U + 0.03 + 1e-12)
    assert v["verdict"] == "hard" and v["m"] == 147
    assert v["s_ref"] == pytest.approx(1.0) and v["s_test"] == pytest.approx(1.0)
    # refuted iff L > U_max
    L = analysis.lower_bound(z)
    assert analysis.pooled_verdict(z, ref, L - 1e-9)["verdict"] == "refuted"
    assert analysis.pooled_verdict(z, ref, L + 1e-9)["verdict"] == "unresolved"
    assert analysis.one_half_verdict(z, L - 1e-9)["verdict"] == "refuted"
    # vectorised over cohorts
    zz = np.stack([standardised(147, 1.0, 5), standardised(147, 1.6, 6)])
    np.testing.assert_array_equal(analysis.hard_mask(zz, ref, 1.30), [True, False])
    np.testing.assert_array_equal(analysis.refuted_mask(zz, 1.30), [False, True])


def test_lower_tripwire():
    for m, factor in ((77, 1.322), (70, 1.342), (147, 1.215)):
        value, fires = analysis.lower_tripwire(standardised(m, 1.0, m))
        assert round(float(value), 3) == factor and not fires
    value, fires = analysis.lower_tripwire(standardised(77, 0.75, 7))
    assert value == pytest.approx(0.75 * 1.3217, abs=1e-3) and fires
    value, fires = analysis.lower_tripwire(standardised(77, 1.0 / 1.3216, 8))
    assert value > 1.0 and not fires


# ---------------------------------------------------------------- Q1

def test_q1_describe():
    d = analysis.q1_describe(standardised(147, 1.0, 9))
    assert round(d["s_lo"], 3) == 0.897 and round(d["s_hi"], 3) == 1.129
    assert not d["extra_spread"] and not d["offset"]
    d = analysis.q1_describe(standardised(147, 1.2, 10, mean=0.5))
    assert d["s_lo"] > 1.0 and d["extra_spread"]
    t = st.t.ppf(0.975, 146)
    assert d["b_lo"] == pytest.approx(0.5 - t * 1.2 / np.sqrt(147))
    assert d["offset"]                                           # |b| >= 0.43 and the interval excludes 0
    d = analysis.q1_describe(standardised(147, 1.2, 10, mean=0.42))
    assert not d["offset"]                                       # interval excludes 0, |b| below 0.43
    d = analysis.q1_describe(standardised(10, 3.0, 10, mean=0.5))
    assert d["b_lo"] < 0 and not d["offset"]                     # |b| >= 0.43, interval holds 0


# ---------------------------------------------------------------- Q2 / Q3

ALL7 = ("A", "B_T", "C_T", "B_P", "C_P", "BC", "D43")


def hard_of(*cells):
    return {c: c in cells for c in ALL7}


def test_q2_cascade_steps():
    r = analysis.q2_cascade(hard_of("B_P", "C_P", "B_T", "C_T", "BC"))
    assert (r["step"], r["zones"], r["border"], r["middle"]) == (1, 4, "P", ["B_P", "C_P"])
    assert r["hard_rows"] == ["B_P", "C_P"] and not r["idea_ends"]
    r = analysis.q2_cascade(hard_of("B_P", "B_T", "C_T", "A"))
    assert (r["step"], r["zones"], r["border"], r["middle"]) == (2, 4, "T", ["B_T", "C_T"])
    assert r["hard_rows"] == ["A", "B_T", "C_T"]
    r = analysis.q2_cascade(hard_of("C_P", "C_T", "BC", "D43"))
    assert (r["step"], r["zones"], r["border"], r["middle"]) == (3, 3, None, ["BC"])
    assert r["hard_rows"] == ["BC", "D43"]
    r = analysis.q2_cascade(hard_of("C_P", "C_T", "D43"))
    assert (r["step"], r["border"], r["middle"]) == (4, None, [])
    assert r["hard_rows"] == ["D43"] and not r["idea_ends"]
    r = analysis.q2_cascade(hard_of("B_P", "C_T"))
    assert r["step"] == 4 and r["hard_rows"] == [] and r["idea_ends"]
    with pytest.raises(ValueError):
        analysis.q2_cascade({"A": True})


def test_top3_share():
    z = np.zeros(147)
    z[[5, 40, 100]] = [10.0, -12.0, 8.0]
    share, idx = analysis.top3_share(z)
    assert share == pytest.approx(1.0, abs=0.01)
    assert list(idx) == [40, 5, 100]
    share = analysis.top3_share(standardised(147, 1.0, 14))[0]
    assert share < analysis.TOP3_FLAG


def test_residual_correlation():
    x = standardised(147, 1.0, 15)
    assert analysis.residual_correlation(x, 2 * x + 1) == pytest.approx(1.0)
    assert analysis.residual_correlation(x, -x) == pytest.approx(-1.0)


def test_cell_cohort_variant_driven():
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z = standardised(147, 1.0, 16)
    z[[3, 90, 120]] = [9.0, -10.0, 8.0]
    carriers = {"S003", "S090", "S120", "NOT_IN_USE"}
    out = analysis.cell_cohort(z, ids, ref, 1.3, carriers)
    assert out["all"]["verdict"] != "hard" and out["no_carriers"]["verdict"] == "hard"
    assert out["no_carriers"]["m"] == 144 and out["n_carriers"] == 3
    assert out["variant_driven"] and not out["hard"]
    assert out["top3"]["flag"]
    # largest (z - b)^2 first
    assert [t["id"] for t in out["top3"]["samples"]] == ["S090", "S003", "S120"]
    assert all(t["carrier"] for t in out["top3"]["samples"])
    assert out["q1_all"]["m"] == 147 and out["q1_no_carriers"]["m"] == 144
    for key in ("s", "b", "U", "L", "s_ref", "s_test", "tripwire"):
        assert key in out["all"]
    # the same shifts on non-carriers: not variant-driven
    out = analysis.cell_cohort(z, ids, ref, 1.3, {"S010"})
    assert not out["variant_driven"] and not out["hard"]
    assert not any(t["carrier"] for t in out["top3"]["samples"])
    # a quiet cell is hard, and not variant-driven
    out = analysis.cell_cohort(standardised(147, 1.0, 17), ids, ref, 1.3, set())
    assert out["hard"] and not out["variant_driven"]


# ---------------------------------------------------------------- Q4

def test_q4_decision():
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z29 = standardised(147, 1.2, 18)
    zE = standardised(147, 1.2, 19)
    z43 = np.sqrt(0.88) * z29 + np.sqrt(0.12) * zE
    d = analysis.q4_decision(zE, z43, z29, ref, 1 / np.sqrt(0.88), ids)
    assert d["decision"] == "D43" and not d["rule_a"]["fires"] and not d["rule_b"]["fires"]
    zE2 = zE.copy()
    zE2[100] += 8.0
    d = analysis.q4_decision(zE2, z43, z29, ref, 1 / np.sqrt(0.88), ids)
    assert d["decision"] == "D29" and d["rule_a"]["fires"] and d["rule_a"]["samples"] == ["S100"]
    zE6 = standardised(147, 1.2 * np.sqrt(9), 20)
    z43b = np.sqrt(0.88) * z29 + np.sqrt(0.12) * zE6
    d = analysis.q4_decision(zE, z43b, z29, ref, 1 / np.sqrt(0.88), ids)
    assert d["rule_b"]["fires"] and d["decision"] == "D29"
    assert d["rule_b"]["lower"] == pytest.approx(
        np.exp(np.log(z43b.std(ddof=1) / z29.std(ddof=1)) - 1.645 * d["rule_b"]["se_jk"]))


def test_q4_rule_b_paired_jackknife_matches_definition():
    rng = np.random.default_rng(21)
    z29 = rng.normal(0, 1.2, 40)
    z43 = 0.9 * z29 + rng.normal(0, 0.8, 40)
    m = z29.size
    l_i = np.array([np.log(np.delete(z43, i).std(ddof=1)) - np.log(np.delete(z29, i).std(ddof=1)) for i in range(m)])
    se = np.sqrt((m - 1) / m * np.sum((l_i - l_i.mean()) ** 2))
    ratio = z43.std(ddof=1) / z29.std(ddof=1)
    out = analysis.q4_rule_b(z43, z29, 1.05)
    assert out["se_jk"] == pytest.approx(se, rel=1e-10)
    assert out["lower"] == pytest.approx(np.exp(np.log(ratio) - 1.645 * se), rel=1e-12)
    assert bool(out["fires"]) == (np.exp(np.log(ratio) - 1.645 * se) > 1.05)


def test_c_e():
    assert round(analysis.c_e(77), 2) == 4.12
    assert round(analysis.c_e(77), 4) == 4.1215


# ---------------------------------------------------------------- refusals (review 1 of task 3): broken counting and degenerate input never pass silently

def nan_at(z, i):
    z = np.array(z, dtype=float)
    z[i] = np.nan
    return z


def test_z_score_refuses_n_not_positive():
    with pytest.raises(ValueError, match="n <= 0"):
        analysis.z_score(0, 0)
    with pytest.raises(ValueError, match="n <= 0"):
        analysis.z_score([3, 1], [6, -1])
    with pytest.raises(ValueError, match="n <= 0"):
        analysis.z_score([[3, 1], [2, 2]], [[6, 4], [4, 0]])     # vectorised: one bad cohort is enough


def test_pooled_verdict_refuses_non_finite_z():
    ref = np.arange(147) < 77
    z = nan_at(standardised(147, 1.0, 30), 5)
    with pytest.raises(ValueError, match="not finite"):
        analysis.pooled_verdict(z, ref, 1.3)
    z = standardised(147, 1.0, 30)
    z[100] = np.inf
    with pytest.raises(ValueError, match="not finite"):
        analysis.pooled_verdict(z, ref, 1.3)


def test_one_half_verdict_refuses_non_finite_z():
    with pytest.raises(ValueError, match="not finite"):
        analysis.one_half_verdict(nan_at(standardised(77, 1.0, 31), 0), 1.3)


def test_lower_tripwire_refuses_non_finite_z():
    with pytest.raises(ValueError, match="not finite"):
        analysis.lower_tripwire(nan_at(standardised(77, 1.0, 32), 40))


def test_q1_describe_refuses_non_finite_z():
    with pytest.raises(ValueError, match="not finite"):
        analysis.q1_describe(nan_at(standardised(147, 1.0, 33), 146))


def test_cell_cohort_refuses_non_finite_z():
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z = nan_at(standardised(147, 1.0, 34), 7)
    with pytest.raises(ValueError, match="not finite"):
        analysis.cell_cohort(z, ids, ref, 1.3, set())
    with pytest.raises(ValueError, match="not finite"):              # also when the NaN sample is a carrier
        analysis.cell_cohort(z, ids, ref, 1.3, {"S007"})


def test_q4_decision_refuses_non_finite_z():
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    zs = [standardised(147, 1.2, 35), standardised(147, 1.2, 36), standardised(147, 1.2, 37)]
    for j in range(3):                                               # a NaN in z_E, in z_D43, in z_D29
        args = [z.copy() for z in zs]
        args[j][60] = np.nan
        with pytest.raises(ValueError, match="not finite"):
            analysis.q4_decision(args[0], args[1], args[2], ref, 1 / np.sqrt(0.88), ids)


def test_q4_decision_checks_shapes_before_computing(monkeypatch):
    def must_not_run(*a, **k):
        raise AssertionError("a Q4 rule ran before the shapes were checked")

    monkeypatch.setattr(analysis, "q4_rule_a", must_not_run)
    monkeypatch.setattr(analysis, "q4_rule_b", must_not_run)
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z = standardised(147, 1.2, 38)
    z2 = np.stack([z, z])
    with pytest.raises(ValueError, match="q4_decision"):
        analysis.q4_decision(z2, z2, z2, ref, 1.05, ids)                     # 2-D: more than one cohort
    with pytest.raises(ValueError, match="q4_decision"):
        analysis.q4_decision(z, z, z, ref[:-1], 1.05, ids)                   # REF mask one short
    with pytest.raises(ValueError, match="q4_decision"):
        analysis.q4_decision(z, z[:-1], z[:-1], ref, 1.05, ids)              # D43/D29 one short
    with pytest.raises(ValueError, match="q4_decision"):
        analysis.q4_decision(z, z, z, ref, 1.05, ids[:-1])                   # one ID short


def test_jackknife_needs_m_at_least_3():
    for m in (1, 2):
        z = np.arange(float(m))
        with pytest.raises(ValueError, match="m >= 3"):
            analysis.jackknife_se_ln_s(z)
        with pytest.raises(ValueError, match="m >= 3"):
            analysis.upper_bound(z)
        with pytest.raises(ValueError, match="m >= 3"):
            analysis.q4_rule_b(z, z + 1.0, 1.05)
    assert np.isfinite(analysis.jackknife_se_ln_s(np.array([0.0, 1.0, 3.0])))   # m = 3 is computable


def test_jackknife_refuses_zero_variance():
    with pytest.raises(ValueError, match="zero variance"):
        analysis.jackknife_se_ln_s(np.full(20, 0.7))
    with pytest.raises(ValueError, match="zero variance"):
        analysis.lower_bound(np.full(20, 0.7))
    zz = np.stack([standardised(20, 1.0, 39), np.full(20, 0.7)])             # vectorised: one flat cohort is enough
    with pytest.raises(ValueError, match="zero variance"):
        analysis.upper_bound(zz)
    with pytest.raises(ValueError, match="zero variance"):
        analysis.q4_rule_b(standardised(20, 1.0, 40), np.full(20, 0.7), 1.05)


def test_cell_cohort_half_left_too_small_is_not_computable():
    ids = [f"S{i:03d}" for i in range(147)]
    ref = np.arange(147) < 77
    z = standardised(147, 1.0, 41)
    carriers = {ids[i] for i in range(77, 146)}                      # every TEST sample but one is a carrier
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = analysis.cell_cohort(z, ids, ref, 1.3, carriers)
    assert out["n_carriers"] == 69
    assert out["no_carriers"] is None
    assert "TEST" in out["no_carriers_reason"] and "fewer than 2" in out["no_carriers_reason"]
    assert out["variant_driven"] is False
    assert out["all"]["verdict"] == "hard" and out["hard"]
    assert out["q1_no_carriers"]["m"] == 78
    # the normal case reports no reason
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = analysis.cell_cohort(z, ids, ref, 1.3, {"S003"})
    assert out["no_carriers"]["m"] == 146 and out["no_carriers_reason"] is None
