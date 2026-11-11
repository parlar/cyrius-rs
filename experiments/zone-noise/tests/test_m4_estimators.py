"""Control M4 (plan section 8): estimator recovery. Made-up cohorts, m = 147, n = column C_P_30 of `pw/gb_plain147.tsv`
(gene-blind file counts, opened by path) x 0.98, rounded to integers. The estimators are the real `analysis.spread` and
`analysis.offset`; only the generator of made-up (k, n) lives here (the one the plan's helper scripts use).
"""
import numpy as np

import analysis
from helpers import gb_plain147

SEEDS = (4101, 4102, 4103, 4104, 4105, 4106, 4107, 4108, 4109, 4110,
         4111, 4112, 4113, 4114, 4115, 4116, 4117, 4118, 4119, 4120)
PLANTED_S = (1.0, 1.2, 1.5)
PLANTED_B = (0.0, 0.5)
M = 147


def n_cp():
    n = np.rint(np.array([float(r["C_P_30"]) for r in gb_plain147()]) * 0.98).astype(np.int64)
    assert n.shape == (M,)
    return n


def made_up_z(n, s, b, seed):
    """sigma_f^2 = (s^2 - 1)/(4 n_bar); f_i = 0.5 + b/(2 sqrt(n_i)) + Normal(0, sigma_f), clipped to [0, 1];
    k_i ~ Binomial(n_i, f_i); z = analysis.z_score(k, n)."""
    rng = np.random.default_rng(seed)
    sigma_f = np.sqrt((s * s - 1.0) / (4.0 * n.mean()))
    f = np.clip(0.5 + b / (2.0 * np.sqrt(n)) + rng.normal(0.0, sigma_f, n.shape), 0.0, 1.0)
    k = rng.binomial(n, f)
    return analysis.z_score(k, n)


def m4_checks(spread_fn, offset_fn):
    """Run the M4 checks with the given estimators. Returns per setting (s, b): seeds passing the s check, seeds
    passing the b check, mean s estimate; plus the number of cohorts made."""
    n = n_cp()
    out, cohorts = {}, 0
    for s in PLANTED_S:
        for b in PLANTED_B:
            s_hat, b_hat = [], []
            for seed in SEEDS:
                z = made_up_z(n, s, b, seed)
                s_hat.append(float(spread_fn(z)))
                b_hat.append(float(offset_fn(z)))
                cohorts += 1
            s_hat, b_hat = np.array(s_hat), np.array(b_hat)
            out[(s, b)] = {
                "s_ok": int(np.sum(np.abs(s_hat - s) <= 0.117 * s)),
                "b_ok": int(np.sum(np.abs(b_hat - b) <= 2 * s / np.sqrt(M))),
                "s_mean": float(s_hat.mean()),
            }
    return out, cohorts


def alive(res):
    """The 12 checks: per setting, s check and b check each in at least 15 of 20 seeds."""
    return {(key, which): res[key][which] >= 15 for key in res for which in ("s_ok", "b_ok")}


def test_m4_estimator_recovery():
    res, cohorts = m4_checks(analysis.spread, analysis.offset)
    assert cohorts == 6 * 20
    checks = alive(res)
    for (s, b), r in res.items():
        print(f"M4 s={s} b={b}: s within 11.7 % in {r['s_ok']}/20 seeds, b within 2s/sqrt(147) in {r['b_ok']}/20, mean s {r['s_mean']:.3f}")
    diffs = {b: res[(1.5, b)]["s_mean"] - res[(1.0, b)]["s_mean"] for b in PLANTED_B}
    print(f"M4 settings 6, seeds per setting 20, cohorts {cohorts}, checks {len(checks)}, passed {sum(checks.values())}; "
          f"mean s at 1.5 minus at 1.0: b=0 {diffs[0.0]:.3f}, b=0.5 {diffs[0.5]:.3f}")
    assert len(checks) == 12
    failed = [k for k, ok in checks.items() if not ok]
    assert not failed, f"M4 checks failed: {failed}"
    for b, d in diffs.items():
        assert d >= 0.25, f"M4 dead-when: mean s at 1.5 minus at 1.0 is {d:.3f} (b={b})"


def test_m4_flat_estimator_is_caught():
    res, cohorts = m4_checks(lambda z: np.ones(np.shape(z)[:-1]), analysis.offset)
    assert cohorts == 120
    checks = alive(res)
    caught = [k for k, ok in checks.items() if not ok]
    diffs = {b: res[(1.5, b)]["s_mean"] - res[(1.0, b)]["s_mean"] for b in PLANTED_B}
    print(f"M4 mutant flat s = 1: checks failed {len(caught)} of {len(checks)}: {sorted(caught)}; "
          f"s check at s=1.5: {res[(1.5, 0.0)]['s_ok']}/20 and {res[(1.5, 0.5)]['s_ok']}/20 seeds; difference {diffs}")
    for b in PLANTED_B:
        assert not checks[((1.5, b), "s_ok")], "the flat estimator passes the 15-of-20 s check at s = 1.5"
        assert diffs[b] < 0.25, "the flat estimator passes the 0.25 difference clause"
