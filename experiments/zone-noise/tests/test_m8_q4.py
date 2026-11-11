"""Control M8 (plan section 8): the Q4 rules. Made-up cohorts only; every decision is made by the real functions
`analysis.q4_rule_a`, `analysis.q4_rule_b` and `analysis.c_e`.
"""
import numpy as np

import analysis

M = 147
M_REF = 77
COHORTS = 2000
W = 0.88
T4 = 1 / np.sqrt(W)
REF = np.arange(M) < M_REF


def rule_b_rate(v, seed):
    rng = np.random.default_rng(seed)
    z29 = rng.normal(0, 1.2, (COHORTS, M))
    zE = rng.normal(0, 1.2 * np.sqrt(v), (COHORTS, M))
    z43 = np.sqrt(W) * z29 + np.sqrt(1 - W) * zE
    fires = analysis.q4_rule_b(z43, z29, T4)["fires"]
    assert fires.shape == (COHORTS,)
    return float(fires.mean())


def test_m8_rule_b():
    rates = {1: rule_b_rate(1, 8101), 6: rule_b_rate(6, 8106)}
    print(f"M8 rule (b): cohorts {COHORTS} per setting, settings {len(rates)}; P(D29) at v=1 {rates[1]:.4f} (<= 0.02), "
          f"at v=6 {rates[6]:.4f} (>= 0.85)")
    assert len(rates) == 2
    assert rates[1] <= 0.02
    assert rates[6] >= 0.85


def null_rate(s, seed, fire_fn):
    z = np.random.default_rng(seed).normal(0, s, (COHORTS, M))
    any_fire = fire_fn(z)
    assert any_fire.shape == (COHORTS,)
    return float(any_fire.mean())


def real_fires(z):
    return analysis.q4_rule_a(z, REF)["any"]


def old_cut_fires(z):
    """Mutant: the normal cut 3.58 in place of c_E, with the same fitted constants of the real rule."""
    return (np.abs(analysis.q4_rule_a(z, REF)["z_prime"]) > 3.58).any(-1)


NULL_SEEDS = {1.0: 8210, 1.2: 8212, 1.4: 8214, 1.5: 8215, 1.6: 8216}
CARRIER_SEEDS = {1.0: 8310, 1.2: 8312, 1.4: 8314}
POWER = {1.0: 0.73, 1.2: 0.51, 1.4: 0.31}


def test_m8_rule_a_null_and_carrier():
    ce = analysis.c_e(M_REF)
    print(f"M8 c_E(77) = {ce:.4f}")
    assert round(ce, 2) == 4.12
    out = analysis.q4_rule_a(np.zeros((3, M)), REF)
    assert out["cut"] == ce and out["fires"].shape == (3, M)
    null = {s: null_rate(s, seed, real_fires) for s, seed in NULL_SEEDS.items()}
    print(f"M8 rule (a) null: cohorts {COHORTS} per setting, settings {len(null)}; fire rate "
          + ", ".join(f"s={s} {r:.4f}" for s, r in null.items()) + " (each <= 0.05)")
    assert len(null) == 5
    for s, r in null.items():
        assert r <= 0.05, f"null fire rate {r:.4f} at s = {s}"
    power = {}
    for s, seed in CARRIER_SEEDS.items():
        rng = np.random.default_rng(seed)
        z = rng.normal(0, s, (COHORTS, M))
        pos = rng.integers(0, M, COHORTS)
        z[np.arange(COHORTS), pos] += 0.5 * np.sqrt(100)
        fires = analysis.q4_rule_a(z, REF)["fires"]
        power[s] = float(fires[np.arange(COHORTS), pos].mean())
    print(f"M8 rule (a) one planted carrier: cohorts {COHORTS} per setting, settings {len(power)}; carrier's own |z'| > c_E in "
          + ", ".join(f"s={s} {p:.4f} (band {POWER[s] - 0.10:.2f}-{POWER[s] + 0.10:.2f})" for s, p in power.items()))
    assert len(power) == 3
    for s, p in power.items():
        assert abs(p - POWER[s]) <= 0.10, f"carrier power {p:.4f} at s = {s}, expected {POWER[s]} +- 0.10"


def test_m8_null_check_can_fail_with_old_cut():
    real = null_rate(1.4, NULL_SEEDS[1.4], real_fires)
    old = null_rate(1.4, NULL_SEEDS[1.4], old_cut_fires)
    print(f"M8 mutant normal cut 3.58 at s=1.4: null fire rate {old:.4f} (real c_E: {real:.4f}); cohorts {COHORTS}")
    assert real <= 0.05
    assert old > 0.05, f"the old cut 3.58 passes the null check ({old:.4f})"
