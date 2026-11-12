"""Control M6 (plan section 8): the Q5 cut and the cross-fit alarm count on a synthetic null. Made-up normal z, no
carriers. Every check calls the real `analysis.crossfit` (which fits with `analysis.fit_robust` and cuts with
`analysis.c_k`). Sizes 77 fit (REF) / 70 test (TEST), as in the plan. Seeds are literals written here.

Single-direction checks use direction 1 of the cross-fit (fit on REF, score TEST) and the per-sample alarm rate over the
70 TEST samples. The count check uses A over both directions, 100,000 replicates per (k, s) in 5 chunks of 20,000 with
seed 1000*k + 10*chunk + index of s (the scheme of `pw/sim_q5_k14.py`), over a `multiprocessing` pool (spawn).
"""
import multiprocessing
import os

import numpy as np

import analysis

M_FIT, M_TEST = 77, 70
M = M_FIT + M_TEST
REF = np.arange(M) < M_FIT
RATE_BAND = (0.0075, 0.0125)
INFLATED_BAND = (0.023, 0.042)
SINGLE_REPS = 20000
COUNT_REPS, COUNT_CHUNK = 100000, 20000
COUNT_KS = (1, 2, 3, 4)
COUNT_SS = (1.0, 1.2, 1.3, 1.5, 1.75, 2.0)
P5_MAX, P8_MAX = 0.065, 0.010
SINGLE_SEEDS = {1.3: 6013, 1.5: 6015, "x1.18": 6118, 1.0: 6010}


def draw(rng, reps, k, s_fit, s_test):
    """(reps, k, 147) made-up z: the 77 REF columns with SD s_fit, then the 70 TEST columns with SD s_test."""
    a = rng.normal(0.0, s_fit, (reps, k, M_FIT))
    b = rng.normal(0.0, s_test, (reps, k, M_TEST))
    return np.concatenate([a, b], axis=-1)


def no_carriers(k):
    return np.zeros((k, M), dtype=bool)


def single_direction(z, k, cut_fn=None):
    """Direction 1 of the real cross-fit: per-sample alarm rate over the TEST samples, the cut and m_fit."""
    out = analysis.crossfit(z, REF, no_carriers(k), cut_fn=cut_fn)
    d1 = out["directions"][0]
    assert d1["direction"] == 1
    b, s_star = analysis.fit_robust(z[:, :, :M_FIT])          # the constants are fit_robust's on the 77 REF samples
    np.testing.assert_array_equal(d1["b_ref"], b)
    np.testing.assert_array_equal(d1["s_star"], s_star)
    alarm = d1["alarm"][..., ~REF]
    assert alarm.shape == (z.shape[0], M_TEST)
    return float(alarm.mean()), d1["cut"], d1["m_fit"], int(alarm.shape[0])


def mutant_normal_cut(m_fit, k):
    """Mutant: the normal Sidak cut used with the MAD scale (no t, no location term)."""
    return analysis.sidak_normal_cut(k)


def mutant_per_row(m_fit, k):
    """Mutant: 1 % per row instead of per sample (the k = 1 cut used for every k)."""
    return analysis.c_k(m_fit, 1)


def count_setting(args):
    """Worker: A over both directions for one (k, s), COUNT_REPS replicates. Returns plain numbers."""
    k, si, s = args
    totals = []
    for ch in range(COUNT_REPS // COUNT_CHUNK):
        rng = np.random.default_rng(1000 * k + 10 * ch + si)
        z = draw(rng, COUNT_CHUNK, k, s, s)
        out = analysis.crossfit(z, REF, no_carriers(k))
        assert out["directions"][0]["m_fit"] == M_FIT and out["directions"][1]["m_fit"] == M_TEST
        totals.append(np.asarray(out["A"]))
    a = np.concatenate(totals)
    return {"k": k, "s": s, "reps": int(a.size), "p5": float(np.mean(a >= 5)), "p8": float(np.mean(a >= 8)),
            "rate": float(a.mean() / M), "cut1": float(analysis.c_k(M_FIT, k)), "cut2": float(analysis.c_k(M_TEST, k))}


def test_m6_single_direction_rate():
    checked = 0
    for s in (1.3, 1.5):
        z = draw(np.random.default_rng(SINGLE_SEEDS[s]), SINGLE_REPS, 4, s, s)
        rate, cut, m_fit, reps = single_direction(z, 4)
        print(f"M6 single direction k 4 s {s}: {reps} replicates x {M_TEST} test samples, m_fit {m_fit}, cut {cut:.3f}, "
              f"per-sample alarm rate {rate * 100:.3f} % (band {RATE_BAND[0] * 100:.2f}-{RATE_BAND[1] * 100:.2f} %)")
        assert reps == SINGLE_REPS and m_fit == M_FIT
        assert cut == analysis.c_k(77, 4)
        assert RATE_BAND[0] <= rate <= RATE_BAND[1], f"s {s}: rate {rate}"
        checked += 1
    print(f"M6 single direction settings checked: {checked} ({SINGLE_REPS} replicates each)")
    assert checked == 2


def test_m6_inflated_test_spread():
    z = draw(np.random.default_rng(SINGLE_SEEDS["x1.18"]), SINGLE_REPS, 4, 1.3, 1.3 * 1.18)
    rate, cut, m_fit, reps = single_direction(z, 4)
    print(f"M6 test spread x1.18 k 4 fit s 1.3: {reps} replicates x {M_TEST} test samples, cut {cut:.3f}, "
          f"per-sample alarm rate {rate * 100:.3f} % (band {INFLATED_BAND[0] * 100:.1f}-{INFLATED_BAND[1] * 100:.1f} %)")
    assert reps == SINGLE_REPS and m_fit == M_FIT
    assert INFLATED_BAND[0] <= rate <= INFLATED_BAND[1], f"rate {rate}"


def test_m6_mutants_fall_outside():
    caught = 0
    for name, fn in (("normal cut with MAD scale", mutant_normal_cut), ("1 % per row (k = 1 cut)", mutant_per_row)):
        for s in (1.3, 1.5):
            z = draw(np.random.default_rng(SINGLE_SEEDS[s]), SINGLE_REPS, 4, s, s)   # the same cohorts as the real cut
            rate, cut, m_fit, reps = single_direction(z, 4, cut_fn=fn)
            real_rate, real_cut, _, _ = single_direction(z, 4)
            inside = RATE_BAND[0] <= rate <= RATE_BAND[1]
            print(f"M6 mutant {name} k 4 s {s}: {reps} replicates x {M_TEST} test samples, cut {cut:.3f} "
                  f"(real {real_cut:.3f}), per-sample alarm rate {rate * 100:.3f} % (real {real_rate * 100:.3f} %), "
                  f"inside band {inside}")
            assert reps == SINGLE_REPS
            assert cut < real_cut
            assert RATE_BAND[0] <= real_rate <= RATE_BAND[1]          # the same check passes for the real cut ...
            assert rate > RATE_BAND[1], f"mutant {name} s {s}: rate {rate} not above the band"   # ... and fails here
            caught += 1
    print(f"M6 mutant settings caught: {caught} of 4 ({SINGLE_REPS} replicates each)")
    assert caught == 4


def test_m6_rate_at_s_one_printed():
    z = draw(np.random.default_rng(SINGLE_SEEDS[1.0]), SINGLE_REPS, 4, 1.0, 1.0)
    rate, cut, m_fit, reps = single_direction(z, 4)
    print(f"M6 (not a control) single direction k 4 s 1.0: {reps} replicates x {M_TEST} test samples, cut {cut:.3f}, "
          f"per-sample alarm rate {rate * 100:.3f} % (plan states 0.2-0.3 %)")
    assert reps == SINGLE_REPS


def test_m6_crossfit_count_24_settings():
    settings = [(k, si, s) for k in COUNT_KS for si, s in enumerate(COUNT_SS)]
    ctx = multiprocessing.get_context("spawn")
    pool = ctx.Pool(processes=min(len(settings), os.cpu_count() or 1))
    try:
        results = pool.map(count_setting, settings)
        pool.close()
    except BaseException:
        pool.terminate()
        raise
    finally:
        pool.join()
    assert len(results) == 24
    inside = 0
    for r in results:
        ok = r["p5"] <= P5_MAX and r["p8"] <= P8_MAX
        print(f"M6 cross-fit count k {r['k']} s {r['s']}: {r['reps']} replicates, cuts {r['cut1']:.3f} / {r['cut2']:.3f}, "
              f"per-sample rate {r['rate'] * 100:.3f} %, P(A >= 5) {r['p5']:.4f} (<= {P5_MAX}), "
              f"P(A >= 8) {r['p8']:.5f} (<= {P8_MAX}), inside {ok}")
        assert r["reps"] == COUNT_REPS
        inside += ok
    worst5 = max(r["p5"] for r in results)
    worst8 = max(r["p8"] for r in results)
    print(f"M6 cross-fit count settings checked {len(results)} ({COUNT_REPS} replicates each), inside {inside}; max P(A >= 5) {worst5:.4f}, "
          f"max P(A >= 8) {worst8:.5f}")
    assert inside == 24
