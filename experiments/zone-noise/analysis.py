"""Analysis of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md).

This module reads the per-sample name sets written by `cyrius-rs/examples/noise_counts.rs` (plan E0), applies the
hashes, thinning, cells and the cell vote of plan section 6 (E1, E2, E3, E5, split rule) to them, and holds the
verbatim copy of the frozen H6 `zone_counts_from` (plan A5, M3). It also holds the estimators and the decision rules
of Q1-Q4 (plan section 2, E7) and the M5 simulation, as pure numpy/scipy functions that open no file; and the Q5 cut
and cross-fit alarm count, the baseline B0 (section 9), the arithmetic of controls R3, R5, R6, R7, R8, R10 (section 8)
and the PASS gate (section 2 Q5, with amendment 1 H1). Importing it has no side effects.

The run steps (section 12 steps 4-6) wire those functions into three commands:
  analysis.py --arm ref  --repo <root> --cohort <tsv> --positives <tsv> --s2a-dir <dir> --run-dir <dir> [--jobs N] [--restart]
  analysis.py --arm test --repo <root> --cohort <tsv> --run-dir <dir> [--jobs N] [--s3-stops-accepted "<reason>"]
                         [--noise-counts <binary> | --keep-s3-binary]
  analysis.py --s5       --repo <root> --run-dir <dir>
  optional: --split, --carriers, --site-file, --out-dir, --noise-counts (defaults derived from --repo; --noise-counts:
  S3 builds the binary with `cargo build --release --locked` by default and saves a copy as noise_counts.bin in the run
  dir; S4 counts with that copy by default). --arm ref accepts --split / --carriers / --site-file only with the bytes
  of the repository file; --arm test and --s5 accept --split / --carriers / --site-file / --out-dir only as the
  repository's own files.
Exit status: 0 done; 2 a stop (`STOP: <control>: <reason>` lines; results written first where the plan says so);
1 any other error or a refusal (`ERROR: ...` on stderr). S5 exits 2 whenever result.json carries a label.
"""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import json
import multiprocessing
import os
import shutil
import subprocess
import sys
import tempfile
import types

import numpy as np
from scipy import stats as _st

import lock

NAMES_FORMAT = "zone-noise-names-v1"
N_SITES = 117


def load_names(path) -> dict:
    """Load a `noise_counts` names file (gzip-compressed JSON).

    Returns {"sample": str, "contig": str, "d6": [set of names] * 117, "d7": [set of names] * 117}.
    Raises ValueError if the format tag, `n_sites` or the length of either list is not as written by E0, if `sample`
    or `contig` is missing, or if a site list holds a name twice.
    """
    with gzip.open(path, "rb") as fh:
        obj = json.loads(fh.read())
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: not a JSON object")
    if obj.get("format") != NAMES_FORMAT:
        raise ValueError(f"{path}: format {obj.get('format')!r}, expected {NAMES_FORMAT!r}")
    if obj.get("n_sites") != N_SITES:
        raise ValueError(f"{path}: n_sites {obj.get('n_sites')!r}, expected {N_SITES}")
    for key in ("d6", "d7"):
        lists = obj.get(key)
        if not isinstance(lists, list) or len(lists) != N_SITES:
            n = len(lists) if isinstance(lists, list) else None
            raise ValueError(f"{path}: {key} has {n} site lists, expected {N_SITES}")
        for i, names in enumerate(lists):
            if len(set(names)) != len(names):
                raise ValueError(f"{path}: {key} site {i} lists a name more than once")
    for key in ("sample", "contig"):
        if key not in obj:
            raise ValueError(f"{path}: no {key!r} key")
    return {
        "sample": obj["sample"],
        "contig": obj["contig"],
        "d6": [set(names) for names in obj["d6"]],
        "d7": [set(names) for names in obj["d7"]],
    }


# ---------------------------------------------------------------- hashes and thinning (E1, E5, split rule)

FNV_OFFSET = 0xCBF29CE484222325
FNV_PRIME = 0x100000001B3
_MASK64 = 0xFFFFFFFFFFFFFFFF


def fnv1a64(data: bytes) -> int:
    """FNV-1a, 64 bit (offset 0xcbf29ce484222325, prime 0x100000001b3)."""
    h = FNV_OFFSET
    for c in data:
        h = ((h ^ c) * FNV_PRIME) & _MASK64
    return h


def keep(name: str, q: float) -> bool:
    """E1: a name is kept iff (FNV1a64(name) >> 32) / 2^32 < q. One decision per name; q = 1 keeps every name."""
    return (fnv1a64(name.encode()) >> 32) / 2**32 < q


def c9_bit(name: str) -> int:
    """E5 / R5: the within-sample split bit, FNV1a64(name + "|c9") >> 63 (0 or 1)."""
    return fnv1a64((name + "|c9").encode()) >> 63


def plant_drop(name: str) -> bool:
    """E5 / R6: a D6 voter is dropped by the table-level plant iff (FNV1a64(name + "|plant") >> 32) / 2^32 < 0.5."""
    return (fnv1a64((name + "|plant").encode()) >> 32) / 2**32 < 0.5


def half_of(unit: str) -> str:
    """Split rule: "REF" if the first byte of sha256(unit) is even, else "TEST". unit = FamilyID, or the sample ID."""
    return "REF" if hashlib.sha256(unit.encode()).digest()[0] % 2 == 0 else "TEST"


def split_rows(rows) -> dict:
    """Split rule over rows (sample, family_or_empty): {sample: half}. The half depends on the unit alone, so the
    mapping does not depend on row order or on the other rows. A sample listed twice raises ValueError."""
    out = {}
    for sample, family in rows:
        if sample in out:
            raise ValueError(f"sample {sample!r} listed more than once")
        out[sample] = half_of(family or sample)
    return out


# ---------------------------------------------------------------- cells (E3)

CELL_ORDER = ["A", "B_T", "C_T", "B_P", "C_P", "BC", "D43", "D29", "E"]
CELLS = {
    "A": list(range(3, 9)),
    "B_T": list(range(9, 40)),
    "C_T": list(range(40, 74)),
    "B_P": list(range(9, 38)),
    "C_P": list(range(38, 74)),
    "BC": list(range(9, 74)),
    "D43": list(range(74, 117)),
    "D29": list(range(74, 83)) + list(range(97, 117)),
    "E": list(range(83, 97)),
}


# ---------------------------------------------------------------- the cell vote (E2)

def cell_voters(d6, d7, sites, q=1.0):
    """E2 on one cell: for every kept name (keep(name, q), decided before the vote), a = sites of the cell whose D6 set
    holds it, b = sites whose D7 set holds it. Returns (D6 voters (a > b), D7 voters (b > a)); a == b is dropped."""
    a = collections.Counter()
    b = collections.Counter()
    for i in sites:
        a.update(d6[i])
        b.update(d7[i])
    d6_voters, d7_voters = set(), set()
    for name in a.keys() | b.keys():
        if not keep(name, q):
            continue
        if a[name] > b[name]:
            d6_voters.add(name)
        elif b[name] > a[name]:
            d7_voters.add(name)
    return d6_voters, d7_voters


def count_cell(d6, d7, sites, q=1.0):
    """(k, n) of one cell: k = D6 voters, n = D6 + D7 voters."""
    d6_voters, d7_voters = cell_voters(d6, d7, sites, q)
    return len(d6_voters), len(d6_voters) + len(d7_voters)


def sample_table(names: dict, q: float) -> dict:
    """{cell: {k, n, k_a, n_a, k_b, n_b, k_plant, n_plant}} for one sample at thinning q (cells in CELL_ORDER).
    a / b: the same vote restricted to voters with c9_bit 0 / 1 (R5). plant: every D6 voter with plant_drop(name)
    removed (R6): k_plant = k - dropped, n_plant = n - dropped."""
    out = {}
    for cell in CELL_ORDER:
        d6_voters, d7_voters = cell_voters(names["d6"], names["d7"], CELLS[cell], q)
        k6_a = sum(1 for nm in d6_voters if c9_bit(nm) == 0)
        k7_a = sum(1 for nm in d7_voters if c9_bit(nm) == 0)
        k, n = len(d6_voters), len(d6_voters) + len(d7_voters)
        dropped = sum(1 for nm in d6_voters if plant_drop(nm))
        out[cell] = {
            "k": k, "n": n,
            "k_a": k6_a, "n_a": k6_a + k7_a,
            "k_b": k - k6_a, "n_b": n - k6_a - k7_a,
            "k_plant": k - dropped, "n_plant": n - dropped,
        }
    return out


def sharing(names: dict, cell_b: str, cell_c: str, q: float):
    """Q3: (names that vote in both cells, the smaller of the two cells' n)."""
    b6, b7 = cell_voters(names["d6"], names["d7"], CELLS[cell_b], q)
    c6, c7 = cell_voters(names["d6"], names["d7"], CELLS[cell_c], q)
    vb, vc = b6 | b7, c6 | c7
    return len(vb & vc), min(len(vb), len(vc))


# ---------------------------------------------------------------- the second implementation (A5, M3)

# `zone_counts_from` of the frozen H6 script (eval_ds.py lines 98-107), verbatim. Not a character may change.
FROZEN_ZONE_COUNTS_SRC = (
    'def zone_counts_from(fr_sample):\n'
    '    sites = fr_sample["sites"]; out = {}\n'
    '    for z, rng in S.ZONES.items():\n'
    '        votes = defaultdict(lambda: [0, 0])\n'
    '        for i in rng:\n'
    '            for r in sites[i][0]: votes[r][0] += 1\n'
    '            for r in sites[i][1]: votes[r][1] += 1\n'
    '        k6 = sum(1 for a, b in votes.values() if a > b); k7 = sum(1 for a, b in votes.values() if b > a)\n'
    '        out[z] = (k6, k6 + k7)\n'
    '    return out\n'
)
FROZEN_ZONE_COUNTS_SHA256 = "f8789a1ba21ae3b75740b0532c5126ed21d517b0edd2be406648761b0905af03"


def _frozen_zone_counts_from():
    """Check the sha256 of the frozen text, then execute it with S.ZONES = the nine cells and `defaultdict` in scope."""
    digest = hashlib.sha256(FROZEN_ZONE_COUNTS_SRC.encode()).hexdigest()
    if digest != FROZEN_ZONE_COUNTS_SHA256:
        raise ValueError(f"frozen zone_counts_from: sha256 {digest}, expected {FROZEN_ZONE_COUNTS_SHA256}")
    namespace = {
        "S": types.SimpleNamespace(ZONES={cell: list(CELLS[cell]) for cell in CELL_ORDER}),
        "defaultdict": collections.defaultdict,
    }
    exec(FROZEN_ZONE_COUNTS_SRC, namespace)
    return namespace["zone_counts_from"]


def frozen_counts(names: dict, q: float) -> dict:
    """{cell: (k, n)} from the frozen function, on the kept names converted to {"sites": [[d6 names, d7 names]] * 117}."""
    fn = _frozen_zone_counts_from()
    sites = [
        [sorted(nm for nm in names["d6"][i] if keep(nm, q)), sorted(nm for nm in names["d7"][i] if keep(nm, q))]
        for i in range(N_SITES)
    ]
    out = fn({"sites": sites})
    return {cell: tuple(out[cell]) for cell in CELL_ORDER}


def count_differences(names: dict, q: float) -> int:
    """Number of cells (of nine) where count_cell and frozen_counts give a different (k, n)."""
    frozen = frozen_counts(names, q)
    return sum(
        1 for cell in CELL_ORDER
        if count_cell(names["d6"], names["d7"], CELLS[cell], q) != frozen[cell]
    )


# ---------------------------------------------------------------- estimators (section 2, Definitions and Bounds on s)
#
# Every statistic takes numpy arrays whose LAST axis is "samples" and works for any leading axes (cohorts), so the
# made-up-data controls call the same functions as the real analysis. Nothing below opens a file.

Z_JK = 1.96          # section 2: jackknife bound exp(ln s +- 1.96*SE_jk) (plan literal, not norm.ppf)
Z_Q4B = 1.645        # Q4 rule (b): exp(ln ratio - 1.645*SE_jk) (plan literal, not norm.ppf)
HARD_BAND = 0.03     # section 2: hard needs U <= U_max - 0.03
TOP3_FLAG = 0.21     # Q2: top-3 share above 0.21 is a flag, never a veto
Q1_OFFSET = 0.43     # Q1: "offset" needs |b| >= 0.43


def z_score(k, n):
    """z = (2k - n)/sqrt(n) (N = 4, D6 fraction 0.5). Raises ValueError if any n <= 0 (a cell with no voters is broken
    counting, not a z)."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    if not np.all(n > 0):
        raise ValueError(f"z_score: {int(np.sum(~(n > 0)))} value(s) with n <= 0 (or NaN): a cell without voters "
                         "is a sign of broken counting and has no z")
    return (2.0 * k - n) / np.sqrt(n)


def _require_finite(where, **arrays):
    """Scalar entry points of the real analysis: a NaN or inf z must stop, never pass a rule (or the tripwire) silently."""
    for name, a in arrays.items():
        bad = int(np.sum(~np.isfinite(np.asarray(a, dtype=float))))
        if bad:
            raise ValueError(f"{where}: {name} is not finite in {bad} value(s) (broken counting upstream?)")


def spread(z):
    """s = SD of z over samples (last axis), ddof 1."""
    return np.asarray(z, dtype=float).std(axis=-1, ddof=1)


def offset(z):
    """b = mean of z over samples (last axis)."""
    return np.asarray(z, dtype=float).mean(axis=-1)


def _ln_sd_leave_one_out(z):
    """l_i = ln of the SD (ddof 1) of the samples without i, for every i (same shape as z)."""
    z = np.asarray(z, dtype=float)
    m = z.shape[-1]
    if m < 3:
        raise ValueError(f"jackknife of ln s needs m >= 3 samples (got m = {m}): the delete-one SD has m - 2 degrees of freedom")
    d = z - z.mean(axis=-1, keepdims=True)
    ss = (d * d).sum(axis=-1, keepdims=True)
    # sum of squares about the leave-one-out mean: ss - d_i^2 * m/(m-1); the SD has m-2 degrees of freedom
    var = (ss - d * d * m / (m - 1)) / (m - 2)
    zs = np.sort(z, axis=-1)
    # exact test: some delete-one sample is constant iff all values but the smallest or all but the largest are equal
    flat = (zs[..., 1] == zs[..., -1]) | (zs[..., 0] == zs[..., -2])
    if np.any(flat) or not np.all(var > 0):
        raise ValueError("jackknife of ln s: zero variance once a sample is left out (all z equal, or all but one): "
                         "ln s is not defined")
    return 0.5 * np.log(var)


def _jackknife_se(l_i):
    """SE = sqrt((m-1)/m * sum((l_i - mean(l))^2)) over the last axis."""
    m = l_i.shape[-1]
    return np.sqrt((m - 1) / m * ((l_i - l_i.mean(axis=-1, keepdims=True)) ** 2).sum(axis=-1))


def jackknife_se_ln_s(z):
    """Delete-one jackknife SE of ln s over the last axis."""
    return _jackknife_se(_ln_sd_leave_one_out(z))


def _chi2_factor(m, p):
    """sqrt((m-1)/chi2_p(m-1)): s times this is the chi-square bound at lower-tail probability p."""
    return np.sqrt((m - 1) / _st.chi2.ppf(p, m - 1))


def upper_bound(z):
    """U = max(s*sqrt((m-1)/chi2_(0.025,m-1)), exp(ln s + 1.96*SE_jk))."""
    z = np.asarray(z, dtype=float)
    m = z.shape[-1]
    se = jackknife_se_ln_s(z)      # first: it refuses m < 3 and zero variance
    s = spread(z)
    return np.maximum(s * _chi2_factor(m, 0.025), np.exp(np.log(s) + Z_JK * se))


def lower_bound(z):
    """L = min(s*sqrt((m-1)/chi2_(0.975,m-1)), exp(ln s - 1.96*SE_jk))."""
    z = np.asarray(z, dtype=float)
    m = z.shape[-1]
    se = jackknife_se_ln_s(z)      # first: it refuses m < 3 and zero variance
    s = spread(z)
    return np.minimum(s * _chi2_factor(m, 0.975), np.exp(np.log(s) - Z_JK * se))


def u_max(n_ref):
    """The bar: sqrt(1 + n_bar*(1/144 - 1/n_q10)), n_bar = mean and n_q10 = numpy.percentile(n, 10) (linear) of the
    reference half's n for the cell (last axis)."""
    n = np.asarray(n_ref, dtype=float)
    n_bar = n.mean(axis=-1)
    n_q10 = np.percentile(n, 10, axis=-1)
    return np.sqrt(1.0 + n_bar * (1.0 / 144.0 - 1.0 / n_q10))


def fit_robust(z_fit):
    """(b_ref, s_star) = (median, max(1, 1.4826*MAD)), MAD = median of |z - median|, over the last axis."""
    z = np.asarray(z_fit, dtype=float)
    b = np.median(z, axis=-1)
    mad = np.median(np.abs(z - b[..., None]), axis=-1)
    return b, np.maximum(1.0, 1.4826 * mad)


# ---------------------------------------------------------------- flips (E7): reads n only

class FlipsError(ValueError):
    """flips(): a value that would be written into flips.json is not finite (a negative root in U_max, an n of 0).
    `--arm ref` reports it as `STOP: flips: ...`; no NaN or null reaches flips.json."""


def flips(n_ref):
    """E7 flips from the reference half's n alone. n_ref: {cell: array of n, one value per reference sample, the same
    sample order in every cell}. Returns {"cells": {cell: {n_bar, n_q10, u_max}}, "rho": median over the reference
    samples of n(D29)/n(D43), "T4": 1/sqrt(rho)}. It takes no k. Raises FlipsError naming every cell whose U_max is
    not finite (1 + n_bar*(1/144 - 1/n_q10) below 0: a negative root), and if rho or T4 is not finite."""
    cells, bad = {}, []
    for cell in sorted(n_ref):
        n = np.asarray(n_ref[cell], dtype=float)
        n_bar, n_q10 = float(n.mean()), float(np.percentile(n, 10))
        with np.errstate(invalid="ignore", divide="ignore"):
            um = float(u_max(n))
            root = float(1.0 + n_bar * (1.0 / 144.0 - 1.0 / np.float64(n_q10)))
        if not np.isfinite(um):
            bad.append(f"cell {cell}: U_max is not finite (1 + n_bar*(1/144 - 1/n_q10) = {root:.4g} with n_bar {n_bar:.4g}, "
                       f"n_q10 {n_q10:.4g}: a negative root or an n of 0)")
        cells[cell] = {"n_bar": n_bar, "n_q10": n_q10, "u_max": um}
    n29 = np.asarray(n_ref["D29"], dtype=float)
    n43 = np.asarray(n_ref["D43"], dtype=float)
    if n29.shape != n43.shape:
        raise ValueError(f"D29 has {n29.shape} values, D43 {n43.shape}: not the same reference samples")
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = float(np.median(n29 / n43))
        t4 = float(1.0 / np.sqrt(rho))
    if not (np.isfinite(rho) and np.isfinite(t4)):
        bad.append(f"rho = median n(D29)/n(D43) = {rho!r}, T4 = {t4!r}: not finite")
    if bad:
        raise FlipsError("; ".join(bad))
    return {"cells": cells, "rho": rho, "T4": t4}


# ---------------------------------------------------------------- verdict per cell (section 2)

def hard_mask(z, ref_mask, umax):
    """Pooled rule, vectorised: hard iff U(all samples) <= U_max - 0.03 and s(REF) <= U_max and s(TEST) <= U_max.
    ref_mask: boolean per sample (last axis), True = REF. Returns a boolean per cohort."""
    z = np.asarray(z, dtype=float)
    ref = np.asarray(ref_mask, dtype=bool)
    return (upper_bound(z) <= umax - HARD_BAND) & (spread(z[..., ref]) <= umax) & (spread(z[..., ~ref]) <= umax)


def hard_mask_one_half(z, umax):
    """One-half rule (K_ref), vectorised: hard iff U(z of that half) <= U_max - 0.03."""
    return upper_bound(z) <= umax - HARD_BAND


def refuted_mask(z, umax):
    """Refuted iff L > U_max (vectorised)."""
    return lower_bound(z) > umax


def lower_tripwire(z):
    """(value, fires): value = s*sqrt((m-1)/chi2_(0.001,m-1)) (chi-square form only), fires iff value < 1.0."""
    z = np.asarray(z, dtype=float)
    _require_finite("lower_tripwire", z=z)
    value = spread(z) * _chi2_factor(z.shape[-1], 0.001)
    return value, value < 1.0


def _word(hard, refuted):
    return "hard" if hard else ("refuted" if refuted else "unresolved")


def pooled_verdict(z, ref_mask, umax):
    """Pooled rule on one cell's z (1-D): the word ("hard" / "refuted" / "unresolved") and the numbers used."""
    z = np.asarray(z, dtype=float)
    ref = np.asarray(ref_mask, dtype=bool)
    if z.ndim != 1 or ref.shape != z.shape:
        raise ValueError("pooled_verdict takes one cell's z (1-D) and a REF mask of the same length")
    _require_finite("pooled_verdict", z=z)
    trip, trip_fires = lower_tripwire(z)
    out = {
        "m": int(z.size), "m_ref": int(ref.sum()), "m_test": int((~ref).sum()),
        "s": float(spread(z)), "b": float(offset(z)),
        "U": float(upper_bound(z)), "L": float(lower_bound(z)),
        "s_ref": float(spread(z[ref])), "s_test": float(spread(z[~ref])),
        "u_max": float(umax), "tripwire": float(trip), "tripwire_fires": bool(trip_fires),
    }
    out["verdict"] = _word(bool(hard_mask(z, ref, umax)), bool(refuted_mask(z, umax)))
    return out


def one_half_verdict(z, umax):
    """One-half rule on one cell's z of one half (1-D): the word and the numbers used."""
    z = np.asarray(z, dtype=float)
    if z.ndim != 1:
        raise ValueError("one_half_verdict takes one cell's z (1-D)")
    _require_finite("one_half_verdict", z=z)
    out = {"m": int(z.size), "s": float(spread(z)), "U": float(upper_bound(z)), "L": float(lower_bound(z)),
           "u_max": float(umax)}
    out["verdict"] = _word(bool(hard_mask_one_half(z, umax)), bool(refuted_mask(z, umax)))
    return out


# ---------------------------------------------------------------- Q1 (descriptive)

def q1_describe(z):
    """Q1 for one cell's z (1-D): s with its two-sided 95 % chi-square interval, b with b +- t_(0.975,m-1)*s/sqrt(m);
    "extra spread" iff the lower limit of the s interval is above 1.00; "offset" iff |b| >= 0.43 and the b interval
    excludes 0. Descriptive: no rule reads it."""
    z = np.asarray(z, dtype=float)
    if z.ndim != 1:
        raise ValueError("q1_describe takes one cell's z (1-D)")
    _require_finite("q1_describe", z=z)
    m = z.size
    s, b = float(spread(z)), float(offset(z))
    half_width = float(_st.t.ppf(0.975, m - 1)) * s / np.sqrt(m)
    out = {
        "m": int(m), "s": s,
        "s_lo": s * float(_chi2_factor(m, 0.975)), "s_hi": s * float(_chi2_factor(m, 0.025)),
        "b": b, "b_lo": b - half_width, "b_hi": b + half_width,
    }
    out["extra_spread"] = bool(out["s_lo"] > 1.00)
    out["offset"] = bool(abs(b) >= Q1_OFFSET and (out["b_lo"] > 0 or out["b_hi"] < 0))
    return out


# ---------------------------------------------------------------- Q2 / Q3 (cascade), top-3 share, variant-driven

Q2_ROWS = ("A", "B_T", "C_T", "B_P", "C_P", "BC", "D43")
Q2_STEPS = (
    (1, ("B_P", "C_P"), 4, "P"),   # four zones, border 37|38
    (2, ("B_T", "C_T"), 4, "T"),   # four zones, border 39|40
    (3, ("BC",), 3, None),         # three zones (A, BC, D)
)


def q2_cascade(hard):
    """Q2 / Q3 cascade. hard: {cell: bool} for A, B_T, C_T, B_P, C_P, BC, D43. Walk in order, stop at the first hit:
    (1) B_P and C_P both hard, (2) B_T and C_T both hard, (3) BC hard, (4) none (no hard middle). A and D43 are hard
    or display by their own test. Returns step, zones (4 / 4 / 3 / None), middle rows, border ("P" iff step 1, "T" iff
    step 2, else None), hard_rows (hard rows among A, the middle rows, D43) and idea_ends (no hard row)."""
    missing = [c for c in Q2_ROWS if c not in hard]
    if missing:
        raise ValueError(f"q2_cascade: no verdict for {missing}")
    h = {c: bool(hard[c]) for c in Q2_ROWS}
    step, middle, zones, border = 4, [], None, None
    for step_, rows, zones_, border_ in Q2_STEPS:
        if all(h[r] for r in rows):
            step, middle, zones, border = step_, list(rows), zones_, border_
            break
    hard_rows = [r for r in ["A"] + middle + ["D43"] if h[r]]
    return {"step": step, "zones": zones, "middle": middle, "border": border,
            "hard_rows": hard_rows, "idea_ends": not hard_rows}


def top3_share(z):
    """(share, indices): share = sum of the three largest (z - b)^2 over their total (b = mean), and the sample
    indices of those three, largest first (ties: lower index first). A share above TOP3_FLAG is a flag, never a veto."""
    z = np.asarray(z, dtype=float)
    r2 = (z - z.mean(axis=-1, keepdims=True)) ** 2
    idx = np.argsort(-r2, axis=-1, kind="stable")[..., :3]
    return np.take_along_axis(r2, idx, axis=-1).sum(axis=-1) / r2.sum(axis=-1), idx


def residual_correlation(z_b, z_c):
    """Pearson correlation of the two cells' z - b over samples (Q3 prints it; report only)."""
    db = np.asarray(z_b, dtype=float)
    dc = np.asarray(z_c, dtype=float)
    db = db - db.mean(axis=-1, keepdims=True)
    dc = dc - dc.mean(axis=-1, keepdims=True)
    return (db * dc).sum(axis=-1) / np.sqrt((db * db).sum(axis=-1) * (dc * dc).sum(axis=-1))


def cell_cohort(z, ids, ref_mask, umax, carriers):
    """One cell, pooled samples in use. z, ids, ref_mask: one value per sample; carriers: the sample IDs that are VCF
    carriers of this cell (IDs not in use are ignored). Returns the pooled verdict with its numbers ("all"), the same
    without the carriers ("no_carriers"), "variant_driven" (not hard with all samples, hard once the carriers are
    removed), "hard" (the verdict with all samples: a variant-driven cell stays not hard), the top-3 share with the
    three sample IDs and their carrier status, and Q1 with all samples and without carriers. If removing the carriers
    leaves REF or TEST with fewer than 2 samples, the verdict without carriers is not computable: "no_carriers" is None,
    "no_carriers_reason" says why (else None), and the cell is not variant-driven."""
    z = np.asarray(z, dtype=float)
    ref = np.asarray(ref_mask, dtype=bool)
    ids = list(ids)
    if z.ndim != 1 or ref.shape != z.shape or len(ids) != z.size:
        raise ValueError("cell_cohort: z, ids and ref_mask must have one value per sample")
    if len(set(ids)) != len(ids):
        raise ValueError("cell_cohort: a sample ID is listed more than once")
    _require_finite("cell_cohort", z=z)
    carriers = set(carriers)
    is_carrier = np.array([i in carriers for i in ids], dtype=bool)
    keep_ = ~is_carrier
    all_ = pooled_verdict(z, ref, umax)
    left = {"REF": int((keep_ & ref).sum()), "TEST": int((keep_ & ~ref).sum())}
    small = [f"{h} {c}" for h, c in left.items() if c < 2]
    if small:
        no_car = None
        no_car_reason = (f"not computable: without the carriers fewer than 2 samples are left in {', '.join(small)} "
                         "(the SD of a half needs 2)")
    else:
        no_car = pooled_verdict(z[keep_], ref[keep_], umax)
        no_car_reason = None
    share, idx = top3_share(z)
    return {
        "all": all_,
        "no_carriers": no_car,
        "no_carriers_reason": no_car_reason,
        "n_carriers": int(is_carrier.sum()),
        "hard": all_["verdict"] == "hard",
        "variant_driven": all_["verdict"] != "hard" and no_car is not None and no_car["verdict"] == "hard",
        "top3": {
            "share": float(share),
            "flag": bool(share > TOP3_FLAG),
            "samples": [{"id": ids[i], "carrier": bool(is_carrier[i])} for i in idx.tolist()],
        },
        "q1_all": q1_describe(z),
        "q1_no_carriers": q1_describe(z[keep_]) if keep_.sum() >= 2 else None,
    }


# ---------------------------------------------------------------- Q4 (rules (a) and (b))

def c_e(m_ref):
    """c_E = t_{0.3675*(m_ref-1)}(1 - 0.025/147) * sqrt(1 + 1.57/m_ref) (the 147 is the plan's literal)."""
    return float(_st.t.ppf(1 - 0.025 / 147, 0.3675 * (m_ref - 1)) * np.sqrt(1 + 1.57 / m_ref))


def q4_rule_a(z_E, ref_mask):
    """Rule (a), vectorised. Constants (b_E, s_E*) = fit_robust(z_E of the REF samples in use); every sample in use
    is scored: z_E' = (z_E - b_E)/s_E*; a sample fires iff |z_E'| > c_e(m_ref), m_ref = number of REF samples.
    Returns {"b", "s_star", "m_ref", "cut", "z_prime", "fires" (per sample), "any" (per cohort)}."""
    z = np.asarray(z_E, dtype=float)
    ref = np.asarray(ref_mask, dtype=bool)
    b, s_star = fit_robust(z[..., ref])
    m_ref = int(ref.sum())
    cut = c_e(m_ref)
    zp = (z - b[..., None]) / s_star[..., None]
    fires = np.abs(zp) > cut
    return {"b": b, "s_star": s_star, "m_ref": m_ref, "cut": cut, "z_prime": zp, "fires": fires,
            "any": fires.any(axis=-1)}


def q4_rule_b(z_D43, z_D29, T4):
    """Rule (b), vectorised: paired delete-one jackknife one-sided lower 95 % bound of s(D43)/s(D29),
    exp(ln ratio - 1.645*SE_jk), SE_jk from l_i = ln s_D43(-i) - ln s_D29(-i); fires iff the bound is above T4.
    Returns {"ratio", "se_jk", "lower", "T4", "fires"}."""
    z43 = np.asarray(z_D43, dtype=float)
    z29 = np.asarray(z_D29, dtype=float)
    if z43.shape != z29.shape:
        raise ValueError("q4_rule_b: D43 and D29 must hold the same samples")
    se = _jackknife_se(_ln_sd_leave_one_out(z43) - _ln_sd_leave_one_out(z29))   # first: refuses m < 3, zero variance
    ratio = spread(z43) / spread(z29)
    lower = np.exp(np.log(ratio) - Z_Q4B * se)
    return {"ratio": ratio, "se_jk": se, "lower": lower, "T4": T4, "fires": lower > T4}


def q4_decision(z_E, z_D43, z_D29, ref_mask, T4, ids):
    """Q4 for the samples in use (1-D arrays, one value per sample): D29 iff rule (a) or rule (b) fires, else D43
    (the policy default, with E shown as a display row)."""
    ids = list(ids)
    arrays = {"z_E": np.asarray(z_E, dtype=float), "z_D43": np.asarray(z_D43, dtype=float),
              "z_D29": np.asarray(z_D29, dtype=float), "ref_mask": np.asarray(ref_mask, dtype=bool)}
    if any(a.ndim != 1 or a.size != len(ids) for a in arrays.values()):
        raise ValueError("q4_decision takes one cohort (1-D z_E, z_D43, z_D29 and REF mask) and one ID per sample: shapes "
                         + ", ".join(f"{k} {a.shape}" for k, a in arrays.items()) + f", ids {len(ids)}")
    _require_finite("q4_decision", z_E=arrays["z_E"], z_D43=arrays["z_D43"], z_D29=arrays["z_D29"])
    a = q4_rule_a(arrays["z_E"], arrays["ref_mask"])
    b = q4_rule_b(arrays["z_D43"], arrays["z_D29"], T4)
    fired = [ids[i] for i in np.flatnonzero(a["fires"])]
    rule_a = {"fires": bool(a["any"]), "samples": fired, "b_E": float(a["b"]), "s_E_star": float(a["s_star"]),
              "m_ref": a["m_ref"], "c_E": a["cut"]}
    rule_b = {"fires": bool(b["fires"]), "ratio": float(b["ratio"]), "se_jk": float(b["se_jk"]),
              "lower": float(b["lower"]), "T4": float(T4)}
    decision = "D29" if (rule_a["fires"] or rule_b["fires"]) else "D43"
    return {"decision": decision, "E_display_row": decision == "D43", "rule_a": rule_a, "rule_b": rule_b}


# ---------------------------------------------------------------- the M5 simulation (rerun at S3 with another n table)

M5_BANDS = (
    {"cell": "C_P", "s": 1.0, "kind": ">=", "limit": 0.97, "shift3": False},
    {"cell": "C_P", "s": 1.7, "kind": "<=", "limit": 0.03, "shift3": False},
    {"cell": "B_P", "s": 0.85, "kind": ">=", "limit": 0.60, "shift3": False},
    {"cell": "B_P", "s": 1.0, "kind": "<=", "limit": 0.20, "shift3": False},
    {"cell": "A", "s": 0.9, "kind": ">=", "limit": 0.80, "shift3": False},
    {"cell": "A", "s": 1.2, "kind": "<=", "limit": 0.05, "shift3": False},
    {"cell": "BC", "s": 1.5, "kind": ">=", "limit": 0.85, "shift3": False},
    {"cell": "BC", "s": 1.9, "kind": "<=", "limit": 0.12, "shift3": False},
    {"cell": "D43", "s": 1.2, "kind": ">=", "limit": 0.90, "shift3": False},
    {"cell": "D43", "s": 1.6, "kind": "<=", "limit": 0.05, "shift3": False},
    {"cell": "D29", "s": 1.0, "kind": "in", "limit": (0.40, 0.92), "shift3": True},   # 3 samples shifted by 4 SD
)
M5_M, M5_M_REF = 147, 77


def _inside(kind, limit, p):
    if kind == ">=":
        return p >= limit
    if kind == "<=":
        return p <= limit
    if kind == "in":
        return limit[0] <= p <= limit[1]
    raise ValueError(f"unknown band kind {kind!r}")


def m5_check(n_ref, cohorts=2000, seed=20261113, rule=hard_mask):
    """Control M5: for each band of M5_BANDS, `cohorts` made-up cohorts of m = 147 normal z with the planted s (the
    first 77 stand for REF, the last 70 for TEST; for the shifted band 4 is added to the first three samples),
    U_max = u_max(n_ref[cell]), P(hard) under `rule` (the pooled hard rule). Returns one dict per band with the band,
    U_max, P(hard) and whether it is inside. Bands are never rewritten."""
    rng = np.random.default_rng(seed)
    ref = np.arange(M5_M) < M5_M_REF
    out = []
    for band in M5_BANDS:
        um = float(u_max(np.asarray(n_ref[band["cell"]], dtype=float)))
        z = rng.normal(0.0, band["s"], (cohorts, M5_M))
        if band["shift3"]:
            z[:, :3] += 4.0
        p = float(np.mean(rule(z, ref, um)))
        out.append({**band, "u_max": um, "cohorts": int(cohorts), "p_hard": p,
                    "inside": bool(_inside(band["kind"], band["limit"], p))})
    return out


# ---------------------------------------------------------------- Q5: the cut (section 2, Q5) and the B0 cut (section 9)

Q5_ALPHA = 0.01            # 1 % per sample, Sidak over k rows
Q5_DF_FACTOR = 0.3675      # df = 0.3675*(m_fit - 1): the MAD's large-sample efficiency
Q5_LOC_VAR = 1.57          # location variance 1.57/m_fit: the median's large-sample constant
Q5_NOT_REFUTED_MAX = 4     # owner: A <= 4 "not refuted"
Q5_REFUTED_MIN = 5         # owner: A >= 5 "the 1 % budget is refuted"
Q5_ENDS_MIN = 8            # owner: A >= 8 "the idea ends"
B0_MARGIN = 4              # section 9: calibration earns its place iff B0 has at least 4 more alarms than A


def c_k(m_fit, k):
    """c_k = t_{0.3675*(m_fit-1)}(1 - p_k/2) * sqrt(1 + 1.57/m_fit), p_k = 1 - 0.99^(1/k). Vectorised over m_fit.
    Raises ValueError if m_fit < 2 or k < 1."""
    m = np.asarray(m_fit, dtype=float)
    kk = np.asarray(k, dtype=float)
    if not (np.all(m >= 2) and np.all(kk >= 1)):
        raise ValueError(f"c_k: needs m_fit >= 2 and k >= 1 (got m_fit {m_fit!r}, k {k!r})")
    p = 1.0 - (1.0 - Q5_ALPHA) ** (1.0 / kk)
    out = _st.t.ppf(1.0 - p / 2.0, Q5_DF_FACTOR * (m - 1.0)) * np.sqrt(1.0 + Q5_LOC_VAR / m)
    return float(out) if np.ndim(out) == 0 else out


def sidak_normal_cut(k):
    """The cut of B0: norm.ppf(1 - (1 - 0.99^(1/k))/2)."""
    if k < 1:
        raise ValueError(f"sidak_normal_cut: k = {k!r}, needs k >= 1")
    return float(_st.norm.ppf(1.0 - (1.0 - (1.0 - Q5_ALPHA) ** (1.0 / k)) / 2.0))


# ---------------------------------------------------------------- K_ref (section 2, Q5)

def k_ref_rows(z_ref_by_cell, umax_by_cell) -> dict:
    """K_ref: the rows that are hard by the one-half rule on the reference half alone, in the layout that q2_cascade
    picks on the reference half alone; row D is D43 (other cells given are ignored). z_ref_by_cell: {cell: z of the REF
    samples in use (1-D)}; umax_by_cell: {cell: U_max}. Returns {"rows": the ordered K_ref cells (A if hard, the middle
    rows of the step that hit, D43 if hard), "no_row": rows empty, "layout": the cascade, "verdicts": {cell: one-half
    verdict}}. It reads no tag, genotype or call."""
    missing = [c for c in Q2_ROWS if c not in z_ref_by_cell or c not in umax_by_cell]
    if missing:
        raise ValueError(f"k_ref_rows: no z or U_max for {missing}")
    verdicts = {c: one_half_verdict(z_ref_by_cell[c], float(umax_by_cell[c])) for c in Q2_ROWS}
    layout = q2_cascade({c: verdicts[c]["verdict"] == "hard" for c in Q2_ROWS})
    rows = list(layout["hard_rows"])
    return {"rows": rows, "no_row": not rows, "layout": layout, "verdicts": verdicts}


# ---------------------------------------------------------------- Q5: the cross-fit alarm count

def crossfit(z, ref_mask, carrier, cut_fn=None) -> dict:
    """The Q5 cross-fit, vectorised over leading axes. z: (..., k, m), k = K_ref rows, m = samples in use; ref_mask:
    (m,), True = REF; carrier: (k, m), True where the sample is a VCF carrier of that row's cell.

    Direction 1 fits on REF and scores TEST; direction 2 fits on TEST and scores REF. Per direction and row the fit set
    is the fit half's non-carriers of that row's cell, (b_ref, s_ref*) = fit_robust(z of the fit set), s_fit = SD
    (ddof 1) of the same set; m_fit = the smallest fit set among the rows; cut = cut_fn(m_fit, k) (default c_k). A
    scored sample alarms iff any row has |(z - b_ref)/s_ref*| > cut. A = alarms over both directions among the samples
    that are non-carriers of every K_ref cell ("in_A"); the alarms of the other samples are counted apart.

    Returns {"directions": [two dicts with direction, fit_sizes, m_fit, cut, b_ref (..., k), s_star (..., k),
    s_fit (..., k), alarm (..., m; False where not scored), scored (m,)], "in_A" (m,), "A" (...), "carrier_alarms" (...)}.
    Raises ValueError on non-finite z, wrong shapes, or a fit set with fewer than 2 samples."""
    z = np.asarray(z, dtype=float)
    if z.ndim < 2:
        raise ValueError(f"crossfit: z must be (..., k, m), got shape {z.shape}")
    k, m = z.shape[-2:]
    ref = np.asarray(ref_mask, dtype=bool)
    car = np.asarray(carrier, dtype=bool)
    if k < 1 or ref.shape != (m,) or car.shape != (k, m):
        raise ValueError(f"crossfit: z {z.shape}, ref_mask {ref.shape}, carrier {car.shape}: need (..., k, m), (m,), (k, m)")
    _require_finite("crossfit", z=z)
    cut_fn = c_k if cut_fn is None else cut_fn
    in_a = ~car.any(axis=0)
    lead = z.shape[:-2]
    directions = []
    for d, (fit_half, score_half) in ((1, (ref, ~ref)), (2, (~ref, ref))):
        b = np.empty(lead + (k,))
        s_star = np.empty(lead + (k,))
        s_fit = np.empty(lead + (k,))
        sizes = []
        for r in range(k):
            idx = np.flatnonzero(fit_half & ~car[r])
            if idx.size < 2:
                raise ValueError(f"crossfit: direction {d}, row {r}: {idx.size} non-carrier(s) in the fit half, needs >= 2")
            zf = z[..., r, idx]
            b[..., r], s_star[..., r] = fit_robust(zf)
            s_fit[..., r] = spread(zf)
            sizes.append(int(idx.size))
        m_fit = min(sizes)
        cut = float(cut_fn(m_fit, k))
        sc = np.flatnonzero(score_half)
        zp = (z[..., :, sc] - b[..., None]) / s_star[..., None]
        alarm = np.zeros(lead + (m,), dtype=bool)
        alarm[..., sc] = (np.abs(zp) > cut).any(axis=-2)
        directions.append({"direction": d, "fit_sizes": sizes, "m_fit": m_fit, "cut": cut, "b_ref": b,
                           "s_star": s_star, "s_fit": s_fit, "alarm": alarm, "scored": score_half.copy()})
    a_count = sum((dd["alarm"] & in_a).sum(axis=-1) for dd in directions)
    carrier_alarms = sum((dd["alarm"] & ~in_a).sum(axis=-1) for dd in directions)
    return {"directions": directions, "in_A": in_a, "A": a_count, "carrier_alarms": carrier_alarms}


def q5_decision(a_count) -> dict:
    """Q5 words from A: <= 4 "not refuted"; >= 5 "the 1 % budget is refuted"; >= 8 "the idea ends" (constants do not
    carry from person to person)."""
    a = int(a_count)
    if a >= Q5_ENDS_MIN:
        word = "the idea ends"
    elif a >= Q5_REFUTED_MIN:
        word = "the 1 % budget is refuted"
    else:
        word = "not refuted"
    return {"A": a, "decision": word, "refuted": a >= Q5_REFUTED_MIN, "ends": a >= Q5_ENDS_MIN}


def b0_alarms(z, carrier) -> dict:
    """Baseline B0 (section 9), vectorised: no fit, b = 0, s = 1, cut = sidak_normal_cut(k), the same rows, one pass over
    all samples (both halves) that are non-carriers of every K_ref cell. z: (..., k, m); carrier: (k, m).
    Returns {"cut", "alarm" (..., m; False for samples out), "in_A" (m,), "count" (...)}."""
    z = np.asarray(z, dtype=float)
    car = np.asarray(carrier, dtype=bool)
    if z.ndim < 2 or car.shape != z.shape[-2:]:
        raise ValueError(f"b0_alarms: z {z.shape}, carrier {car.shape}: need (..., k, m) and (k, m)")
    _require_finite("b0_alarms", z=z)
    cut = sidak_normal_cut(z.shape[-2])
    in_a = ~car.any(axis=0)
    alarm = (np.abs(z) > cut).any(axis=-2) & in_a
    return {"cut": cut, "alarm": alarm, "in_A": in_a, "count": alarm.sum(axis=-1)}


def calibration_earns_place(b0_count, a_count) -> bool:
    """Section 9: calibration earns its place iff B0 has at least B0_MARGIN more alarms than A."""
    return bool(int(b0_count) - int(a_count) >= B0_MARGIN)


def _carrier_matrix(rows, ids, carriers_by_cell):
    """(matrix (rows, ids), {cell: number of its carrier IDs that match no sample ID}). The count makes an ID-format
    mismatch visible in the report (carriers not in use are counted too); it decides nothing."""
    missing = [c for c in rows if c not in carriers_by_cell]
    if missing:
        raise ValueError(f"no carrier list for K_ref cell(s) {missing} (an empty list must be given explicitly)")
    id_set = set(ids)
    mat = np.zeros((len(rows), len(ids)), dtype=bool)
    unmatched = {}
    for r, c in enumerate(rows):
        cset = set(carriers_by_cell[c])
        mat[r] = [i in cset for i in ids]
        unmatched[c] = len(cset - id_set)
    return mat, unmatched


def q5_cohort(k_ref, z_by_cell, ids, ref_mask, carriers_by_cell) -> dict:
    """Q5 and B0 on one cohort. k_ref: the ordered K_ref cells (k_ref_rows(...)["rows"]); z_by_cell: {cell: z of the
    samples in use, in the order of ids}; ref_mask: True = REF per sample; carriers_by_cell: {cell: IDs of its VCF
    carriers} for every K_ref cell. If K_ref is empty, Q5 and B0 are "no row" and not run. Returns a JSON-serialisable
    dict: per direction the constants per cell, m_fit, cut and the alarms by ID (carriers apart); A and its decision;
    B0's cut, count and alarms; whether calibration earns its place; and per K_ref cell the number of carrier IDs that
    match no sample ID ("carriers_unmatched", report only)."""
    rows = list(k_ref)
    if not rows:
        return {"status": "no row", "Q5": "no row", "B0": "no row", "rows": []}
    ids = list(ids)
    if len(set(ids)) != len(ids):
        raise ValueError("q5_cohort: a sample ID is listed more than once")
    ref = np.asarray(ref_mask, dtype=bool)
    z = np.array([np.asarray(z_by_cell[c], dtype=float) for c in rows])
    if z.shape != (len(rows), len(ids)) or ref.shape != (len(ids),):
        raise ValueError(f"q5_cohort: z {z.shape}, ref_mask {ref.shape} for {len(rows)} rows and {len(ids)} IDs")
    car, unmatched = _carrier_matrix(rows, ids, carriers_by_cell)
    cf = crossfit(z, ref, car)
    b0 = b0_alarms(z, car)
    in_a = cf["in_A"]
    directions = {}
    for dd in cf["directions"]:
        fit_name, scored_name = ("REF", "TEST") if dd["direction"] == 1 else ("TEST", "REF")
        directions[str(dd["direction"])] = {
            "fit": fit_name, "scored": scored_name, "m_fit": dd["m_fit"], "cut": dd["cut"],
            "constants": {c: {"b_ref": float(dd["b_ref"][r]), "s_star": float(dd["s_star"][r]),
                              "s_fit": float(dd["s_fit"][r]), "fit_size": dd["fit_sizes"][r]}
                          for r, c in enumerate(rows)},
            "alarms": [ids[i] for i in np.flatnonzero(dd["alarm"] & in_a)],
            "carrier_alarms": [ids[i] for i in np.flatnonzero(dd["alarm"] & ~in_a)],
        }
    a_count = int(cf["A"])
    return {
        "status": "run", "rows": rows, "k": len(rows), "m": len(ids), "m_in_A": int(in_a.sum()),
        "directions": directions, "A": a_count, "carrier_alarm_count": int(cf["carrier_alarms"]),
        "carriers_unmatched": unmatched,
        "decision": q5_decision(a_count),
        "B0": {"cut": b0["cut"], "count": int(b0["count"]), "alarms": [ids[i] for i in np.flatnonzero(b0["alarm"])]},
        "calibration_earns_place": calibration_earns_place(int(b0["count"]), a_count),
    }


# ---------------------------------------------------------------- R3: count glue (A4)

R3_MEDIAN_RANGE = (0.88, 1.00)
R3_RATIO_MAX = 1.00
R3_SD_MULT = 5.0
R3_FLOOR = 0.06


def r3_check(n_voters, n_gb, is_positive) -> dict:
    """R3 for one cell and one half: r_i = n_voters_i/n_gb_i. Alive iff the median of r over the PLAIN samples is in
    [0.88, 1.00], no sample (plain or positive) has r > 1.00, and no PLAIN sample is below that median by more than
    max(5*sqrt(r(1-r)/n_gb_i), 0.06) (r = the half's plain median, the sample's own n_gb_i). For positives only the
    clause "not above 1.00" applies. Returns the median, the violations by kind (sample indices) and alive."""
    nv = np.asarray(n_voters, dtype=float)
    ng = np.asarray(n_gb, dtype=float)
    pos = np.asarray(is_positive, dtype=bool)
    if nv.ndim != 1 or ng.shape != nv.shape or pos.shape != nv.shape:
        raise ValueError(f"r3_check: n_voters {nv.shape}, n_gb {ng.shape}, is_positive {pos.shape}: need one value per sample")
    _require_finite("r3_check", n_voters=nv, n_gb=ng)
    if not np.all(ng > 0):
        raise ValueError(f"r3_check: {int(np.sum(~(ng > 0)))} sample(s) with n_gb <= 0")
    plain = ~pos
    if not plain.any():
        raise ValueError("r3_check: no plain sample (the median is over the plain samples)")
    r = nv / ng
    med = float(np.median(r[plain]))
    # r(1 - r) is clipped at 0 for a median above 1 (which already fails the median clause)
    tol = np.maximum(R3_SD_MULT * np.sqrt(max(med * (1.0 - med), 0.0) / ng), R3_FLOOR)
    above = np.flatnonzero(r > R3_RATIO_MAX).tolist()
    below = np.flatnonzero(plain & (r < med - tol)).tolist()
    in_range = bool(R3_MEDIAN_RANGE[0] <= med <= R3_MEDIAN_RANGE[1])
    return {"median": med, "median_in_range": in_range, "above_1": above, "below_median": below,
            "alive": in_range and not above and not below, "m_plain": int(plain.sum()), "m_positive": int(pos.sum()),
            "ratios": r.tolist()}


# ---------------------------------------------------------------- R5: within-sample split

R5_TAIL = 0.001


def r5_stat(k_a, n_a, k_b, n_b):
    """(z_w, SD): z_w = (k_a/n_a - k_b/n_b)/sqrt(0.25*(1/n_a + 1/n_b)) per sample, SD (ddof 1) of z_w over the samples
    (last axis). Raises ValueError if any n_a or n_b <= 0, or any k is not finite or outside [0, n]."""
    k_a, n_a, k_b, n_b = (np.asarray(x, dtype=float) for x in (k_a, n_a, k_b, n_b))
    if not (np.all(n_a > 0) and np.all(n_b > 0)):
        raise ValueError("r5_stat: a half of a sample with n <= 0 (or NaN) has no z_w")
    _require_finite("r5_stat", k_a=k_a, k_b=k_b)
    if not (np.all((k_a >= 0) & (k_a <= n_a)) and np.all((k_b >= 0) & (k_b <= n_b))):
        raise ValueError("r5_stat: a half of a sample with k outside [0, n]")
    z_w = (k_a / n_a - k_b / n_b) / np.sqrt(0.25 * (1.0 / n_a + 1.0 / n_b))
    return z_w, spread(z_w)


def r5_band(m):
    """(lo_m, hi_m) = (sqrt(chi2_(0.001,m-1)/(m-1)), sqrt(chi2_(0.999,m-1)/(m-1))). Raises ValueError if m < 2 (the
    band would be NaN and a stop control would pass silently)."""
    if not m >= 2:
        raise ValueError(f"r5_band: m = {m!r}, needs m >= 2")
    return (float(np.sqrt(_st.chi2.ppf(R5_TAIL, m - 1) / (m - 1))),
            float(np.sqrt(_st.chi2.ppf(1.0 - R5_TAIL, m - 1) / (m - 1))))


def r5_verdict(sd, m) -> dict:
    """R5 per cell: below lo_m "lower tripwire" (a stop: a look for double counting); above hi_m "within-sample" (a label,
    no stop); inside "alive"."""
    _require_finite("r5_verdict", sd=sd)
    lo, hi = r5_band(m)
    sd = float(sd)
    verdict = "lower tripwire" if sd < lo else ("within-sample" if sd > hi else "alive")
    return {"sd": sd, "m": int(m), "lo": lo, "hi": hi, "verdict": verdict, "stop": verdict == "lower tripwire"}


# ---------------------------------------------------------------- R6 / R7: closed-form powers and the Poisson-binomial band

R6_F = 1.0 / 3.0           # f' = 1/3 after the plant
R6_COUNT_VAR = 0.889       # counting variance 4f'(1 - f'), the constant of the record
R6_EXCESS_W = 0.593        # excess variance weight after the plant (0.77^2)
R6_OFFSET_W = 0.23         # offset weight after the plant
LABEL_PI = 0.9             # "cannot see a deletion" iff mean pi below 0.9
BAND_FAMILY = 0.95         # per-check level 1 - 0.95^(1/c), c = 3 * K_ref rows
R7_MAX_FIRE = 2            # R7 (ii): alive iff at most 2 positives fire
LABEL_READING = "one mean over all planted samples of the row"  # amendment 1 H1 (owner, 2026-11-12, before S3)
GATE_HOLDS = "every condition of the Q5 gate holds (amendment 1 H1)"
GATE_LABELLED = "the run is labelled ({}): no row touches PASS"


def _two_sided_power(mu, sd, cut):
    """P(|N(mu, sd^2)| > cut)."""
    return _st.norm.sf((cut - mu) / sd) + _st.norm.cdf((-cut - mu) / sd)


def r6_pi(k, n, b_ref, s_star, s_fit, cut):
    """R6 closed form per planted sample: pi_i = P(|N(mu_i, sd_i^2)| > cut), mu_i = (2f' - 1)*sqrt(n_i')/s* -
    0.23*b_ref/s*, f' = 1/3, n_i' = n_i - k_i/2 (the sample's own unplanted k and n), sd_i = sqrt(0.889 + 0.593*(s^2 -
    1))/s*, s = s_fit (SD of z over the fit half's non-carriers of the cell), s* = s_ref*."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    n_prime = n - k / 2.0
    var = R6_COUNT_VAR + R6_EXCESS_W * (float(s_fit) ** 2 - 1.0)
    if not np.all(n_prime > 0) or not var > 0 or not float(s_star) > 0:
        raise ValueError(f"r6_pi: needs n - k/2 > 0, s* > 0 and 0.889 + 0.593*(s^2 - 1) > 0 (s {s_fit!r}, s* {s_star!r})")
    mu = (2.0 * R6_F - 1.0) * np.sqrt(n_prime) / s_star - R6_OFFSET_W * b_ref / s_star
    return _two_sided_power(mu, np.sqrt(var) / s_star, cut)


def r7_pi(n, s_star, s_fit, cut, d=0.0):
    """R7 (i) closed form per positive (no plant): mu_i = (-sqrt(n_i)/3 + d)/s* with d = 0, sd_i = sqrt(0.889 + s^2 -
    1)/s*, s = s_fit, s* = s_ref*."""
    n = np.asarray(n, dtype=float)
    var = R6_COUNT_VAR + float(s_fit) ** 2 - 1.0
    if not np.all(n > 0) or not var > 0 or not float(s_star) > 0:
        raise ValueError(f"r7_pi: needs n > 0, s* > 0 and 0.889 + s^2 - 1 > 0 (s {s_fit!r}, s* {s_star!r})")
    mu = (-np.sqrt(n) / 3.0 + d) / s_star
    return _two_sided_power(mu, np.sqrt(var) / s_star, cut)


def poisson_binomial_pmf(p):
    """Exact distribution of a sum of independent Bernoulli(p_i) (convolution)."""
    p = np.asarray(p, dtype=float).ravel()
    if not (np.all(np.isfinite(p)) and np.all((p >= 0) & (p <= 1))):
        raise ValueError("poisson_binomial_pmf: every p must be a finite number in [0, 1]")
    pmf = np.array([1.0])
    for x in p:
        pmf = np.convolve(pmf, [1.0 - x, x])
    return pmf


def pb_band(p, level):
    """(lo, hi): lo = smallest j with P(X <= j) >= level/2, hi = smallest j with P(X <= j) >= 1 - level/2, X the
    Poisson-binomial sum of p. The last value of the cumulative sum is set to exactly 1 (it is 1 by definition)."""
    if not 0 < level < 1:
        raise ValueError(f"pb_band: level {level!r} not in (0, 1)")
    cdf = np.minimum(np.cumsum(poisson_binomial_pmf(p)), 1.0)
    cdf[-1] = 1.0
    return int(np.argmax(cdf >= level / 2.0)), int(np.argmax(cdf >= 1.0 - level / 2.0))


def band_level(n_rows):
    """Per-check level of R6 / R7 (i): 1 - 0.95^(1/c), c = 3 * (number of K_ref rows)."""
    if n_rows < 1:
        raise ValueError(f"band_level: {n_rows!r} K_ref rows, needs >= 1")
    return float(1.0 - BAND_FAMILY ** (1.0 / (3 * n_rows)))


def r6_direction(k_plant, n_plant, k, n, b_ref, s_star, s_fit, cut, level) -> dict:
    """R6 for one K_ref row and one direction: every plain sample in use of the scored half, planted. Planted z =
    z_score(k_plant, n_plant), z' = (z - b_ref)/s_ref* with the fit half's constants of the row; flags = scored samples
    with |z'| > cut (the direction's cut). Band [lo, hi] = pb_band(r6_pi(...), level); alive iff lo <= flags <= hi."""
    z_plant = z_score(k_plant, n_plant)
    _require_finite("r6_direction", z_plant=z_plant, b_ref=b_ref, s_star=s_star, s_fit=s_fit)
    zp = (z_plant - b_ref) / s_star
    flags = int(np.sum(np.abs(zp) > cut))
    pi = r6_pi(k, n, b_ref, s_star, s_fit, cut)
    lo, hi = pb_band(pi, level)
    return {"n_scored": int(np.size(z_plant)), "flags": flags, "lo": lo, "hi": hi, "alive": bool(lo <= flags <= hi),
            "mean_pi": float(np.mean(pi)), "pi": pi.tolist(), "cut": float(cut), "level": float(level)}


def r6_cohort(q5, tables_by_cell, ids, ref_mask) -> dict:
    """R6 for every K_ref row and both directions (TEST plants with the REF constants of direction 1, REF plants with
    the TEST constants of direction 2). q5: the result of q5_cohort; tables_by_cell: {cell: {"k", "n", "k_plant",
    "n_plant"}, one value per sample in the order of ids}. A row is dead if either direction is outside its band.
    The label "cannot see a deletion" is read as one mean of pi over all planted samples of the row (amendment 1 H1):
    `labelled` is that mean below 0.9. The two one-direction means are printed, report only. K_ref empty: "no row"."""
    if q5.get("status") != "run":
        return {"status": "no row"}
    ids = list(ids)
    ref = np.asarray(ref_mask, dtype=bool)
    if ref.shape != (len(ids),):
        raise ValueError(f"r6_cohort: ref_mask {ref.shape} for {len(ids)} IDs")
    level = band_level(len(q5["rows"]))
    rows = {}
    for cell in q5["rows"]:
        t = {key: np.asarray(tables_by_cell[cell][key], dtype=float) for key in ("k", "n", "k_plant", "n_plant")}
        if any(a.shape != (len(ids),) for a in t.values()):
            raise ValueError(f"r6_cohort: the tables of {cell} need one value per sample")
        dirs = {}
        for d, scored in (("1", ~ref), ("2", ref)):
            dq = q5["directions"][d]
            c = dq["constants"][cell]
            dirs[d] = r6_direction(t["k_plant"][scored], t["n_plant"][scored], t["k"][scored], t["n"][scored],
                                   c["b_ref"], c["s_star"], c["s_fit"], dq["cut"], level)
        pooled = float(np.mean(dirs["1"]["pi"] + dirs["2"]["pi"]))
        label = {"reading": LABEL_READING, "labelled": bool(pooled < LABEL_PI)}
        for key, mean_pi in (("direction_1", dirs["1"]["mean_pi"]), ("direction_2", dirs["2"]["mean_pi"]),
                             ("pooled", pooled)):
            label[key] = {"mean_pi": mean_pi, "below_0_9": bool(mean_pi < LABEL_PI)}
        rows[cell] = {"directions": dirs, "alive": bool(dirs["1"]["alive"] and dirs["2"]["alive"]), "label": label}
    return {"status": "run", "level": level, "rows": rows}


def r7_cohort(q5, pos_tables_by_cell, pos_ids) -> dict:
    """R7 on the positives (N = 3, f = 1/3), scored with the REF constants and cut (direction 1 of q5).
    (i) wrong claim "plain": z = z_score(k, n), z' = (z - b_ref)/s_ref*, flags per row; band from r7_pi with the same
    rule and level as R6; label "cannot see a deletion" iff mean pi < 0.9 (reported); the minimum over the positives of
    |z'|/cut; how many positives are flagged by at least one K_ref row.
    (ii) right claim: z_c = (3k - n)/sqrt(2n), divided by s_ref*, b = 0, the same cut; a positive fires iff any K_ref
    row has |z_c/s_ref*| > cut; alive iff at most 2 fire. pos_tables_by_cell: {cell: {"k", "n"}, one value per
    positive in the order of pos_ids}. K_ref empty: "no row"."""
    if q5.get("status") != "run":
        return {"status": "no row"}
    pos_ids = list(pos_ids)
    d1 = q5["directions"]["1"]
    cut = d1["cut"]
    level = band_level(len(q5["rows"]))
    flagged_any = np.zeros(len(pos_ids), dtype=bool)
    fires = np.zeros(len(pos_ids), dtype=bool)
    rows = {}
    for cell in q5["rows"]:
        k = np.asarray(pos_tables_by_cell[cell]["k"], dtype=float)
        n = np.asarray(pos_tables_by_cell[cell]["n"], dtype=float)
        if k.shape != (len(pos_ids),) or n.shape != k.shape:
            raise ValueError(f"r7_cohort: the tables of {cell} need one value per positive")
        c = d1["constants"][cell]
        z = z_score(k, n)
        _require_finite("r7_cohort", z=z)
        zp = (z - c["b_ref"]) / c["s_star"]
        flagged = np.abs(zp) > cut
        flagged_any |= flagged
        pi = r7_pi(n, c["s_star"], c["s_fit"], cut)
        lo, hi = pb_band(pi, level)
        flags = int(flagged.sum())
        mean_pi = float(np.mean(pi))
        zc = (3.0 * k - n) / np.sqrt(2.0 * n) / c["s_star"]
        fires |= np.abs(zc) > cut
        rows[cell] = {"flags": flags, "lo": lo, "hi": hi, "alive": bool(lo <= flags <= hi), "mean_pi": mean_pi,
                      "expected_misses": float(np.sum(1.0 - pi)), "label_cannot_see_deletion": bool(mean_pi < LABEL_PI),
                      "min_ratio": float(np.min(np.abs(zp)) / cut)}
    n_fire = int(fires.sum())
    return {"status": "run", "level": level, "cut": cut, "rows": rows,
            "n_flagged_any_row": int(flagged_any.sum()), "n_positives": len(pos_ids),
            "right_claim": {"n_fire": n_fire, "fired": [pos_ids[i] for i in np.flatnonzero(fires)],
                            "alive": n_fire <= R7_MAX_FIRE}}


# ---------------------------------------------------------------- R8: spread scales with n

R8_SE_MULT = 3.0


def _var_leave_one_out(z):
    """Variance (ddof 1) of the samples without i, for every i (last axis)."""
    m = z.shape[-1]
    d = z - z.mean(axis=-1, keepdims=True)
    ss = (d * d).sum(axis=-1, keepdims=True)
    return (ss - d * d * m / (m - 1)) / (m - 2)


def r8_check(z30, n30, z_nat, n_nat) -> dict:
    """R8 for one row: d = (s30^2 - 1)/n_bar30 - (s_nat^2 - 1)/n_bar_nat (the same samples in both arms), paired
    delete-one jackknife SE of d (sample i left out of both arms); alive iff |d| <= 3*SE_jk."""
    arrays = [np.asarray(x, dtype=float) for x in (z30, n30, z_nat, n_nat)]
    if any(a.ndim != 1 or a.shape != arrays[0].shape for a in arrays):
        raise ValueError("r8_check: z30, n30, z_nat, n_nat need one value per sample (the same samples)")
    z30, n30, z_nat, n_nat = arrays
    _require_finite("r8_check", z30=z30, n30=n30, z_nat=z_nat, n_nat=n_nat)
    m = z30.size
    if m < 3:
        raise ValueError(f"r8_check: needs m >= 3 samples (got {m})")
    d = (z30.var(ddof=1) - 1.0) / n30.mean() - (z_nat.var(ddof=1) - 1.0) / n_nat.mean()
    nb30 = (n30.sum() - n30) / (m - 1)
    nbnat = (n_nat.sum() - n_nat) / (m - 1)
    d_i = (_var_leave_one_out(z30) - 1.0) / nb30 - (_var_leave_one_out(z_nat) - 1.0) / nbnat
    se = float(_jackknife_se(d_i))
    return {"d": float(d), "se_jk": se, "m": int(m), "alive": bool(abs(d) <= R8_SE_MULT * se)}


# ---------------------------------------------------------------- R10: leave-out

def r10_leave_out(z, carrier, ids=None) -> dict:
    """R10 for one row (1-D z, b = mean): s with the top 1 and with the top 3 samples (largest |z - b|, ties: lower
    index first) left out; the 10 largest |z - b| with sample index, ID and carrier mark; the top-3 share and its flag
    (above 0.21: a flag, no veto)."""
    z = np.asarray(z, dtype=float)
    car = np.asarray(carrier, dtype=bool)
    if z.ndim != 1 or car.shape != z.shape or (ids is not None and len(ids) != z.size):
        raise ValueError("r10_leave_out: z, carrier (and ids) need one value per sample")
    _require_finite("r10_leave_out", z=z)
    if z.size < 5:
        raise ValueError(f"r10_leave_out: needs m >= 5 (s with 3 samples out needs 2 left), got {z.size}")
    dev = np.abs(z - offset(z))
    order = np.argsort(-dev, kind="stable")
    share, _ = top3_share(z)
    return {
        "s": float(spread(z)),
        "s_top1_out": float(spread(np.delete(z, order[:1]))),
        "s_top3_out": float(spread(np.delete(z, order[:3]))),
        "top10": [{"index": int(i), "id": None if ids is None else ids[i], "abs_dev": float(dev[i]),
                   "carrier": bool(car[i])} for i in order[:10]],
        "top3_share": float(share), "top3_flag": bool(share > TOP3_FLAG),
    }


# ---------------------------------------------------------------- the PASS gate (section 2 Q5, amendment 1 H1)

MIDDLE_ROWS = ("B_P", "C_P", "B_T", "C_T", "BC")
LAYOUT_KEYS = ("step", "zones", "middle", "border")   # the layout part of a q2_cascade result (hard_rows is not layout)
NOT_APPLICABLE = "not applicable"


def gate_under_labels(gate, status) -> dict:
    """The PASS gate after the run's labels (section 10, R9): if the run is exploratory, has no result or a withheld
    verdict, every row gets may_touch_pass False and the reason names the labels. Returns a new dict."""
    labels = [n for n in ("exploratory", "no_result", "verdict_withheld") if status[n]]
    out = json.loads(json.dumps(gate))
    if labels:
        for row in out["rows"]:
            row["may_touch_pass"] = False
            row["reason"] = GATE_LABELLED.format(", ".join(labels))
    return out


def _q4_word(q4_result):
    """The Q4 decision ("D43" or "D29") from the dict returned by q4_decision, or from that bare word."""
    word = q4_result.get("decision") if isinstance(q4_result, dict) else q4_result
    if not (isinstance(word, str) and word in ("D43", "D29")):
        raise ValueError(f"pass_gate: Q4 result {q4_result!r} is neither a q4_decision result nor 'D43' / 'D29'")
    return word


def _layout_key(layout, name):
    if not (isinstance(layout, dict) and all(k in layout for k in LAYOUT_KEYS)):
        raise ValueError(f"pass_gate: {name} {layout!r} is not a q2_cascade layout (needs {list(LAYOUT_KEYS)})")
    return tuple(tuple(v) if isinstance(v, list) else v for v in (layout[k] for k in LAYOUT_KEYS))


def pass_gate(k_ref, final_hard, q5, r6, r7, q4_result, ref_layout, pooled_layout) -> dict:
    """Per K_ref row, each condition of the gate of Q5: in K_ref, hard in the final verdict, A <= 4, R6 band alive in
    both directions, R7 (i) band alive, R7 (ii) alive (at most 2 of the positives fire), the R7 label, the three R6
    label readings, D row display-only if Q4 ended in D29, and for a middle row (B_P, C_P, B_T, C_T, BC) whether the
    reference-half layout equals the pooled one (A and D43: "not applicable"). q4_result: the dict returned by
    q4_decision (or its word "D43" / "D29"); ref_layout, pooled_layout: q2_cascade results (k_ref_rows(...)["layout"]
    and the pooled cascade). may_touch_pass is True only if every condition holds: in K_ref, hard in the final verdict,
    A <= 4, the R6 band alive in both directions, R6 not labelled (one mean, amendment 1 H1), the R7 (i) band alive,
    R7 (ii) alive, R7 (i) not labelled, not the D row under a Q4 of D29, and for a middle row the same layout on the
    reference half as pooled. `reason` names the failed conditions. S5 sets every row to False when the run is
    labelled (exploratory, no result, verdict withheld). K_ref empty: "no row"."""
    q4_word = _q4_word(q4_result)
    same_layout = _layout_key(ref_layout, "ref_layout") == _layout_key(pooled_layout, "pooled_layout")
    rows = []
    for cell in k_ref:
        r6row = r6["rows"][cell]
        r7row = r7["rows"][cell]
        cond = {
            "in_k_ref": True,
            "hard_final": bool(final_hard[cell]),
            "A_le_4": bool(q5["A"] <= Q5_NOT_REFUTED_MAX),
            "r6_band_alive_direction_1": bool(r6row["directions"]["1"]["alive"]),
            "r6_band_alive_direction_2": bool(r6row["directions"]["2"]["alive"]),
            "r7_i_band_alive": bool(r7row["alive"]),
            "r7_ii_alive": bool(r7["right_claim"]["alive"]),
            "r7_label_cannot_see_deletion": bool(r7row["label_cannot_see_deletion"]),
            "d_row_display_only": cell == "D43" and q4_word == "D29",
            "ref_layout_equals_pooled": same_layout if cell in MIDDLE_ROWS else NOT_APPLICABLE,
        }
        for key in ("direction_1", "direction_2", "pooled"):
            cond[f"r6_label_{key}_below_0_9"] = bool(r6row["label"][key]["below_0_9"])
        cond["r6_labelled_cannot_see_deletion"] = bool(r6row["label"]["labelled"])
        need = {"in_k_ref": True, "hard_final": True, "A_le_4": True, "r6_band_alive_direction_1": True,
                "r6_band_alive_direction_2": True, "r6_labelled_cannot_see_deletion": False, "r7_i_band_alive": True,
                "r7_ii_alive": True, "r7_label_cannot_see_deletion": False, "d_row_display_only": False}
        failed = [k for k, want in need.items() if cond[k] is not want]
        if cell in MIDDLE_ROWS and cond["ref_layout_equals_pooled"] is not True:
            failed.append("ref_layout_equals_pooled")
        rows.append({"cell": cell, "conditions": cond, "may_touch_pass": not failed,
                     "reason": GATE_HOLDS if not failed else "fails: " + ", ".join(failed)})
    return {"status": "run" if rows else "no row", "rows": rows}


# ================================================================ the run steps S3, S4, S5 (section 12 steps 4-6)
#
# Everything above is pure. The functions below read and write files and run `noise_counts`. Per-sample counts go only
# into the run-dir tables; stdout and the JSON results carry cohort-level numbers and sample IDs where the plan asks
# for IDs, and nothing per site.

SITE_FILE_REL = "cyrius-rs/data/CYP2D6_SNP_38.txt"
CRATE_REL = "cyrius-rs"
NOISE_COUNTS_REL = "cyrius-rs/target/release/examples/noise_counts"
NOISE_COUNTS_RS = lock.CODE[0]                          # cyrius-rs/examples/noise_counts.rs (an amendment may name it)
OUT_DIR_REL = os.path.dirname(lock.LOCK_JSON)          # experiments/zone-noise
THIN_JSON = os.path.basename(lock.RESULTS[2])          # thin.json
FLIPS_JSON = os.path.basename(lock.RESULTS[1])         # flips.json
REF_RESULTS_JSON = os.path.basename(lock.RESULTS[0])   # ref_results.json
RUN_HASHES_TSV = os.path.basename(lock.RUN_HASHES)     # run_hashes.tsv
LOCK_NAME = os.path.basename(lock.LOCK_JSON)           # lock.json
S4_RESULTS_JSON = "s4_results.json"
RESULT_JSON = "result.json"
TABLES = {"ref": "tables_ref.tsv", "test": "tables_test.tsv"}
EXTRAS = {"ref": "extras_ref.tsv", "test": "extras_test.tsv"}
NOISE_COUNTS_BIN = "noise_counts.bin"                  # the copy of the binary of S3, in the run dir (S4 counts with it)
NAMES_SUFFIX = ".names.json.gz"

POS_MIN = 15                                           # A1 / section 10: fewer than 15 positives in use: R2 cannot run
ARMS = ("30x", "native")
COUNT_KEYS = ("k", "n", "k_a", "n_a", "k_b", "n_b", "k_plant", "n_plant")
TABLE_COLUMNS = ("sample", "group", "arm", "cell") + COUNT_KEYS + ("n_gb",)
EXTRAS_COLUMNS = ("sample", "group", "r4_30x", "r4_native", "shared_T", "min_n_T", "shared_P", "min_n_P")
POSITIVE_COUNTS = ("n", "n_a", "n_b", "n_gb")           # a (sample, arm, cell) with one of these <= 0 is a table stop
SIGN_CELLS = ("A", "B_T", "C_T", "D43")
SHARING_PAIRS = {"T": ("B_T", "C_T"), "P": ("B_P", "C_P")}
M5_RERUN_COHORTS = 2000
STOP_STATUS = 2
PASS_SENTENCE = ("A row may touch PASS only if every condition of the Q5 gate holds (section 2 Q5; the R6 label read as "
                 "one mean over all planted samples of the row, amendment 1 H1): see the PASS gate lines.")
U1_NOTE = ("no freeze, back to the owner (amendment 1 H2; Unresolved at lock U1): the run stops here for a "
           "look by the owner")
# result.json: every top-level block carries the three labels of the status object (plan R9 and section 10)
RESULT_BLOCKS = ("checks", "Q1", "cells", "Q2", "Q3", "Q4", "Q5", "B0", "R5", "R6", "R7", "R8", "R10", "pass_gate", "ends",
                 "binomial_prediction")
CHECK_STOP_PREFIXES = ("STOP: R3:", "STOP: R4:", "STOP: R5:", "STOP: lower tripwire:")
NO_RESULT_PREFIXES = ("STOP: R3:", "STOP: R4:")                  # section 10: R3, R4 dead: no result is reported
WITHHELD_PREFIXES = ("STOP: R5:", "STOP: lower tripwire:")       # section 10: no verdict until double counting is ruled out
S2A_FILES = ("in_use.tsv", "s2a_checks.json", "gb_s2a.tsv")      # written by gene_blind.py s2a (sha256 kept at S3)
S2A_CHECKS = ("A1", "A2", "A3")                                  # the S2a checks that stop (A8 is report only)
BINOMIAL_NOTE = ("Section 9 asks for 'the all-binomial prediction of every bar (all cells hard if counting were the "
                 "only noise)' and does not define the item further. Here: per cell, the chi-square upper bound "
                 "sqrt((m-1)/chi2_(0.025, m-1)) of a cohort with s exactly 1 at the pooled m, against the bar "
                 "U_max - 0.03. Report only: it decides nothing.")


class RunError(Exception):
    """A refusal or a broken input of a run step (exit status 1, `ERROR: ...`)."""


class ArmRefusal(RunError):
    """A per-sample step was asked to read a sample its arm may not read (E0, R9)."""


class StepStop(Exception):
    """A stop raised inside a step: its message is the `STOP: ...` line (printed; exit status 2)."""


# ---------------------------------------------------------------- small file helpers

def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if np.isfinite(x) else None
    return x


def dump_json(obj) -> bytes:
    """The bytes of every JSON result file: sorted keys, indent 1, LF, a final newline (non-finite numbers -> null)."""
    return (json.dumps(_jsonable(obj), sort_keys=True, indent=1) + "\n").encode()


def _temp_beside(path):
    """A new empty temp file in the directory of `path` (same file system, so os.replace is atomic)."""
    d, base = os.path.split(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix=f".{base}.", suffix=".tmp", dir=d)
    os.close(fd)
    return tmp


def _unlink_quiet(path):
    try:
        os.unlink(path)
    except OSError:
        pass


def _write_tmp(tmp, data, mode):
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.chmod(tmp, mode)


def _write_bytes(path, data, mode=0o644):
    """Write a file atomically: a temp file in the same directory, then os.replace (a crash leaves the old file or the
    new one, never a part)."""
    tmp = _temp_beside(path)
    try:
        _write_tmp(tmp, data, mode)
        os.replace(tmp, path)
    except BaseException:
        _unlink_quiet(tmp)
        raise


class _Staged:
    """All-or-none writes of a run step: each file goes to a temp name beside its target; commit() renames them all
    (in the order staged); abort() removes the temp files and the staging directories. Nothing else is deleted."""

    def __init__(self):
        self.items, self.dirs = [], []

    def write(self, final, data, mode=0o644):
        tmp = _temp_beside(final)
        self.items.append((tmp, final))
        _write_tmp(tmp, data, mode)
        return tmp

    def adopt(self, tmp, final):
        self.items.append((tmp, final))

    def directory(self, parent):
        d = tempfile.mkdtemp(prefix=".staging-", dir=parent)
        self.dirs.append(d)
        return d

    def commit(self):
        for tmp, final in self.items:
            os.replace(tmp, final)
        self.items = []
        for d in self.dirs:
            try:
                os.rmdir(d)  # empty once every staged file is renamed; a stray file keeps it (nothing is deleted)
            except OSError:
                pass
        self.dirs = []

    def abort(self):
        for tmp, _ in self.items:
            _unlink_quiet(tmp)
        for d in self.dirs:
            shutil.rmtree(d, ignore_errors=True)
        self.items, self.dirs = [], []


def _sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def _sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def _read_rows(path, columns):
    """Rows of a tab-separated table with a header line (dicts); the listed columns must exist."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        rows = list(reader)
    missing = [c for c in columns if c not in header]
    if missing:
        raise RunError(f"{path}: missing column(s) {missing}")
    return rows


def _tsv_bytes(columns, rows):
    return "".join("\t".join(str(x) for x in r) + "\n" for r in [list(columns)] + rows).encode()


def _err_line(e):
    return lock._one_line(f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------- inputs: split, positives, in-use list, carriers, cohort

def read_split(path):
    """{sample: "REF" | "TEST"} from the split TSV (columns sample, half)."""
    out = {}
    for r in _read_rows(path, ["sample", "half"]):
        if r["sample"] in out:
            raise RunError(f"{path}: sample {r['sample']} listed twice")
        if r["half"] not in ("REF", "TEST"):
            raise RunError(f"{path}: half {r['half']!r} of {r['sample']} is not REF or TEST")
        out[r["sample"]] = r["half"]
    return out


def read_positives(path):
    out = [r["sample"] for r in _read_rows(path, ["sample"])]
    if len(set(out)) != len(out):
        raise RunError(f"{path}: a positive is listed twice")
    return out


def read_in_use(path):
    """{sample: {"role", "half", "in_use"}} from the in_use.tsv of gene_blind.py s2a."""
    out = {}
    for r in _read_rows(path, ["sample", "role", "half", "in_use"]):
        if r["sample"] in out:
            raise RunError(f"{path}: sample {r['sample']} listed twice")
        if r["in_use"] not in ("0", "1"):
            raise RunError(f"{path}: in_use {r['in_use']!r} of {r['sample']} is not 0 or 1")
        out[r["sample"]] = {"role": r["role"], "half": r["half"], "in_use": r["in_use"] == "1"}
    return out


def sample_groups(split, positives, in_use):
    """The samples in use per group: {"REF": [...], "TEST": [...], "POS": [...]} (sorted), and the set-aside counts.
    Every plain sample of the split and every positive must be in the in-use list with the matching role and half."""
    both = sorted(set(split) & set(positives))
    if both:
        raise RunError(f"sample(s) both plain and positive: {', '.join(both)}")
    problems = []
    for s in sorted(set(split) | set(positives)):
        u = in_use.get(s)
        role, half = ("plain", split[s]) if s in split else ("positive", "-")
        if u is None:
            problems.append(f"{s} not in the in-use list")
        elif (u["role"], u["half"]) != (role, half):
            problems.append(f"{s}: role/half {u['role']}/{u['half']} in the in-use list, {role}/{half} expected")
    extra = sorted(set(in_use) - set(split) - set(positives))
    if extra:
        problems.append(f"{len(extra)} sample(s) of the in-use list are neither in the split nor positives")
    if problems:
        raise RunError("sample lists disagree: " + "; ".join(problems[:10]))
    groups = {
        "REF": sorted(s for s, h in split.items() if h == "REF" and in_use[s]["in_use"]),
        "TEST": sorted(s for s, h in split.items() if h == "TEST" and in_use[s]["in_use"]),
        "POS": sorted(s for s in positives if in_use[s]["in_use"]),
    }
    aside = {
        "REF": sum(1 for s, h in split.items() if h == "REF" and not in_use[s]["in_use"]),
        "TEST": sum(1 for s, h in split.items() if h == "TEST" and not in_use[s]["in_use"]),
        "POS": sum(1 for s in positives if not in_use[s]["in_use"]),
    }
    return groups, aside


def read_carriers(path):
    """{cell: set of sample IDs} for every cell of CELL_ORDER (empty set if none), from the carrier list (sample, cell)."""
    out = {c: set() for c in CELL_ORDER}
    for r in _read_rows(path, ["sample", "cell"]):
        if r["cell"] not in out:
            raise RunError(f"{path}: unknown cell {r['cell']!r}")
        out[r["cell"]].add(r["sample"])
    return out


def read_cohort(path, samples):
    """{sample: BAM path} for the listed samples only. The other rows' paths are never looked at (no path is built for
    a sample of a group the arm may not read)."""
    wanted = set(samples)
    out = {}
    for r in _read_rows(path, ["sample", "bam", "json"]):
        if r["sample"] not in wanted:
            continue
        if r["sample"] in out:
            raise RunError(f"{path}: sample {r['sample']} listed twice")
        out[r["sample"]] = r["bam"]
    missing = sorted(wanted - set(out))
    if missing:
        raise RunError(f"{path}: no row for {len(missing)} sample(s): {', '.join(missing[:10])}")
    return out


def read_thin(path, samples):
    """{sample: q_s} from thin.json for the listed samples; every q_s a number in (0, 1]."""
    with open(path) as fh:
        thin = json.load(fh)
    out = {}
    for s in samples:
        q = thin.get(s, {}).get("q_s") if isinstance(thin.get(s), dict) else None
        if isinstance(q, bool) or not isinstance(q, (int, float)) or not 0 < q <= 1:
            raise RunError(f"{path}: no valid q_s for {s} ({q!r})")
        out[s] = float(q)
    return out


# ---------------------------------------------------------------- the guard and the per-sample step

def guard(arm, sample, group, split, test_in_use=()):
    """E0 / R9: the arm refuses a sample it may not read, judged against the SPLIT (not the group label alone).
    `ref`: refuses any sample whose half in the split is TEST; a REF sample must be REF in the split, a POS sample must
    not be in the split. `test`: refuses any sample that is not a TEST sample in use (TEST in the split and in the TEST
    in-use list of ref_results.json). Any other arm refuses everything."""
    half = split.get(sample)
    if arm == "ref":
        ok = half != "TEST" and ((group == "REF" and half == "REF") or (group == "POS" and half is None))
    elif arm == "test":
        ok = group == "TEST" and half == "TEST" and sample in set(test_in_use)
    else:
        ok = False
    if not ok:
        raise ArmRefusal(f"the {arm!r} arm may not read sample {sample} (group {group!r}, half in the split "
                         f"{half or 'none'}{', not a TEST sample in use' if arm == 'test' else ''})")


def gene_blind_n_gb(bam, site_file, q):
    """n_gb per cell at q and native, from gene_blind.site_names and gene_blind.cell_counts (the same thinning)."""
    import gene_blind  # imported here: gene_blind imports this module
    sets = gene_blind.site_names(bam, site_file)
    return gene_blind.cell_counts(sets, q), gene_blind.cell_counts(sets, 1.0)


def count_sample(task):
    """One sample of an arm (runs in a worker process). task: dict with arm, sample, group, bam, names_out, binary,
    site_file, q_s, n_gb_fn (None: gene_blind_n_gb), split, test_in_use. The guard runs first; any failure names the
    sample."""
    guard(task["arm"], task["sample"], task["group"], task["split"], task["test_in_use"])
    try:
        return _count_sample(task)
    except Exception as e:  # noqa: BLE001 - re-raised naming the sample; no zero fill
        msg = _err_line(e)
        for p in (task["bam"], task["names_out"]):
            msg = msg.replace(str(p), os.path.basename(str(p)))
        raise RuntimeError(f"sample {task['sample']} ({task['group']}): {msg}") from None


def _count_sample(task):
    sample, q = task["sample"], task["q_s"]
    out = task["names_out"]
    r = subprocess.run([str(task["binary"]), "--bam", str(task["bam"]), "--sample", sample, "--out", str(out)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"noise_counts exited with status {r.returncode}: {lock._one_line(r.stderr)}")
    sha = _sha256_file(out)
    names = load_names(out)
    if names["sample"] != sample:
        raise ValueError(f"names file says sample {names['sample']!r}")
    n_gb_fn = task.get("n_gb_fn") or gene_blind_n_gb
    gb30, gbnat = n_gb_fn(task["bam"], task["site_file"], q)
    tables = {"30x": sample_table(names, q), "native": sample_table(names, 1.0)}
    for arm, gb in (("30x", gb30), ("native", gbnat)):
        for cell in CELL_ORDER:
            tables[arm][cell]["n_gb"] = int(gb[cell])
    return {
        "sample": sample, "group": task["group"], "names_file": os.path.basename(str(out)), "sha256": sha,
        "tables": tables,
        "r4": {"30x": count_differences(names, q), "native": count_differences(names, 1.0)},
        "sharing": {lay: sharing(names, b, c, q) for lay, (b, c) in SHARING_PAIRS.items()},
    }


def _map_samples(tasks, jobs):
    """count_sample over the tasks, in order; jobs > 1 uses a spawn process pool (closed before returning). The first
    failure aborts the arm: pending samples are cancelled and the error is raised."""
    if jobs < 1:
        raise RunError("--jobs must be at least 1")
    if jobs == 1:
        return [count_sample(t) for t in tasks]
    ctx = multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs, mp_context=ctx) as ex:
        futures = [ex.submit(count_sample, t) for t in tasks]
        try:
            return [f.result() for f in futures]
        except BaseException:
            for f in futures:
                f.cancel()
            raise


def _tasks(arm, groups_samples, bams, q, names_dir, binary, site_file, n_gb_fn, split, test_in_use=()):
    """The per-sample tasks; the guard runs on every sample here (and again in the worker)."""
    tasks = []
    split = dict(split)
    test_in_use = tuple(test_in_use)
    for group, samples in groups_samples:
        for s in samples:
            guard(arm, s, group, split, test_in_use)
            tasks.append({"arm": arm, "sample": s, "group": group, "bam": bams[s],
                          "names_out": os.path.join(names_dir, s + NAMES_SUFFIX), "binary": binary,
                          "site_file": site_file, "q_s": q[s], "n_gb_fn": n_gb_fn, "split": split,
                          "test_in_use": test_in_use})
    return tasks


# ---------------------------------------------------------------- the run-dir tables

def table_bytes(results):
    """tables_*.tsv: one row per (sample, arm, cell), samples sorted, arms 30x then native, cells in CELL_ORDER."""
    rows = []
    for r in sorted(results, key=lambda x: x["sample"]):
        for arm in ARMS:
            for cell in CELL_ORDER:
                t = r["tables"][arm][cell]
                rows.append([r["sample"], r["group"], arm, cell] + [int(t[k]) for k in COUNT_KEYS + ("n_gb",)])
    return _tsv_bytes(TABLE_COLUMNS, rows)


def extras_bytes(results):
    """extras_*.tsv: per sample the R4 differing-cell counts (both arms) and the sharing counts of (B_T, C_T), (B_P, C_P)."""
    rows = []
    for r in sorted(results, key=lambda x: x["sample"]):
        rows.append([r["sample"], r["group"], int(r["r4"]["30x"]), int(r["r4"]["native"]),
                     int(r["sharing"]["T"][0]), int(r["sharing"]["T"][1]),
                     int(r["sharing"]["P"][0]), int(r["sharing"]["P"][1])])
    return _tsv_bytes(EXTRAS_COLUMNS, rows)


def result_rows(results):
    """{(sample, arm, cell): counts} of the in-memory per-sample results (the shape of read_tables(...)["rows"])."""
    return {(r["sample"], arm, cell): r["tables"][arm][cell] for r in results for arm in ARMS for cell in CELL_ORDER}


def count_problems(rows, stage):
    """`STOP: <stage> table: ...` lines, one per (sample, arm, cell) with n, a C9 half (n_a, n_b) or n_gb <= 0, naming
    the sample and the cell (the counts themselves stay in the run-dir table). rows: {(sample, arm, cell): counts}."""
    out = []
    for s, a, c in sorted(rows, key=lambda k: (k[0], ARMS.index(k[1]), CELL_ORDER.index(k[2]))):
        bad = [key for key in POSITIVE_COUNTS if not rows[(s, a, c)][key] > 0]
        if bad:
            out.append(f"STOP: {stage} table: sample {s}, arm {a}, cell {c}: {', '.join(bad)} <= 0 (a cell without "
                       "voters is broken counting; no z)")
    return out


def read_n_only(path):
    """E7: the columns sample, group, arm, cell and n of a tables file, and nothing else (no other column is parsed)."""
    keep_cols = ("sample", "group", "arm", "cell", "n")
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        missing = [c for c in keep_cols if c not in header]
        if missing:
            raise RunError(f"{path}: missing column(s) {missing}")
        idx = [header.index(c) for c in keep_cols]
        out = []
        for row in reader:
            s, g, a, c, n = (row[i] for i in idx)
            out.append((s, g, a, c, int(n)))
    return out


def flips_from_tables(path):
    """E7: flips(...) on the REF rows of arm 30x, from the n column alone (read_n_only)."""
    by_cell = {c: {} for c in CELL_ORDER}
    for s, g, a, c, n in read_n_only(path):
        if g == "REF" and a == "30x":
            if c not in by_cell or s in by_cell[c]:
                raise RunError(f"{path}: unexpected or repeated REF row {s} {c}")
            by_cell[c][s] = n
    samples = sorted(by_cell[CELL_ORDER[0]])
    if not samples or any(sorted(by_cell[c]) != samples for c in CELL_ORDER):
        raise RunError(f"{path}: the REF 30x rows do not cover the same samples in every cell")
    return flips({c: [by_cell[c][s] for s in samples] for c in CELL_ORDER})


def read_tables(path):
    """Full parse of a tables file: {"rows": {(sample, arm, cell): {count: int}}, "group": {sample: group}}."""
    rows, group = {}, {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = tuple(next(reader))
        if header != TABLE_COLUMNS:
            raise RunError(f"{path}: header {header}, expected {TABLE_COLUMNS}")
        for line in reader:
            s, g, a, c = line[:4]
            key = (s, a, c)
            if key in rows or a not in ARMS or c not in CELLS:
                raise RunError(f"{path}: unexpected or repeated row {key}")
            if group.setdefault(s, g) != g:
                raise RunError(f"{path}: sample {s} in two groups")
            rows[key] = {k: int(v) for k, v in zip(TABLE_COLUMNS[4:], line[4:])}
    for s in group:
        if any((s, a, c) not in rows for a in ARMS for c in CELL_ORDER):
            raise RunError(f"{path}: sample {s} lacks an (arm, cell) row")
    return {"rows": rows, "group": group}


def read_extras(path):
    out = {}
    for r in _read_rows(path, EXTRAS_COLUMNS):
        if r["sample"] in out:
            raise RunError(f"{path}: sample {r['sample']} listed twice")
        out[r["sample"]] = {k: (r[k] if k in ("sample", "group") else int(r[k])) for k in EXTRAS_COLUMNS}
    return out


def _col(rows, samples, arm, cell, key):
    return np.array([rows[(s, arm, cell)][key] for s in samples], dtype=float)


# ---------------------------------------------------------------- run_hashes.tsv and the recorded sha256 values

def verify_tables(out_dir, run_dir, files):
    """[problems] for each run-dir file whose sha256 is not the one row (sample '-', file) of run_hashes.tsv (parsed by
    lock.parse_run_hashes)."""
    rows = lock.parse_run_hashes(os.path.join(out_dir, RUN_HASHES_TSV))
    problems = []
    for name in files:
        want = [r[3] for r in rows if r[0] == "-" and r[2] == name]
        p = os.path.join(run_dir, name)
        if len(want) != 1:
            problems.append(f"{name}: {len(want)} rows in {RUN_HASHES_TSV}, expected 1")
        elif not os.path.isfile(p):
            problems.append(f"{name}: missing in the run dir")
        elif _sha256_file(p) != want[0]:
            problems.append(f"{name}: sha256 differs from {RUN_HASHES_TSV}")
    return problems


def verify_ref_results_hashes(out_dir, run_dir, ref_results):
    """[problems] for thin.json, flips.json (out dir), tables_ref.tsv, extras_ref.tsv (run dir) whose sha256 on disk
    is not the value recorded in ref_results.json."""
    recorded = ref_results.get("sha256", {})
    problems = []
    for name, d in ((THIN_JSON, out_dir), (FLIPS_JSON, out_dir), (TABLES["ref"], run_dir), (EXTRAS["ref"], run_dir)):
        p = os.path.join(d, name)
        if name not in recorded:
            problems.append(f"{name}: no sha256 in {REF_RESULTS_JSON}")
        elif not os.path.isfile(p):
            problems.append(f"{name}: missing")
        elif _sha256_file(p) != recorded[name]:
            problems.append(f"{name}: sha256 differs from the value in {REF_RESULTS_JSON}")
    return problems


# ---------------------------------------------------------------- per-half checks and the S3 k-steps (pure: tables in, dicts out)

def r4_differing_pairs(extras, samples) -> int:
    """R4 (A5): the number of differing (sample, cell) pairs between the two implementations over the samples, both arms
    (the per-sample counts of count_differences, from the extras table)."""
    return int(sum(extras[s]["r4_30x"] + extras[s]["r4_native"] for s in samples))


def sign_gate(k_by_cell, n_by_cell) -> dict:
    """R2 (A6): {cell: "-" | "0" | "+"}, the sign of the median z (N = 4) over the positives of A, B_T, C_T, D43.
    Returns the four signs and nothing else."""
    out = {}
    for c in SIGN_CELLS:
        med = float(np.median(z_score(k_by_cell[c], n_by_cell[c])))
        if not np.isfinite(med):
            raise ValueError(f"sign_gate: median z of {c} is not finite")
        out[c] = "-" if med < 0 else ("+" if med > 0 else "0")
    return out


def r3_cells(rows, plain, positives, arm="30x"):
    """R3 per cell on one half (plain samples) with the positives under the "not above 1.00" clause. Sample indices of
    violations become IDs; the per-sample ratios are dropped (the positives' median ratio is kept)."""
    ids = list(plain) + list(positives)
    is_pos = [False] * len(plain) + [True] * len(positives)
    out = {}
    for c in CELL_ORDER:
        res = r3_check(_col(rows, ids, arm, c, "n"), _col(rows, ids, arm, c, "n_gb"), is_pos)
        ratios = np.asarray(res.pop("ratios"))
        res["above_1"] = [ids[i] for i in res["above_1"]]
        res["below_median"] = [ids[i] for i in res["below_median"]]
        res["positives_median_ratio"] = float(np.median(ratios[len(plain):])) if positives else None
        out[c] = res
    return out


def r5_cells(rows, samples, arm="30x"):
    out = {}
    for c in CELL_ORDER:
        _, sd = r5_stat(*(_col(rows, samples, arm, c, k) for k in ("k_a", "n_a", "k_b", "n_b")))
        out[c] = r5_verdict(sd, len(samples))
    return out


def z_cells(rows, samples, arm="30x"):
    return {c: z_score(_col(rows, samples, arm, c, "k"), _col(rows, samples, arm, c, "n")) for c in CELL_ORDER}


def tripwire_cells(z):
    out = {}
    for c in CELL_ORDER:
        value, fires = lower_tripwire(z[c])
        out[c] = {"value": float(value), "fires": bool(fires)}
    return out


def half_checks(rows, extras, plain, positives=()):
    """R3, R4, R5 and the lower tripwire on one half (m = its plain samples in use); stop lines for R3 dead, R4 > 0,
    R5 below lo and the tripwire. R4 counts the plain samples and the positives given."""
    z = z_cells(rows, plain)
    res = {
        "R3": r3_cells(rows, plain, positives),
        "R4": {"differing_pairs": r4_differing_pairs(extras, list(plain) + list(positives)),
               "pairs_checked": (len(plain) + len(positives)) * len(CELL_ORDER) * len(ARMS)},
        "R5": r5_cells(rows, plain),
        "tripwire": tripwire_cells(z),
    }
    stops = []
    for c in CELL_ORDER:
        r = res["R3"][c]
        if not r["alive"]:
            stops.append(f"STOP: R3: cell {c}: median n_voters/n_gb {r['median']:.4f} (in [0.88, 1.00]: {r['median_in_range']}), "
                         f"{len(r['above_1'])} sample(s) above 1.00, {len(r['below_median'])} plain sample(s) below the "
                         "median clause (IDs in the results file)")
    if res["R4"]["differing_pairs"] > 0:
        stops.append(f"STOP: R4: {res['R4']['differing_pairs']} differing (sample, cell) pair(s) between the two "
                     f"implementations (of {res['R4']['pairs_checked']} checked, both arms)")
    for c in CELL_ORDER:
        r = res["R5"][c]
        if r["stop"]:
            stops.append(f"STOP: R5: cell {c}: SD of z_w {r['sd']:.4f} below lo_m {r['lo']:.4f} (m = {r['m']}): the lower "
                         "tripwire; a look for double counting")
    for c in CELL_ORDER:
        t = res["tripwire"][c]
        if t["fires"]:
            stops.append(f"STOP: lower tripwire: cell {c}: s*sqrt((m-1)/chi2_0.001) = {t['value']:.4f} below 1.0 "
                         f"(m = {len(plain)}): no verdict until double counting is ruled out")
    return res, stops, z


def direction1_constants(z_ref, ref_ids, rows_kref, carriers):
    """The direction-1 constants per K_ref row (fit set = the REF non-carriers of the row's cell): b_ref, s_ref*, s of
    the fit set and its size; m_fit = the smallest fit set; cut c_k(m_fit, k). The shape of q5_cohort's result, so that
    r7_cohort can use it. K_ref empty: "no row"."""
    rows_kref = list(rows_kref)
    if not rows_kref:
        return {"status": "no row", "rows": []}
    consts, sizes = {}, []
    for c in rows_kref:
        fit = [i for i, s in enumerate(ref_ids) if s not in carriers[c]]
        if len(fit) < 2:
            raise ValueError(f"direction 1, row {c}: {len(fit)} REF non-carrier(s), needs >= 2")
        zf = np.asarray(z_ref[c])[fit]
        b, s_star = fit_robust(zf)
        consts[c] = {"b_ref": float(b), "s_star": float(s_star), "s_fit": float(spread(zf)), "fit_size": len(fit)}
        sizes.append(len(fit))
    m_fit = min(sizes)
    return {"status": "run", "rows": rows_kref,
            "directions": {"1": {"fit": "REF", "scored": "TEST", "m_fit": m_fit, "cut": c_k(m_fit, len(rows_kref)),
                                 "constants": consts}}}


def r7_positives(ref_results, ref_rows):
    """R7 for the positives with the locked constants: their S3 tables (arm 30x, from tables_ref.tsv) scored with the
    direction-1 constants and cut of ref_results.json. K_ref empty: "no row"."""
    d1 = ref_results["results"]["direction_1"]
    pos_ids = list(ref_results["groups"]["POS"])
    if d1["status"] != "run":
        return {"status": "no row"}
    return r7_cohort(d1, {c: {"k": _col(ref_rows, pos_ids, "30x", c, "k"), "n": _col(ref_rows, pos_ids, "30x", c, "n")}
                          for c in d1["rows"]}, pos_ids)


def q3_block(z, layout, extras, samples):
    """Q3 (report): the layout of the cascade, s of B_P and B_T, the median sharing per layout (names voting in both
    cells, the smaller n, and their ratio; medians over the samples) and the residual correlations."""
    share = {}
    for lay in SHARING_PAIRS:
        shared = np.array([extras[s][f"shared_{lay}"] for s in samples], dtype=float)
        mn = np.array([extras[s][f"min_n_{lay}"] for s in samples], dtype=float)
        share[lay] = {"median_shared": float(np.median(shared)), "median_min_n": float(np.median(mn)),
                      "median_share": float(np.median(shared / mn))}
    return {
        "layout": {k: layout[k] for k in LAYOUT_KEYS}, "border": layout["border"],
        "s_B_P": float(spread(z["B_P"])), "s_B_T": float(spread(z["B_T"])), "sharing": share,
        "residual_correlation": {lay: float(residual_correlation(z[b], z[c])) for lay, (b, c) in SHARING_PAIRS.items()},
    }


def m5_rerun(rows, ref_ids, cohorts=M5_RERUN_COHORTS):
    bands = m5_check({c: _col(rows, ref_ids, "30x", c, "n") for c in CELL_ORDER}, cohorts=cohorts)
    return {"bands": bands, "n_bands": len(bands), "n_inside": sum(1 for b in bands if b["inside"]),
            "all_inside": all(b["inside"] for b in bands), "m_ref": len(ref_ids)}


def ref_steps(tables, extras, groups, flips_res, carriers, m5_cohorts=M5_RERUN_COHORTS):
    """Steps 6-8 of S3 on parsed tables (pure). Returns (results, stop lines)."""
    rows = tables["rows"]
    ref, pos = list(groups["REF"]), list(groups["POS"])
    half, stops, z = half_checks(rows, extras, ref, pos)
    umax = {c: float(flips_res["cells"][c]["u_max"]) for c in CELL_ORDER}
    q1 = {}
    for c in CELL_ORDER:
        keep_ = np.array([s not in carriers[c] for s in ref])
        q1[c] = {"all": q1_describe(z[c]),
                 "no_carriers": q1_describe(z[c][keep_]) if keep_.sum() >= 2 else None,
                 "n_carriers": int((~keep_).sum())}
    one_half = {c: one_half_verdict(z[c], umax[c]) for c in CELL_ORDER}
    kref = k_ref_rows({c: z[c] for c in Q2_ROWS}, umax)
    d1 = direction1_constants(z, ref, kref["rows"], carriers)
    q3 = q3_block(z, kref["layout"], extras, ref)
    q4 = q4_decision(z["E"], z["D43"], z["D29"], np.ones(len(ref), dtype=bool), flips_res["T4"], ref)
    q4.update({"rho": flips_res["rho"], "T4": flips_res["T4"], "provisional": True, "scored": "REF alone"})
    m5 = m5_rerun(rows, ref, m5_cohorts)
    signs = sign_gate({c: _col(rows, pos, "30x", c, "k") for c in SIGN_CELLS},
                      {c: _col(rows, pos, "30x", c, "n") for c in SIGN_CELLS})
    if any(signs[c] != "-" for c in SIGN_CELLS):
        stops.append("STOP: R2: sign gate: " + ", ".join(f"{c} {signs[c]}" for c in SIGN_CELLS)
                     + ": a sign that is not negative (a D6/D7 swap or a wrong positive is not ruled out)")
    if not m5["all_inside"]:
        out = [f"{b['cell']} at s = {b['s']}" for b in m5["bands"] if not b["inside"]]
        stops.append(f"STOP: M5: rerun with the S3 reference-half n table: {len(out)} of {m5['n_bands']} band(s) outside "
                     f"({'; '.join(out)}); {U1_NOTE}")
    res = dict(half)
    res.update({
        "Q1": q1, "one_half": one_half,
        "K_ref": {"rows": kref["rows"], "no_row": kref["no_row"], "layout": kref["layout"]},
        "direction_1": d1, "Q3_provisional": q3, "Q4_provisional": q4, "M5_rerun": m5,
        "R2": {"signs": signs, "m_positives": len(pos)},
    })
    return res, stops


# ---------------------------------------------------------------- command-line plumbing

def _paths(args):
    repo = os.path.realpath(args.repo)
    if not os.path.isdir(repo):
        raise RunError(f"--repo {args.repo} is not a directory")
    p = {
        "repo": repo,
        "out_dir": os.path.realpath(args.out_dir) if args.out_dir else os.path.join(repo, OUT_DIR_REL),
        "split": args.split or os.path.join(repo, lock.SPLIT),
        "carriers": args.carriers or os.path.join(repo, lock.CARRIERS),
        "site_file": args.site_file or os.path.join(repo, SITE_FILE_REL),
    }
    if not args.run_dir:
        raise RunError("--run-dir is required")
    run_dir = os.path.realpath(args.run_dir)
    if os.path.commonpath([run_dir, repo]) == repo:
        raise RunError(f"--run-dir {args.run_dir} lies inside the repository: large raw outputs go outside it "
                       "(the seal needs a clean tree)")
    p["run_dir"] = run_dir
    return p


def _need(args, *names):
    missing = [f"--{n.replace('_', '-')}" for n in names if not getattr(args, n)]
    if missing:
        raise RunError(f"missing argument(s): {', '.join(missing)}")


def _opt(name):
    return "--" + name.replace("_", "-")


def _check_jobs(args):
    if not isinstance(args.jobs, int) or args.jobs < 1:
        raise RunError(f"--jobs {args.jobs!r}: must be at least 1")


_OWN_FILES = (("split", lock.SPLIT), ("carriers", lock.CARRIERS), ("site_file", SITE_FILE_REL))


def _sealed_paths(args, p):
    """--arm test and --s5 use the sealed files: --split, --carriers, --site-file and --out-dir may only name the
    repository's own files (the defaults)."""
    repo = p["repo"]
    bad = []
    for key, rel in _OWN_FILES + (("out_dir", OUT_DIR_REL),):
        given = getattr(args, key, None)
        if given and os.path.realpath(given) != os.path.realpath(os.path.join(repo, rel)):
            bad.append(f"{_opt(key)} {given} (the sealed file is {rel})")
    if bad:
        raise RunError(f"the sealed steps use the repository's own files: refused {'; '.join(bad)}")


def _ref_overrides(args, p):
    """--arm ref: an overriding --split / --carriers / --site-file must hold the bytes of the repository file (the lock
    and the git diff of the seal hold the repository files)."""
    for key, rel in _OWN_FILES:
        given = getattr(args, key, None)
        if not given:
            continue
        own = os.path.join(p["repo"], rel)
        if not os.path.isfile(own):
            raise RunError(f"{_opt(key)} {given} given, but the repository file {rel} is missing")
        if not os.path.isfile(given):
            raise RunError(f"{_opt(key)} {given}: no such file")
        with open(given, "rb") as fh_a, open(own, "rb") as fh_b:
            if fh_a.read() != fh_b.read():
                raise RunError(f"{_opt(key)} {given}: its bytes differ from the repository file {rel} (S3 must use the "
                               "bytes the lock will hold)")


def read_s2a(s2a_dir):
    """The outcome of gene_blind.py s2a (F3 of the final review): {"stops": [`STOP: <check>: S2a ended with a stop: ...`
    for every stop of A1, A2, A3 in s2a_checks.json], "sha256": {in_use.tsv, s2a_checks.json, gb_s2a.tsv}}. A missing
    file or a check without a stop list is an error."""
    missing = [f for f in S2A_FILES + (THIN_JSON,) if not os.path.isfile(os.path.join(s2a_dir, f))]
    if missing:
        raise RunError(f"--s2a-dir {s2a_dir}: missing {', '.join(missing)} (gene_blind.py s2a writes them)")
    path = os.path.join(s2a_dir, "s2a_checks.json")
    with open(path) as fh:
        checks = json.load(fh)
    stops = []
    for name in S2A_CHECKS:
        c = checks.get(name) if isinstance(checks, dict) else None
        if not isinstance(c, dict) or not isinstance(c.get("stop"), list) or not all(isinstance(x, str) for x in c["stop"]):
            raise RunError(f"{path}: no stop list for {name}")
        stops += [f"STOP: {name}: S2a ended with a stop: {lock._one_line(x)}" for x in c["stop"]]
    return {"stops": stops, "sha256": {f: _sha256_file(os.path.join(s2a_dir, f)) for f in S2A_FILES}}


def s3_provenance(repo):
    """F9 (recorded only; no decision is taken from them): `git rev-parse HEAD` and whether `git status --porcelain --
    cyrius-rs experiments/zone-noise <plan>` printed nothing when S3 started."""
    try:
        _, head = lock._git(repo, "rev-parse", "--verify", "HEAD^{commit}")
        _, status = lock._git(repo, "status", "--porcelain", "--", *lock.CLEAN_PATHS)
    except lock.LockError as e:
        raise RunError(f"provenance: {e}")
    return {"git_head": head.decode().strip(), "git_status_clean": not status.strip()}


def smoke_count(binary, bam, sample, hash_rows, work_dir):
    """F1: recount one REF sample of S3 with `binary` into a temp dir under `work_dir` and compare the sha256 of the
    names file with the sample's row in run_hashes.tsv. Returns None if equal, else the reason ("differs: ..." or
    "failed: ..."). The temp dir is removed."""
    want = [r[3] for r in hash_rows if r[0] == sample and r[1] == "REF" and r[2] == sample + NAMES_SUFFIX]
    if len(want) != 1:
        return f"failed: {len(want)} rows for its names file in {RUN_HASHES_TSV}, expected 1"
    if not os.path.isfile(bam):
        return f"failed: its BAM {os.path.basename(bam)} does not exist"
    with tempfile.TemporaryDirectory(prefix=".smoke-", dir=work_dir) as td:
        out = os.path.join(td, sample + NAMES_SUFFIX)
        try:
            r = subprocess.run([str(binary), "--bam", str(bam), "--sample", sample, "--out", out],
                               capture_output=True, text=True)
        except OSError as e:
            return f"failed: {_err_line(e)}"
        if r.returncode != 0:
            msg = lock._one_line(r.stderr).replace(str(bam), os.path.basename(str(bam))).replace(out, os.path.basename(out))
            return f"failed: noise_counts exited with status {r.returncode}: {msg}"
        if not os.path.isfile(out):
            return "failed: no names file was written"
        got = _sha256_file(out)
    if got != want[0]:
        return (f"differs: the recounted names file has sha256 {got[:16]}, {RUN_HASHES_TSV} holds {want[0][:16]} from S3 "
                "(the binary or the BAM does not count as at S3)")
    return None


def noise_counts_binary(repo, override):
    """The `noise_counts` binary of S3: --noise-counts if given, else built with `cargo build --release --locked` in
    <repo>/cyrius-rs (writes only under the git-ignored target/; --locked: Cargo.lock is never rewritten)."""
    if override:
        path = os.path.realpath(override)
    else:
        r = subprocess.run(["cargo", "build", "--release", "--locked", "--example", "noise_counts"],
                           cwd=os.path.join(repo, CRATE_REL), capture_output=True, text=True)
        if r.returncode != 0:
            raise RunError(f"cargo build failed ({r.returncode}): {lock._one_line(r.stderr)[-500:]}")
        path = os.path.join(repo, NOISE_COUNTS_REL)
    if not (os.path.isfile(path) and os.access(path, os.X_OK)):
        raise RunError(f"noise_counts binary {path} missing or not executable")
    return path


def s4_binary(repo, run_dir, ref_results, override):
    """The binary S4 counts with (IMPORTANT 2 of the review: the sealed half is counted by the binary of S3).
    Default: the copy saved by S3 in the run dir, after its sha256 is checked against ref_results.json. --noise-counts:
    accepted if its sha256 is that of S3, or if lock.json holds an amendment entry for noise_counts.rs (its sha256 and
    the amendment's reason are recorded). Otherwise StepStop `STOP: R9: noise_counts binary differs ...` (before
    `started`). Returns (path, record for s4_results.json)."""
    want = ref_results["sha256"]["noise_counts"]
    head = "STOP: R9: noise_counts binary differs from the one used at S3"
    tail = "before `started`; nothing of the test half was opened"
    if override:
        path = os.path.realpath(override)
        if not (os.path.isfile(path) and os.access(path, os.X_OK)):
            raise RunError(f"noise_counts binary {path} missing or not executable")
        sha = _sha256_file(path)
        if sha == want:
            return path, {"sha256": sha, "same_as_s3": True, "source": "--noise-counts"}
        amends = [a for a in lock._read_lock(repo)["amendments"] if a["file"] == NOISE_COUNTS_RS]
        if amends:
            return path, {"sha256": sha, "same_as_s3": False, "source": "--noise-counts", "s3_sha256": want,
                          "amendment_reason": amends[-1]["reason"]}
        raise StepStop(f"{head} (--noise-counts sha256 {sha[:16]}, S3 {want[:16]}; lock.json holds no amendment entry "
                       f"for {NOISE_COUNTS_RS}; {tail})")
    saved = os.path.join(run_dir, NOISE_COUNTS_BIN)
    if not os.path.isfile(saved):
        raise StepStop(f"{head} (the saved copy {NOISE_COUNTS_BIN} is missing in the run dir; {tail})")
    sha = _sha256_file(saved)
    if sha != want:
        raise StepStop(f"{head} (the saved copy {NOISE_COUNTS_BIN} has sha256 {sha[:16]}, S3 recorded {want[:16]}; {tail})")
    if not os.access(saved, os.X_OK):
        raise RunError(f"{saved} is not executable")
    return saved, {"sha256": sha, "same_as_s3": True, "source": "saved copy"}


def _print(lines):
    for ln in lines:
        print(ln)
    sys.stdout.flush()


def _fmt_cells(d, fmt="{:.3f}"):
    return ", ".join(f"{c} {fmt.format(d[c])}" for c in CELL_ORDER if c in d)


def _half_lines(tag, half, m):
    r3, r5, tw = half["R3"], half["R5"], half["tripwire"]
    lo, hi = r5_band(m)
    return [
        f"{tag} R3: cells alive {sum(r3[c]['alive'] for c in CELL_ORDER)} of {len(CELL_ORDER)}; median n_voters/n_gb: "
        + _fmt_cells({c: r3[c]["median"] for c in CELL_ORDER})
        + f"; samples above 1.00 in {sum(1 for c in CELL_ORDER if r3[c]['above_1'])} cell(s)",
        f"{tag} R4: differing (sample, cell) pairs: {half['R4']['differing_pairs']} (of {half['R4']['pairs_checked']} checked)",
        f"{tag} R5: m = {m}, band [{lo:.3f}, {hi:.3f}]; alive {sum(r5[c]['verdict'] == 'alive' for c in CELL_ORDER)}, "
        f"within-sample {sum(r5[c]['verdict'] == 'within-sample' for c in CELL_ORDER)}, "
        f"lower tripwire {sum(r5[c]['verdict'] == 'lower tripwire' for c in CELL_ORDER)}; SD of z_w: "
        + _fmt_cells({c: r5[c]["sd"] for c in CELL_ORDER}),
        f"{tag} lower tripwire on s: fires in {sum(tw[c]['fires'] for c in CELL_ORDER)} of {len(CELL_ORDER)} cells",
    ]


# ---------------------------------------------------------------- S3: --arm ref

def _restarts(out_dir, restart):
    """The restart count of this S3 run (0 or 1). Earlier S3 output without --restart is refused; --restart is accepted
    once, and only if the existing ref_results.json lists at least one stop (one restart, in answer to a stop)."""
    earlier = [f for f in (REF_RESULTS_JSON, FLIPS_JSON, RUN_HASHES_TSV) if os.path.lexists(os.path.join(out_dir, f))]
    if not restart:
        if earlier:
            raise RunError(f"{', '.join(earlier)} exist(s) in {out_dir}: S3 runs again only with --restart (one restart "
                           "before the freeze, in answer to a stop)")
        return 0
    path = os.path.join(out_dir, REF_RESULTS_JSON)
    if not os.path.isfile(path):
        raise RunError(f"--restart given, but there is no {REF_RESULTS_JSON} in {out_dir} (a restart answers a stop)")
    with open(path) as fh:
        prev = json.load(fh)
    if not prev.get("stops"):
        raise RunError(f"--restart refused: {REF_RESULTS_JSON} lists no stop; the plan allows one restart of S3 in "
                       "answer to a stop")
    done = int(prev.get("restarts", 0))
    if done >= 1:
        raise RunError(f"--restart refused: S3 was already restarted once ({REF_RESULTS_JSON} restarts {done}); the plan "
                       "allows one restart; a second stop ends the run with no result")
    return done + 1


def arm_ref(args, n_gb_fn=None):
    """S3. Returns the exit status (0 done, 2 stop). n_gb_fn: the n_gb source (default gene_blind_n_gb). All files of
    the run (out dir and run dir) are written to temp names and renamed at the end: all or none."""
    _need(args, "cohort", "positives", "s2a_dir", "run_dir")
    _check_jobs(args)
    other = [_opt(n) for n in ("s3_stops_accepted", "keep_s3_binary", "smoke_count") if getattr(args, n, None)]
    if other:
        raise RunError(f"--arm ref does not take {', '.join(other)} (arguments of --arm test)")
    p = _paths(args)
    repo, out_dir, run_dir = p["repo"], p["out_dir"], p["run_dir"]
    _ref_overrides(args, p)
    for d in sorted({out_dir, os.path.join(repo, OUT_DIR_REL)}):
        if os.path.lexists(os.path.join(d, LOCK_NAME)):
            raise RunError(f"{LOCK_NAME} exists in {d}: the reference half is frozen and is never recomputed")
    restarts = _restarts(out_dir, args.restart)
    s2a = read_s2a(args.s2a_dir)
    if s2a["stops"]:
        _print([f"{ln}; S3 does not run (nothing was opened)" for ln in s2a["stops"]])
        return STOP_STATUS
    provenance = s3_provenance(repo)
    split = read_split(p["split"])
    positives = read_positives(args.positives)
    in_use = read_in_use(os.path.join(args.s2a_dir, "in_use.tsv"))
    groups, aside = sample_groups(split, positives, in_use)
    if len(groups["POS"]) < POS_MIN:
        _print([f"STOP: A1: {len(groups['POS'])} positives in use, fewer than {POS_MIN}: R2 cannot run; S3 stops "
                "(back to the owner); nothing was opened"])
        return STOP_STATUS
    if not groups["REF"]:
        raise RunError("no REF sample in use")
    carriers = read_carriers(p["carriers"])
    thin_src = os.path.join(args.s2a_dir, THIN_JSON)
    with open(thin_src, "rb") as fh:
        thin_bytes = fh.read()
    thin_dst = os.path.join(out_dir, THIN_JSON)
    if os.path.lexists(thin_dst):
        with open(thin_dst, "rb") as fh:
            if fh.read() != thin_bytes:
                raise RunError(f"{thin_dst} exists and differs from {thin_src}")
    q = read_thin(thin_src, groups["REF"] + groups["POS"])
    bams = read_cohort(args.cohort, groups["REF"] + groups["POS"])
    missing = [s for s in sorted(bams) if not os.path.isfile(bams[s])]
    if missing:
        raise RunError(f"BAM missing for {len(missing)} sample(s): {', '.join(missing[:10])}")
    binary = noise_counts_binary(repo, args.noise_counts)
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(run_dir, exist_ok=True)
    st = _Staged()
    try:
        status, lines = _arm_ref_staged(st, p, args, n_gb_fn, restarts, split, groups, aside, carriers, q, bams, binary,
                                        thin_bytes, s2a, provenance)
        st.commit()
    except BaseException:
        st.abort()
        raise
    _print(lines)
    return status


def _arm_ref_staged(st, p, args, n_gb_fn, restarts, split, groups, aside, carriers, q, bams, binary, thin_bytes, s2a,
                    provenance):
    out_dir, run_dir = p["out_dir"], p["run_dir"]
    # the binary used is the copy saved into the run dir (S4 counts with the same bytes)
    with open(binary, "rb") as fh:
        bin_bytes = fh.read()
    binary_sha = _sha256_bytes(bin_bytes)
    bin_tmp = st.write(os.path.join(run_dir, NOISE_COUNTS_BIN), bin_bytes, mode=0o755)
    names_dir = st.directory(run_dir)
    tasks = _tasks("ref", (("REF", groups["REF"]), ("POS", groups["POS"])), bams, q, names_dir, bin_tmp,
                   p["site_file"], n_gb_fn, split)
    results = _map_samples(tasks, args.jobs)
    for r in results:
        st.adopt(os.path.join(names_dir, r["names_file"]), os.path.join(run_dir, r["names_file"]))
    table_stops = count_problems(result_rows(results), "S3")
    tables_b, extras_b = table_bytes(results), extras_bytes(results)
    tables_tmp = st.write(os.path.join(run_dir, TABLES["ref"]), tables_b)
    extras_tmp = st.write(os.path.join(run_dir, EXTRAS["ref"]), extras_b)
    names_rows = sorted([r["sample"], r["group"], r["names_file"], r["sha256"]] for r in results)
    hash_rows = names_rows + [["-", "REF", TABLES["ref"], _sha256_bytes(tables_b)],
                              ["-", "REF", EXTRAS["ref"], _sha256_bytes(extras_b)],
                              ["-", "REF", NOISE_COUNTS_BIN, binary_sha]]
    hashes_tmp = st.write(os.path.join(out_dir, RUN_HASHES_TSV), _tsv_bytes(lock.RUN_HASHES_HEADER.split("\t"), hash_rows))
    written = lock.parse_run_hashes(hashes_tmp)
    n_names = sum(1 for r in written if r[0] != "-")
    if not (n_names == len(groups["REF"]) + len(groups["POS"]) and len(written) == n_names + 3
            and sorted(r[0] for r in written if r[0] != "-") == sorted(groups["REF"] + groups["POS"])):
        raise RunError(f"{RUN_HASHES_TSV} does not hold exactly one names row per REF and POS sample plus the two table "
                       "rows and the binary row")
    st.write(os.path.join(out_dir, THIN_JSON), thin_bytes)
    del results  # E7: nothing below uses the counts held in memory; k is parsed from the file after flips.json

    sha = {THIN_JSON: _sha256_bytes(thin_bytes), TABLES["ref"]: _sha256_bytes(tables_b),
           EXTRAS["ref"]: _sha256_bytes(extras_b), "noise_counts": binary_sha}
    try:
        flips_res = flips_from_tables(tables_tmp)
    except FlipsError as e:  # F6: a stop, results written first; no flips.json (no NaN or null in it)
        flips_res = None
        res, check_stops = None, [f"STOP: flips: {lock._one_line(e)}; {FLIPS_JSON} is not written and the k-dependent "
                                  "steps are not run"]
    if flips_res is not None:
        flips_b = dump_json(flips_res)
        st.write(os.path.join(out_dir, FLIPS_JSON), flips_b)  # written (to its temp name) before any k is parsed
        sha[FLIPS_JSON] = _sha256_bytes(flips_b)
        try:
            tables = read_tables(tables_tmp)
            extras = read_extras(extras_tmp)
            if sorted(tables["group"]) != sorted(groups["REF"] + groups["POS"]):
                raise RunError(f"{TABLES['ref']}: samples differ from the REF and POS samples in use")
            res, check_stops = ref_steps(tables, extras, groups, flips_res, carriers)
        except Exception as e:  # noqa: BLE001 - a stop before the freeze, written into ref_results.json
            res, check_stops = None, [f"STOP: S3 arithmetic: {_err_line(e)}"]
    stops = table_stops + check_stops
    ref_results = {
        "stage": "S3", "restarts": restarts, "groups": groups, "set_aside": aside,
        "counts": {g: len(v) for g, v in groups.items()},
        "results": res, "stops": stops, "table_problems": len(table_stops),
        "sha256": sha,
        "s2a": {"sha256": s2a["sha256"], "stops": list(s2a["stops"])},
        "git_head": provenance["git_head"], "git_status_clean": provenance["git_status_clean"],
    }
    st.write(os.path.join(out_dir, REF_RESULTS_JSON), dump_json(ref_results))

    lines = [
        f"S3: samples in use REF {len(groups['REF'])}, POS {len(groups['POS'])} (TEST {len(groups['TEST'])} listed, never "
        f"opened); set aside REF {aside['REF']}, TEST {aside['TEST']}, POS {aside['POS']}; restarts {restarts}",
        f"S3: noise_counts sha256 {binary_sha[:16]} (saved as {NOISE_COUNTS_BIN} in the run dir); {len(names_rows)} names "
        f"files; {RUN_HASHES_TSV} {len(hash_rows)} rows",
        f"S3: S2a outputs recorded ({', '.join(S2A_FILES)}); git HEAD {provenance['git_head'][:12]}, tree clean at the start "
        f"of S3: {provenance['git_status_clean']} (recorded only)",
    ]
    if flips_res is not None:
        lines.append(f"S3 E7: {FLIPS_JSON} written from n only: rho {flips_res['rho']:.4f}, T4 {flips_res['T4']:.4f}; U_max: "
                     + _fmt_cells({c: flips_res["cells"][c]["u_max"] for c in CELL_ORDER}))
    if res is not None:
        kr, d1, q4, m5 = res["K_ref"], res["direction_1"], res["Q4_provisional"], res["M5_rerun"]
        lines += _half_lines("S3", res, len(groups["REF"])) + [
            "S3 one-half verdicts (REF): " + ", ".join(f"{c} {res['one_half'][c]['verdict']}" for c in CELL_ORDER),
            f"S3 K_ref: {', '.join(kr['rows']) if kr['rows'] else 'no row'} (cascade step {kr['layout']['step']}, border "
            f"{kr['layout']['border']})" + (f"; m_fit {d1['directions']['1']['m_fit']}, c_k {d1['directions']['1']['cut']:.4f}"
                                            if d1["status"] == "run" else ""),
            f"S3 Q4 provisional (REF alone): {q4['decision']}; rule (a) fires {q4['rule_a']['fires']} (c_E {q4['rule_a']['c_E']:.3f}); "
            f"rule (b) lower bound {q4['rule_b']['lower']:.3f} against T4 {q4['T4']:.3f}",
            f"S3 M5 rerun: {m5['n_inside']} of {m5['n_bands']} bands inside",
            "S3 R2 sign gate: " + ", ".join(f"{c} {res['R2']['signs'][c]}" for c in SIGN_CELLS),
        ]
    else:
        lines.append("S3: the k-dependent steps were not computed (see the stops)")
    if stops:
        return STOP_STATUS, lines + stops
    return 0, lines + [
        f"S3 done. Next (owner): python3 {OUT_DIR_REL}/lock.py make --repo <repository root>; then commit "
        f"{REF_RESULTS_JSON}, {FLIPS_JSON}, {THIN_JSON}, {RUN_HASHES_TSV}, {LOCK_NAME} and ledger.tsv in one commit "
        "whose message starts `freeze:`"]


# ---------------------------------------------------------------- S4: --arm test

def s4_arithmetic(run_dir, test_ids, ref_results):
    """The S4 arithmetic after the tables (and after `finished`): R3, R4, R5 and the lower tripwire on the TEST half
    (m = TEST in use), and R7 for the positives with the locked constants. Returns (half checks, stop lines, R7)."""
    t_test = read_tables(os.path.join(run_dir, TABLES["test"]))
    e_test = read_extras(os.path.join(run_dir, EXTRAS["test"]))
    if sorted(t_test["group"]) != sorted(test_ids):
        raise RunError(f"{TABLES['test']}: samples differ from the TEST samples in use")
    half, stops, _ = half_checks(t_test["rows"], e_test, test_ids)
    r7 = r7_positives(ref_results, read_tables(os.path.join(run_dir, TABLES["ref"]))["rows"])
    return half, stops, r7


def _s4_lines(test_ids, new_rows, nc_record, half, r7, accepted):
    """The S4 summary (cohort-level numbers only)."""
    lines = [f"S4: TEST samples counted {len(test_ids)}; {len(new_rows)} TEST rows appended to {RUN_HASHES_TSV}; "
             f"noise_counts {nc_record['source']}, same as S3: {nc_record['same_as_s3']}"
             + (f" (amendment: {nc_record['amendment_reason']}; choice {nc_record.get('amendment_choice')})"
                if "amendment_reason" in nc_record else "")
             + "; ledger: started, finished"]
    if accepted:
        lines.append(f"S4: the reference run's {len(accepted['stops'])} stop(s) were accepted by the owner: {accepted['reason']}")
    lines += _half_lines("S4", half, len(test_ids))
    if r7["status"] == "run":
        lines.append(f"S4 R7 (positives, locked constants): rows {', '.join(r7['rows'])}; flagged by at least one row "
                     f"{r7['n_flagged_any_row']} of {r7['n_positives']}; right claim fires {r7['right_claim']['n_fire']} "
                     f"(alive {r7['right_claim']['alive']}); "
                     + ", ".join(f"{c} flags {r7['rows'][c]['flags']} band [{r7['rows'][c]['lo']}, {r7['rows'][c]['hi']}]"
                                 f" {'alive' if r7['rows'][c]['alive'] else 'DEAD'}" for c in r7["rows"]))
    else:
        lines.append("S4 R7: no row (K_ref empty)")
    return lines


BEFORE_STARTED = "before `started`; nothing of the test half was opened"
SMOKE_NOTE = "departs from the plan sentence 'each refuses a sample of the other group': owner's explicit choice"


def _s4_arguments(args):
    """F1: the arguments of --arm test that need no file, checked first."""
    _need(args, "cohort", "run_dir")
    _check_jobs(args)
    other = [_opt(n) for n in ("positives", "s2a_dir") if getattr(args, n, None)]
    other += ["--restart"] if getattr(args, "restart", False) else []
    if other:
        raise RunError(f"--arm test does not take {', '.join(other)} (arguments of --arm ref)")
    acc = getattr(args, "s3_stops_accepted", None)
    if acc is not None and not acc.strip():
        raise RunError("--s3-stops-accepted needs a reason (a non-empty text)")
    if getattr(args, "keep_s3_binary", False) and args.noise_counts:
        raise RunError("give --noise-counts or --keep-s3-binary, not both")
    if not os.path.isfile(args.cohort):
        raise RunError(f"--cohort {args.cohort}: no such file")


def arm_test(args, n_gb_fn=None, s4_arith=None):
    """S4 (once). Returns the exit status. Everything that can be checked is checked before `started` (arguments, the
    seal, how S3 ended, the S3 outputs, the binary and the owner's choice after an amendment of noise_counts.rs, every
    TEST BAM and its index, the imports of the workers, and, only with --smoke-count, a smoke count of one REF sample with
    the binary about to be used). Without --smoke-count noise_counts runs on TEST samples only (the plan: each arm
    refuses a sample of the other group). Then `started`, count the TEST samples, write the tables and the TEST rows of run_hashes.tsv, `finished`,
    then the arithmetic and its summary (a failure there is a reported stop). A crash before `finished` leaves the
    ledger in state `started`. s4_arith: the arithmetic step (default s4_arithmetic; a parameter so that a test can
    inject a failure)."""
    _s4_arguments(args)
    p = _paths(args)
    repo, out_dir, run_dir = p["repo"], p["out_dir"], p["run_dir"]
    _sealed_paths(args, p)
    res = lock.check(repo)
    if not res.ok:
        _print(res.lines())
        return STOP_STATUS
    with open(os.path.join(out_dir, REF_RESULTS_JSON)) as fh:
        ref_results = json.load(fh)
    # F2: how S3 ended
    if ref_results.get("results") is None:
        _print([f"STOP: R9: the reference run has no results (S3 did not complete its arithmetic; {REF_RESULTS_JSON} "
                f"lists: {' | '.join(ref_results.get('stops') or []) or 'no stop'}; {BEFORE_STARTED})"])
        return STOP_STATUS
    s3_stops = list(ref_results.get("stops") or [])
    acc = getattr(args, "s3_stops_accepted", None)
    accepted = None
    if s3_stops:
        if acc is None:
            _print([f"STOP: R9: the reference run ended with stops: {' | '.join(s3_stops)} (pass --s3-stops-accepted "
                    f"\"<reason>\" to run S4 on it; {BEFORE_STARTED})"])
            return STOP_STATUS
        accepted = {"reason": acc, "stops": s3_stops}
    elif acc is not None:
        raise RunError("--s3-stops-accepted given, but the reference run lists no stop")
    problems = verify_ref_results_hashes(out_dir, run_dir, ref_results)
    problems += verify_tables(out_dir, run_dir, [TABLES["ref"], EXTRAS["ref"]])
    if problems:
        _print([f"STOP: R9: the S3 outputs do not match {REF_RESULTS_JSON} / {RUN_HASHES_TSV}: {'; '.join(problems)} "
                f"({BEFORE_STARTED})"])
        return STOP_STATUS
    # F10: after an amendment of noise_counts.rs the owner chooses the binary explicitly
    amends = [a for a in lock._read_lock(repo)["amendments"] if a["file"] == NOISE_COUNTS_RS]
    keep = bool(getattr(args, "keep_s3_binary", False))
    if amends and not args.noise_counts and not keep:
        _print(["STOP: R9: noise_counts.rs was amended: pass --noise-counts <new binary>, or --keep-s3-binary to count "
                "with the S3 binary"])
        return STOP_STATUS
    if keep and not amends:
        raise RunError(f"--keep-s3-binary applies only when {LOCK_NAME} holds an amendment entry for {NOISE_COUNTS_RS}")
    try:
        binary, nc_record = s4_binary(repo, run_dir, ref_results, args.noise_counts)
    except StepStop as e:
        _print([str(e)])
        return STOP_STATUS
    if amends:
        nc_record["amendment_choice"] = "--keep-s3-binary" if keep else "--noise-counts"
        nc_record["amendment_reason"] = amends[-1]["reason"]
    split = read_split(p["split"])
    groups = ref_results["groups"]
    test_ids = list(groups["TEST"])
    if not test_ids:
        raise RunError("no TEST sample in use in ref_results.json")
    smoke = None
    if getattr(args, "smoke_count", False):  # opt-in: departs from the plan's sample rule (the owner's explicit choice)
        if not groups.get("REF"):
            raise RunError("no REF sample in use in ref_results.json (the smoke count needs one)")
        smoke = min(groups["REF"])
        if split.get(smoke) != "REF":
            raise RunError(f"the smoke sample {smoke} is not REF in the split (half {split.get(smoke)!r}); {BEFORE_STARTED}")
    q = read_thin(os.path.join(out_dir, THIN_JSON), test_ids)
    bams = read_cohort(args.cohort, test_ids + ([smoke] if smoke else []))
    try:  # what the workers need, imported here (before `started`)
        import gene_blind
        import pysam  # noqa: F401
    except ImportError as e:
        raise RunError(f"cannot import what the workers need ({_err_line(e)}); {BEFORE_STARTED}")
    missing = [s for s in test_ids if not os.path.isfile(bams[s])]
    if missing:
        raise RunError(f"BAM missing for {len(missing)} TEST sample(s): {', '.join(missing[:10])} (refused {BEFORE_STARTED})")
    no_index = [s for s in test_ids if not gene_blind._index_exists(bams[s])]
    if no_index:
        raise RunError(f"no index (.bai or .csi) for the BAM of {len(no_index)} TEST sample(s): {', '.join(no_index[:10])} "
                       f"(refused {BEFORE_STARTED})")
    present = [f for f in [TABLES["test"], EXTRAS["test"]] + [s + NAMES_SUFFIX for s in test_ids]
               if os.path.lexists(os.path.join(run_dir, f))]
    if present:
        raise RunError(f"{len(present)} TEST output(s) already in the run dir before `started` (e.g. {present[0]})")
    tasks = _tasks("test", (("TEST", test_ids),), {s: bams[s] for s in test_ids}, q, run_dir, binary, p["site_file"],
                   n_gb_fn, split, test_ids)
    if smoke:
        problem = smoke_count(binary, bams[smoke], smoke, lock.parse_run_hashes(os.path.join(out_dir, RUN_HASHES_TSV)),
                              run_dir)
        if problem:
            _print([f"STOP: R9: smoke count of {smoke} {problem} (a REF sample of S3 recounted with the binary S4 is about "
                    f"to use; {BEFORE_STARTED})"])
            return STOP_STATUS
        smoke_record = {"used": True, "sample": smoke, "note": SMOKE_NOTE}
        smoke_line = (f"S4: smoke count: used ({smoke}, a REF sample, recounted before `started`; departs from the plan's "
                      "sample rule by the owner's choice)")
    else:
        smoke_record = {"used": False}
        smoke_line = "S4: smoke count: not used (only TEST samples were counted, as the plan says)"
    try:
        lock.ledger_started(repo)
    except lock.LockError as e:
        _print([f"STOP: R9: {lock._one_line(e)}"])
        return STOP_STATUS

    # ---- from here to ledger_finished: no commit, no change to a locked file; a crash leaves the ledger `started`
    results = _map_samples(tasks, args.jobs)
    table_stops = count_problems(result_rows(results), "S4")
    tables_b, extras_b = table_bytes(results), extras_bytes(results)
    _write_bytes(os.path.join(run_dir, TABLES["test"]), tables_b)
    _write_bytes(os.path.join(run_dir, EXTRAS["test"]), extras_b)
    hashes_path = os.path.join(out_dir, RUN_HASHES_TSV)
    new_rows = sorted([r["sample"], "TEST", r["names_file"], r["sha256"]] for r in results)
    new_rows += [["-", "TEST", TABLES["test"], _sha256_bytes(tables_b)],
                 ["-", "TEST", EXTRAS["test"], _sha256_bytes(extras_b)]]
    _write_bytes(hashes_path, _tsv_bytes(lock.RUN_HASHES_HEADER.split("\t"), lock.parse_run_hashes(hashes_path) + new_rows))
    del results
    lock.ledger_finished(repo)

    # ---- after `finished`: arithmetic and its summary only; a failure is a reported stop (nothing is repaired)
    stops = list(table_stops)
    half = r7 = None
    try:
        half, check_stops, r7 = (s4_arith or s4_arithmetic)(run_dir, test_ids, ref_results)
        stops += check_stops
        lines = _s4_lines(test_ids, new_rows, nc_record, half, r7, accepted)
    except Exception as e:  # noqa: BLE001 - reported, not repaired: the ledger is finished, the tables are complete
        stops.append(f"STOP: S4 arithmetic: {_err_line(e)}")
        lines = [f"S4: TEST samples counted {len(test_ids)}; {len(new_rows)} TEST rows appended to {RUN_HASHES_TSV}; "
                 "ledger: started, finished", "S4: the arithmetic or its summary after the tables failed (see the stops)"]
    lines.insert(1, smoke_line)
    s4 = {
        "stage": "S4", "m_test": len(test_ids), "results": half, "R7": r7, "stops": stops, "ledger": "finished",
        "table_problems": len(table_stops),
        "sha256": {TABLES["test"]: _sha256_bytes(tables_b), EXTRAS["test"]: _sha256_bytes(extras_b)},
        "noise_counts": nc_record, "s3_stops_accepted": accepted, "smoke_count": smoke_record,
    }
    _write_bytes(os.path.join(out_dir, S4_RESULTS_JSON), dump_json(s4))
    _print(lines)
    if stops:
        _print([ln + " (S4: reported, not repaired)" for ln in stops])
        return STOP_STATUS
    return 0


# ---------------------------------------------------------------- S5: --s5 (arithmetic only)

def _strip_r6(r6):
    """R6 without the per-sample powers (pi lists)."""
    if r6.get("status") != "run":
        return r6
    out = json.loads(json.dumps(_jsonable(r6)))
    for row in out["rows"].values():
        for d in row["directions"].values():
            d.pop("pi", None)
    return out


def _s3_checks(ref_results):
    r = ref_results["results"]
    return {"R3_alive": {c: r["R3"][c]["alive"] for c in CELL_ORDER},
            "R4_differing_pairs": r["R4"]["differing_pairs"],
            "R5_stop": {c: r["R5"][c]["stop"] for c in CELL_ORDER},
            "tripwire_fires": {c: r["tripwire"][c]["fires"] for c in CELL_ORDER},
            "stops": list(ref_results.get("stops", []))}


def binomial_prediction(umax_by_cell, m):
    """Section 9, report only: the all-binomial prediction of every bar. Per cell: U_max, the bar U_max - 0.03, the
    chi-square upper bound sqrt((m-1)/chi2_(0.025, m-1)) of a cohort with s exactly 1 at the pooled m, and whether that
    bound is within the bar (<= bar). The plan does not define the item further (BINOMIAL_NOTE). Decides nothing."""
    bound = float(_chi2_factor(m, 0.025))
    cells = {}
    for c in CELL_ORDER:
        um = float(umax_by_cell[c])
        bar = um - HARD_BAND
        cells[c] = {"u_max": um, "bar": bar, "chi2_upper_s1": bound, "within_bar": bool(bound <= bar)}
    return {"report_only": True, "note": BINOMIAL_NOTE, "s": 1.0, "m_pooled": int(m), "cells": cells,
            "n_within_bar": sum(1 for c in CELL_ORDER if cells[c]["within_bar"])}


def direction1_differences(q5, ref_results):
    """F8: the keys (rows, m_fit, cut, constants) whose JSON values differ between the direction-1 fit that S5 refits
    from the tables (q5_cohort) and the one stored by S3 in ref_results.json (exact equality of the JSON values)."""
    d1 = ref_results["results"]["direction_1"]
    stored_run, refit_run = d1.get("status") == "run", q5.get("status") == "run"
    if not stored_run and not refit_run:
        return []
    if stored_run != refit_run:
        return ["status"]
    want = json.loads(dump_json({"rows": d1["rows"], **{k: d1["directions"]["1"][k] for k in ("m_fit", "cut", "constants")}}))
    got = json.loads(dump_json({"rows": q5["rows"], **{k: q5["directions"]["1"][k] for k in ("m_fit", "cut", "constants")}}))
    return [k for k in ("rows", "m_fit", "cut", "constants") if want[k] != got[k]]


def s5_compute(t_ref, t_test, e_ref, e_test, ref_results, flips_res, carriers):
    """S5 arithmetic on parsed inputs (pure). Recomputes the S4 checks (R3, R4, R5, tripwire on TEST) and R7 from the
    tables. Returns (blocks: one entry per RESULT_BLOCKS name, pooled stop lines, meta)."""
    groups = ref_results["groups"]
    ref_ids, test_ids = list(groups["REF"]), list(groups["TEST"])
    ids = ref_ids + test_ids
    rows = dict(t_ref["rows"])
    rows.update(t_test["rows"])
    extras = dict(e_ref)
    extras.update(e_test)
    ref_mask = np.array([i < len(ref_ids) for i in range(len(ids))])
    test_half, test_stops, _ = half_checks(t_test["rows"], e_test, test_ids)
    z = z_cells(rows, ids)
    z_nat = z_cells(rows, ids, "native")
    umax = {c: float(flips_res["cells"][c]["u_max"]) for c in CELL_ORDER}
    cells, q1, r5_pooled, stops = {}, {}, {}, []
    for c in CELL_ORDER:
        cc = cell_cohort(z[c], ids, ref_mask, umax[c], carriers[c])
        _, sd = r5_stat(*(_col(rows, ids, "30x", c, k) for k in ("k_a", "n_a", "k_b", "n_b")))
        r5 = r5_verdict(sd, len(ids))
        cells[c] = {"pooled": cc, "ref_only": one_half_verdict(z[c][ref_mask], umax[c]),
                    "test_only": one_half_verdict(z[c][~ref_mask], umax[c]),
                    "tripwire": {"value": cc["all"]["tripwire"], "fires": cc["all"]["tripwire_fires"]}}
        q1[c] = {"all": cc["q1_all"], "no_carriers": cc["q1_no_carriers"]}
        r5_pooled[c] = r5
        if r5["stop"]:
            stops.append(f"STOP: R5: pooled, cell {c}: SD of z_w {r5['sd']:.4f} below lo_m {r5['lo']:.4f} (m = {len(ids)}): "
                         "no verdict until double counting is ruled out")
        if cells[c]["tripwire"]["fires"]:
            stops.append(f"STOP: lower tripwire: pooled, cell {c}: {cc['all']['tripwire']:.4f} below 1.0: no verdict "
                         "until double counting is ruled out")
    q2 = q2_cascade({c: cells[c]["pooled"]["hard"] for c in Q2_ROWS})
    q3 = q3_block(z, q2, extras, ids)
    q4 = q4_decision(z["E"], z["D43"], z["D29"], ref_mask, flips_res["T4"], ids)
    k_ref = list(ref_results["results"]["K_ref"]["rows"])
    q5 = q5_cohort(k_ref, {c: z[c] for c in k_ref}, ids, ref_mask, {c: sorted(carriers[c]) for c in k_ref})
    if q5.get("status") == "run":
        q5["B0_minus_A"] = int(q5["B0"]["count"]) - int(q5["A"])
        b0 = {"status": "run", "B0": q5["B0"], "A": q5["A"], "B0_minus_A": q5["B0_minus_A"], "margin": B0_MARGIN,
              "calibration_earns_place": q5["calibration_earns_place"]}
    else:
        b0 = {"status": "no row"}
    r6 = r6_cohort(q5, {c: {key: _col(rows, ids, "30x", c, key) for key in ("k", "n", "k_plant", "n_plant")}
                        for c in k_ref}, ids, ref_mask)
    r7 = r7_positives(ref_results, t_ref["rows"])
    r8, r10 = {}, {}
    for c in q2["hard_rows"]:
        r8[c] = r8_check(z[c], _col(rows, ids, "30x", c, "n"), z_nat[c], _col(rows, ids, "native", c, "n"))
        car = np.array([s in carriers[c] for s in ids])
        lo = r10_leave_out(z[c], car, ids)
        lo["top10"] = [{"id": t["id"], "carrier": t["carrier"]} for t in lo["top10"]]
        r10[c] = lo
    gate = pass_gate(k_ref, {c: cells[c]["pooled"]["hard"] for c in k_ref}, q5, r6, r7, q4,
                     ref_results["results"]["K_ref"]["layout"], q2)
    ends = []
    if q2["idea_ends"]:
        ends.append("Q2: no row hard: zone rows cannot remove PASS at about 30x; the H6 idea of a zone profile as PASS "
                    "evidence is dead at this depth")
    if q5.get("status") == "run":
        if q5["A"] >= Q5_ENDS_MIN:
            ends.append(f"Q5: A = {q5['A']} >= 8: constants do not carry from person to person; zone rows stay display-only")
        if q5["A"] >= Q5_REFUTED_MIN:
            ends.append(f"Q5: A = {q5['A']} >= 5: the 1 % budget is refuted, rows stay display-only, the cut goes to K-follow-up")
    if r6.get("status") == "run":
        for c in k_ref:
            dead = [name for name, alive in (("R6", r6["rows"][c]["alive"]),
                                             ("R7 (i)", r7.get("rows", {}).get(c, {}).get("alive", True))) if not alive]
            if dead:
                ends.append(f"row {c}: {' and '.join(dead)} dead: the row never touches PASS and is not rescued with "
                            "another cell or layout")
    blocks = {
        "checks": {"S3": _s3_checks(ref_results), "S4_recomputed": test_half, "S4_recomputed_stops": test_stops},
        "Q1": q1, "cells": cells, "Q2": q2, "Q3": q3, "Q4": q4, "Q5": q5, "B0": b0, "R5": r5_pooled,
        "R6": _strip_r6(r6), "R7": r7, "R8": r8, "R10": r10, "pass_gate": gate, "ends": ends,
        "binomial_prediction": binomial_prediction(umax, len(ids)),
    }
    meta = {"m": {"REF": len(ref_ids), "TEST": len(test_ids), "pooled": len(ids)}}
    return blocks, stops, meta


def s5_status(state, ref_results, blocks, s4_reported, table_lines, arithmetic=None):
    """The status object of result.json: exploratory (with its reason), no_result and verdict_withheld (lists of reasons).
    - exploratory: the ledger is not `finished` (R9: "the test half is spent; the result is exploratory and moves no
      verdict").
    - no_result (section 10: "R1, R3, R4, R9 dead ...: no result is reported"): R3 or R4 dead in the S3 results or in
      the S4 checks (recomputed from the tables at S5); R9 dead (the ledger is not `finished`: both wordings of R9 apply).
    - verdict_withheld (section 10: "no verdict until double counting is ruled out"): the lower tripwire on s or the
      lower edge of R5 in the REF, TEST or pooled stage; also any other stop listed by S3 or reported by S4 that S5 does
      not recompute (S4 arithmetic, R2, M5, ...), a count-table problem, and a failed S5 arithmetic.
    - When the S5 arithmetic failed (blocks None), the S4 checks are not recomputed: the R3 / R4 lines S4 reported go
      into no_result, its R5 / tripwire lines into verdict_withheld.
    - An S2a stop recorded in ref_results.json (`s2a.stops`) goes into no_result (section 10: R1 dead).
    blocks: the blocks of s5_compute (None if it failed); s4_reported: the stops of s4_results.json (None if missing)."""
    exploratory = state != "finished"
    reason = (f"the ledger is in state {state!r}, not 'finished': the test half is spent; this result is exploratory "
              "and moves no verdict") if exploratory else None
    no_result, withheld = [], []
    if exploratory:
        no_result.append(f"R9 dead: the ledger is in state {state!r}, not 'finished' (section 10: R9 dead: no result "
                         "is reported)")
    halves = [("S3 (REF)", ref_results["results"])] if ref_results and ref_results.get("results") else []
    if blocks is not None:
        halves.append(("S4 (TEST, recomputed at S5)", blocks["checks"]["S4_recomputed"]))
    for stage, half in halves:
        dead3 = [c for c in CELL_ORDER if not half["R3"][c]["alive"]]
        if dead3:
            no_result.append(f"R3 dead at {stage} in cell(s) {', '.join(dead3)}")
        if half["R4"]["differing_pairs"] > 0:
            no_result.append(f"R4 dead at {stage}: {half['R4']['differing_pairs']} differing (sample, cell) pair(s)")
        trip = [c for c in CELL_ORDER if half["tripwire"][c]["fires"]]
        if trip:
            withheld.append(f"lower tripwire on s at {stage} in cell(s) {', '.join(trip)}")
        r5 = [c for c in CELL_ORDER if half["R5"][c]["stop"]]
        if r5:
            withheld.append(f"lower edge of R5 at {stage} in cell(s) {', '.join(r5)}")
    if blocks is not None:
        trip = [c for c in CELL_ORDER if blocks["cells"][c]["tripwire"]["fires"]]
        if trip:
            withheld.append(f"lower tripwire on s, pooled, in cell(s) {', '.join(trip)}")
        r5 = [c for c in CELL_ORDER if blocks["R5"][c]["stop"]]
        if r5:
            withheld.append(f"lower edge of R5, pooled, in cell(s) {', '.join(r5)}")
    for ln in ((ref_results or {}).get("s2a") or {}).get("stops", []):
        no_result.append(f"S2a stop recorded in {REF_RESULTS_JSON} (section 10: R1 / A1-A3 dead: no result is reported): {ln}")
    for ln in (ref_results or {}).get("stops", []):
        if not ln.startswith(CHECK_STOP_PREFIXES + ("STOP: S3 table:",)):
            withheld.append(f"S3 listed a stop: {ln}")
    for ln in s4_reported or []:
        if blocks is None and ln.startswith(NO_RESULT_PREFIXES):  # not recomputed at S5: the S4 report counts
            no_result.append(f"S4 reported (not recomputed: the S5 arithmetic failed): {ln}")
        elif blocks is None and ln.startswith(WITHHELD_PREFIXES):
            withheld.append(f"S4 reported (not recomputed: the S5 arithmetic failed): {ln}")
        elif not ln.startswith(CHECK_STOP_PREFIXES + ("STOP: S4 table:",)):
            withheld.append(f"S4 reported a stop: {ln}")
    withheld += [f"count table: {ln[len('STOP: '):]}" for ln in table_lines]
    if arithmetic:
        withheld.append(arithmetic)
    return {"exploratory": exploratory, "exploratory_reason": reason, "ledger_state": state,
            "no_result": no_result, "verdict_withheld": withheld, "notes": []}


def label_blocks(blocks, status):
    """Every block of RESULT_BLOCKS as {exploratory, exploratory_reason, no_result, verdict_withheld, value}: the
    numbers are written, under the labels. A block missing or not in RESULT_BLOCKS is an error (nothing unlabelled)."""
    missing = [b for b in RESULT_BLOCKS if b not in blocks]
    extra = sorted(set(blocks) - set(RESULT_BLOCKS))
    if missing or extra:
        raise ValueError(f"label_blocks: blocks missing {missing}, not labelled {extra}")
    return {b: {"exploratory": status["exploratory"], "exploratory_reason": status["exploratory_reason"],
                "no_result": list(status["no_result"]), "verdict_withheld": list(status["verdict_withheld"]),
                "value": blocks[b]} for b in RESULT_BLOCKS}


def _summary(status):
    if status["exploratory"]:
        return "no verdict moves: " + status["exploratory_reason"]
    if status["no_result"]:
        return "no result is reported: " + "; ".join(status["no_result"])
    if status["verdict_withheld"]:
        return "no verdict: " + "; ".join(status["verdict_withheld"])
    return PASS_SENTENCE


def _status_lines(status):
    """The three labels, printed first."""
    return [
        f"S5 status: exploratory {status['exploratory']}"
        + (f" ({status['exploratory_reason']})" if status["exploratory"] else ""),
        f"S5 status: no_result {len(status['no_result'])}: {'; '.join(status['no_result']) or 'none'}",
        f"S5 status: verdict_withheld {len(status['verdict_withheld'])}: {'; '.join(status['verdict_withheld']) or 'none'}",
    ]


def _status_stops(status):
    out = [f"STOP: R9: {status['exploratory_reason']}"] if status["exploratory"] else []
    out += [f"STOP: no result: {r}" for r in status["no_result"]]
    out += [f"STOP: verdict withheld: {r}" for r in status["verdict_withheld"]]
    return out


def _with_label_ends(ends, status):
    ends = list(ends)
    if status["no_result"]:
        ends.append("section 10: R1, R3, R4, R9 dead: no result is reported (reasons in status.no_result)")
    w = status["verdict_withheld"]
    if any("tripwire" in r or "R5" in r for r in w):
        ends.append("section 10: lower tripwire or the lower edge of R5: no verdict until double counting is ruled out")
    if any(not ("tripwire" in r or "R5" in r) for r in w):
        ends.append("a stop that S5 does not recompute: no verdict until the owner has looked (reasons in "
                    "status.verdict_withheld)")
    return ends


def _s5_lines(blocks, meta, exploratory):
    tag = "S5 (EXPLORATORY)" if exploratory else "S5"
    cells, q2, q4, q5 = blocks["cells"], blocks["Q2"], blocks["Q4"], blocks["Q5"]
    m = meta["m"]
    lines = [f"{tag}: pooled REF {m['REF']} + TEST {m['TEST']} = {m['pooled']} samples; no BAM opened"]
    lines.append(f"{tag} pooled verdicts: " + ", ".join(
        f"{c} {cells[c]['pooled']['all']['verdict']}{' (variant-driven)' if cells[c]['pooled']['variant_driven'] else ''}"
        for c in CELL_ORDER))
    lines.append(f"{tag} REF-only / TEST-only: " + ", ".join(
        f"{c} {cells[c]['ref_only']['verdict']}/{cells[c]['test_only']['verdict']}" for c in CELL_ORDER))
    lines += _half_lines(f"{tag} S4 checks recomputed:", blocks["checks"]["S4_recomputed"], m["TEST"])
    lines.append(f"{tag} Q2: step {q2['step']}, zones {q2['zones']}, hard rows {', '.join(q2['hard_rows']) or 'none'}")
    lines.append(f"{tag} Q4: {q4['decision']}")
    if q5.get("status") == "run":
        lines.append(f"{tag} Q5: K_ref {', '.join(q5['rows'])}; A = {q5['A']} ({q5['decision']['decision']}); carrier alarms "
                     f"{q5['carrier_alarm_count']}; B0 {q5['B0']['count']} (B0 - A = {q5['B0_minus_A']}); calibration earns "
                     f"its place: {q5['calibration_earns_place']}")
    else:
        lines.append(f"{tag} Q5: no row (K_ref empty)")
    r6 = blocks["R6"]
    if r6.get("status") == "run":
        for c, row in r6["rows"].items():
            lab = row["label"]
            lines.append(f"{tag} R6 {c}: band {'alive' if row['alive'] else 'DEAD'}; label 'cannot see a deletion' "
                         f"({LABEL_READING}, amendment 1 H1): {lab['labelled']} (mean pi {lab['pooled']['mean_pi']:.3f}); "
                         f"report only: direction 1 {lab['direction_1']['below_0_9']}, direction 2 "
                         f"{lab['direction_2']['below_0_9']}")
    r7 = blocks["R7"]
    lines.append(f"{tag} R7 (recomputed from the tables): " + (", ".join(
        f"{c} {'alive' if r7['rows'][c]['alive'] else 'DEAD'}" for c in r7["rows"]) + f"; right claim alive "
        f"{r7['right_claim']['alive']}" if r7.get("status") == "run" else "no row"))
    for row in blocks["pass_gate"]["rows"]:
        lines.append(f"{tag} PASS gate {row['cell']}: may_touch_pass {row['may_touch_pass']} ({row['reason']})")
    bp = blocks["binomial_prediction"]
    lines.append(f"{tag} binomial prediction (report only): not defined further by the plan; chi-square bound at s = 1, "
                 f"m = {bp['m_pooled']}: {bp['cells'][CELL_ORDER[0]]['chi2_upper_s1']:.4f}; within the bar in "
                 f"{bp['n_within_bar']} of {len(CELL_ORDER)} cells: "
                 + ", ".join(f"{c} {'in' if bp['cells'][c]['within_bar'] else 'OUT'} (bar {bp['cells'][c]['bar']:.3f})"
                             for c in CELL_ORDER))
    lines.append(f"{tag} {PASS_SENTENCE}")
    for e in blocks["ends"]:
        lines.append(f"{tag} end: {e}")
    return lines


def run_s5(args):
    """S5: arithmetic only; opens no BAM, runs neither noise_counts nor gene_blind. Returns the exit status (0 only if
    no label is set). Does not depend on s4_results.json: the S4 checks and R7 are recomputed from the tables.
    First: the sealed paths only (F5), the locked files against lock.json (lock.verify_locked, F8; a mismatch is
    `STOP: R9`, exit 2, nothing written), and a fresh ledger (S4 has not run: exit 1, nothing written, F4). The
    arguments of the other steps are refused, not ignored."""
    other = [_opt(n) for n in ("cohort", "positives", "s2a_dir", "restart", "s3_stops_accepted", "keep_s3_binary",
                               "noise_counts", "smoke_count", "jobs") if getattr(args, n, None) not in (None, False)]
    if other:
        raise RunError(f"--s5 does not take {', '.join(other)} (arguments of --arm ref / --arm test; S5 is arithmetic "
                       "only)")
    _need(args, "run_dir")
    p = _paths(args)
    repo, out_dir, run_dir = p["repo"], p["out_dir"], p["run_dir"]
    _sealed_paths(args, p)
    try:
        n_locked = lock.verify_locked(repo)
    except lock.LockError as e:
        _print([f"STOP: R9: the frozen files do not match {LOCK_NAME}: {lock._one_line(e)} (S5 writes nothing)"])
        return STOP_STATUS
    state = lock.ledger_state(repo)
    if state == "fresh":
        raise RunError(f"the ledger is fresh: S4 has not run, so there is no test half to compute on; S5 refused and "
                       f"wrote nothing ({n_locked} locked files match {LOCK_NAME})")
    needed = [os.path.join(run_dir, f) for f in (TABLES["ref"], TABLES["test"], EXTRAS["ref"], EXTRAS["test"])]
    needed += [os.path.join(out_dir, f) for f in (REF_RESULTS_JSON, FLIPS_JSON, RUN_HASHES_TSV)]
    missing = [os.path.basename(f) for f in needed if not os.path.isfile(f)]
    if missing:
        if state == "finished":
            raise RunError(f"S5 input(s) missing: {', '.join(missing)}")
        rr_path = os.path.join(out_dir, REF_RESULTS_JSON)
        ref_results = None
        if os.path.isfile(rr_path):
            with open(rr_path) as fh:
                ref_results = json.load(fh)
        status = s5_status(state, ref_results, None, None, [])
        result = {"stage": "S5", "computed": False, "missing_inputs": missing, "status": status,
                  "summary": _summary(status) + "; the inputs of S5 are incomplete"}
        _write_bytes(os.path.join(out_dir, RESULT_JSON), dump_json(result))
        _print(_status_lines(status) + [f"S5 (EXPLORATORY): not computed; missing input(s): {', '.join(missing)}"]
               + _status_stops(status))
        return STOP_STATUS
    problems = verify_tables(out_dir, run_dir, [TABLES["ref"], EXTRAS["ref"], TABLES["test"], EXTRAS["test"]])
    if problems:
        _print([f"STOP: R9: S5 inputs do not match {RUN_HASHES_TSV}: {'; '.join(problems)}"])
        return STOP_STATUS
    with open(os.path.join(out_dir, REF_RESULTS_JSON)) as fh:
        ref_results = json.load(fh)
    with open(os.path.join(out_dir, FLIPS_JSON)) as fh:
        flips_res = json.load(fh)
    notes = []
    s4_path = os.path.join(out_dir, S4_RESULTS_JSON)
    if os.path.isfile(s4_path):
        with open(s4_path) as fh:
            s4_reported = list(json.load(fh).get("stops", []))
    else:
        s4_reported = None
        notes.append(f"{S4_RESULTS_JSON} missing: S5 recomputes the S4 checks and R7 from the tables and goes on")
    if ref_results.get("results") is None:
        raise RunError(f"{REF_RESULTS_JSON} holds no S3 results (S3 stopped in its arithmetic)")
    split = read_split(p["split"])
    groups = ref_results["groups"]
    wrong = [s for h in ("REF", "TEST") for s in groups[h] if split.get(s) != h]
    if wrong:
        raise RunError(f"{len(wrong)} sample(s) of ref_results.json are not in that half of the split")
    carriers = read_carriers(p["carriers"])
    t_ref, t_test = read_tables(needed[0]), read_tables(needed[1])
    if sorted(t_test["group"]) != sorted(groups["TEST"]) or not set(groups["REF"]) <= set(t_ref["group"]):
        raise RunError("the tables do not hold the samples in use of ref_results.json")
    table_lines = count_problems(t_ref["rows"], "S3") + count_problems(t_test["rows"], "S4")
    try:
        blocks, pooled_stops, meta = s5_compute(t_ref, t_test, read_extras(needed[2]), read_extras(needed[3]),
                                                ref_results, flips_res, carriers)
        arithmetic = None
    except Exception as e:  # noqa: BLE001 - written under the labels, not repaired
        blocks, pooled_stops, meta = None, [], None
        arithmetic = f"S5 arithmetic: {_err_line(e)}"
    if blocks is not None:  # F8: the direction-1 constants and cut refitted from the tables are those of S3
        differ = direction1_differences(blocks["Q5"], ref_results)
        if differ:
            _print([f"STOP: R9: the direction-1 constants and cut refitted at S5 from the tables differ from "
                    f"{REF_RESULTS_JSON} in {', '.join(differ)} (S5 writes nothing)"])
            return STOP_STATUS
    else:
        notes.append("the direction-1 constants could not be refitted (the S5 arithmetic failed): not compared with "
                     f"{REF_RESULTS_JSON}")
    status = s5_status(state, ref_results, blocks, s4_reported, table_lines, arithmetic)
    status["notes"] = notes
    sha = {f: _sha256_file(os.path.join(run_dir, f)) for f in (TABLES["ref"], TABLES["test"], EXTRAS["ref"], EXTRAS["test"])}
    result = {"stage": "S5", "computed": blocks is not None, "status": status, "summary": _summary(status),
              "s4_reported_stops": s4_reported, "sha256": sha}
    lines = _status_lines(status) + [f"S5: {n}" for n in notes]
    if blocks is not None:
        blocks["ends"] = _with_label_ends(blocks["ends"], status)
        blocks["pass_gate"] = gate_under_labels(blocks["pass_gate"], status)
        result.update(meta)
        result.update(label_blocks(blocks, status))
        lines += _s5_lines(blocks, meta, status["exploratory"])
    else:
        lines.append(f"S5: not computed ({arithmetic})")
    _write_bytes(os.path.join(out_dir, RESULT_JSON), dump_json(result))
    _print(lines + _status_stops(status))
    labelled = status["exploratory"] or status["no_result"] or status["verdict_withheld"]
    return STOP_STATUS if labelled else 0


# ---------------------------------------------------------------- main

class _Parser(argparse.ArgumentParser):
    def error(self, message):  # a usage error is an "other error": status 1 (2 is kept for stops)
        self.print_usage(sys.stderr)
        sys.stderr.write(f"ERROR: {message}\n")
        sys.exit(1)


def main(argv=None):
    ap = _Parser(description="zone-noise run steps: --arm ref (S3), --arm test (S4), --s5 (S5)")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--arm", choices=("ref", "test"))
    mode.add_argument("--s5", action="store_true")
    ap.add_argument("--repo", required=True)
    ap.add_argument("--cohort")
    ap.add_argument("--positives")
    ap.add_argument("--run-dir")
    ap.add_argument("--jobs", type=int, help="--arm ref / --arm test: worker processes (default 8)")
    ap.add_argument("--split")
    ap.add_argument("--carriers")
    ap.add_argument("--site-file")
    ap.add_argument("--out-dir")
    ap.add_argument("--noise-counts")
    ap.add_argument("--s2a-dir")
    ap.add_argument("--restart", action="store_true")
    ap.add_argument("--s3-stops-accepted", help="--arm test: the owner's reason to run S4 on a reference run that ended "
                                                "with stops (recorded in s4_results.json)")
    ap.add_argument("--keep-s3-binary", action="store_true", help="--arm test after an amendment of noise_counts.rs: "
                                                                  "count with the S3 binary (recorded)")
    ap.add_argument("--smoke-count", action="store_true", help="--arm test: before `started`, recount the first REF sample "
                    "in use with the S4 binary and stop if its names file differs from S3 (departs from the plan's "
                    "sentence 'each refuses a sample of the other group'; off by default)")
    args = ap.parse_args(argv)
    if args.jobs is None and not args.s5:
        args.jobs = 8
    try:
        if args.s5:
            return run_s5(args)
        return arm_ref(args) if args.arm == "ref" else arm_test(args)
    except Exception as e:  # noqa: BLE001 - every error that is not a stop exits 1
        sys.stderr.write(f"ERROR: {_err_line(e)}\n")
        return 1


if __name__ == "__main__":
    import analysis as _self  # run through the importable module so that worker processes pickle analysis.count_sample
    sys.exit(_self.main())
