"""Analysis of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md).

This module reads the per-sample name sets written by `cyrius-rs/examples/noise_counts.rs` (plan E0), applies the
hashes, thinning, cells and the cell vote of plan section 6 (E1, E2, E3, E5, split rule) to them, and holds the
verbatim copy of the frozen H6 `zone_counts_from` (plan A5, M3). It also holds the estimators and the decision rules
of Q1-Q4 (plan section 2, E7) and the M5 simulation, as pure numpy/scipy functions that open no file.
Importing it has no side effects.
"""
import collections
import gzip
import hashlib
import json
import types

import numpy as np
from scipy import stats as _st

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

def flips(n_ref):
    """E7 flips from the reference half's n alone. n_ref: {cell: array of n, one value per reference sample, the same
    sample order in every cell}. Returns {"cells": {cell: {n_bar, n_q10, u_max}}, "rho": median over the reference
    samples of n(D29)/n(D43), "T4": 1/sqrt(rho)}. It takes no k."""
    cells = {}
    for cell in sorted(n_ref):
        n = np.asarray(n_ref[cell], dtype=float)
        cells[cell] = {
            "n_bar": float(n.mean()),
            "n_q10": float(np.percentile(n, 10)),
            "u_max": float(u_max(n)),
        }
    n29 = np.asarray(n_ref["D29"], dtype=float)
    n43 = np.asarray(n_ref["D43"], dtype=float)
    if n29.shape != n43.shape:
        raise ValueError(f"D29 has {n29.shape} values, D43 {n43.shape}: not the same reference samples")
    rho = float(np.median(n29 / n43))
    return {"cells": cells, "rho": rho, "T4": float(1.0 / np.sqrt(rho))}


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
