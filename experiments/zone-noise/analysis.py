"""Analysis of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md).

This module reads the per-sample name sets written by `cyrius-rs/examples/noise_counts.rs` (plan E0), applies the
hashes, thinning, cells and the cell vote of plan section 6 (E1, E2, E3, E5, split rule) to them, and holds the
verbatim copy of the frozen H6 `zone_counts_from` (plan A5, M3). It also holds the estimators and the decision rules
of Q1-Q4 (plan section 2, E7) and the M5 simulation, as pure numpy/scipy functions that open no file; and the Q5 cut
and cross-fit alarm count, the baseline B0 (section 9), the arithmetic of controls R3, R5, R6, R7, R8, R10 (section 8)
and the PASS gate under "Unresolved at lock" U2. Importing it has no side effects.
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
U2_REASON = "Unresolved at lock U2: the R6 label is report only; the owner fixes the reading"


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
    The label "cannot see a deletion" is REPORT ONLY (U2): the mean pi and "below 0.9" under each reading (direction 1,
    direction 2, one mean over all planted samples of the row); no decision is taken from it. K_ref empty: "no row"."""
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
        label = {"report_only": True}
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


# ---------------------------------------------------------------- the PASS gate (section 2 Q5, with U2)

MIDDLE_ROWS = ("B_P", "C_P", "B_T", "C_T", "BC")
LAYOUT_KEYS = ("step", "zones", "middle", "border")   # the layout part of a q2_cascade result (hard_rows is not layout)
NOT_APPLICABLE = "not applicable"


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
    and the pooled cascade). may_touch_pass is False for every row (U2: the R6 label is report only; the owner fixes
    the reading); this record has no path that returns True. K_ref empty: "no row"."""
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
        rows.append({"cell": cell, "conditions": cond, "may_touch_pass": False, "reason": U2_REASON})
    return {"status": "run" if rows else "no row", "rows": rows}
