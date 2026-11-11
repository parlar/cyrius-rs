"""Analysis of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md).

This module reads the per-sample name sets written by `cyrius-rs/examples/noise_counts.rs` (plan E0), applies the
hashes, thinning, cells and the cell vote of plan section 6 (E1, E2, E3, E5, split rule) to them, and holds the
verbatim copy of the frozen H6 `zone_counts_from` (plan A5, M3). Statistics come in later build steps.
Importing it has no side effects.
"""
import collections
import gzip
import hashlib
import json
import types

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
