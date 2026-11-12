"""Control M7 (plan section 8): hashes, thinning, split. Made-up data only, plus the authority check against the
gene-blind table `pw/plan_split.tsv` (sample IDs, units and halves; opened by path).
"""
import csv
import json
import os
import subprocess
import sys

import numpy as np

import analysis
from helpers import PLAN_WORK, ZN_DIR

QS = (0.50, 0.73, 0.90)

# Run in a fresh Python process. Line 1: the sample tables (FNV), serialised as the real analysis serialises them.
# Line 2: the FNV keep / split decisions and the salted-hash mutant built on Python's built-in hash().
CHILD = r"""
import json, sys
sys.path.insert(0, sys.argv[1])
import analysis
names = analysis.load_names(sys.argv[2])
tables = {repr(q): analysis.sample_table(names, q) for q in (1.0, 0.5, 0.73, 0.9)}
all_names = sorted(set().union(*names["d6"], *names["d7"]))
units = [f"FAM{i:03d}" for i in range(200)]
fnv = {"keep": [nm for nm in all_names if analysis.keep(nm, 0.5)], "split": [analysis.half_of(u) for u in units]}
salted = {"keep": [nm for nm in all_names if (hash(nm) & 0xFFFFFFFF) / 2**32 < 0.5],
          "split": ["REF" if hash(u) % 2 == 0 else "TEST" for u in units]}
sys.stdout.write(json.dumps(tables, sort_keys=True) + "\n" + json.dumps({"fnv": fnv, "salted": salted}, sort_keys=True) + "\n")
"""


def child_run(names_path, seed):
    env = {**os.environ, "PYTHONHASHSEED": str(seed)}
    r = subprocess.run([sys.executable, "-c", CHILD, str(ZN_DIR), str(names_path)],
                       capture_output=True, env=env)
    assert r.returncode == 0, r.stderr.decode()
    return r.stdout


def all_names_of(names):
    return set().union(*names["d6"], *names["d7"])


# ---------------------------------------------------------------- hashes and keep

def test_m7_fnv_vectors_and_keep_edges(madeup_names):
    vectors = {b"": 0xcbf29ce484222325, b"a": 0xaf63dc4c8601ec8c, b"foobar": 0x85944171f73967e8}
    got = {k: analysis.fnv1a64(k) for k in vectors}
    names = sorted(all_names_of(analysis.load_names(madeup_names)))
    kept1 = [nm for nm in names if analysis.keep(nm, 1.0)]
    kept0 = [nm for nm in names if analysis.keep(nm, 0.0)]
    print(f"\nM7 FNV and keep: vectors checked {len(vectors)}, wrong {sum(got[k] != v for k, v in vectors.items())}; "
          f"names {len(names)}, kept at q = 1 {len(kept1)}, kept at q = 0 {len(kept0)}")
    assert got == vectors
    assert len(names) > 1000
    assert kept1 == names and kept0 == []


def test_m7_derived_hashes(madeup_names):
    """keep, c9_bit and plant_drop are the stated functions of FNV-1a (keep: the top 32 bits over the name; c9: the top
    bit over name + "|c9"; plant: the top 32 bits over name + "|plant"), and the split bits take both values."""
    names = sorted(all_names_of(analysis.load_names(madeup_names)))
    bad_keep = sum(analysis.keep(nm, q) != ((analysis.fnv1a64(nm.encode()) >> 32) / 2**32 < q) for nm in names for q in QS)
    c9 = [analysis.c9_bit(nm) for nm in names]
    plant = [analysis.plant_drop(nm) for nm in names]
    bad_c9 = sum(b != analysis.fnv1a64((nm + "|c9").encode()) >> 63 for nm, b in zip(names, c9))
    bad_pl = sum(p != ((analysis.fnv1a64((nm + "|plant").encode()) >> 32) / 2**32 < 0.5) for nm, p in zip(names, plant))
    thin = [analysis.keep(nm, 0.5) for nm in names]
    agree_c9 = sum((b == 0) == t for b, t in zip(c9, thin)) / len(names)
    agree_pl = sum(p == t for p, t in zip(plant, thin)) / len(names)
    print(f"\nM7 derived hashes: names checked {len(names)}; keep wrong {bad_keep} of {len(names) * len(QS)} (name, q); "
          f"c9 wrong {bad_c9}, plant wrong {bad_pl}; "
          f"c9 bit 1 share {sum(c9) / len(names):.3f}, plant share {sum(plant) / len(names):.3f}; "
          f"agreement with keep(q = 0.5): c9 {agree_c9:.3f}, plant {agree_pl:.3f}")
    assert len(names) > 1000
    assert bad_keep == 0 and bad_c9 == 0 and bad_pl == 0
    assert set(c9) == {0, 1} and set(plant) == {False, True}
    assert all(type(b) is int for b in c9) and all(type(p) is bool for p in plant)


# ---------------------------------------------------------------- two runs give identical files

def test_m7_two_processes_identical_and_salted_mutant(madeup_names):
    tab1, dec1 = child_run(madeup_names, 1).split(b"\n")[:2]
    tab2, dec2 = child_run(madeup_names, 2).split(b"\n")[:2]
    t1 = json.loads(tab1)
    d1, d2 = json.loads(dec1), json.loads(dec2)
    tables_same = tab1 == tab2
    fnv_same = d1["fnv"] == d2["fnv"]
    salted_keep_same = d1["salted"]["keep"] == d2["salted"]["keep"]
    salted_split_same = d1["salted"]["split"] == d2["salted"]["split"]
    n_cells = sum(len(t) for t in t1.values())
    print(f"\nM7 two runs (PYTHONHASHSEED 1, 2): tables {len(t1)}, cells {n_cells}, sample_table JSON bytes {len(tab1)}, "
          f"byte-identical {tables_same}; FNV keep / split identical {fnv_same}; salted keep identical {salted_keep_same}, "
          f"salted split identical {salted_split_same} (names kept by FNV {len(d1['fnv']['keep'])}, units {len(d1['fnv']['split'])})")
    assert len(t1) == 4 and n_cells == 36
    assert tables_same and fnv_same
    # the in-process table equals the children's (same function, same input)
    here = analysis.sample_table(analysis.load_names(madeup_names), 0.5)
    assert json.dumps(here, sort_keys=True) == json.dumps(t1["0.5"], sort_keys=True)
    # mutant (a): a salted hash changes between the two processes, the FNV version does not
    assert not salted_keep_same
    assert not salted_split_same
    assert len(d1["fnv"]["split"]) == 200 and len(d1["fnv"]["keep"]) > 0


# ---------------------------------------------------------------- thinned is a subset of native

def test_m7_thinned_subset(madeup_names):
    names = analysis.load_names(madeup_names)
    every = all_names_of(names)
    checks = bad = strict = 0
    for q in QS:
        kept = {nm for nm in every if analysis.keep(nm, q)}
        assert kept <= every and len(kept) < len(every)
        for c in analysis.CELL_ORDER:
            sites = analysis.CELLS[c]
            n6, n7 = analysis.cell_voters(names["d6"], names["d7"], sites, 1.0)
            t6, t7 = analysis.cell_voters(names["d6"], names["d7"], sites, q)
            checks += 1
            bad += not (t6 <= n6 and t7 <= n7)
            strict += len(t6 | t7) < len(n6 | n7)
            # thinning before the vote: the voters at q are exactly the kept voters at q = 1
            assert t6 == {nm for nm in n6 if analysis.keep(nm, q)} and t7 == {nm for nm in n7 if analysis.keep(nm, q)}
    print(f"\nM7 thinned subset: (q, cell) pairs checked {checks}, not a subset {bad}, strictly smaller {strict}; names {len(every)}")
    assert checks == 27 and bad == 0 and strict == 27


# ---------------------------------------------------------------- split

PEDIGREE = [
    ("SIB1", "FAM_SIB"), ("SIB2", "FAM_SIB"),        # sibling pair
    ("PAR1", "FAM_PC"), ("OTHER1", ""), ("CHILD1", "FAM_PC"),  # parent-child pair (one row between them)
] + [(f"S{i:02d}", "") for i in range(20)] + [(f"F{i:02d}", f"FAM{i // 2:02d}") for i in range(10)]
PAIRS = {"sibling": ("SIB1", "SIB2"), "parent-child": ("PAR1", "CHILD1")}


def row_order_split(rows):
    """Mutant (b): alternate rows REF / TEST in input order."""
    return {s: ("REF" if j % 2 == 0 else "TEST") for j, (s, _f) in enumerate(rows)}


def separated(mapping):
    return sorted(p for p, (x, y) in PAIRS.items() if mapping[x] != mapping[y])


def test_m7_split():
    base = analysis.split_rows(PEDIGREE)
    assert sorted(base) == sorted(s for s, _ in PEDIGREE)
    assert base == {s: analysis.half_of(f or s) for s, f in PEDIGREE}
    rng = np.random.default_rng(20261111)
    perms = [rng.permutation(len(PEDIGREE)) for _ in range(5)] + [np.arange(len(PEDIGREE))[::-1]]
    shuffled_same = sum(analysis.split_rows([PEDIGREE[j] for j in p]) == base for p in perms)
    moved = 0
    for drop in range(len(PEDIGREE)):
        rest = PEDIGREE[:drop] + PEDIGREE[drop + 1:]
        m = analysis.split_rows(rest)
        moved += sum(m[s] != base[s] for s, _ in rest)
    halves = {h: sum(v == h for v in base.values()) for h in ("REF", "TEST")}
    print(f"\nM7 split: samples {len(PEDIGREE)} ({halves}); permutations checked {len(perms)}, identical {shuffled_same}; "
          f"removals checked {len(PEDIGREE)}, other samples moved {moved}; pairs checked {len(PAIRS)}, separated {separated(base)}")
    assert len(PEDIGREE) == 35 and len(perms) == 6
    assert shuffled_same == len(perms)
    assert moved == 0
    assert separated(base) == []
    families = {}
    for smp, fam in PEDIGREE:
        if fam:
            families.setdefault(fam, set()).add(base[smp])
    assert len(families) == 7 and all(len(h) == 1 for h in families.values())
    assert halves["REF"] > 0 and halves["TEST"] > 0
    # a sample listed twice is refused (the mapping could depend on row order)
    try:
        analysis.split_rows(PEDIGREE + [("SIB1", "")])
    except ValueError:
        refused = True
    else:
        refused = False
    assert refused


def test_m7_split_mutant_row_order():
    real = separated(analysis.split_rows(PEDIGREE))
    mutant = separated(row_order_split(PEDIGREE))
    print(f"\nM7 split mutant (row order): pairs checked {len(PAIRS)}; real separates {real}, mutant separates {mutant}")
    assert len(PAIRS) == 2
    assert real == []
    assert mutant == ["sibling"]  # rows 0 and 1; the parent-child pair sits on rows 2 and 4 (same parity)


def test_m7_split_authority_plan_split_tsv():
    path = PLAN_WORK / "plan_split.tsv"
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    wrong = [r["sample"] for r in rows if analysis.half_of(r["unit"]) != r["half"]]
    via_rows = analysis.split_rows([(r["sample"], "" if r["unit"] == r["sample"] else r["unit"]) for r in rows])
    wrong_rows = [r["sample"] for r in rows if via_rows[r["sample"]] != r["half"]]
    n_ref = sum(r["half"] == "REF" for r in rows)
    n_test = sum(r["half"] == "TEST" for r in rows)
    print(f"\nM7 split authority: rows of plan_split.tsv checked {len(rows)} (REF {n_ref}, TEST {n_test}); "
          f"half_of differs {len(wrong)}, split_rows differs {len(wrong_rows)}")
    assert len(rows) == 147 and n_ref == 77 and n_test == 70
    assert wrong == [] and wrong_rows == []


# ---------------------------------------------------------------- kept fraction: REPORT ONLY

def test_m7_kept_fraction_report_only():
    """REPORT ONLY by the plan's "Unresolved at lock", U3: the kept-fraction clause of M7 (within 4 binomial SD of q)
    and its mutant (a wrong modulus) cannot stop the run and decide nothing. This test prints them and asserts only
    that the computation ran on exactly 5,000 names and three values of q; it never asserts the band."""
    rng = np.random.default_rng(20261111)
    digits = rng.integers(0, 16, size=(5000, 16))
    names = ["".join("0123456789abcdef"[d] for d in row) for row in digits]
    hashes = [analysis.fnv1a64(nm.encode()) >> 32 for nm in names]
    m = len(names)
    parts, parts_mut = [], []
    for q in QS:
        sd = (q * (1 - q) / m) ** 0.5
        frac = sum(analysis.keep(nm, q) for nm in names) / m
        frac_mut = sum(h / 2**31 < q for h in hashes) / m  # mutant: wrong modulus
        z, z_mut = (frac - q) / sd, (frac_mut - q) / sd
        parts.append(f"q {q:.2f}: {frac:.4f} ({z:+.2f} SD, within 4 SD: {abs(z) <= 4})")
        parts_mut.append(f"q {q:.2f}: {frac_mut:.4f} ({z_mut:+.2f} SD, 4 SD clause would catch it: {abs(z_mut) > 4})")
    print(f"\nM7 REPORT ONLY kept fraction: names {m}, 16 random hex characters, seed 20261111; " + "; ".join(parts))
    print("M7 REPORT ONLY kept fraction, wrong-modulus mutant (2**31): " + "; ".join(parts_mut))
    assert m == 5000 and all(len(nm) == 16 for nm in names)
    assert len(parts) == len(parts_mut) == 3
