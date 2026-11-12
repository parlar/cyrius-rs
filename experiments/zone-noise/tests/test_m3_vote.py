"""Control M3 (plan section 8; input assumption A5): the cell vote of E2 against hand-set (k, n) and against the
verbatim copy of the frozen H6 `zone_counts_from`. Made-up fragment tables only.
"""
import hashlib

import analysis

N = analysis.N_SITES

# Hand-made fragment table: name -> (D6 sites, D7 sites).
HAND = {
    "a_d6": ({3, 4}, set()),            # A: D6 at two sites
    "a_tie": ({5}, {6}),                # A: tie a = b = 1 -> dropped
    "a_d7": (set(), {7}),               # A: D7
    "both_only": ({10}, {10}),          # one site, in both its D6 and D7 set -> tie, dropped (B_T, B_P, BC)
    "both_plus": ({12}, {12, 13}),      # in both sets of site 12, D7 at 13 -> D7 (B_T, B_P, BC)
    "mates": ({20, 21}, {22}),          # mates that disagree at different sites of one cell -> D6
    "border": ({38, 39, 40}, set()),    # across the 39|40 and 37|38 borders: B_T, C_T, C_P, BC (not B_P)
    "cross": ({8}, {9}),                # D6 in A, D7 in B_T / B_P / BC
    "sites02": ({0, 1, 2}, set()),      # only at sites 0-2: no cell
    "bc_tie": ({30}, {50}),             # D6 in B_T / B_P, D7 in C_T / C_P, tie in BC
    "c_d7": ({62}, {60, 61}),           # D7 in C_T / C_P / BC
    "e_d6": ({85}, set()),              # D6 in D43 and E, not in D29
    "d29_d7": (set(), {75, 100}),       # D7 in D43 and D29
    "de_split": ({80}, {90, 91}),       # D43 D7 (1 < 2), D29 D6, E D7
}

# Hand-set (k, n) of the real rule (E2), in all nine cells.
EXPECTED = {
    "A": (2, 3), "B_T": (3, 5), "C_T": (1, 3), "B_P": (2, 4), "C_P": (1, 3),
    "BC": (2, 5), "D43": (1, 3), "D29": (1, 2), "E": (1, 2),
}
# Hand-set D6 / D7 voters of the real rule (for the sample_table and sharing checks).
VOTERS = {
    "A": ({"a_d6", "cross"}, {"a_d7"}),
    "B_T": ({"mates", "border", "bc_tie"}, {"cross", "both_plus"}),
    "C_T": ({"border"}, {"bc_tie", "c_d7"}),
    "B_P": ({"mates", "bc_tie"}, {"cross", "both_plus"}),
    "C_P": ({"border"}, {"bc_tie", "c_d7"}),
    "BC": ({"mates", "border"}, {"cross", "both_plus", "c_d7"}),
    "D43": ({"e_d6"}, {"d29_d7", "de_split"}),
    "D29": ({"de_split"}, {"d29_d7"}),
    "E": ({"e_d6"}, {"de_split"}),
}
# What the mutants give on the same table (hand-set): ties counted as D6; every (site, name) occurrence a vote.
EXPECTED_TIES_D6 = {**EXPECTED, "A": (3, 4), "B_T": (4, 6), "B_P": (3, 5), "BC": (4, 7)}
EXPECTED_PER_READ = {
    "A": (4, 6), "B_T": (7, 12), "C_T": (2, 5), "B_P": (5, 10), "C_P": (4, 7),
    "BC": (9, 17), "D43": (2, 6), "D29": (1, 3), "E": (1, 3),
}


def hand_names():
    d6 = [set() for _ in range(N)]
    d7 = [set() for _ in range(N)]
    for nm, (s6, s7) in HAND.items():
        for i in s6:
            d6[i].add(nm)
        for i in s7:
            d7[i].add(nm)
    return {"sample": "hand", "contig": "chr22", "d6": d6, "d7": d7}


# ---------------------------------------------------------------- vote variants (mutants live here, not in analysis.py)

def vote_real(d6, d7, sites):
    return analysis.count_cell(d6, d7, sites, 1.0)


def vote_ties_d6(d6, d7, sites):
    """Mutant: a tie (a == b > 0) is counted as a D6 voter."""
    names = set().union(*(d6[i] | d7[i] for i in sites))
    k = n = 0
    for nm in names:
        a = sum(nm in d6[i] for i in sites)
        b = sum(nm in d7[i] for i in sites)
        if a >= b:
            k += 1
            n += 1
        elif b > a:
            n += 1
    return k, n


def vote_per_read(d6, d7, sites):
    """Mutant: every (site, name) occurrence is a vote."""
    k = sum(len(d6[i]) for i in sites)
    return k, k + sum(len(d7[i]) for i in sites)


def table_diff(vote, names, expected):
    """The M3 check: cells (in CELL_ORDER) where `vote` gives a (k, n) different from `expected`."""
    return [c for c in analysis.CELL_ORDER if vote(names["d6"], names["d7"], analysis.CELLS[c]) != expected[c]]


# ---------------------------------------------------------------- alive

def test_m3_hand_table_alive():
    names = hand_names()
    # the hand table holds every case the brief names
    assert any(s6 & s7 for s6, s7 in HAND.values())                        # a name in both sets of one site
    assert HAND["sites02"][0] == {0, 1, 2} and not HAND["sites02"][1]
    bad_real = table_diff(vote_real, names, EXPECTED)
    frozen = analysis.frozen_counts(names, 1.0)
    bad_frozen = [c for c in analysis.CELL_ORDER if frozen[c] != EXPECTED[c]]
    ndiff = analysis.count_differences(names, 1.0)
    print(f"\nM3 hand table: cells checked {len(EXPECTED)}, names {len(HAND)}; count_cell differing {len(bad_real)}, "
          f"frozen differing {len(bad_frozen)}, count_differences {ndiff}")
    assert len(EXPECTED) == 9 and list(frozen) == analysis.CELL_ORDER
    assert bad_real == [] and bad_frozen == [] and ndiff == 0
    # voters by hand, and the name with sites 0-2 only votes nowhere
    for c in analysis.CELL_ORDER:
        d6v, d7v = analysis.cell_voters(names["d6"], names["d7"], analysis.CELLS[c], 1.0)
        assert (d6v, d7v) == VOTERS[c], c
        assert "sites02" not in d6v | d7v


def test_m3_madeup_names_alive(madeup_names):
    names = analysis.load_names(madeup_names)
    res = {}
    for q in (1.0, 0.5):
        res[q] = analysis.count_differences(names, q)
    full = {c: analysis.count_cell(names["d6"], names["d7"], analysis.CELLS[c], 1.0) for c in analysis.CELL_ORDER}
    half = {c: analysis.count_cell(names["d6"], names["d7"], analysis.CELLS[c], 0.5) for c in analysis.CELL_ORDER}
    print(f"\nM3 made-up names: cells checked 9 at q = 1 and 9 at q = 0.5; differing {res[1.0]} and {res[0.5]}; "
          f"n at q = 1 {[full[c][1] for c in analysis.CELL_ORDER]}, at q = 0.5 {[half[c][1] for c in analysis.CELL_ORDER]}")
    assert res == {1.0: 0, 0.5: 0}
    # not vacuous: every cell has voters, and thinning removed some in every cell
    assert all(full[c][1] > 0 for c in analysis.CELL_ORDER)
    assert all(0 < half[c][1] < full[c][1] for c in analysis.CELL_ORDER)


def test_m3_frozen_source():
    src = analysis.FROZEN_ZONE_COUNTS_SRC
    digest = hashlib.sha256(src.encode()).hexdigest()
    lines = src.split("\n")
    print(f"\nM3 frozen source: lines {src.count(chr(10))}, sha256 {digest}")
    assert digest == "f8789a1ba21ae3b75740b0532c5126ed21d517b0edd2be406648761b0905af03"
    assert analysis.FROZEN_ZONE_COUNTS_SHA256 == digest
    assert src.count("\n") == 10 and src.endswith("\n") and lines[-1] == "" and len(lines) == 11
    assert lines[0] == "def zone_counts_from(fr_sample):" and lines[9] == "    return out"


def test_m3_frozen_hash_checked_before_exec(monkeypatch):
    """The frozen text is executed only if its sha256 matches: an edited copy is refused, not run."""
    names = hand_names()
    edited = analysis.FROZEN_ZONE_COUNTS_SRC.replace("if a > b", "if a >= b")
    assert edited != analysis.FROZEN_ZONE_COUNTS_SRC
    monkeypatch.setattr(analysis, "FROZEN_ZONE_COUNTS_SRC", edited)
    try:
        analysis.frozen_counts(names, 1.0)
    except ValueError as e:
        refused = "sha256" in str(e)
    else:
        refused = False
    print(f"\nM3 frozen hash check: edited copies tried 1, refused {int(refused)}")
    assert refused


def test_m3_sample_table():
    names = hand_names()
    t = analysis.sample_table(names, 1.0)
    assert list(t) == analysis.CELL_ORDER
    fields = ["k", "n", "k_a", "n_a", "k_b", "n_b", "k_plant", "n_plant"]
    for c in analysis.CELL_ORDER:
        row = t[c]
        assert sorted(row) == sorted(fields) and all(type(row[f]) is int for f in fields), c
        d6v, d7v = VOTERS[c]
        assert (row["k"], row["n"]) == EXPECTED[c]
        a6 = {nm for nm in d6v if analysis.c9_bit(nm) == 0}
        a7 = {nm for nm in d7v if analysis.c9_bit(nm) == 0}
        assert (row["k_a"], row["n_a"]) == (len(a6), len(a6) + len(a7)), c
        assert (row["k_b"], row["n_b"]) == (len(d6v) - len(a6), len(d6v) + len(d7v) - len(a6) - len(a7)), c
        assert row["n_a"] + row["n_b"] == row["n"] and row["k_a"] + row["k_b"] == row["k"]
        dropped = sum(analysis.plant_drop(nm) for nm in d6v)
        assert (row["k_plant"], row["n_plant"]) == (row["k"] - dropped, row["n"] - dropped), c
    # the hand names fall on both sides of both hash bits (so the split and the plant are exercised)
    bits = {analysis.c9_bit(nm) for nm in HAND}
    drops = {analysis.plant_drop(nm) for nm in HAND}
    print(f"\nM3 sample_table: cells checked {len(t)}, fields per cell {len(fields)}; c9 bits seen {sorted(bits)}, "
          f"plant decisions seen {sorted(drops)}")
    assert len(t) == 9 and bits == {0, 1} and drops == {False, True}


def test_m3_sharing():
    names = hand_names()
    cases = {("B_T", "C_T"): (2, 3), ("B_P", "C_P"): (1, 3), ("A", "B_T"): (1, 3), ("D29", "E"): (1, 2)}
    got = {pair: analysis.sharing(names, pair[0], pair[1], 1.0) for pair in cases}
    print(f"\nM3 sharing: cell pairs checked {len(cases)}; {got}")
    assert len(cases) == 4
    assert got == cases


# ---------------------------------------------------------------- mutants

def test_m3_mutants():
    names = hand_names()
    real = table_diff(vote_real, names, EXPECTED)
    ties = table_diff(vote_ties_d6, names, EXPECTED)
    per_read = table_diff(vote_per_read, names, EXPECTED)
    print(f"\nM3 mutants: cells checked 9; real differs in {real}; ties as D6 differs in {ties}; "
          f"per read differs in {per_read}")
    assert real == []
    assert ties == ["A", "B_T", "B_P", "BC"]
    assert per_read == analysis.CELL_ORDER
    # and each mutant gives exactly its hand-set (k, n), so the difference is the stated one
    assert table_diff(vote_ties_d6, names, EXPECTED_TIES_D6) == []
    assert table_diff(vote_per_read, names, EXPECTED_PER_READ) == []
