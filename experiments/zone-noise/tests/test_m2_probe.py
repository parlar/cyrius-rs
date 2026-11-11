"""Control M2 (plan section 8): the coordinate probe, the only control that sees a one-site shift of a cell border.

One made-up fragment per probe site (`noise_madeup` writes `probe.bam`; positions from `CYP2D6_SNP_38.txt`) is counted by
`noise_counts`, and the cells in which `probe_<i>` votes (q = 1) must equal the [C6] list of `pw/derive_counts.out`.
The T-layout borders of `analysis.CELLS` must equal the private constants of `cnv_hybrid.rs`, read as text.
Made-up data only.
"""
import ast
import copy
import csv
import re

import analysis
from helpers import CNV_HYBRID_RS, PLAN_WORK, SITE_FILE, run_counts

PROBE_SITES = [2, 3, 8, 9, 37, 38, 39, 40, 73, 74, 82, 83, 96, 97, 116]

# The E3 table of the plan, written out here independently of analysis.py.
E3_TABLE = {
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
E3_SIZES = {"A": 6, "B_T": 31, "C_T": 34, "B_P": 29, "C_P": 36, "BC": 65, "D43": 43, "D29": 29, "E": 14}


def parse_c6(path):
    """The [C6] block of derive_counts.out: {site: (pos_d6, set of cells)}; ['none'] -> empty set."""
    lines = path.read_text().splitlines()
    start = lines.index("== [C6] probe sites -> cells")
    out = {}
    for line in lines[start + 1:]:
        if line.startswith("=="):
            break
        m = re.fullmatch(r"\s+(\d+) (\d+) (\[.*\])", line)
        assert m, f"unparsed [C6] line: {line!r}"
        cells = ast.literal_eval(m.group(3))
        out[int(m.group(1))] = (int(m.group(2)), set() if cells == ["none"] else set(cells))
    return out


def site_positions():
    pos = []
    for line in SITE_FILE.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        pos.append(int(line.split()[1]))
    return pos


def probe_cells(names, cells):
    """For each probe site i: (set of cells in which probe_<i> votes D6, set of cells in which it votes D7)."""
    out = {}
    for i in PROBE_SITES:
        nm = f"probe_{i}"
        d6_in, d7_in = set(), set()
        for cell, sites in cells.items():
            d6v, d7v = analysis.cell_voters(names["d6"], names["d7"], sites, 1.0)
            if nm in d6v:
                d6_in.add(cell)
            if nm in d7v:
                d7_in.add(cell)
        out[i] = (d6_in, d7_in)
    return out


def probe_check(names, cells, expected):
    """The M2 check: returns (probes checked, sorted list of probe sites whose voting cells differ from `expected`).
    A probe carries D6 bases only, so it must vote D6 in exactly the expected cells and D7 in none."""
    got = probe_cells(names, cells)
    differ = sorted(i for i in PROBE_SITES if got[i] != (expected[i], set()))
    return len(got), differ


def probe_names(example_bins, madeup, tmp_path):
    out = tmp_path / "probe.names.json.gz"
    r = run_counts(example_bins["noise_counts"], madeup["probe.bam"], "probe", out)
    assert r.returncode == 0, r.stderr
    return analysis.load_names(out)


def c6_expected():
    c6 = parse_c6(PLAN_WORK / "derive_counts.out")
    assert sorted(c6) == PROBE_SITES
    return {i: cells for i, (_, cells) in c6.items()}


# ---------------------------------------------------------------- alive

def test_m2_probe_alive(example_bins, madeup, tmp_path):
    names = probe_names(example_bins, madeup, tmp_path)
    c6 = parse_c6(PLAN_WORK / "derive_counts.out")
    # the [C6] positions are the D6 positions of the site file, and the probe file names the same sites
    pos = site_positions()
    assert all(c6[i][0] == pos[i] for i in PROBE_SITES)
    with open(madeup["probe.tsv"], newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [(int(r["site"]), r["name"], int(r["pos_d6"])) for r in rows] == [(i, f"probe_{i}", pos[i]) for i in PROBE_SITES]
    # each probe is counted at its own site only, on the D6 side
    for i in PROBE_SITES:
        nm = f"probe_{i}"
        assert [j for j in range(analysis.N_SITES) if nm in names["d6"][j]] == [i], nm
        assert [j for j in range(analysis.N_SITES) if nm in names["d7"][j]] == [], nm
    expected = c6_expected()
    n, differ = probe_check(names, analysis.CELLS, expected)
    print(f"\nM2 probe: probes checked {n}, differing from [C6] {len(differ)} {differ}; "
          f"site 2 in no cell: {expected[2] == set()}")
    assert n == 15
    assert expected[2] == set()
    assert differ == []


def test_m2_borders():
    src = CNV_HYBRID_RS.read_text()
    consts = {}
    for name in ("REP_END_POSITION", "EXON9_END_POSITION", "INTRON4_BP_POSITION", "INTRON1_BP_POSITION"):
        m = re.findall(rf"^const {name}: usize = (\d+);$", src, flags=re.M)
        assert len(m) == 1, f"{name}: {len(m)} matches"
        consts[name] = int(m[0])
    assert consts == {"REP_END_POSITION": 3, "EXON9_END_POSITION": 9, "INTRON4_BP_POSITION": 40, "INTRON1_BP_POSITION": 74}
    cells = analysis.CELLS
    rep_end, exon9_end = consts["REP_END_POSITION"], consts["EXON9_END_POSITION"]
    intron4, intron1 = consts["INTRON4_BP_POSITION"], consts["INTRON1_BP_POSITION"]
    t_layout = {"A": (rep_end, exon9_end - 1), "B_T": (exon9_end, intron4 - 1),
                "C_T": (intron4, intron1 - 1), "D43": (intron1, analysis.N_SITES - 1)}
    for cell, (lo, hi) in t_layout.items():
        assert cells[cell] == list(range(lo, hi + 1)), cell
    # the whole table against E3 (the P-layout border 38 is asserted here)
    assert analysis.CELL_ORDER == ["A", "B_T", "C_T", "B_P", "C_P", "BC", "D43", "D29", "E"]
    assert list(cells) == analysis.CELL_ORDER
    assert {c: list(s) for c, s in cells.items()} == E3_TABLE
    assert {c: len(s) for c, s in cells.items()} == E3_SIZES
    assert cells["B_P"][-1] == 37 and cells["C_P"][0] == 38
    in_any = set().union(*map(set, cells.values()))
    assert {0, 1, 2}.isdisjoint(in_any) and in_any == set(range(3, analysis.N_SITES))
    print(f"\nM2 borders: constants read {len(consts)} {consts}; T-layout cells checked {len(t_layout)}; "
          f"cells checked against E3 {len(E3_TABLE)}; P-layout border 38")
    assert len(t_layout) == 4 and len(E3_TABLE) == 9


# ---------------------------------------------------------------- mutants

def test_m2_mutants_border_moved(example_bins, madeup, tmp_path):
    names = probe_names(example_bins, madeup, tmp_path)
    expected = c6_expected()
    m_bt = copy.deepcopy(analysis.CELLS)
    m_bt["B_T"] = list(range(9, 41))  # B_T ends at 40 instead of 39
    m_cp = copy.deepcopy(analysis.CELLS)
    m_cp["C_P"] = list(range(39, 74))  # C_P starts at 39 instead of 38
    n_real, d_real = probe_check(names, analysis.CELLS, expected)
    n_bt, d_bt = probe_check(names, m_bt, expected)
    n_cp, d_cp = probe_check(names, m_cp, expected)
    print(f"\nM2 mutants: probes checked {n_bt} and {n_cp}; B_T ends at 40 -> differing probes {d_bt}; "
          f"C_P starts at 39 -> differing probes {d_cp}; real table -> {d_real}")
    assert n_real == n_bt == n_cp == 15
    assert d_real == []
    assert d_bt == [40]  # probe 40 now also votes in B_T
    assert d_cp == [38]  # probe 38 no longer votes in C_P
    got_bt = probe_cells(names, m_bt)[40][0]
    got_cp = probe_cells(names, m_cp)[38][0]
    assert got_bt - expected[40] == {"B_T"} and expected[40] - got_bt == set()
    assert expected[38] - got_cp == {"C_P"} and got_cp - expected[38] == set()
