"""Control M1 (plan section 8): the counting of `noise_counts` against the made-up BAM of `noise_madeup`.

The comparator reads the `noise_counts` output file through `analysis.load_names` and the expectation
files written by `noise_madeup` (CIGAR walk = `walk` rows, hand labels = `hand` rows). Made-up data only.
"""
import csv
import gzip
import json
import re

import pysam
import pytest

import analysis
from helpers import MADEUP_FILES, SITE_FILE, run_counts, run_madeup

N_SITES = 117
N_HAND = 4448  # plan section 8, M1: "4,448 hand-labelled cases"
PROBE_SITES = [2, 3, 8, 9, 37, 38, 39, 40, 73, 74, 82, 83, 96, 97, 116]


# ---------------------------------------------------------------- comparator

def read_expected(path):
    """Return (walk, hand): walk = {"D6": [set]*117, "D7": [set]*117}; hand = {name: (site, in_d6, in_d7)}."""
    walk = {"D6": [set() for _ in range(N_SITES)], "D7": [set() for _ in range(N_SITES)]}
    hand_rows = {}
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["kind", "site", "base", "name"], rows[0]
    for kind, site, base, name in rows[1:]:
        site = int(site)
        assert 0 <= site < N_SITES
        if kind == "walk":
            assert base in ("D6", "D7")
            walk[base][site].add(name)
        elif kind == "hand":
            assert base in ("D6", "D7", "none")
            hand_rows.setdefault(name, []).append((site, base))
        else:
            raise AssertionError(f"unknown kind {kind!r}")
    hand = {}
    for name, entries in hand_rows.items():
        sites = {s for s, _ in entries}
        bases = [b for _, b in entries]
        assert len(sites) == 1, f"{name}: more than one own site"
        assert len(bases) == len(set(bases)), f"{name}: repeated base"
        assert "none" not in bases or bases == ["none"], f"{name}: 'none' together with a base"
        hand[name] = (sites.pop(), "D6" in bases, "D7" in bases)
    return walk, hand


def c1_diff(names, walk):
    """Gene-aware C1: per site, D6 set == walk D6 set and D7 set == walk D7 set.
    Returns (sites compared, differing sites, differing names)."""
    bad_sites, bad_names = [], set()
    for i in range(N_SITES):
        d6 = names["d6"][i] ^ walk["D6"][i]
        d7 = names["d7"][i] ^ walk["D7"][i]
        if d6 or d7:
            bad_sites.append(i)
            bad_names |= d6 | d7
    return N_SITES, bad_sites, bad_names


def c1_direction(names, walk):
    """Direction of a C1 difference: (names in the output but not in the expectation, names in the expectation but not
    in the output), each as a set over all sites and both bases."""
    extra, missing = set(), set()
    for i in range(N_SITES):
        extra |= (names["d6"][i] - walk["D6"][i]) | (names["d7"][i] - walk["D7"][i])
        missing |= (walk["D6"][i] - names["d6"][i]) | (walk["D7"][i] - names["d7"][i])
    return extra, missing


def c1b_diff(names, hand):
    """Gene-aware C1b: own-site membership of every hand-labelled name equals its label.
    Returns (names compared, differing names)."""
    bad = []
    for name, (site, in_d6, in_d7) in hand.items():
        if (name in names["d6"][site], name in names["d7"][site]) != (in_d6, in_d7):
            bad.append(name)
    return len(hand), bad


def gb_diff(names, walk):
    """Gene-blind GB: per site, D6 | D7 and |D6| + |D7| equal the expectation's. Returns (sites, differing)."""
    bad = []
    for i in range(N_SITES):
        same_union = (names["d6"][i] | names["d7"][i]) == (walk["D6"][i] | walk["D7"][i])
        same_sum = len(names["d6"][i]) + len(names["d7"][i]) == len(walk["D6"][i]) + len(walk["D7"][i])
        if not (same_union and same_sum):
            bad.append(i)
    return N_SITES, bad


def swapped(names):
    return {**names, "d6": names["d7"], "d7": names["d6"]}


# ---------------------------------------------------------------- alive: the real program

def test_m1_c1_gene_aware(madeup, madeup_names):
    names = analysis.load_names(madeup_names)
    walk, _ = read_expected(madeup["expected.tsv"])
    n, bad, _ = c1_diff(names, walk)
    print(f"\nM1 C1: sites compared {n}, differing {len(bad)}")
    assert n == N_SITES
    # the expectation is not empty at any site and holds both bases
    assert all(walk["D6"][i] and walk["D7"][i] for i in range(N_SITES))
    assert bad == []


def test_m1_c1b_hand_labels(madeup, madeup_names):
    names = analysis.load_names(madeup_names)
    _, hand = read_expected(madeup["expected.tsv"])
    n, bad = c1b_diff(names, hand)
    print(f"\nM1 C1b: hand-labelled names compared {n}, differing {len(bad)}")
    assert n == N_HAND
    assert bad == []


def test_m1_gb_gene_blind(madeup, madeup_names):
    names = analysis.load_names(madeup_names)
    walk, _ = read_expected(madeup["expected.tsv"])
    n, bad = gb_diff(names, walk)
    print(f"\nM1 GB: sites compared {n}, differing {len(bad)}")
    assert n == N_SITES
    assert bad == []


# ---------------------------------------------------------------- mutants

def test_m1_mutant_dup_counted(madeup, madeup_names):
    names = analysis.load_names(madeup_names)
    walk, _ = read_expected(madeup["expected_mutant_dup_counted.tsv"])
    n, bad, bad_names = c1_diff(names, walk)
    print(f"\nM1 mutant dup_counted: C1 sites compared {n}, differing {len(bad)}, differing names {len(bad_names)}")
    # one dup_d6 name per site and locus, each carrying the D6 base at its own site
    assert len(bad) == N_SITES
    assert len(bad_names) == 2 * N_SITES
    assert all(nm.endswith("dup_d6") for nm in bad_names)
    # direction: every differing name is in the mutant expectation and absent from the real output
    extra, missing = c1_direction(names, walk)
    print(f"M1 mutant dup_counted direction: in output only {len(extra)}, in mutant expectation only {len(missing)}")
    assert extra == set()
    assert missing == bad_names


def test_m1_mutant_room_ge(madeup, madeup_names):
    names = analysis.load_names(madeup_names)
    walk, hand = read_expected(madeup["expected_mutant_room_ge.tsv"])
    n, bad, bad_names = c1_diff(names, walk)
    print(f"\nM1 mutant room_ge: C1 sites compared {n}, differing {len(bad)}, differing names {len(bad_names)}")
    assert len(bad) > 0
    assert all(nm.endswith("tight_d6") or nm.endswith("end_d6") for nm in bad_names)
    # tight_d6 at every site and locus; end_d6 wherever it is counted under the real rule (1 bp alleles)
    end_counted = sum(1 for nm, (_, a, _b) in hand.items() if nm.endswith("end_d6") and a)
    assert len(bad_names) == 2 * N_SITES + end_counted
    assert len(bad) == N_SITES
    # direction: the mutant rule (room >=) drops these reads, so every differing name is in the real output and
    # absent from the mutant expectation (the reverse of the dup_counted mutant, which counts reads the real rule drops)
    extra, missing = c1_direction(names, walk)
    print(f"M1 mutant room_ge direction: in output only {len(extra)}, in mutant expectation only {len(missing)}")
    assert missing == set()
    assert extra == bad_names


def test_m1_mutant_swap(madeup, madeup_names):
    names = swapped(analysis.load_names(madeup_names))
    walk, hand = read_expected(madeup["expected.tsv"])
    n, bad, _ = c1_diff(names, walk)
    nb, bad_b = c1b_diff(names, hand)
    ng, bad_g = gb_diff(names, walk)
    one_sided = sum(1 for (_, a, b) in hand.values() if a != b)
    print(f"\nM1 mutant swap: C1 sites compared {n}, differing {len(bad)}; "
          f"C1b names compared {nb}, differing {len(bad_b)} (one-sided labels {one_sided}); "
          f"GB sites compared {ng}, differing {len(bad_g)} (GB is inert to a swap by design)")
    assert len(bad) == N_SITES
    assert nb == N_HAND
    # one-sided labels: D6 only = 6 label types x 234 + end_d6 at 115 one-base sites x 2 + alt_allele_d6 x 2 = 1636;
    # D7 only = 4 label types x 234 = 936; total 2572
    assert len(bad_b) == one_sided == 2572
    assert bad_g == []


# ---------------------------------------------------------------- program behaviour

def test_m1_strand_cover(madeup):
    """At every site and locus the made-up BAM holds, for each of the four (base, strand) classes, a read that is
    the only read of its name and is counted for exactly one base. Without the lone reverse-strand D6 read a
    counter that leaves its reverse D6 set out of the merge passed every other M1 check (measured on e1d1572:
    `d6_reg1_rev` dropped in `noise_counts.rs`, 12 of 12 tests passed)."""
    _, hand = read_expected(madeup["expected.tsv"])
    strands = {}
    with pysam.AlignmentFile(str(madeup["madeup.bam"]), "rb") as bam:
        for r in bam.fetch(until_eof=True):
            strands.setdefault(r.query_name, []).append("rev" if r.is_reverse else "fwd")
    classes = {}
    lone = 0
    for name, (site, in_d6, in_d7) in hand.items():
        if in_d6 == in_d7 or len(strands.get(name, ())) != 1:
            continue
        m = re.fullmatch(r"s(\d+)_([67])_.+", name)
        assert m and int(m.group(1)) == site, name
        lone += 1
        classes.setdefault((site, m.group(2)), set()).add(("D6" if in_d6 else "D7", strands[name][0]))
    want = {("D6", "fwd"), ("D6", "rev"), ("D7", "fwd"), ("D7", "rev")}
    pairs = [(i, locus) for i in range(N_SITES) for locus in "67"]
    short = {p: sorted(want - classes.get(p, set())) for p in pairs if want - classes.get(p, set())}
    print(f"\nM1 strand cover: site-locus pairs checked {len(pairs)}, lone single-base reads {lone}, "
          f"pairs missing a (base, strand) class {len(short)}")
    assert len(pairs) == 2 * N_SITES == 234
    assert not short, f"{len(short)} site-locus pairs lack a class, e.g. {list(short.items())[:3]}"


def test_m1_no_chr22_contig(example_bins, tmp_path):
    bam = tmp_path / "nochr22.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
        a = pysam.AlignedSegment(fh.header)
        a.query_name = "r0"
        a.reference_id = 0
        a.reference_start = 1000
        a.mapping_quality = 60
        a.cigarstring = "100M"
        a.query_sequence = "A" * 100
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        fh.write(a)
    pysam.index(str(bam))
    out = tmp_path / "out.names.json.gz"
    r = run_counts(example_bins["noise_counts"], bam, "nochr22", out)
    left = sorted(p.name for p in tmp_path.iterdir())
    print(f"\nM1 no-chr22: exit status {r.returncode}, files after run {len(left)} ({left})")
    assert r.returncode != 0
    assert "contig chr22 not in the header" in r.stderr, r.stderr
    assert not out.exists()
    assert left == ["nochr22.bam", "nochr22.bam.bai"]


def test_m1_determinism(example_bins, madeup, madeup_names, tmp_path):
    out2 = tmp_path / "again.names.json.gz"
    r = run_counts(example_bins["noise_counts"], madeup["madeup.bam"], "madeup", out2)
    assert r.returncode == 0, r.stderr
    same_names = madeup_names.read_bytes() == out2.read_bytes()
    dir2 = tmp_path / "madeup2"
    dir2.mkdir()
    run_madeup(example_bins["noise_madeup"], dir2)
    differing = [f for f in MADEUP_FILES if (madeup["dir"] / f).read_bytes() != (dir2 / f).read_bytes()]
    print(f"\nM1 determinism: names files compared 1, differing {0 if same_names else 1}; "
          f"noise_madeup files compared {len(MADEUP_FILES)}, differing {len(differing)}")
    assert same_names
    assert differing == []


def test_m1_stdout_lines(example_bins, madeup, madeup_names, tmp_path):
    names = analysis.load_names(madeup_names)
    out = tmp_path / "x.names.json.gz"
    r = run_counts(example_bins["noise_counts"], madeup["madeup.bam"], "madeup", out)
    assert r.returncode == 0, r.stderr
    # F11 (final review): no D6 / D7 name totals on stdout (on a real sample they amount to an allele fraction)
    assert r.stdout == "noise_counts sample=madeup sites=117\n"
    assert len(names["d6"]) == len(names["d7"]) == 117
    with open(madeup["expected.tsv"], newline="") as fh:
        walk_rows = sum(1 for row in csv.reader(fh, delimiter="\t") if row[0] == "walk")
    assert madeup["stdout"] == f"noise_madeup sites=117 hand_labelled_names={N_HAND} walk_rows={walk_rows} probes=15\n"
    print(f"\nM1 stdout: lines compared 2 (noise_counts prints sample and sites only), walk_rows {walk_rows}")


def test_m1_names_file_format(madeup_names):
    with gzip.open(madeup_names, "rb") as fh:
        raw = fh.read()
    obj = json.loads(raw)
    assert list(obj) == ["contig", "d6", "d7", "format", "n_sites", "sample"]
    assert obj["contig"] == "chr22" and obj["format"] == "zone-noise-names-v1"
    assert obj["n_sites"] == 117 and obj["sample"] == "madeup"
    lists = obj["d6"] + obj["d7"]
    unsorted = [lst for lst in lists if lst != sorted(lst, key=lambda s: s.encode())]
    dups = [lst for lst in lists if len(lst) != len(set(lst))]
    print(f"\nM1 names format: lists checked {len(lists)}, unsorted {len(unsorted)}, with repeats {len(dups)}")
    assert len(lists) == 2 * N_SITES
    assert unsorted == [] and dups == []
    assert raw.startswith(b'{"contig":"chr22","d6":[[')


def test_m1_load_names_rejects(tmp_path, madeup_names):
    with gzip.open(madeup_names, "rb") as fh:
        good = json.loads(fh.read())
    bad_cases = {
        "format": {**good, "format": "zone-noise-names-v0"},
        "n_sites": {**good, "n_sites": 116},
        "d6_len": {**good, "d6": good["d6"][:-1]},
        "d7_len": {**good, "d7": good["d7"] + [[]]},
        "no_sample": {k: v for k, v in good.items() if k != "sample"},
        "no_contig": {k: v for k, v in good.items() if k != "contig"},
        "d6_repeat": {**good, "d6": [good["d6"][0] + good["d6"][0][:1]] + good["d6"][1:]},
        "d7_repeat": {**good, "d7": good["d7"][:-1] + [good["d7"][-1] + good["d7"][-1][:1]]},
    }
    assert good["d6"][0] and good["d7"][-1]  # the repeat cases really repeat a name
    for label, obj in bad_cases.items():
        p = tmp_path / f"{label}.json.gz"
        with gzip.open(p, "wb") as fh:
            fh.write(json.dumps(obj).encode())
        # a KeyError (missing key) is not a ValueError and fails here
        with pytest.raises(ValueError):
            analysis.load_names(p)
    loaded = analysis.load_names(madeup_names)
    assert loaded["sample"] == "madeup" and loaded["contig"] == "chr22"
    assert all(isinstance(s, set) for s in loaded["d6"] + loaded["d7"])
    print(f"\nM1 load_names: bad files rejected {len(bad_cases)} of {len(bad_cases)}")


def test_m1_probe_outputs(madeup):
    """The M2 probe files (used by a later task): one forward 100M MAPQ 60 read per probe site at its D6 position."""
    d6_pos, d6_allele = [], []
    for line in SITE_FILE.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        d6_pos.append(int(f[1]))
        d6_allele.append(f[2].upper().split(",")[0])
    assert len(d6_pos) == N_SITES
    with open(madeup["probe.tsv"], newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["site", "name", "pos_d6"]
    assert rows[1:] == [[str(i), f"probe_{i}", str(d6_pos[i])] for i in PROBE_SITES]
    with pysam.AlignmentFile(str(madeup["probe.bam"]), "rb") as bam:
        reads = list(bam.fetch("chr22"))
    by_name = {r.query_name: r for r in reads}
    assert len(reads) == len(by_name) == len(PROBE_SITES)
    for i in PROBE_SITES:
        r = by_name[f"probe_{i}"]
        assert r.cigarstring == "100M" and r.mapping_quality == 60 and not r.is_reverse and r.flag == 0
        assert r.reference_start == d6_pos[i] - 1
        seq = r.query_sequence
        a = d6_allele[i]
        assert seq[: len(a)] == a and re.fullmatch("N*", seq[len(a):])
    print(f"\nM1 probe files: probes checked {len(reads)}")
