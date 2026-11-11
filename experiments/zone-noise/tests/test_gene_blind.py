"""Tests of `gene_blind.py`, the gene-blind pass S2a (plan sections 3, 4 A1-A3 A8, 6 E1, 12 steps 2-3). Made-up data only.

Every test prints a line starting `GB ` with the number of cases it checked and asserts that number.
"""
import ast
import collections
import csv
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest

import analysis
import gene_blind
import madeup_cohort as mc
from helpers import CRATE_DIR, SITE_FILE, ZN_DIR

BED = CRATE_DIR / "data" / "CYP2D6_region_38.bed"
GENE_BLIND = ZN_DIR / "gene_blind.py"
N_SITES = 117
C11 = ("chr22", 42127600, 42130500)  # the [C11] window of pw/derive_counts.py (pysam fetch coordinates)


# ---------------------------------------------------------------- independent expectation: a CIGAR walk

def cigar_walk(bam_path, count_dups=False, count_dels=False, contig="chr22"):
    """For each site: names of records whose CIGAR places an aligned base (M, =, X) on the D6 or D7 position.
    Records that are secondary, supplementary or unmapped are dropped; duplicates unless `count_dups`;
    a deletion over the position counts only if `count_dels`. Pileup is not used."""
    sites = mc.site_table(SITE_FILE)
    at = collections.defaultdict(list)  # 0-based position -> site indices
    for i, (_c, p6, _a6, p7, _a7) in enumerate(sites):
        at[p6 - 1].append(i)
        at[p7 - 1].append(i)
    out = [set() for _ in sites]
    with pysam.AlignmentFile(str(bam_path)) as fh:
        for r in fh.fetch(contig):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            if r.is_duplicate and not count_dups:
                continue
            pos = r.reference_start
            for op, n in r.cigartuples:
                if op in (0, 7, 8) or (op == 2 and count_dels):
                    for p in range(pos, pos + n):
                        for i in at.get(p, ()):
                            out[i].add(r.query_name)
                if op in (0, 2, 3, 7, 8):
                    pos += n
    return out


def sites_differing(got, exp):
    assert len(got) == len(exp) == N_SITES
    return sum(1 for a, b in zip(got, exp) if a != b)


def test_site_names_equal_cigar_walk(madeup, monkeypatch):
    bam = madeup["madeup.bam"]
    exp = cigar_walk(bam)
    got = gene_blind.site_names(str(bam), str(SITE_FILE))
    n_names = sum(len(s) for s in got)
    diff = sites_differing(got, exp)
    # mutant 1: duplicates counted
    exp_dup = cigar_walk(bam, count_dups=True)
    monkeypatch.setattr(gene_blind, "_record_counted", lambda r: not (r.is_secondary or r.is_supplementary or r.is_unmapped))
    got_dup = gene_blind.site_names(str(bam), str(SITE_FILE))
    monkeypatch.undo()
    # mutant 2: deletions over the site counted
    exp_del = cigar_walk(bam, count_dels=True)
    monkeypatch.setattr(gene_blind, "_column_counted", lambda pr: not pr.is_refskip)
    got_del = gene_blind.site_names(str(bam), str(SITE_FILE))
    monkeypatch.undo()
    d_dup, d_del = sites_differing(got_dup, exp), sites_differing(got_del, exp)
    print(f"GB site_names: {N_SITES} sites compared with the CIGAR walk ({n_names} site-name pairs), {diff} differ; "
          f"mutant 'duplicates counted': {d_dup} differ; mutant 'deletions counted': {d_del} differ")
    assert len(got) == N_SITES and n_names > 0
    assert diff == 0
    # each mutant is caught by the same comparison, and differs exactly where the walk says it should
    assert d_dup == sites_differing(exp_dup, exp) > 0
    assert sites_differing(got_dup, exp_dup) == 0
    assert d_del == sites_differing(exp_del, exp) > 0
    assert sites_differing(got_del, exp_del) == 0


def test_cell_counts_bound_the_voters(madeup, madeup_names):
    """R3 clause "no ratio above 1.00" on made-up data: voters n of analysis.count_cell <= n_gb of cell_counts."""
    names = analysis.load_names(madeup_names)
    sets = gene_blind.site_names(str(madeup["madeup.bam"]), str(SITE_FILE))
    cases = above = below = 0
    for q in (1.0, 0.5):
        gb = gene_blind.cell_counts(sets, q)
        assert list(gb) == analysis.CELL_ORDER
        for cell in analysis.CELL_ORDER:
            _k, n = analysis.count_cell(names["d6"], names["d7"], analysis.CELLS[cell], q)
            cases += 1
            above += n > gb[cell]
            below += n < gb[cell]
    print(f"GB cell_counts vs voters: {cases} (cell, q) cases, n > n_gb in {above}, n < n_gb in {below}")
    assert cases == 18
    assert above == 0
    assert below > 0


def test_cell_counts_union_and_thinning():
    """cell_counts = distinct names in the union over the cell's sites, kept by analysis.keep(name, q)."""
    rng = np.random.default_rng(20261121)
    pool = [rng.bytes(8).hex() for _ in range(400)]
    sets = [set(pool[(7 * i) % 400:(7 * i) % 400 + 30]) for i in range(N_SITES)]
    cases = 0
    for q in (1.0, 0.6):
        got = gene_blind.cell_counts(sets, q)
        for cell, idx in analysis.CELLS.items():
            u = set().union(*[sets[i] for i in idx])
            assert got[cell] == sum(1 for nm in u if analysis.keep(nm, q))
            cases += 1
    print(f"GB cell_counts by hand: {cases} (cell, q) cases agree")
    assert cases == 18


# ---------------------------------------------------------------- control depth

def test_control_depth(tmp_path, monkeypatch):
    # 26 windows at 40, 12 at 35, 12 at 80: median 40, mean 48.4
    wd = [40] * 26 + [35] * 12 + [80] * 12
    wd = [wd[(17 * i) % 50] for i in range(50)]
    assert sorted(wd) == sorted([40] * 26 + [35] * 12 + [80] * 12)
    s = mc.write_sample(tmp_path, "CD1", site_file=SITE_FILE, bed=BED, seed=20261122, window_depths=wd, site_depth=1,
                        control_qcfail=5, control_extra_flags=(0x400, 0x100, 0x800))
    d = gene_blind.control_depth(s["bam"], str(BED))
    # mutants of the samtools flags: QC-fail dropped gives 35; duplicates counted, supplementary counted give 41
    monkeypatch.setattr(gene_blind, "BEDCOV_FLAGS", ["-G", "0x800"])
    d_noqc = gene_blind.control_depth(s["bam"], str(BED))
    monkeypatch.setattr(gene_blind, "BEDCOV_FLAGS", ["-g", "0x600", "-G", "0x800"])
    d_dup = gene_blind.control_depth(s["bam"], str(BED))
    monkeypatch.setattr(gene_blind, "BEDCOV_FLAGS", ["-g", "0x200"])
    d_sup = gene_blind.control_depth(s["bam"], str(BED))
    monkeypatch.undo()
    # no-chr header: same depth
    s2 = mc.write_sample(tmp_path, "CD2", site_file=SITE_FILE, bed=BED, seed=20261123, depth=33, site_depth=1, chr_prefix=False)
    d2 = gene_blind.control_depth(s2["bam"], str(BED))
    # a missing norm contig raises
    s3 = mc.write_sample(tmp_path, "CD3", site_file=SITE_FILE, bed=BED, seed=20261124, depth=2, site_depth=1, drop_contigs=("chr7",))
    with pytest.raises(ValueError, match="chr7"):
        gene_blind.control_depth(s3["bam"], str(BED))
    print(f"GB control_depth: 3 made-up BAMs x 50 norm windows; D_s {d} (built 40, mean of windows {np.mean(wd)}), "
          f"no-chr header {d2} (built 33); mutant 'QC-fail dropped' {d_noqc}; mutant 'duplicates counted' {d_dup}; mutant 'supplementary counted' {d_sup}; missing chr7 raises")
    assert abs(d - 40) <= 0.01 * 40
    assert abs(d2 - 33) <= 0.01 * 33
    assert d_noqc == 35.0 and abs(d_noqc - 40) > 0.01 * 40
    assert d_dup == 41.0 and abs(d_dup - 40) > 0.01 * 40
    assert d_sup == 41.0 and abs(d_sup - 40) > 0.01 * 40
    assert gene_blind.thinning_q(45.0) == 30.0 / 45.0 and gene_blind.thinning_q(25.0) == 1.0 and gene_blind.thinning_q(30.0) == 1.0


def test_contig_from_header(tmp_path):
    """site_names and control_depth find `22` when the header has no `chr22`; a header with neither raises."""
    s = mc.write_sample(tmp_path, "NC1", site_file=SITE_FILE, bed=BED, seed=20261125, depth=2, site_depth=2, chr_prefix=False)
    sets = gene_blind.site_names(s["bam"], str(SITE_FILE))
    n_sites_hit = sum(1 for x in sets if x)
    n_diff = sites_differing(sets, cigar_walk(s["bam"], contig="22"))
    bad = str(tmp_path / "bad.bam")
    with pysam.AlignmentFile(bad, "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrZ", "LN": 1000}]}) as fh:
        pass
    pysam.index(bad)
    with pytest.raises(ValueError, match="chr22"):
        gene_blind.site_names(bad, str(SITE_FILE))
    with pytest.raises(ValueError):
        gene_blind.control_depth(bad, str(BED))
    with pytest.raises(ValueError, match="chr22"):
        gene_blind.window_names(bad, *C11)
    print(f"GB contig from header: no-chr BAM {n_sites_hit} of {N_SITES} sites with names, {n_diff} differ from the CIGAR walk on `22`; "
          f"header without the contig raises (3 functions)")
    assert n_sites_hit == N_SITES
    assert n_diff == 0


def test_read_groups_dup_fraction_window_names(tmp_path):
    extra = [{"name": f"dup{j}", "pos0": 42126000 + 10 * j, "cigar": "100M", "flag": 0x400} for j in range(5)]
    extra += [{"name": "sec0", "pos0": 42126000, "cigar": "100M", "flag": 0x100},
              {"name": "sup0", "pos0": 42126000, "cigar": "100M", "flag": 0x800},
              {"name": "unm0", "pos0": 42126000, "cigar": "100M", "flag": 0x4},
              {"name": "dupsec", "pos0": 42126000, "cigar": "100M", "flag": 0x500},
              {"name": "far0", "pos0": 42150000, "cigar": "100M", "flag": 0x400}]
    s = mc.write_sample(tmp_path, "RG1", site_file=SITE_FILE, bed=BED, seed=20261126, depth=2, site_depth=3, sm="OTHER", extra_records=extra)
    sm = gene_blind.read_group_samples(s["bam"])
    frac = gene_blind.duplicate_fraction(s["bam"], "chr22", 42123000, 42146000)
    n_site_reads = N_SITES * 2 * 3  # every site read lies inside 42123000-42146000
    wn = gene_blind.window_names(s["bam"], *C11)
    with pysam.AlignmentFile(s["bam"]) as fh:
        exp_wn = {r.query_name for r in fh.fetch(*C11)}
    print(f"GB read groups / dup fraction / window names: SM {sorted(sm)}; dup fraction {frac} over {n_site_reads + 5} records "
          f"(5 duplicates); [C11] window names {len(wn)}")
    assert sm == {"OTHER"}
    assert frac == 5 / (n_site_reads + 5)
    assert wn == exp_wn and len(wn) > 0


def test_read_groups_without_sm_mismatch(tmp_path):
    """A2 (i) "`@RG SM` = sample ID for all": an `@RG` line without SM, and a BAM with no `@RG` line, are mismatches."""
    s_none = mc.write_sample(tmp_path, "RN1", site_file=SITE_FILE, bed=BED, seed=20261140, depth=1, site_depth=1, read_groups=[])
    s_nosm = mc.write_sample(tmp_path, "RN2", site_file=SITE_FILE, bed=BED, seed=20261141, depth=1, site_depth=1,
                             read_groups=[{"ID": "rg1", "SM": "RN2"}, {"ID": "rg2", "PL": "ILLUMINA"}])
    s_ok = mc.write_sample(tmp_path, "RN3", site_file=SITE_FILE, bed=BED, seed=20261142, depth=1, site_depth=1)
    sm = {"RN1": gene_blind.read_group_samples(s_none["bam"]), "RN2": gene_blind.read_group_samples(s_nosm["bam"]),
          "RN3": gene_blind.read_group_samples(s_ok["bam"])}
    sm_in, site, win, nat = _a2_inputs()
    r = gene_blind.a2_check(sm, {k: v for k, v in zip(sm, site.values())}, {k: v for k, v in zip(sm, win.values())},
                            {k: v for k, v in zip(sm, nat.values())})
    print(f"GB read groups without SM: {len(sm)} BAMs; SM sets {sm}; A2 mismatching {r['sm']['mismatching']}; stop {r['stop']}")
    assert len(sm) == 3
    assert sm["RN1"] == set() and sm["RN3"] == {"RN3"}
    assert "RN2" in sm["RN2"] and len(sm["RN2"]) == 2
    assert r["sm"]["mismatching"] == ["RN1", "RN2"]
    assert r["stop"] == ["@RG SM differs from the sample ID in 2 of 3 BAMs"]
    json.dumps(r, sort_keys=True)  # the result stays writable to s2a_checks.json


def test_duplicate_fraction_no_record_is_none(tmp_path):
    """A report-only quantity never aborts the run: no primary record in the window gives None; A8 skips it with a count."""
    s = mc.write_sample(tmp_path, "DF1", site_file=SITE_FILE, bed=BED, seed=20261143, depth=1, site_depth=1,
                        extra_records=[{"name": "sec1", "pos0": 1500, "cigar": "100M", "flag": 0x100}])
    empty = gene_blind.duplicate_fraction(s["bam"], "chr22", 1000, 2000)
    half = {"r1": "REF", "r2": "REF", "r3": "REF", "t1": "TEST", "t2": "TEST", "t3": "TEST"}
    dup = {"r1": None, "r2": 0.1, "r3": 0.2, "t1": None, "t2": None, "t3": None}
    res = gene_blind.a8_report(half, {s_: 30.0 + j for j, s_ in enumerate(half)}, dup, {s_: {c: 100 for c in analysis.CELL_ORDER} for s_ in half})
    q = res["quantities"]["dup_fraction"]
    lines = gene_blind.a8_lines(res)
    dup_line = [ln for ln in lines if "dup_fraction" in ln]
    print(f"GB dup fraction without a record: value {empty}; A8 over 6 samples, skipped {q['skipped']}; {dup_line}")
    assert empty is None
    assert q["skipped"] == 4 and q["median_ref"] == 0.15000000000000002 and q["median_test"] is None and q["within_2se"] is None
    assert res["quantities"]["D_s"]["skipped"] == 0
    assert "stop" not in res
    assert len(dup_line) == 1 and "4 sample(s) without a value skipped" in dup_line[0]


# ---------------------------------------------------------------- caller JSON

def test_total_cn_raw(tmp_path, monkeypatch):
    p = tmp_path / "a.json"
    mc.write_json(p, "S1", 4.12)
    text = p.read_text()
    assert "d67_snp_raw" in text and "Kmer_validation" in text and "other_sample" in text
    got = gene_blind.total_cn_raw(str(p), "S1")
    parsed = gene_blind.read_caller_json(str(p), "S1")
    other_keys = [k for k in parsed if k != "S1"] + [k for k in parsed.get("S1", {}) if k != "Total_CN_raw"]
    # mutant: a hook that keeps every key -> the same check sees the other keys
    monkeypatch.setattr(gene_blind, "_only_keys_hook", lambda keys: dict)
    parsed_mut = gene_blind.read_caller_json(str(p), "S1")
    monkeypatch.undo()
    other_mut = [k for k in parsed_mut if k != "S1"] + [k for k in parsed_mut.get("S1", {}) if k != "Total_CN_raw"]
    mc.write_json(tmp_path / "b.json", "S1", mc.MISSING)
    mc.write_json(tmp_path / "c.json", "S1", None)
    nones = [gene_blind.total_cn_raw(str(tmp_path / "b.json"), "S1"), gene_blind.total_cn_raw(str(tmp_path / "c.json"), "S1"),
             gene_blind.total_cn_raw(str(p), "S9")]
    n_cases = 1 + len(nones)  # the value, three None cases (non-numbers: test_total_cn_raw_not_a_finite_number)
    print(f"GB total_cn_raw: {n_cases} cases on 3 JSONs; value {got}; None for missing key / null / missing sample: {nones}; "
          f"parsed object {parsed}, other keys held: {len(other_keys)}; mutant hook holds {len(other_mut)} other keys")
    assert n_cases == 4
    assert got == 4.12
    assert nones == [None, None, None]
    assert parsed == {"S1": {"Total_CN_raw": 4.12}} and other_keys == []
    assert "d67_snp_raw" in other_mut and "other_sample" in other_mut


def test_total_cn_raw_not_a_finite_number(tmp_path):
    """A non-finite (NaN, Infinity, an overflowing literal) or non-numeric Total_CN_raw gives None, so A1 sets the sample
    aside instead of the run crashing after all the work."""
    cases = {"nan": float("nan"), "inf": float("inf"), "-inf": float("-inf"), "string": "4.1", "bool": True}
    paths = {}
    for k, v in cases.items():
        paths[k] = tmp_path / f"{k.replace('-', 'm')}.json"
        mc.write_json(paths[k], "S1", v)
    paths["1e400"] = tmp_path / "big.json"
    paths["1e400"].write_text('{"S1": {"Total_CN_raw": 1e400, "d67_snp_raw": [0.5]}}\n')
    assert "NaN" in paths["nan"].read_text() and "-Infinity" in paths["-inf"].read_text()
    got = {k: gene_blind.total_cn_raw(str(p), "S1") for k, p in paths.items()}
    a1 = gene_blind.a1_check({k: v for k, v in got.items()}, {f"q{j:02d}": 3.0 for j in range(15)})
    print(f"GB total_cn_raw not a finite number: {len(got)} JSONs; values {got}; A1 set aside {a1['plain']['n_set_aside']} of {a1['plain']['checked']}")
    assert len(got) == 6
    assert all(v is None for v in got.values())
    assert a1["plain"]["n_set_aside"] == 6 and a1["plain"]["passing"] == []


# ---------------------------------------------------------------- A1

def test_a1_edges():
    plain = {"p_hi_in": 4.6, "p_hi_out": 4.61, "p_lo_in": 3.4, "p_lo_out": 3.39, "p_none": None, "p_mid": 4.0}
    pos = {f"q{j:02d}": 3.0 for j in range(15)}
    pos.update({"q_hi_in": 3.6, "q_hi_out": 3.61, "q_lo_in": 2.4, "q_lo_out": 2.39, "q_none": None})
    r = gene_blind.a1_check(plain, pos)
    pp, qp = r["plain"]["passing"], r["positives"]["passing"]
    print(f"GB A1 edges: {len(plain)} plain, {len(pos)} positives checked; plain set aside {r['plain']['set_aside']}; "
          f"positives set aside {r['positives']['set_aside']}")
    assert r["plain"]["checked"] == 6 and r["positives"]["checked"] == 20
    assert sorted(pp) == ["p_hi_in", "p_lo_in", "p_mid"]
    assert r["plain"]["set_aside"] == ["p_hi_out", "p_lo_out", "p_none"]
    assert sorted(qp) == sorted([f"q{j:02d}" for j in range(15)] + ["q_hi_in", "q_lo_in"])
    assert r["positives"]["set_aside"] == ["q_hi_out", "q_lo_out", "q_none"]
    assert r["stop"] == []


@pytest.mark.parametrize("n_out,verdict,stops", [(5, "go", False), (6, "report and go", False), (10, "report and go", False), (11, "stop", True)])
def test_a1_plain_counts(n_out, verdict, stops):
    plain = {f"s{j:03d}": (5.0 if j < n_out else 4.1) for j in range(40)}
    pos = {f"q{j:02d}": 3.1 for j in range(17)}
    r = gene_blind.a1_check(plain, pos)
    print(f"GB A1 plain: 40 plain checked, {r['plain']['n_set_aside']} set aside -> {r['plain']['verdict']}")
    assert r["plain"]["checked"] == 40 and r["plain"]["n_set_aside"] == n_out
    assert r["plain"]["verdict"] == verdict
    assert bool(r["stop"]) == stops
    if stops:
        assert r["stop"] == ["the label does not mean N = 4 (11 of 40 plain samples set aside, more than 10)"]


@pytest.mark.parametrize("n_pass,stops", [(14, True), (15, False)])
def test_a1_positive_counts(n_pass, stops):
    plain = {f"s{j:03d}": 4.0 for j in range(10)}
    pos = {f"q{j:02d}": (3.0 if j < n_pass else 4.0) for j in range(17)}
    r = gene_blind.a1_check(plain, pos)
    print(f"GB A1 positives: 17 checked, {len(r['positives']['passing'])} pass -> stop {bool(r['stop'])}")
    assert r["positives"]["checked"] == 17 and len(r["positives"]["passing"]) == n_pass
    assert bool(r["stop"]) == stops
    if stops:
        assert r["stop"] == ["R2 cannot run; S3 must not start; back to the owner (14 of 17 positives pass, fewer than 15)"]


# ---------------------------------------------------------------- A2

def _a2_inputs(d_by_cell=None):
    samples = ["s1", "s2", "s3"]
    sm = {s: {s} for s in samples}
    site = {s: {f"{s}-site-{j}" for j in range(50)} for s in samples}
    win = {s: {f"{s}-win-{j}" for j in range(20)} for s in samples}
    d_by_cell = d_by_cell or {}
    nat = {}
    for k, s in enumerate(samples):
        nat[s] = {c: 100 + (k - 1) * d_by_cell.get(c, 17) for c in analysis.CELL_ORDER}
    return sm, site, win, nat


def test_a2_pass_and_edges():
    cases = 0
    for d in (10, 17, 25):
        r = gene_blind.a2_check(*_a2_inputs({c: d for c in analysis.CELL_ORDER}))
        assert r["stop"] == [], (d, r["stop"])
        assert all(r["cv"][c]["cv"] == d / 100 for c in analysis.CELL_ORDER)
        cases += 1
    print(f"GB A2 pass: {cases} cohorts (CV 0.10, 0.17, 0.25 in all 9 cells) pass, 3 samples each")
    assert cases == 3


def test_a2_stops():
    out = {}
    sm, site, win, nat = _a2_inputs()
    sm["s2"] = {"WRONG"}
    out["sm"] = gene_blind.a2_check(sm, site, win, nat)
    sm, site, win, nat = _a2_inputs()
    sm["s3"] = {"s3", "s3b"}
    out["sm2"] = gene_blind.a2_check(sm, site, win, nat)
    sm, site, win, nat = _a2_inputs()
    site["s3"].add("s1-site-7")
    out["site"] = gene_blind.a2_check(sm, site, win, nat)
    sm, site, win, nat = _a2_inputs()
    win["s2"].add("s1-win-3")
    out["win"] = gene_blind.a2_check(sm, site, win, nat)
    out["cv09"] = gene_blind.a2_check(*_a2_inputs({"D29": 9}))
    out["cv26"] = gene_blind.a2_check(*_a2_inputs({"B_T": 26}))
    print(f"GB A2 stops: {len(out)} cohorts; " + "; ".join(f"{k}: {v['stop']}" for k, v in out.items()))
    assert len(out) == 6 and all(len(v["stop"]) == 1 for v in out.values())
    assert out["sm"]["sm"]["mismatching"] == ["s2"] and out["sm"]["stop"] == ["@RG SM differs from the sample ID in 1 of 3 BAMs"]
    assert out["sm2"]["sm"]["mismatching"] == ["s3"] and len(out["sm2"]["stop"]) == 1
    assert out["site"]["names_sites"]["shared_names"] == 1 and out["site"]["names_window"]["shared_names"] == 0
    assert out["site"]["names_sites"]["sample_pairs"] == [["s1", "s3"]]
    assert out["site"]["stop"] == ["1 read name(s) seen at the 234 site windows occur in more than one sample"]
    assert out["win"]["names_window"]["shared_names"] == 1 and out["win"]["names_sites"]["shared_names"] == 0
    assert out["win"]["stop"] == ["1 read name(s) in the read-name window occur in more than one sample"]
    assert out["cv09"]["stop"] == ["native n_gb CV across 3 plain samples outside [0.10, 0.25] in cell(s) D29"]
    assert out["cv26"]["stop"] == ["native n_gb CV across 3 plain samples outside [0.10, 0.25] in cell(s) B_T"]
    assert out["cv09"]["cv"]["D29"]["cv"] == 0.09 and out["cv26"]["cv"]["B_T"]["cv"] == 0.26


def test_a2_empty_name_sets_stop():
    """A2 (ii) cannot pass on nothing: a sample with no name in the read-name window (for example a wrong --name-window),
    or with no name at the 234 site windows, is a stop that names how many such samples there are."""
    out = {}
    sm, site, win, nat = _a2_inputs()
    win["s2"] = set()
    out["win1"] = gene_blind.a2_check(sm, site, win, nat)
    sm, site, win, nat = _a2_inputs()
    win = {s: set() for s in win}
    out["win_all"] = gene_blind.a2_check(sm, site, win, nat)
    sm, site, win, nat = _a2_inputs()
    site["s3"] = set()
    out["site1"] = gene_blind.a2_check(sm, site, win, nat)
    lines = gene_blind.a2_lines(out["win_all"])
    print(f"GB A2 empty name sets: {len(out)} cohorts of 3; " + "; ".join(f"{k}: {v['stop']}" for k, v in out.items()) + f"; {lines[2]}")
    assert len(out) == 3
    assert out["win1"]["stop"] == ["1 sample(s) with no read name in the read-name window"]
    assert out["win1"]["names_window"]["samples_without_names"] == 1 and out["win1"]["names_sites"]["samples_without_names"] == 0
    assert out["win_all"]["stop"] == ["3 sample(s) with no read name in the read-name window"]
    assert out["site1"]["stop"] == ["1 sample(s) with no read name at the 234 site windows"]
    assert out["site1"]["names_sites"]["samples_without_names"] == 1
    assert "without names 3" in lines[2]


# ---------------------------------------------------------------- A3

def _wrong_keep(name, q):
    return (analysis.fnv1a64(name.encode()) >> 32) / 2**31 < q


def test_a3():
    rng = np.random.default_rng(20261127)
    names = {f"S-{rng.bytes(8).hex()}" for _ in range(3000)}
    assert len(names) == 3000
    rows = []
    for q in (30 / 33.13, 30 / 41.04, 30 / 64.16):
        ok = gene_blind.a3_check(len(names), gene_blind.a3_kept(names, q), q)
        bad = gene_blind.a3_check(len(names), gene_blind.a3_kept(names, q, keep=_wrong_keep), q)
        rows.append((q, ok, bad))
    one_ok = gene_blind.a3_check(3000, gene_blind.a3_kept(names, 1.0), 1.0)
    one_bad = gene_blind.a3_check(3000, 2999, 1.0)
    coh = gene_blind.a3_cohort({"a": (3000, rows[0][1]["kept"], rows[0][0]), "b": (3000, rows[0][2]["kept"], rows[0][0])})
    print("GB A3: 3000 made-up names, 3 q values + q = 1; " + "; ".join(
        f"q {q:.4f}: kept {ok['kept']} dev {ok['deviation']:.4f} <= bound {ok['bound']:.4f}; wrong keep kept {bad['kept']} dev {bad['deviation']:.4f}"
        for q, ok, bad in rows) + f"; q=1 kept {one_ok['kept']} bound {one_ok['bound']}; cohort of 2 failing {coh['failing']}")
    for q, ok, bad in rows:
        assert ok["pass"] and ok["deviation"] <= ok["bound"]
        assert not bad["pass"] and bad["deviation"] > bad["bound"]
        assert bad["kept"] < ok["kept"]
    assert one_ok["pass"] and one_ok["kept"] == 3000 and one_ok["bound"] == 0.0
    assert not one_bad["pass"] and one_bad["bound"] == 0.0 and one_bad["deviation"] > 0
    assert coh["checked"] == 2 and coh["failing"] == ["b"]
    assert coh["stop"] == ["kept/N outside q_s +- 4*sqrt(q_s(1-q_s)/N) in 1 of 2 samples"]
    with pytest.raises(ValueError):
        gene_blind.a3_check(0, 0, 0.5)


# ---------------------------------------------------------------- A8

def test_a8_reports_and_never_stops():
    half = {"r1": "REF", "r2": "REF", "r3": "REF", "t1": "TEST", "t2": "TEST", "t3": "TEST"}
    small = gene_blind.a8_report(half, {"r1": 1.0, "r2": 2.0, "r3": 3.0, "t1": 2.0, "t2": 3.0, "t3": 4.0},
                                 {s: 0.1 for s in half}, {s: {c: 100 for c in analysis.CELL_ORDER} for s in half})
    gross = gene_blind.a8_report(half, {"r1": 40.0, "r2": 41.0, "r3": 42.0, "t1": 80.0, "t2": 90.0, "t3": 85.0},
                                 {"r1": 0.1, "r2": 0.11, "r3": 0.12, "t1": 0.5, "t2": 0.6, "t3": 0.55},
                                 {s: {c: (100 + j if s[0] == "r" else 900 + j) for c in analysis.CELL_ORDER} for j, s in enumerate(half)})
    lines = gene_blind.a8_lines(gross)
    for ln in lines:
        print(ln)
    d = small["quantities"]["D_s"]
    se = 1.2533 * 1.0 / math.sqrt(3)
    print(f"GB A8: 2 cohorts of 3 REF + 3 TEST; small: D_s diff {d['diff']} within 2 SE {d['within_2se']}; gross: "
          f"{sum(1 for q in gross['quantities'].values() if q['within_2se'] is False)} of {len(gross['quantities'])} quantities outside; {len(lines)} lines")
    assert d["median_ref"] == 2.0 and d["median_test"] == 3.0 and d["diff"] == 1.0
    assert abs(d["se_ref"] - se) < 1e-12 and abs(d["se_diff"] - math.sqrt(2) * se) < 1e-12 and d["within_2se"] is True
    assert "stop" not in gross and "stop" not in small
    assert len(gross["quantities"]) == 2 + 9
    assert all(q["within_2se"] is False for q in gross["quantities"].values())
    assert lines and all(ln.startswith("S2a A8 (report only): ") for ln in lines)


# ---------------------------------------------------------------- S2a end to end

PLAIN = [  # sample, half, control depth, site depth, Total_CN_raw
    ("P01", "REF", 45, 8, 4.1), ("P02", "REF", 25, 10, 3.9), ("P03", "REF", 40, 12, 4.3),
    ("P04", "TEST", 35, 9, 4.0), ("P05", "TEST", 28, 11, 3.8), ("P06", "TEST", 50, 13, 4.2),
    ("P07", "TEST", 38, 10, 5.0),  # set aside by A1
]
POSITIVES = [(f"Q{j:02d}", 31 + j, 7 + (j % 4), 3.0 + 0.04 * (j % 5)) for j in range(15)]
GAP0 = 42128100  # a 100-bp span inside the [C11] window that covers no site position (checked in the fixture)


@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("cohort")
    sites = mc.site_table(SITE_FILE)
    assert not any(GAP0 < p <= GAP0 + 100 for s in sites for p in (s[1], s[3]))
    info = {}
    seed = 20261130
    for k, (s, _h, dep, sd, cn) in enumerate(PLAIN):
        extra = [{"name": f"{s}-gap", "pos0": GAP0, "cigar": "100M"},
                 {"name": f"{s}-dup0", "pos0": 42126000, "cigar": "100M", "flag": 0x400},
                 {"name": f"{s}-dup1", "pos0": 42136000, "cigar": "100M", "flag": 0x400}]
        info[s] = mc.write_sample(d, s, site_file=SITE_FILE, bed=BED, seed=seed + k, depth=dep, site_depth=sd,
                                  total_cn_raw=cn, extra_records=extra)
    for k, (s, dep, sd, cn) in enumerate(POSITIVES):
        info[s] = mc.write_sample(d, s, site_file=SITE_FILE, bed=BED, seed=seed + 100 + k, depth=dep, site_depth=sd, total_cn_raw=cn)
    # variants: SM mismatch (P02), a P01 site name in P04 (site 0, outside [C11]), the P01 gap name in P05 (window only)
    v = d / "variants"
    v.mkdir()
    p01_site = sorted(info["P01"]["names"]["sites"])[0]
    var = {
        "sm": ("P02", mc.write_sample(v, "P02", site_file=SITE_FILE, bed=BED, seed=seed + 1, depth=25, site_depth=10,
                                      total_cn_raw=3.9, sm="NOT_P02")),
        "site": ("P04", mc.write_sample(v, "P04", site_file=SITE_FILE, bed=BED, seed=seed + 3, depth=35, site_depth=9, total_cn_raw=4.0,
                                        extra_records=[{"name": p01_site, "pos0": sites[0][1] - 50, "cigar": "100M"}])),
        "win": ("P05", mc.write_sample(v, "P05", site_file=SITE_FILE, bed=BED, seed=seed + 4, depth=28, site_depth=11, total_cn_raw=3.8,
                                       extra_records=[{"name": "P01-gap", "pos0": GAP0, "cigar": "100M"}])),
    }

    def write_inputs(dirpath, override=None):
        dirpath.mkdir(exist_ok=True)
        bams = {s: (x["bam"], x["json"]) for s, x in info.items()}
        if override:
            s, x = override
            bams[s] = (x["bam"], x["json"])
        with open(dirpath / "cohort.tsv", "w", newline="\n") as fh:
            fh.write("sample\tbam\tjson\textra\n")
            for s in sorted(bams):
                fh.write(f"{s}\t{bams[s][0]}\t{bams[s][1]}\tignored\n")
        with open(dirpath / "split.tsv", "w", newline="\n") as fh:
            fh.write("sample\thalf\n" + "".join(f"{s}\t{h}\n" for s, h, *_ in PLAIN))
        with open(dirpath / "positives.tsv", "w", newline="\n") as fh:
            fh.write("sample\n" + "".join(f"{s}\n" for s, *_ in POSITIVES))
        return dirpath

    base = write_inputs(d / "in")
    variants = {k: write_inputs(d / f"in_{k}", ov) for k, ov in var.items()}
    return {"dir": d, "in": base, "variants": variants, "info": info}


def run_s2a(inputs, out_dir, jobs=None, extra=()):
    cmd = [sys.executable, str(GENE_BLIND), "s2a", "--cohort", str(inputs / "cohort.tsv"), "--split", str(inputs / "split.tsv"),
           "--positives", str(inputs / "positives.tsv"), "--site-file", str(SITE_FILE), "--bed", str(BED), "--out-dir", str(out_dir)]
    if jobs is not None:
        cmd += ["--jobs", str(jobs)]
    return subprocess.run(cmd + list(extra), capture_output=True, text=True)


OUT_FILES = ("thin.json", "gb_s2a.tsv", "in_use.tsv", "s2a_checks.json", "s2a_report.txt")


def test_s2a_end_to_end(cohort):
    d = cohort["dir"]
    r1 = run_s2a(cohort["in"], d / "out1", jobs=3)
    r2 = run_s2a(cohort["in"], d / "out2", jobs=3)
    r3 = run_s2a(cohort["in"], d / "out3", jobs=1)
    for r in (r1, r2, r3):
        assert r.returncode == 0, r.stderr + r.stdout
    print(r1.stdout, end="")
    files = {name: [(d / o / name).read_bytes() for o in ("out1", "out2", "out3")] for name in OUT_FILES}
    identical = sum(1 for v in files.values() if v[0] == v[1] == v[2])
    thin = json.loads(files["thin.json"][0])
    rows = list(csv.DictReader(open(d / "out1" / "gb_s2a.tsv", newline=""), delimiter="\t"))
    use = {r["sample"]: r for r in csv.DictReader(open(d / "out1" / "in_use.tsv", newline=""), delimiter="\t")}
    built = {s: dep for s, _h, dep, *_ in PLAIN} | {s: dep for s, dep, *_ in POSITIVES}
    n_samples = len(PLAIN) + len(POSITIVES)
    q_exact = sum(1 for s, v in thin.items() if v["q_s"] == min(1.0, 30.0 / v["D_s"]))
    d_close = sum(1 for s, v in thin.items() if abs(v["D_s"] - built[s]) <= 0.01 * built[s])
    thinned_le = sum(1 for r in rows for c in analysis.CELL_ORDER if int(r[c + "_30"]) <= int(r[c + "_nat"]))
    thinned_lt = sum(1 for r in rows for c in analysis.CELL_ORDER if int(r[c + "_30"]) < int(r[c + "_nat"]))
    q1_equal = sum(1 for r in rows if float(r["q_s"]) == 1.0 for c in analysis.CELL_ORDER if r[c + "_30"] == r[c + "_nat"])
    n_q1 = sum(1 for r in rows if float(r["q_s"]) == 1.0)
    print(f"GB S2a end to end: {n_samples} samples ({len(PLAIN)} plain, {len(POSITIVES)} positives), 3 runs (--jobs 3, 3, 1): "
          f"{identical} of {len(OUT_FILES)} output files byte-identical; q_s exact {q_exact}; D_s within 1 % {d_close}; "
          f"thinned <= native {thinned_le} of {n_samples * 9} (fewer in {thinned_lt}); q_s = 1 samples {n_q1}, equal cells {q1_equal}")
    assert identical == len(OUT_FILES)
    assert sorted(thin) == sorted(built) and len(thin) == n_samples
    assert q_exact == n_samples and d_close == n_samples
    assert [r["sample"] for r in rows] == sorted(built)
    assert thinned_le == n_samples * 9 and thinned_lt > 0
    assert n_q1 == 2 and q1_equal == n_q1 * 9
    assert use["P07"]["in_use"] == "0" and use["P07"]["reason"].startswith("A1")
    assert sum(1 for u in use.values() if u["in_use"] == "1") == n_samples - 1
    for name in OUT_FILES:
        assert b"\r" not in files[name][0]
    rep = (d / "out1" / "s2a_report.txt").read_text()
    assert rep == r1.stdout
    heads = ("S2a A1:", "S2a A2:", "S2a A3:", "S2a A8 (report only):")
    assert all(ln.startswith(heads) for ln in rep.splitlines()) and all(any(ln.startswith(h) for ln in rep.splitlines()) for h in heads)
    assert "STOP:" not in r1.stdout
    checks = json.loads(files["s2a_checks.json"][0])
    assert sorted(checks) == ["A1", "A2", "A3", "A8"]
    assert checks["A1"]["plain"]["set_aside"] == ["P07"] and checks["A3"]["failing"] == [] and checks["A2"]["stop"] == []
    gb = {r["sample"]: r for r in rows}
    assert float(gb["P01"]["dup_fraction"]) > 0 and gb["P07"]["a1_pass"] == "0" and gb["Q00"]["role"] == "positive"


def test_s2a_stops(cohort):
    d = cohort["dir"]
    res = {k: run_s2a(cohort["variants"][k], d / f"out_{k}", jobs=3) for k in ("sm", "site", "win")}
    stops = {k: [ln for ln in r.stdout.splitlines() if ln.startswith("STOP:")] for k, r in res.items()}
    assert len(res) == 3
    print(f"GB S2a stops: {len(res)} variant cohorts; exit {[r.returncode for r in res.values()]}; " + "; ".join(f"{k}: {v}" for k, v in stops.items()))
    for k, r in res.items():
        assert r.returncode == 2, (k, r.stderr)
        for name in OUT_FILES:
            assert (d / f"out_{k}" / name).is_file(), (k, name)
        assert r.stdout.rstrip("\n").splitlines()[-len(stops[k]):] == stops[k]  # STOP lines come last
    assert stops["sm"] == ["STOP: A2: @RG SM differs from the sample ID in 1 of 22 BAMs"]
    assert stops["site"] == ["STOP: A2: 1 read name(s) seen at the 234 site windows occur in more than one sample"]
    assert stops["win"] == ["STOP: A2: 1 read name(s) in the read-name window occur in more than one sample"]


def test_s2a_input_errors(cohort, tmp_path):
    d = cohort["dir"]
    cases = {}
    # a split sample missing from the cohort
    bad = tmp_path / "missing"
    bad.mkdir()
    for f in ("split.tsv", "positives.tsv"):
        (bad / f).write_bytes((cohort["in"] / f).read_bytes())
    lines = (cohort["in"] / "cohort.tsv").read_text().splitlines(keepends=True)
    (bad / "cohort.tsv").write_text("".join(ln for ln in lines if not ln.startswith("P03\t")))
    cases["missing sample"] = (run_s2a(bad, tmp_path / "o1"), tmp_path / "o1")
    # a BAM without its index
    noidx = tmp_path / "noidx"
    noidx.mkdir()
    for f in ("split.tsv", "positives.tsv"):
        (noidx / f).write_bytes((cohort["in"] / f).read_bytes())
    copy_bam = tmp_path / "Q03.bam"
    copy_bam.write_bytes(Path(cohort["info"]["Q03"]["bam"]).read_bytes())
    (noidx / "cohort.tsv").write_text("".join(
        ln.replace(cohort["info"]["Q03"]["bam"], str(copy_bam)) if ln.startswith("Q03\t") else ln for ln in lines))
    cases["missing index"] = (run_s2a(noidx, tmp_path / "o2"), tmp_path / "o2")
    # a non-empty out dir without --force
    full = tmp_path / "o3"
    full.mkdir()
    (full / "x").write_text("x\n")
    cases["non-empty out dir"] = (run_s2a(cohort["in"], full), None)
    assert len(cases) == 3
    print(f"GB S2a input errors: {len(cases)} cases; " + "; ".join(f"{k}: exit {r.returncode}" for k, (r, _o) in cases.items()))
    for k, (r, out) in cases.items():
        assert r.returncode == 1, (k, r.returncode, r.stderr)
        assert "ERROR" in r.stderr, (k, r.stderr)
        if out is not None:
            assert not out.exists() or not any(out.iterdir()), k
    assert (full / "x").read_text() == "x\n" and sorted(p.name for p in full.iterdir()) == ["x"]
    assert "P03" in cases["missing sample"][0].stderr and "index" in cases["missing index"][0].stderr


def _inputs_with_json(cohort, dirpath, sample, json_text):
    """A copy of the cohort inputs in which `sample`'s caller JSON is a new file holding `json_text`."""
    dirpath.mkdir()
    for f in ("split.tsv", "positives.tsv"):
        (dirpath / f).write_bytes((cohort["in"] / f).read_bytes())
    js = dirpath / f"{sample}.json"
    js.write_text(json_text)
    old = cohort["info"][sample]["json"]
    lines = (cohort["in"] / "cohort.tsv").read_text().splitlines(keepends=True)
    (dirpath / "cohort.tsv").write_text("".join(ln.replace(old, str(js)) if ln.startswith(f"{sample}\t") else ln for ln in lines))
    return dirpath


def test_s2a_empty_name_window_stops(cohort, tmp_path):
    """A wrong --name-window (no read in it) must not switch off half of A2 (ii): exit 2 with the A2 stop."""
    out = tmp_path / "out"
    r = run_s2a(cohort["in"], out, jobs=3, extra=["--name-window", "chr22:1000-2000"])
    stops = [ln for ln in r.stdout.splitlines() if ln.startswith("STOP:")]
    print(f"GB S2a empty name window: exit {r.returncode}; {stops}")
    assert r.returncode == 2, r.stderr
    assert stops == ["STOP: A2: 22 sample(s) with no read name in the read-name window"]
    assert all((out / name).is_file() for name in OUT_FILES)


def test_s2a_dup_window_without_records_and_nan_json(cohort, tmp_path):
    """No primary record in the dup window: dup_fraction NA in gb_s2a.tsv, skipped with a count by A8, no stop.
    A NaN Total_CN_raw: the sample is set aside by A1 with a reason, the run goes on."""
    inputs = _inputs_with_json(cohort, tmp_path / "in", "P01", '{"P01": {"Total_CN_raw": NaN, "d67_snp_raw": [0.5]}}\n')
    out = tmp_path / "out"
    r = run_s2a(inputs, out, jobs=3, extra=["--dup-window", "chr22:1000-2000"])
    rows = list(csv.DictReader(open(out / "gb_s2a.tsv", newline=""), delimiter="\t")) if (out / "gb_s2a.tsv").is_file() else []
    use = {u["sample"]: u for u in csv.DictReader(open(out / "in_use.tsv", newline=""), delimiter="\t")} if (out / "in_use.tsv").is_file() else {}
    dup_line = [ln for ln in r.stdout.splitlines() if "dup_fraction" in ln]
    print(f"GB S2a dup window without records + NaN JSON: exit {r.returncode}; {len(rows)} rows, dup_fraction NA in "
          f"{sum(1 for x in rows if x['dup_fraction'] == 'NA')}; P01 {use.get('P01')}; {dup_line}")
    assert r.returncode == 0, r.stderr + r.stdout
    assert len(rows) == 22 and all(x["dup_fraction"] == "NA" for x in rows)
    assert use["P01"]["in_use"] == "0" and use["P01"]["reason"] == "A1: Total_CN_raw missing, null, not a number or not finite"
    assert len(dup_line) == 1 and "5 sample(s) without a value skipped" in dup_line[0]
    checks = json.loads((out / "s2a_checks.json").read_text())
    assert checks["A8"]["quantities"]["dup_fraction"]["skipped"] == 5 and checks["A1"]["plain"]["set_aside"] == ["P01", "P07"]


def test_s2a_worker_error_names_sample(cohort, tmp_path):
    """An error inside the per-sample work names the sample and the BAM's basename (not its full path); exit 1."""
    inputs = _inputs_with_json(cohort, tmp_path / "in", "Q03", "{not json\n")
    out = tmp_path / "out"
    r = run_s2a(inputs, out, jobs=3)
    bam_dir = str(Path(cohort["info"]["Q03"]["bam"]).parent)
    print(f"GB S2a worker error: exit {r.returncode}; stderr {r.stderr.strip()!r}")
    assert r.returncode == 1
    assert "ERROR" in r.stderr and "sample Q03" in r.stderr and "Q03.bam" in r.stderr
    assert bam_dir not in r.stderr
    assert not out.exists() or not any(out.iterdir())


def test_s2a_out_dir_is_a_file(cohort, tmp_path):
    """--out-dir that is a regular file is refused before any BAM work (the broken Q03 JSON is never reached); exit 1."""
    inputs = _inputs_with_json(cohort, tmp_path / "in", "Q03", "{not json\n")
    f = tmp_path / "out_file"
    f.write_text("keep me\n")
    r = run_s2a(inputs, f, jobs=3)
    print(f"GB S2a out dir is a file: exit {r.returncode}; stderr {r.stderr.strip()!r}")
    assert r.returncode == 1
    assert "ERROR" in r.stderr and "is not a directory" in r.stderr
    assert "Q03" not in r.stderr  # refused up front, before the per-sample work
    assert f.read_text() == "keep me\n"


def test_s2a_out_dir_dangling_link(cohort, tmp_path):
    """--out-dir that is a dangling symlink is refused up front (os.path.exists is False for it); exit 1, the link and
    its missing target stay as they were."""
    inputs = _inputs_with_json(cohort, tmp_path / "in", "Q03", "{not json\n")
    link, target = tmp_path / "out_link", tmp_path / "nowhere"
    link.symlink_to(target)
    r = run_s2a(inputs, link, jobs=3)
    print(f"GB S2a out dir a dangling link: 1 case; exit {r.returncode}; stderr {r.stderr.strip()!r}")
    assert r.returncode == 1
    assert "ERROR" in r.stderr and "is not a directory" in r.stderr
    assert "Q03" not in r.stderr  # refused up front, before the per-sample work
    assert link.is_symlink() and not target.exists()


def test_s2a_no_site_names_names_sample(cohort, tmp_path):
    """A sample with 0 names at the 234 site windows: exit 1 with the sample named, before any output."""
    d = tmp_path / "in"
    d.mkdir()
    bam_dir = tmp_path / "bam"
    bam_dir.mkdir()
    s = mc.write_sample(bam_dir, "P03", site_file=SITE_FILE, bed=BED, seed=20261150, depth=40, site_depth=0, total_cn_raw=4.3)
    for f in ("split.tsv", "positives.tsv"):
        (d / f).write_bytes((cohort["in"] / f).read_bytes())
    old = cohort["info"]["P03"]
    lines = (cohort["in"] / "cohort.tsv").read_text().splitlines(keepends=True)
    (d / "cohort.tsv").write_text("".join(ln.replace(old["bam"], s["bam"]).replace(old["json"], s["json"])
                                          if ln.startswith("P03\t") else ln for ln in lines))
    assert s["names"]["sites"] == set()
    out = tmp_path / "out"
    r = run_s2a(d, out, jobs=3)
    print(f"GB S2a no site names: 1 sample of 22 with N = 0; exit {r.returncode}; stderr {r.stderr.strip()!r}")
    assert r.returncode == 1
    assert "ERROR" in r.stderr and "sample P03" in r.stderr and "N = 0" in r.stderr
    assert "STOP:" not in r.stdout and r.stdout == ""
    assert not out.exists() or not any(out.iterdir())


# ---------------------------------------------------------------- the gene-blind rule, on the source text

FORBIDDEN = ("query_sequence", "query_alignment_sequence", "get_forward_sequence", "query_qualities", "seq", "qual",
             "query_alignment_qualities", "get_forward_qualities", "get_query_sequences", "get_query_qualities",
             "get_reference_sequence", "with_seq", "FastaFile", "faidx",
             # pysam 0.23 AlignedSegment aliases and accessors that read bases, qualities or tags
             "query", "qqual", "tags", "get_tag", "get_tags", "set_tag", "has_tag", "opt", "to_string", "tostring",
             "get_aligned_pairs",
             # AlignedSegment.to_dict() returns seq, qual and tags (the header's to_dict is not needed: SM is read from the text)
             "to_dict")
MUTANT_LINES = ("x = r.query_sequence", "y = getattr(r, 'qual')", "a = r.query", "b = r.qqual", "c = r.tags", "d = r.get_tag('NM')",
                "e = r.get_tags()", "r.set_tag('XX', 1)", "f = r.has_tag('MD')", "g = r.opt('NM')", "h = r.to_string()",
                "i = r.tostring()", "j = r.query_alignment_qualities", "k = r.get_reference_sequence()",
                "m = r.get_aligned_pairs(with_seq=True)", "n = list(pr.alignment.to_dict().values())")


def lint_hits(text):
    return [(w, m.start()) for w in FORBIDDEN for m in re.finditer(rf"(?<![A-Za-z0-9_]){re.escape(w)}(?![A-Za-z0-9_])", text)]


def test_source_reads_no_base():
    """The text of gene_blind.py (code, comments and strings) holds none of the FORBIDDEN names as a whole word, so
    `query_name` and `query_position` stay legal while `query` is not.

    Out of this lint's reach: printing a record or pileup object (`str(r)`, `repr(r)`, an f-string `{r}`) would write its
    bases and qualities without naming any attribute; a regex cannot tell a record from a float. The second guard,
    test_source_attribute_allow_list, bounds the attributes the module accesses; neither guard sees a record formatted
    as a whole."""
    text = GENE_BLIND.read_text()
    hits = lint_hits(text)
    mutant = lint_hits(text + "\n" + "\n".join(MUTANT_LINES) + "\n")
    mutant_words = sorted(w for w, _ in mutant)
    print(f"GB source lint: {len(FORBIDDEN)} forbidden names checked over {len(text.splitlines())} lines of gene_blind.py: "
          f"{len(hits)} hits; mutant text ({len(MUTANT_LINES)} lines): {len(mutant)} hits {mutant_words}")
    assert len(text.splitlines()) > 100
    assert hits == []
    assert mutant_words == sorted(["query_sequence", "qual", "query", "qqual", "tags", "get_tag", "get_tags", "set_tag", "has_tag",
                                   "opt", "to_string", "tostring", "query_alignment_qualities", "get_reference_sequence",
                                   "get_aligned_pairs", "with_seq", "to_dict"])
    assert lint_hits("r.query_name r.query_position min_base_quality") == []


# Every attribute name gene_blind.py may access. pysam record / pileup / file attributes first, then the standard library
# and the module's own (argparse namespace fields, analysis.py names).
#
# Names that also exist on pysam.AlignedSegment, PileupRead or PileupColumn (pysam 0.23.3, `dir()` of each class), and why
# each is safe:
#   AlignedSegment.header        - the file's AlignmentHeader (contigs, @RG lines); no read data. The module reads it from
#                                  the AlignmentFile only, as text (`str(fh.header)`), never `to_dict` (forbidden).
#   AlignedSegment.is_secondary, .is_supplementary, .is_duplicate, .is_unmapped - one bit of the FLAG field each.
#   AlignedSegment.query_name    - the read name (QNAME), which the plan needs (A2 (ii), the thinning hash).
#   PileupRead.alignment         - the record itself; on it only the flag bits and query_name above are allowed.
#   PileupRead.is_del, .is_refskip - CIGAR-derived booleans (deletion / reference skip at the column).
#   PileupRead.query_position    - an integer offset into the read (or None); not the base at that offset.
#   PileupColumn.pileups         - the list of PileupRead objects of the column (bounded as above).
#   PileupColumn.reference_pos   - the column's 0-based reference coordinate.
# AlignmentHeader also has `get`, `items`, `keys`, `values` (dict-like over header records, still header only); the
# module uses those names on plain dicts. Removed after the re-review: `to_dict` (on a record it returns seq, qual, tags).
ALLOWED_ATTRS = frozenset({
    # pysam: AlignmentFile, PileupColumn, PileupRead, AlignedSegment (flags and name only), header
    "AlignmentFile", "fetch", "pileup", "references", "header", "reference_pos", "pileups", "alignment",
    "is_del", "is_refskip", "query_position", "query_name", "is_secondary", "is_supplementary", "is_duplicate", "is_unmapped",
    # analysis.py
    "CELLS", "CELL_ORDER", "N_SITES", "keep",
    # argparse namespace of the s2a command
    "cohort", "split", "positives", "site_file", "bed", "out_dir", "jobs", "dup_window", "name_window", "force",
    # standard library and builtin types
    "ArgumentParser", "add_argument", "add_parser", "add_subparsers", "parse_args", "print_usage", "exit",
    "Counter", "defaultdict", "futures", "ProcessPoolExecutor", "map", "get_context", "DictReader", "dumps", "load",
    "isfinite", "sqrt", "path", "isdir", "isfile", "lexists", "basename", "join", "listdir", "makedirs",
    "median", "fmean", "stdev", "run", "returncode", "stdout", "stderr", "write", "flush", "TemporaryDirectory",
    "add", "append", "update", "union", "get", "items", "keys", "values", "endswith", "startswith", "partition",
    "rpartition", "replace", "rstrip", "strip", "splitlines", "__name__",
})


def attribute_names(text):
    return {n.attr for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Attribute)}


def test_source_attribute_allow_list():
    """Positive guard: every attribute name accessed anywhere in gene_blind.py (parsed with ast) is in ALLOWED_ATTRS, so a
    new access such as `r.query_sequence` or `r.get_tag(...)` fails here even if it is missing from FORBIDDEN."""
    text = GENE_BLIND.read_text()
    used = attribute_names(text)
    outside = sorted(used - ALLOWED_ATTRS)
    mutant = sorted(attribute_names(text + "\ndef _mutant(r, pr):\n    return r.query_sequence, pr.alignment.get_tag('NM')\n") - ALLOWED_ATTRS)
    mutant_dict = sorted(attribute_names(text + "\ndef _mutant(pr):\n    return list(pr.alignment.to_dict().values())\n") - ALLOWED_ATTRS)
    pysam_used = {"query_name", "query_position", "is_del", "is_refskip", "is_secondary", "is_supplementary", "is_duplicate",
                  "is_unmapped", "alignment", "pileups", "reference_pos", "references", "header"}
    print(f"GB source attribute allow-list: {len(used)} attribute names used in gene_blind.py, {len(ALLOWED_ATTRS)} allowed; "
          f"outside {outside}; unused allowed {sorted(ALLOWED_ATTRS - used)}; mutant source outside {mutant}; "
          f"mutant to_dict outside {mutant_dict}")
    assert len(used) > 50 and pysam_used <= used  # the parse saw the module's real accesses
    assert outside == []
    assert ALLOWED_ATTRS - used == set()  # no allowed name the module does not need
    assert mutant == ["get_tag", "query_sequence"]
    assert mutant_dict == ["to_dict"]


# Names that would reach an attribute, a module or code without writing the attribute name (dynamic access).
DYNAMIC_NAMES = frozenset({"getattr", "setattr", "delattr", "vars", "eval", "exec", "compile", "__import__", "globals", "locals",
                           "dir", "__getattribute__", "__dict__"})
DYNAMIC_MODULES = frozenset({"operator", "importlib"})


def dynamic_uses(text):
    """(names used, modules imported) of DYNAMIC_NAMES / DYNAMIC_MODULES: every ast Name, Attribute attr, imported name,
    import alias and imported module (top-level package) is looked at."""
    names, modules = set(), set()
    for n in ast.walk(ast.parse(text)):
        if isinstance(n, ast.Name):
            names.add(n.id)
        elif isinstance(n, ast.Attribute):
            names.add(n.attr)
        elif isinstance(n, ast.Import):
            for a in n.names:
                modules.add(a.name.split(".")[0])
                names.update(x for x in (a.name, a.asname) if x)
        elif isinstance(n, ast.ImportFrom):
            modules.add((n.module or "").split(".")[0])
            for a in n.names:
                names.update(x for x in (a.name, a.asname) if x)
    return sorted(names & DYNAMIC_NAMES), sorted(modules & DYNAMIC_MODULES)


def test_source_no_dynamic_access():
    """gene_blind.py uses none of getattr, setattr, delattr, vars, eval, exec, compile, __import__, globals, locals, dir,
    __getattribute__, __dict__ and imports neither operator nor importlib, so no attribute can be reached by a computed
    string (which neither the word lint nor the attribute allow-list would see)."""
    text = GENE_BLIND.read_text()
    real = dynamic_uses(text)
    mutants = {
        "getattr": "\ndef _mutant(r):\n    return getattr(r, \"query_\" + \"sequence\")\n",
        "__dict__": "\ndef _mutant(r):\n    return r.__dict__\n",
        "vars": "\ndef _mutant(r):\n    return vars(r)\n",
        "import operator": "\nimport operator\n",
        "from importlib": "\nfrom importlib import import_module\n",
        "builtins.eval": "\nimport builtins\nx = builtins.eval('1')\n",
    }
    got = {k: dynamic_uses(text + m) for k, m in mutants.items()}
    print(f"GB source dynamic access: {len(DYNAMIC_NAMES)} names and {len(DYNAMIC_MODULES)} modules checked over "
          f"{len(text.splitlines())} lines of gene_blind.py: names {real[0]}, modules {real[1]}; {len(mutants)} mutants: {got}")
    assert len(text.splitlines()) > 100
    assert real == ([], [])
    assert lint_hits(mutants["getattr"]) == []  # the word lint alone misses the computed name
    assert got == {"getattr": (["getattr"], []), "__dict__": (["__dict__"], []), "vars": (["vars"], []),
                   "import operator": ([], ["operator"]), "from importlib": ([], ["importlib"]),
                   "builtins.eval": (["eval"], [])}
