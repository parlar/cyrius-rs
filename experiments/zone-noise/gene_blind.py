#!/usr/bin/env python3
"""The gene-blind pass S2a of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md,
sections 3, 4 rows A1, A2, A3, A8, 6 E1, 12 steps 2-3).

The logic of the design-stage `plan_work/gene_blind_counts.py`, with every path an argument, a temporary file for the
bed and the contig name taken from the BAM header. Per sample it measures the control depth `D_s` (samtools bedcov
over the 50 `norm` rows), the thinning `q_s = min(1, 30/D_s)`, the names of the reads that the counter sees at the
234 site windows (117 sites x 2 loci), the gene-blind fragment count `n_gb` per cell, the `@RG SM` values, the
duplicate fraction and the read names of a window; from the caller JSON it reads `Total_CN_raw` only. On the cohort
it runs the input checks A1, A2, A3 (stops) and A8 (report only).

GENE-BLIND: this program reads positions, flags, CIGAR-derived pileup columns and read names. It never reads which
base a read carries, nor a base quality, nor the genome itself (a test checks the source text).

Usage:
  gene_blind.py s2a --cohort <tsv> --split <tsv> --positives <tsv> --site-file <txt> --bed <bed> --out-dir <dir>
                    [--jobs N] [--dup-window chr22:42123000-42146000] [--name-window chr22:42127600-42130500] [--force]
Exit status: 0 done; 2 a stop fired (all outputs written first, then `STOP: <check>: <reason>` lines); 1 any other error.
"""
import argparse
import collections
import concurrent.futures
import csv
import json
import math
import multiprocessing
import os
import statistics
import subprocess
import sys
import tempfile
from decimal import Decimal

import pysam

import analysis

N_SITES = analysis.N_SITES
N_NORM = 50          # section 6 E1: 50 norm rows
NORM_LEN = 2000      # each 2000 bp
DEPTH_TARGET = 30.0  # E1: q_s = min(1, 30/D_s)
BEDCOV_FLAGS = ["-g", "0x200", "-G", "0x800"]  # section 3: QC-fail kept, supplementary dropped (dup, secondary, unmapped by default)
PILEUP_ARGS = dict(truncate=True, stepper="nofilter", min_base_quality=0, max_depth=10**8,
                   ignore_overlaps=False, ignore_orphans=False, flag_filter=0)
DUP_WINDOW = "chr22:42123000-42146000"   # D6, spacer and D7 (A8 duplicate fraction)
NAME_WINDOW = "chr22:42127600-42130500"  # the [C11] window of plan_work/derive_counts.py (A2 read names)

A1_TOL = Decimal("0.6")
A1_PLAIN_CN = Decimal(4)
A1_POS_CN = Decimal(3)
A1_PLAIN_GO = 5        # <= 5 set aside: go
A1_PLAIN_REPORT = 10   # 6-10: report and go; > 10: stop
A1_POS_MIN = 15        # fewer than 15 positives pass: stop
A2_CV_BAND = (0.10, 0.25)
A3_SD = 4.0
A8_SE_MEDIAN = 1.2533
A8_N_SE = 2.0


# ---------------------------------------------------------------- per sample

def site_positions(site_file):
    """[(contig, pos_d6, pos_d7)] for the 117 sites: columns 1, 2 and 4 of the site file (1-based), header skipped."""
    out = []
    with open(site_file) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out.append((f[0], int(f[1]), int(f[3])))
    if len(out) != N_SITES:
        raise ValueError(f"{site_file}: {len(out)} sites, expected {N_SITES}")
    return out


def header_contig(references, name):
    """The contig name as the BAM header has it: `name` if present, else `name` without `chr`; else ValueError."""
    if name in references:
        return name
    if name.startswith("chr") and name[3:] in references:
        return name[3:]
    raise ValueError(f"contig {name!r} (or without 'chr') is not in the BAM header")


def _record_counted(r):
    """The counter's record filter: secondary, supplementary, duplicate and unmapped dropped (QC-fail, MAPQ 0 kept)."""
    return not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped)


def _column_counted(pr):
    """A pileup entry counts only with an aligned position: deletions, reference skips and a missing query_position dropped."""
    return not (pr.is_del or pr.is_refskip or pr.query_position is None)


def site_names(bam_path, site_file):
    """For each of the 117 sites: the set of names of the reads that the counter sees at the D6 or the D7 position
    (pileup column exactly at the position, filters `_record_counted` and `_column_counted`)."""
    sites = site_positions(site_file)
    out = [set() for _ in sites]
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        contigs = {}
        for i, (contig, p6, p7) in enumerate(sites):
            if contig not in contigs:
                contigs[contig] = header_contig(fh.references, contig)
            for pos in (p6, p7):
                for col in fh.pileup(contigs[contig], pos - 1, pos, **PILEUP_ARGS):
                    if col.reference_pos != pos - 1:
                        continue
                    for pr in col.pileups:
                        if not _column_counted(pr):
                            continue
                        r = pr.alignment
                        if _record_counted(r):
                            out[i].add(r.query_name)
    return out


def cell_counts(site_name_sets, q):
    """{cell: number of distinct names in the union over the cell's sites with analysis.keep(name, q)} (CELL_ORDER).
    q = 1 is the native count; this is `n_gb`."""
    if len(site_name_sets) != N_SITES:
        raise ValueError(f"cell_counts: {len(site_name_sets)} site sets, expected {N_SITES}")
    out = {}
    for cell in analysis.CELL_ORDER:
        u = set().union(*[site_name_sets[i] for i in analysis.CELLS[cell]])
        out[cell] = sum(1 for name in u if analysis.keep(name, q))
    return out


def norm_rows(bed_path):
    """[(contig, start, end)] of the bed rows whose 5th column is `norm`; there must be 50, each 2000 bp."""
    rows = []
    with open(bed_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[4] == "norm":
                rows.append((f[0], int(f[1]), int(f[2])))
    if len(rows) != N_NORM:
        raise ValueError(f"{bed_path}: {len(rows)} norm rows, expected {N_NORM}")
    bad = [r for r in rows if r[2] - r[1] != NORM_LEN]
    if bad:
        raise ValueError(f"{bed_path}: {len(bad)} norm row(s) not {NORM_LEN} bp long")
    return rows


def control_depth(bam_path, bed_path):
    """D_s: median over the 50 norm rows of `samtools bedcov -g 0x200 -G 0x800` (last column) / row length.
    The norm rows go to a temporary bed with the contig names of the BAM header. A failing samtools, a missing contig
    or a row count that does not match is an error, never a zero."""
    rows = norm_rows(bed_path)
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        refs = set(fh.references)
    named = [(header_contig(refs, c), s, e) for c, s, e in rows]
    with tempfile.TemporaryDirectory() as td:
        bed = os.path.join(td, "norm.bed")
        with open(bed, "w", newline="\n") as fh:
            fh.write("".join(f"{c}\t{s}\t{e}\n" for c, s, e in named))
        r = subprocess.run(["samtools", "bedcov", *BEDCOV_FLAGS, bed, bam_path], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"samtools bedcov failed ({r.returncode}) on {bam_path}: {r.stderr.strip()}")
    lines = [ln.split("\t") for ln in r.stdout.splitlines() if ln.strip()]
    if len(lines) != N_NORM:
        raise RuntimeError(f"samtools bedcov gave {len(lines)} rows on {bam_path}, expected {N_NORM}")
    depths = []
    for f, (c, s, e) in zip(lines, named):
        if (f[0], int(f[1]), int(f[2])) != (c, s, e):
            raise RuntimeError(f"samtools bedcov row {f[:3]} does not match the bed row {(c, s, e)}")
        depths.append(int(f[-1]) / (e - s))
    return statistics.median(depths)


def thinning_q(d_s):
    """E1: q_s = min(1, 30/D_s)."""
    if not (d_s > 0 and math.isfinite(d_s)):
        raise ValueError(f"control depth {d_s!r}: need a finite value above 0")
    return min(1.0, DEPTH_TARGET / d_s)


def read_group_samples(bam_path):
    """The set of `SM` values of the `@RG` header lines; an `@RG` line without SM adds None (a BAM without `@RG` gives
    the empty set), so either is a mismatch in A2 (i). Read from the header text (no read data)."""
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        text = str(fh.header)
    out = set()
    for line in text.splitlines():
        fields = line.split("\t")
        if fields[0] != "@RG":
            continue
        sm = [f[3:] for f in fields[1:] if f.startswith("SM:")]
        out.update(sm if sm else [None])
    return out


def _sorted_sm(values):
    """SM values sorted, None (an `@RG` without SM) last."""
    return sorted(values, key=lambda x: (x is None, "" if x is None else x))


def duplicate_fraction(bam_path, contig, start, end):
    """Among the records fetched in the window that are not secondary, supplementary or unmapped: the share with the
    duplicate flag. `start`, `end` as for pysam fetch; the contig name is matched to the header. No such record: None
    (A8 is report only, so this quantity never aborts the run)."""
    n = n_dup = 0
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        for r in fh.fetch(header_contig(fh.references, contig), start, end):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            n += 1
            n_dup += r.is_duplicate
    if n == 0:
        return None
    return n_dup / n


def window_names(bam_path, contig, start, end):
    """The set of all read names fetched in the window (any flag), as the [C11] check did."""
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        return {r.query_name for r in fh.fetch(header_contig(fh.references, contig), start, end)}


def _only_keys_hook(keys):
    """A json object_pairs_hook that keeps only the pairs whose key is in `keys` (every other value is dropped as soon
    as its object is parsed)."""
    def hook(pairs):
        return {k: v for k, v in pairs if k in keys}
    return hook


def read_caller_json(json_path, sample):
    """The caller JSON parsed so that only `{sample: {"Total_CN_raw": value}}` is held (keys absent are absent)."""
    with open(json_path) as fh:
        obj = json.load(fh, object_pairs_hook=_only_keys_hook({sample, "Total_CN_raw"}))
    return obj


def total_cn_raw(json_path, sample):
    """`Total_CN_raw` of the object under the top-level key `sample`; None if the key or the sample is missing or the
    value is null, not a number or not finite (NaN, Infinity), so A1 sets such a sample aside."""
    obj = read_caller_json(json_path, sample)
    inner = obj.get(sample) if isinstance(obj, dict) else None
    if not isinstance(inner, dict):
        return None
    v = inner.get("Total_CN_raw")
    if v is None or isinstance(v, bool) or not isinstance(v, (int, float)):
        return None
    try:
        v = float(v)
    except OverflowError:
        return None
    return v if math.isfinite(v) else None


def a3_kept(names, q, keep=analysis.keep):
    """A3: how many of `names` the thinning keeps (`keep(name, q)`; default the one hash of analysis.py)."""
    return sum(1 for name in names if keep(name, q))


# ---------------------------------------------------------------- cohort checks (pure)

def _within(value, centre):
    """|value - centre| <= 0.6 on the decimal value written in the JSON (repr of the float), so 4.6 and 3.4 both pass."""
    return abs(Decimal(repr(float(value))) - centre) <= A1_TOL


def a1_check(total_plain, total_pos):
    """A1. Plain: |Total_CN_raw - 4| <= 0.6; positives: |Total_CN_raw - 3| <= 0.6; a missing value does not pass.
    Plain set aside: <= 5 go, 6-10 report and go, > 10 stop. Positives: fewer than 15 pass: stop."""
    out = {"stop": []}
    for group, values, centre in (("plain", total_plain, A1_PLAIN_CN), ("positives", total_pos, A1_POS_CN)):
        passing = sorted(s for s, v in values.items() if v is not None and _within(v, centre))
        aside = sorted(s for s in values if s not in set(passing))
        out[group] = {"checked": len(values), "passing": passing, "set_aside": aside, "n_set_aside": len(aside),
                      "values": {s: values[s] for s in sorted(values)}, "centre": float(centre), "tolerance": float(A1_TOL)}
    p = out["plain"]
    if p["n_set_aside"] <= A1_PLAIN_GO:
        p["verdict"] = "go"
    elif p["n_set_aside"] <= A1_PLAIN_REPORT:
        p["verdict"] = "report and go"
    else:
        p["verdict"] = "stop"
        out["stop"].append(f"the label does not mean N = 4 ({p['n_set_aside']} of {p['checked']} plain samples set aside, "
                           f"more than {A1_PLAIN_REPORT})")
    q = out["positives"]
    if len(q["passing"]) < A1_POS_MIN:
        q["verdict"] = "stop"
        out["stop"].append(f"R2 cannot run; S3 must not start; back to the owner ({len(q['passing'])} of {q['checked']} "
                           f"positives pass, fewer than {A1_POS_MIN})")
    else:
        q["verdict"] = "go"
    return out


def _shared(name_sets):
    """Names present in more than one sample: (count, sorted sample pairs that share a name)."""
    owners = collections.defaultdict(list)
    for s in sorted(name_sets):
        for name in name_sets[s]:
            owners[name].append(s)
    pairs = set()
    n = 0
    for owner in owners.values():
        if len(owner) > 1:
            n += 1
            pairs.update((a, b) for i, a in enumerate(owner) for b in owner[i + 1:])
    return {"samples": len(name_sets), "names_checked": len(owners), "shared_names": n,
            "sample_pairs": [list(p) for p in sorted(pairs)],
            "samples_without_names": sum(1 for s in name_sets if not name_sets[s])}


def a2_check(sm_sets, site_name_sets, window_name_sets, native_plain):
    """A2. (i) every BAM's `@RG SM` set equals {sample}; (ii) no read name in two samples, on the names at the 234 site
    windows and on the names of the read-name window; (iii) per cell, CV (SD ddof 1 / mean) of the native n_gb across
    the plain samples in [0.10, 0.25]. Any failure: stop. A sample with no name in either name set is a stop too (the
    check would otherwise pass on nothing, for example with a wrong read-name window)."""
    out = {"stop": []}
    mism = sorted(s for s, v in sm_sets.items() if set(v) != {s})
    out["sm"] = {"checked": len(sm_sets), "mismatching": mism, "values": {s: _sorted_sm(sm_sets[s]) for s in sorted(sm_sets)}}
    if mism:
        out["stop"].append(f"@RG SM differs from the sample ID in {len(mism)} of {len(sm_sets)} BAMs")
    out["names_sites"] = _shared(site_name_sets)
    if out["names_sites"]["shared_names"]:
        out["stop"].append(f"{out['names_sites']['shared_names']} read name(s) seen at the 234 site windows occur in more than one sample")
    if out["names_sites"]["samples_without_names"]:
        out["stop"].append(f"{out['names_sites']['samples_without_names']} sample(s) with no read name at the 234 site windows")
    out["names_window"] = _shared(window_name_sets)
    if out["names_window"]["shared_names"]:
        out["stop"].append(f"{out['names_window']['shared_names']} read name(s) in the read-name window occur in more than one sample")
    if out["names_window"]["samples_without_names"]:
        out["stop"].append(f"{out['names_window']['samples_without_names']} sample(s) with no read name in the read-name window")
    m = len(native_plain)
    if m < 2:
        raise ValueError(f"a2_check: {m} plain sample(s); the CV needs at least 2")
    cv, outside = {}, []
    for cell in analysis.CELL_ORDER:
        v = [float(native_plain[s][cell]) for s in sorted(native_plain)]
        mean = statistics.fmean(v)
        if not mean > 0:
            raise ValueError(f"a2_check: mean native n_gb of cell {cell} is {mean}")
        c = statistics.stdev(v) / mean
        inside = A2_CV_BAND[0] <= c <= A2_CV_BAND[1]
        cv[cell] = {"cv": c, "mean": mean, "in_band": inside}
        if not inside:
            outside.append(cell)
    out["cv"] = cv
    out["cv_plain_samples"] = m
    out["cv_band"] = list(A2_CV_BAND)
    out["cv_outside"] = outside
    if outside:
        out["stop"].append(f"native n_gb CV across {m} plain samples outside [0.10, 0.25] in cell(s) {', '.join(outside)}")
    return out


def a3_check(N, kept, q):
    """A3 for one sample: |kept/N - q| <= 4*sqrt(q(1-q)/N). At q = 1 the bound is 0 and kept must equal N."""
    if not (isinstance(N, int) and N > 0):
        raise ValueError(f"a3_check: N = {N!r}; need at least one name")
    if not (0 < q <= 1):
        raise ValueError(f"a3_check: q = {q!r} outside (0, 1]")
    dev = abs(kept / N - q)
    bound = A3_SD * math.sqrt(q * (1.0 - q) / N)
    return {"N": N, "kept": kept, "q": q, "deviation": dev, "bound": bound, "pass": dev <= bound}


def a3_cohort(per_sample):
    """A3 over the samples: {sample: (N, kept, q)}. Any sample outside: stop."""
    res = {s: a3_check(*per_sample[s]) for s in sorted(per_sample)}
    failing = [s for s, r in res.items() if not r["pass"]]
    out = {"checked": len(res), "failing": failing, "samples": res, "stop": []}
    if failing:
        out["stop"].append(f"kept/N outside q_s +- 4*sqrt(q_s(1-q_s)/N) in {len(failing)} of {len(res)} samples")
    return out


def _median_se(values):
    v = sorted(values)
    med = statistics.median(v)
    se = A8_SE_MEDIAN * statistics.stdev(v) / math.sqrt(len(v)) if len(v) >= 2 else None
    return med, se


def a8_report(half, d_s, dup, native):
    """A8, report only: REF against TEST (the plain samples in use, `half` = {sample: REF|TEST}). For D_s, the duplicate
    fraction and the native n_gb of each cell: the median per half, diff = median TEST - median REF,
    SE(median) = 1.2533*SD/sqrt(n) per half (SD ddof 1), SE_diff = sqrt(SE_REF^2 + SE_TEST^2), within = |diff| <= 2 SE_diff.
    Decides nothing (a half with fewer than 2 samples gives `within_2se` None). A value None (a duplicate fraction
    without a record) is skipped and counted in `skipped`."""
    groups = {h: sorted(s for s, x in half.items() if x == h) for h in ("REF", "TEST")}
    series = {"D_s": d_s, "dup_fraction": dup}
    for cell in analysis.CELL_ORDER:
        series[f"n_gb_nat_{cell}"] = {s: native[s][cell] for s in native}
    quantities = {}
    for key, vals in series.items():
        ref = [float(vals[s]) for s in groups["REF"] if vals[s] is not None]
        test = [float(vals[s]) for s in groups["TEST"] if vals[s] is not None]
        skipped = len(groups["REF"]) + len(groups["TEST"]) - len(ref) - len(test)
        mr, sr = _median_se(ref) if ref else (None, None)
        mt, st = _median_se(test) if test else (None, None)
        q = {"median_ref": mr, "median_test": mt, "se_ref": sr, "se_test": st, "diff": None, "se_diff": None, "within_2se": None,
             "skipped": skipped}
        if mr is not None and mt is not None:
            q["diff"] = mt - mr
        if sr is not None and st is not None:
            q["se_diff"] = math.sqrt(sr * sr + st * st)
            q["within_2se"] = abs(q["diff"]) <= A8_N_SE * q["se_diff"]
        quantities[key] = q
    return {"n_ref": len(groups["REF"]), "n_test": len(groups["TEST"]), "quantities": quantities, "report_only": True}


def _fmt(x):
    return "NA" if x is None else f"{x:.4g}"


def a8_lines(res):
    head = "S2a A8 (report only): "
    lines = [head + f"REF {res['n_ref']} and TEST {res['n_test']} plain samples in use; decides nothing"]
    q = res["quantities"]
    for key in ("D_s", "dup_fraction"):
        x = q[key]
        lines.append(head + f"{key}: median REF {_fmt(x['median_ref'])}, TEST {_fmt(x['median_test'])}, diff {_fmt(x['diff'])}, "
                     f"2 SE {_fmt(None if x['se_diff'] is None else 2 * x['se_diff'])}, within 2 SE: {x['within_2se']}"
                     + (f" ({x['skipped']} sample(s) without a value skipped)" if x["skipped"] else ""))
    cells = [c for c in analysis.CELL_ORDER]
    within = sum(1 for c in cells if q[f"n_gb_nat_{c}"]["within_2se"] is True)
    lines.append(head + f"native n_gb: {within} of {len(cells)} cells within 2 SE; " + ", ".join(
        f"{c} {_fmt(q[f'n_gb_nat_{c}']['median_ref'])}/{_fmt(q[f'n_gb_nat_{c}']['median_test'])}"
        f" {'in' if q[f'n_gb_nat_{c}']['within_2se'] else 'OUT' if q[f'n_gb_nat_{c}']['within_2se'] is False else 'NA'}"
        for c in cells))
    return lines


def a1_lines(r):
    p, q = r["plain"], r["positives"]
    return [f"S2a A1: plain checked {p['checked']}, passing {len(p['passing'])}, set aside {p['n_set_aside']}"
            f"{' (' + ', '.join(p['set_aside']) + ')' if p['set_aside'] else ''}: {p['verdict']}",
            f"S2a A1: positives checked {q['checked']}, passing {len(q['passing'])}, set aside {q['n_set_aside']}"
            f"{' (' + ', '.join(q['set_aside']) + ')' if q['set_aside'] else ''}: {q['verdict']}"]


def a2_lines(r):
    ns, nw = r["names_sites"], r["names_window"]
    cvs = [r["cv"][c]["cv"] for c in analysis.CELL_ORDER]
    return [f"S2a A2: @RG SM checked {r['sm']['checked']} BAMs, mismatching {len(r['sm']['mismatching'])}",
            f"S2a A2: names at the 234 site windows: {ns['samples']} samples, {ns['names_checked']} names, shared {ns['shared_names']}, "
            f"samples without names {ns['samples_without_names']}",
            f"S2a A2: names in the read-name window: {nw['samples']} samples, {nw['names_checked']} names, shared {nw['shared_names']}, "
            f"samples without names {nw['samples_without_names']}",
            f"S2a A2: native n_gb CV across {r['cv_plain_samples']} plain samples: {len(analysis.CELL_ORDER)} cells, "
            f"outside [0.10, 0.25] {len(r['cv_outside'])}; CV min {min(cvs):.3f} max {max(cvs):.3f}"]


def a3_lines(r):
    return [f"S2a A3: samples checked {r['checked']}, failing {len(r['failing'])}"]


# ---------------------------------------------------------------- the S2a command

def _parse_window(text):
    contig, _, span = text.rpartition(":")
    a, _, b = span.partition("-")
    start, end = int(a.replace(",", "")), int(b.replace(",", ""))
    if not contig or not start < end:
        raise ValueError(f"window {text!r}: need contig:start-end with start < end")
    return contig, start, end


def sample_work(task):
    """Everything S2a needs from one sample (runs in a worker process). Any error is re-raised naming the sample and
    the BAM's basename (full paths of the BAM and the JSON are cut to their basenames in the message)."""
    sample, bam, js = task[:3]
    try:
        return _sample_work(task)
    except Exception as e:  # noqa: BLE001 - re-raised with the sample named
        msg = f"{type(e).__name__}: {e}"
        for p in (bam, js):
            msg = msg.replace(p, os.path.basename(p))
        raise RuntimeError(f"sample {sample} (BAM {os.path.basename(bam)}): {msg}") from None


def _sample_work(task):
    sample, bam, js, site_file, bed, dup_window, name_window = task
    d_s = control_depth(bam, bed)
    q_s = thinning_q(d_s)
    sets = site_names(bam, site_file)
    union = set().union(*sets)
    if not union:
        raise ValueError("N = 0: no read name at the 234 site windows (A3 needs at least one)")
    return {
        "sample": sample, "D_s": d_s, "q_s": q_s, "sm": _sorted_sm(read_group_samples(bam)),
        "site_union": sorted(union), "window_names": sorted(window_names(bam, *name_window)),
        "N_names": len(union), "kept_names": a3_kept(union, q_s),
        "dup_fraction": duplicate_fraction(bam, *dup_window),
        "nat": cell_counts(sets, 1.0), "thin": cell_counts(sets, q_s),
        "total_cn_raw": total_cn_raw(js, sample),
    }


def _read_table(path, columns):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
        header = rows[0].keys() if rows else []
    missing = [c for c in columns if c not in header]
    if missing or not rows:
        raise ValueError(f"{path}: needs columns {columns} and at least one row (missing {missing})")
    seen = collections.Counter(r["sample"] for r in rows)
    twice = sorted(s for s, n in seen.items() if n > 1)
    if twice:
        raise ValueError(f"{path}: sample(s) listed more than once: {', '.join(twice)}")
    return rows


def _index_exists(bam):
    stem = bam[:-4] if bam.endswith(".bam") else bam
    return any(os.path.isfile(p) for p in (bam + ".bai", stem + ".bai", bam + ".csi"))


def _write_text(path, text):
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


def _tsv(rows, columns):
    return "".join("\t".join(str(x) for x in r) + "\n" for r in [columns] + rows)


def s2a(args):
    cohort = {r["sample"]: r for r in _read_table(args.cohort, ["sample", "bam", "json"])}
    split = {r["sample"]: r["half"] for r in _read_table(args.split, ["sample", "half"])}
    positives = [r["sample"] for r in _read_table(args.positives, ["sample"])]
    bad_half = sorted(s for s, h in split.items() if h not in ("REF", "TEST"))
    if bad_half:
        raise ValueError(f"{args.split}: half not REF/TEST for {', '.join(bad_half)}")
    both = sorted(set(split) & set(positives))
    if both:
        raise ValueError(f"sample(s) both plain and positive: {', '.join(both)}")
    samples = sorted(set(split) | set(positives))
    problems = []
    for s in samples:
        if s not in cohort:
            problems.append(f"{s}: not in --cohort")
            continue
        bam, js = cohort[s]["bam"], cohort[s]["json"]
        if not os.path.isfile(bam):
            problems.append(f"{s}: BAM {bam} does not exist")
        elif not _index_exists(bam):
            problems.append(f"{s}: no index for {bam}")
        if not os.path.isfile(js):
            problems.append(f"{s}: JSON {js} does not exist")
    if problems:
        raise ValueError("input check failed: " + "; ".join(problems))
    site_positions(args.site_file)
    norm_rows(args.bed)
    dup_window, name_window = _parse_window(args.dup_window), _parse_window(args.name_window)
    if os.path.lexists(args.out_dir) and not os.path.isdir(args.out_dir):  # lexists: a dangling link is refused too
        raise ValueError(f"out dir {args.out_dir} exists and is not a directory")
    if os.path.isdir(args.out_dir) and os.listdir(args.out_dir) and not args.force:
        raise ValueError(f"out dir {args.out_dir} is not empty (use --force to overwrite)")
    if args.jobs < 1:
        raise ValueError("--jobs must be at least 1")

    tasks = [(s, cohort[s]["bam"], cohort[s]["json"], args.site_file, args.bed, dup_window, name_window) for s in samples]
    ctx = multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs, mp_context=ctx) as ex:
        res = {r["sample"]: r for r in ex.map(sample_work, tasks)}

    plain = sorted(split)
    a1 = a1_check({s: res[s]["total_cn_raw"] for s in plain}, {s: res[s]["total_cn_raw"] for s in positives})
    a2 = a2_check({s: set(res[s]["sm"]) for s in samples}, {s: set(res[s]["site_union"]) for s in samples},
                  {s: set(res[s]["window_names"]) for s in samples}, {s: res[s]["nat"] for s in plain})
    a3 = a3_cohort({s: (res[s]["N_names"], res[s]["kept_names"], res[s]["q_s"]) for s in samples})
    passing = set(a1["plain"]["passing"]) | set(a1["positives"]["passing"])
    in_use_plain = [s for s in plain if s in passing]
    a8 = a8_report({s: split[s] for s in in_use_plain}, {s: res[s]["D_s"] for s in in_use_plain},
                   {s: res[s]["dup_fraction"] for s in in_use_plain}, {s: res[s]["nat"] for s in in_use_plain})

    os.makedirs(args.out_dir, exist_ok=True)
    role = {s: ("plain" if s in split else "positive") for s in samples}
    half = {s: split.get(s, "-") for s in samples}
    _write_text(os.path.join(args.out_dir, "thin.json"),
                json.dumps({s: {"D_s": res[s]["D_s"], "q_s": res[s]["q_s"]} for s in samples}, sort_keys=True) + "\n")
    cols = ["sample", "role", "half", "D_s", "q_s", "N_names", "kept_names", "dup_fraction", "total_cn_raw", "a1_pass"]
    for c in analysis.CELL_ORDER:
        cols += [f"{c}_nat", f"{c}_30"]
    rows = []
    for s in samples:
        r = res[s]
        cn = "NA" if r["total_cn_raw"] is None else repr(r["total_cn_raw"])
        dup = "NA" if r["dup_fraction"] is None else repr(r["dup_fraction"])
        row = [s, role[s], half[s], repr(r["D_s"]), repr(r["q_s"]), r["N_names"], r["kept_names"], dup, cn, int(s in passing)]
        for c in analysis.CELL_ORDER:
            row += [r["nat"][c], r["thin"][c]]
        rows.append(row)
    _write_text(os.path.join(args.out_dir, "gb_s2a.tsv"), _tsv(rows, cols))
    use_rows = []
    for s in samples:
        if s in passing:
            use_rows.append([s, role[s], half[s], 1, "-"])
        else:
            v = res[s]["total_cn_raw"]
            centre = 4 if role[s] == "plain" else 3
            why = "Total_CN_raw missing, null, not a number or not finite" if v is None else f"Total_CN_raw {v!r} outside {centre} +- 0.6"
            use_rows.append([s, role[s], half[s], 0, f"A1: {why}"])
    _write_text(os.path.join(args.out_dir, "in_use.tsv"), _tsv(use_rows, ["sample", "role", "half", "in_use", "reason"]))
    checks = {"A1": a1, "A2": a2, "A3": a3, "A8": a8}
    _write_text(os.path.join(args.out_dir, "s2a_checks.json"), json.dumps(checks, sort_keys=True, indent=1) + "\n")
    report = a1_lines(a1) + a2_lines(a2) + a3_lines(a3) + a8_lines(a8)
    _write_text(os.path.join(args.out_dir, "s2a_report.txt"), "".join(ln + "\n" for ln in report))
    for ln in report:
        print(ln)
    stops = [f"STOP: {name}: {reason}" for name, r in (("A1", a1), ("A2", a2), ("A3", a3)) for reason in r["stop"]]
    for ln in stops:
        print(ln)
    sys.stdout.flush()
    return 2 if stops else 0


class _Parser(argparse.ArgumentParser):
    def error(self, message):  # a usage error is an "other error": status 1 (2 is kept for stops)
        self.print_usage(sys.stderr)
        sys.stderr.write(f"ERROR: {message}\n")
        sys.exit(1)


def main(argv=None):
    ap = _Parser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("s2a", help="the gene-blind pass S2a")
    p.add_argument("--cohort", required=True)
    p.add_argument("--split", required=True)
    p.add_argument("--positives", required=True)
    p.add_argument("--site-file", required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--dup-window", default=DUP_WINDOW)
    p.add_argument("--name-window", default=NAME_WINDOW)
    p.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)
    try:
        return s2a(args)
    except Exception as e:  # noqa: BLE001 - every error that is not a stop exits 1
        sys.stderr.write(f"ERROR: {type(e).__name__}: {e}\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
