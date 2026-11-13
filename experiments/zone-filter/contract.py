#!/usr/bin/env python3
"""Whole-output contract of the zone filter (spec 2026-11-12-zone-filter-design.md, contracts 1-3).

Usage: contract.py MODE BASE_BIN HEAD_BIN OUT_DIR [--jobs N] [--madeup-dir DIR]     MODE = noflag | table | filter
  OUT_DIR must not exist or must be empty. --jobs N: parallel runs (default 8); any other extra argument is refused.
  --madeup-dir DIR (table only): instead of the 65 spent samples, write 3 made-up BAMs (with control windows) into the
          fresh directory DIR and compare base vs head on those; contract 2 "on made-up BAMs".
  noflag  base vs head, no flag, all BAMs in the benchmark directory.
          Allowed: Tool_commit; head-only Flags.zone_filter (must be false).
  table   base vs head, both --evidence-table, the spent samples.  Same allowed differences.
  filter  head --evidence-table vs head --zone-filter, the spent samples (pass HEAD_BIN twice).
          Allowed: Flags.evidence_table / Flags.zone_filter flipping (true/false vs false/true); and, on a sample where
          zone_filter(Filter, Evidence) fires: Filter -> Upstream_zone_misfit, Confidence, Confidence_label, and the
          TSV Filter and Confidence columns. Prints how many samples the rule fired on.
Base Tool_commit must start with 6a1400e. Scope guard: --evidence-table / --zone-filter run only on the spent set
(q_samples.tsv + HG00423), never on a BAM under cyrius-research.
"""
import glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BENCH = "/home/parlar_ai/dev/cyrius-rs/benchmark"
FLAGS = ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"]
BASE_COMMIT = "6a1400e"
LABEL = "Upstream_zone_misfit"
GUARDED = ("--evidence-table", "--zone-filter")
FORBIDDEN_DIR = "/home/parlar_ai/cyrius-research"
Q_SAMPLES = Path(__file__).resolve().parent.parent / "d43-pass" / "q_samples.tsv"
EXTRA_SPENT = ["HG00423"]
FIRE_ALLOWED = ("Filter", "Confidence", "Confidence_label")
MADEUP_SAMPLES = ("MUZF1", "MUZF2", "MUZF3")  # made-up sample ids (not real samples), seeds 20261501-20261503
MADEUP_SEEDS = (20261501, 20261502, 20261503)
REPO = Path(__file__).resolve().parent.parent.parent
REGION_BED = REPO / "cyrius-rs" / "data" / "CYP2D6_region_38.bed"
SITE_FILE = REPO / "cyrius-rs" / "data" / "CYP2D6_SNP_38.txt"


def require_fresh(out):
    """Each mode writes into a fresh directory: refuse one that exists and is not empty."""
    if os.path.exists(out) and (not os.path.isdir(out) or os.listdir(out)):
        raise SystemExit("refusing: output directory %s exists and is not empty" % out)


def make_madeup(dirname):
    """Write the 3 made-up BAMs (q=0.75, control windows at depth 40) into the fresh directory; return their ids."""
    real = os.path.realpath(dirname)  # resolved before anything is created; symlinks followed
    for forbidden in (BENCH, FORBIDDEN_DIR):
        forbidden = os.path.realpath(forbidden)
        if os.path.commonpath([real, forbidden]) == forbidden:  # path component, so benchmark2 is not benchmark
            raise SystemExit("refusing: made-up BAMs must not be written under %s" % real)
    require_fresh(dirname)
    os.makedirs(dirname, exist_ok=True)
    sys.path.insert(0, str(REPO / "experiments" / "zone-noise" / "tests"))
    import madeup_cohort as mc
    layout = mc.locus_layout(SITE_FILE)
    for sample, seed in zip(MADEUP_SAMPLES, MADEUP_SEEDS):
        mc.write_locus_sample(dirname, sample + "_pgx_regions", layout=layout, seed=seed, q=0.75,
                              control_bed=REGION_BED, control_depth=40, sm=sample)
    return MADEUP_SAMPLES


def parse_args(argv):
    """(mode, base, head, out, jobs, madeup_dir); anything unknown is refused instead of being ignored."""
    usage = "usage: contract.py noflag|table|filter BASE_BIN HEAD_BIN OUT_DIR [--jobs N] [--madeup-dir DIR]"
    if len(argv) < 4 or argv[0] not in ("noflag", "table", "filter"):
        raise SystemExit(usage)
    mode, base, head, out = argv[:4]
    jobs, madeup, rest = 8, None, list(argv[4:])
    while rest:
        opt = rest.pop(0)
        if opt in ("--jobs", "--madeup-dir") and rest:
            val = rest.pop(0)
            if opt == "--jobs":
                if not val.isdigit() or int(val) < 1:
                    raise SystemExit("refusing: --jobs needs a positive integer, got %r" % val)
                jobs = int(val)
            else:
                madeup = val
        else:
            raise SystemExit("refusing: unknown or incomplete argument %r. %s" % (opt, usage))
    if madeup is not None and mode != "table":
        raise SystemExit("refusing: --madeup-dir is only for table mode")
    return mode, base, head, out, jobs, madeup


def load_spent():
    """The 64 samples of q_samples.tsv plus HG00423."""
    lines = Q_SAMPLES.read_text().splitlines()
    assert lines[0].split("\t")[0] == "sample"
    return {l.split("\t")[0] for l in lines[1:] if l.strip()} | set(EXTRA_SPENT)


def scope_guard(args, sample, spent):
    """Raise unless a guarded flag appears only on a spent sample and never on a cyrius-research path."""
    if any(a in GUARDED for a in args):
        if sample not in spent:
            raise SystemExit("refusing: %s on unspent sample %s" % ("/".join(a for a in args if a in GUARDED), sample))
        if any(str(a).startswith(FORBIDDEN_DIR) for a in args):
            raise SystemExit("refusing: guarded flag on a path under cyrius-research")


def run(binary, bam, outdir, sample, extra, spent):
    args = [binary, "-i", bam, "-o", outdir, "--id", sample] + FLAGS + list(extra)
    scope_guard(args, sample, spent)
    os.makedirs(outdir, exist_ok=True)
    return subprocess.run(args, capture_output=True, text=True).returncode


def clean(rec, is_head):
    """Return (cleaned record, problems): drops Tool_commit and the head-only Flags.zone_filter (must be false)."""
    problems, out = [], {}
    for sk, sv in rec.items():
        sv = dict(sv)
        tc = sv.pop("Tool_commit", None)
        if not is_head and not (isinstance(tc, str) and tc.startswith(BASE_COMMIT)):
            problems.append("base Tool_commit = %r, not a %s build" % (tc, BASE_COMMIT))
        fl = sv.get("Flags")
        if isinstance(fl, dict):
            fl = dict(fl)
            if is_head:
                if "zone_filter" not in fl:
                    problems.append("head Flags.zone_filter missing")
                elif fl["zone_filter"] is not False:
                    problems.append("head Flags.zone_filter = %r, not false" % (fl["zone_filter"],))
                fl.pop("zone_filter", None)
            elif "zone_filter" in fl:
                problems.append("base has Flags.zone_filter")
            sv["Flags"] = fl
        out[sk] = sv
    return out, problems


def compare_base_head(s, rb, rh, tb, th):
    diffs = []
    jb, pb = clean(rb, False)
    jh, ph = clean(rh, True)
    diffs += ["%s: %s" % (s, p) for p in pb + ph]
    if tb != th:
        diffs.append("%s: TSV differs" % s)
    if json.dumps(jb, sort_keys=True) != json.dumps(jh, sort_keys=True):
        diffs.append("%s: JSON differs after removing allowed keys" % s)
    return diffs


def fires(r):
    """The rule of evidence::zone_filter, on a sample record that carries Evidence: PASS + judged zone_D43 does_not_fit."""
    if r.get("Filter") != "PASS":
        return False
    ev = r.get("Evidence")
    if not isinstance(ev, dict):
        return False
    for row in ev.get("rows") or []:
        if isinstance(row, dict) and row.get("name") == "zone_D43":
            return row.get("judged") is True and row.get("status") == "does_not_fit"
    return False


def _tsv_cols(b):
    return [l.split("\t") for l in b.decode().splitlines()]


def compare_filter(s, ra, rb, ta, tb):
    """ra = head --evidence-table, rb = head --zone-filter. Returns (diffs, fired)."""
    diffs = []
    a, b = ra[s], rb[s]
    fired = fires(a)
    fa, fb = a.get("Flags", {}), b.get("Flags", {})
    if (fa.get("evidence_table"), fa.get("zone_filter")) != (True, False):
        diffs.append("%s: --evidence-table run has Flags %r" % (s, fa))
    if (fb.get("evidence_table"), fb.get("zone_filter")) != (False, True):
        diffs.append("%s: --zone-filter run has Flags %r" % (s, fb))
    drop = FIRE_ALLOWED if fired else ()
    ca = {k: v for k, v in a.items() if k not in ("Flags",) + drop}
    cb = {k: v for k, v in b.items() if k not in ("Flags",) + drop}
    fa2 = {k: v for k, v in fa.items() if k not in ("evidence_table", "zone_filter")}
    fb2 = {k: v for k, v in fb.items() if k not in ("evidence_table", "zone_filter")}
    if json.dumps(ca, sort_keys=True) != json.dumps(cb, sort_keys=True) or fa2 != fb2:
        diffs.append("%s: JSON differs outside the allowed keys" % s)
    if fired:
        if b.get("Confidence") == a.get("Confidence"):
            diffs.append("%s: rule fires but JSON Confidence is the same (%r)" % (s, b.get("Confidence")))
        if b.get("Filter") != LABEL:
            diffs.append("%s: rule fires but Filter = %r, not %s" % (s, b.get("Filter"), LABEL))
        ca_, cb_ = _tsv_cols(ta), _tsv_cols(tb)
        if len(ca_) != len(cb_) or any(len(x) != len(y) for x, y in zip(ca_, cb_)):
            diffs.append("%s: TSV shape differs" % s)
        else:
            for i, (x, y) in enumerate(zip(ca_, cb_)):
                for j, (u, v) in enumerate(zip(x, y)):
                    if i == 0 or j in (2, 3):
                        if i == 0 and u != v:
                            diffs.append("%s: TSV header differs" % s)
                        continue
                    if u != v:
                        diffs.append("%s: TSV column %d differs (%r vs %r)" % (s, j, u, v))
            if not any(len(x) > 2 and x[2] == LABEL for x in cb_[1:]):
                diffs.append("%s: TSV Filter is not %s" % (s, LABEL))
            if not any(len(x) > 3 and x[3] == b.get("Confidence") for x in cb_[1:]):
                diffs.append("%s: TSV Confidence column is not the JSON Confidence %r" % (s, b.get("Confidence")))
    elif ta != tb:
        diffs.append("%s: TSV differs although the rule does not fire" % s)
    return diffs, fired


def main():
    mode, base, head, out, jobs, madeup = parse_args(sys.argv[1:])
    require_fresh(out)
    if madeup is not None:
        names = list(make_madeup(madeup))
        spent = set(names)  # the scope guard allows exactly these made-up ids, which the script just created
        pairs = [(n, os.path.join(madeup, n + "_pgx_regions.bam")) for n in names]
    else:
        spent = load_spent()
        bams = sorted(glob.glob(os.path.join(BENCH, "*_pgx_regions.bam")))
        assert bams, "no BAMs found"
        names = [os.path.basename(b)[: -len("_pgx_regions.bam")] for b in bams]
        pairs = list(zip(names, bams))
        if mode != "noflag":
            pairs = [(n, b) for n, b in pairs if n in spent]
            assert {n for n, _ in pairs} == spent, "spent samples missing: %s" % sorted(spent - {n for n, _ in pairs})
    # side A / side B: (binary, extra flags)
    if mode == "noflag":
        sides = {"a": (base, []), "b": (head, [])}
    elif mode == "table":
        sides = {"a": (base, ["--evidence-table"]), "b": (head, ["--evidence-table"])}
    else:
        sides = {"a": (head, ["--evidence-table"]), "b": (head, ["--zone-filter"])}
    dirs = {k: os.path.join(out, k) for k in sides}
    tasks = [(k, n, bam) for n, bam in pairs for k in sides]
    with ThreadPoolExecutor(jobs) as ex:
        rcs = list(ex.map(lambda t: run(sides[t[0]][0], t[2], dirs[t[0]], t[1], sides[t[0]][1], spent), tasks))
    rc = {(t[0], t[1]): r for t, r in zip(tasks, rcs)}

    diffs, compared, nfired = [], 0, 0
    for n, _ in pairs:
        ra_, rb_ = rc[("a", n)], rc[("b", n)]
        if ra_ != rb_:
            diffs.append("%s: exit code differs a=%d b=%d" % (n, ra_, rb_)); continue
        if ra_ != 0:
            diffs.append("%s: both exit non-zero (%d)" % (n, ra_)); continue
        paths = {(k, e): os.path.join(dirs[k], n + "." + e) for k in sides for e in ("tsv", "json")}
        missing = [p for p in paths.values() if not os.path.exists(p)]
        if missing:
            diffs.append("%s: missing %s" % (n, missing)); continue
        compared += 1
        ja = json.load(open(paths[("a", "json")])); jb = json.load(open(paths[("b", "json")]))
        ta = open(paths[("a", "tsv")], "rb").read(); tb = open(paths[("b", "tsv")], "rb").read()
        if mode == "filter":
            d, f = compare_filter(n, ja, jb, ta, tb)
            nfired += f
        else:
            d = compare_base_head(n, ja, jb, ta, tb)
        diffs += d

    print("mode: %s%s" % (mode, " (made-up BAMs)" if madeup is not None else ""))
    print("BAMs considered: %d" % len(pairs))
    print("samples compared: %d" % compared)
    if mode == "filter":
        print("rule fired: %d" % nfired)
    print("samples with differences: %d" % len({x.split(":")[0] for x in diffs}))
    for x in diffs:
        print("DIFF " + x)
    if compared < len(pairs) or diffs:
        print("FAIL")
        sys.exit(1)
    print("OK: 0 differences")


if __name__ == "__main__":
    main()
