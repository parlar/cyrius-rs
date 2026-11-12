#!/usr/bin/env python3
"""Contract: without --evidence-table, HEAD output equals the 5671615 build on every benchmark BAM.

Usage: contract.py BASE_BIN HEAD_BIN OUT_DIR [--jobs N]
Allowed differences: Tool_commit (HEAD: any value; BASE: must start with 5671615, else the base is the wrong build);
Flags.evidence_table (only in HEAD, must be false). An argument equal to --evidence-table is refused.
"""
import glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

BENCH = "/home/parlar_ai/dev/cyrius-rs/benchmark"
FLAGS = ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"]
BASE_COMMIT = "5671615"


def refuse_flag(args):
    """Raise unless no argument is exactly `--evidence-table` (a path that merely contains the text is fine)."""
    if any(a == "--evidence-table" for a in args):
        raise SystemExit("refusing: --evidence-table in args")


def run(binary, bam, outdir, sample):
    args = [binary, "-i", bam, "-o", outdir, "--id", sample] + FLAGS
    refuse_flag(args)
    p = subprocess.run(args, capture_output=True, text=True)
    return p.returncode


def clean(rec, is_head):
    """Return (cleaned record, problems). Record is {sample: {...}}."""
    problems = []
    out = {}
    for sk, sv in rec.items():
        sv = dict(sv)
        tc = sv.pop("Tool_commit", None)
        if not is_head and not (isinstance(tc, str) and tc.startswith(BASE_COMMIT)):
            problems.append("base Tool_commit = %r, not a %s build" % (tc, BASE_COMMIT))
        fl = sv.get("Flags")
        if isinstance(fl, dict):
            fl = dict(fl)
            if is_head:
                if "evidence_table" not in fl:
                    problems.append("head Flags.evidence_table missing")
                elif fl["evidence_table"] is not False:
                    problems.append("head Flags.evidence_table = %r, not false" % (fl["evidence_table"],))
                fl.pop("evidence_table", None)
            elif "evidence_table" in fl:
                problems.append("base has Flags.evidence_table")
            sv["Flags"] = fl
        out[sk] = sv
    return out, problems


def main():
    if len(sys.argv) < 4:
        sys.exit("usage: contract.py BASE_BIN HEAD_BIN OUT_DIR [--jobs N]")
    base, head, out = sys.argv[1:4]
    jobs = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[4] == "--jobs" else 16
    bams = sorted(glob.glob(os.path.join(BENCH, "*_pgx_regions.bam")))
    assert bams, "no BAMs found"
    d = {"base": os.path.join(out, "base"), "head": os.path.join(out, "head")}
    for v in d.values():
        os.makedirs(v, exist_ok=True)
    samples = [os.path.basename(b)[: -len("_pgx_regions.bam")] for b in bams]
    tasks = [(k, b, bam, s) for bam, s in zip(bams, samples) for k, b in (("base", base), ("head", head))]
    with ThreadPoolExecutor(jobs) as ex:
        rcs = list(ex.map(lambda t: run(t[1], t[2], d[t[0]], t[3]), tasks))
    rc = {(t[0], t[3]): r for t, r in zip(tasks, rcs)}

    diffs = []
    compared = 0
    for s in samples:
        rb, rh = rc[("base", s)], rc[("head", s)]
        if rb != rh:
            diffs.append("%s: exit code differs base=%d head=%d" % (s, rb, rh))
            continue
        if rb != 0:
            diffs.append("%s: both exit non-zero (%d)" % (s, rb))
            continue
        ok = True
        for ext in ("tsv", "json"):
            for k in d:
                if not os.path.exists(os.path.join(d[k], s + "." + ext)):
                    diffs.append("%s: %s missing in %s" % (s, ext, k)); ok = False
        if not ok:
            continue
        compared += 1
        tb = open(os.path.join(d["base"], s + ".tsv"), "rb").read()
        th = open(os.path.join(d["head"], s + ".tsv"), "rb").read()
        if tb != th:
            diffs.append("%s: TSV differs" % s)
        jb, pb = clean(json.load(open(os.path.join(d["base"], s + ".json"))), False)
        jh, ph = clean(json.load(open(os.path.join(d["head"], s + ".json"))), True)
        for p in pb + ph:
            diffs.append("%s: %s" % (s, p))
        if json.dumps(jb) != json.dumps(jh):
            diffs.append("%s: JSON differs after removing allowed keys" % s)

    print("BAMs found: %d" % len(bams))
    print("samples compared: %d" % compared)
    print("samples with differences: %d" % len({x.split(":")[0] for x in diffs}))
    for x in diffs:
        print("DIFF " + x)
    if compared < len(bams) or diffs:
        print("FAIL")
        sys.exit(1)
    print("OK: 0 differences")


if __name__ == "__main__":
    main()
