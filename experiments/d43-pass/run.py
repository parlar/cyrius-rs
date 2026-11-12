#!/usr/bin/env python3
"""D43 PASS test (plan docs/superpowers/plans/2026-11-12-d43-pass-test.md): run script, controls, catch part.

Subcommands: check (pre-run controls C1-C4), run (once; check, then the benchmark run, counting C5, verdict),
p1 (exact-binomial power table), p2 (made-up swap/twin through evidence_numbers).
Every path is an option so the tests can point at tmp files. Made-up data only in the tests.
"""
import argparse
import csv
import datetime
import hashlib
import json
import math
import statistics
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
CRATE = REPO / "cyrius-rs"
ZN_TESTS = REPO / "experiments" / "zone-noise" / "tests"

Q_SHA256 = "dca1d790a167a65c586d5a234d4d23c4526aaeff9e9929e34724ec256982503e"
BASE_COMMIT = "45ef97c"
EXTRA_SAMPLE = "HG00423"
DEFAULT_BENCH = Path("/home/parlar_ai/dev/cyrius-rs/benchmark")
DEFAULT_BINARY = REPO / "cyrius-rs" / "target" / "release" / "cyrius-rs"
DEFAULT_NUMBERS = REPO / "cyrius-rs" / "target" / "release" / "examples" / "evidence_numbers"
FLAGS = ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check", "--evidence-table"]
MIN_J = 40
P1_SHARES = (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4))
P1_NS = (284, 380, 438)
P1_SWAP_MIN = 0.99
P1_HALF_MAX = 0.01
P1_PLAN = {  # (share, n) -> value to 4 decimals, from plan section 8
    **{(s, n): 1.0 for s in (Fraction(1, 4), Fraction(3, 4)) for n in P1_NS},
    (Fraction(1, 2), 284): 0.0013, (Fraction(1, 2), 380): 0.0011, (Fraction(1, 2), 438): 0.0011,
}
P2_SEEDS = (20261401, 20261402, 20261404, 20261405)
P2_TABLE = {  # seed: ((swap k, n, n_gb), (twin k, n, n_gb)), plan section 8
    20261401: ((95, 385, 385), (182, 380, 380)),
    20261402: ((107, 357, 357), (206, 384, 384)),
    20261404: ((99, 383, 383), (179, 388, 388)),
    20261405: ((106, 399, 399), (177, 353, 353)),
}
FROZEN_JSON = CRATE / "data" / "evidence_frozen_d43.json"
REGION_BED = CRATE / "data" / "CYP2D6_region_38.bed"
SITE_FILE = CRATE / "data" / "CYP2D6_SNP_38.txt"


# ---------------------------------------------------------------- helpers

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def git_head(repo):
    r = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else "unknown"


def read_q(path):
    """Rows of q_samples.tsv as a list of dicts."""
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def frozen_constants(path=FROZEN_JSON):
    d = json.loads(Path(path).read_text())
    return {"b_ref": float(d["b_ref"]), "s_star": float(d["s_star"]), "cut": float(d["cut"])}


def z_prime(k, n, b_ref, s_star):
    return ((2 * k - n) / math.sqrt(n) - b_ref) / s_star


def does_not_fit(k, n, consts, cut=None):
    cut = consts["cut"] if cut is None else cut
    return abs(z_prime(k, n, consts["b_ref"], consts["s_star"])) > cut


# ---------------------------------------------------------------- controls C1-C4, C6

def check_pins(pins):
    r = subprocess.run(["sha256sum", "-c", "--quiet", str(pins)], capture_output=True, text=True)
    ok = r.returncode == 0 and r.stdout == "" and r.stderr == ""
    return ok, "sha256sum -c --quiet printed nothing" if ok else f"rc={r.returncode} {r.stdout.strip()} {r.stderr.strip()}"


def check_list(qfile, expected=Q_SHA256):
    got = sha256_file(qfile)
    return got == expected, f"sha256 {got}" + ("" if got == expected else f" != {expected}")


def check_once(ledger):
    p = Path(ledger)
    if p.exists():
        for line in p.read_text().splitlines():
            if line.split("\t")[0] == "started":
                return False, f"{ledger} already holds a started line"
    return True, "no started line in the ledger"


def check_nocaller(repo=REPO, base=BASE_COMMIT):
    r = subprocess.run(["git", "-C", str(repo), "diff", "--stat", f"{base}..HEAD", "--", "cyrius-rs/"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return False, f"git diff failed: {r.stderr.strip()}"
    return r.stdout.strip() == "", "no change under cyrius-rs/" if r.stdout.strip() == "" else r.stdout.strip()


def run_checks(pins, qfile, ledger, repo, base, q_sha=Q_SHA256):
    """[(name, ok, message)] for C1-C4."""
    out = []
    for name, fn in (("C1 pins", lambda: check_pins(pins)), ("C2 list", lambda: check_list(qfile, q_sha)),
                     ("C3 once", lambda: check_once(ledger)), ("C4 no caller change", lambda: check_nocaller(repo, base))):
        ok, msg = fn()
        out.append((name, ok, msg))
    return out


def refuse_foreign(samples, q_samples):
    """C6: raise ValueError if any sample is not in Q or HG00423. Nothing is run before this is called."""
    allowed = set(q_samples) | {EXTRA_SAMPLE}
    foreign = [s for s in samples if s not in allowed]
    if foreign:
        raise ValueError(f"C6 scope: refusing samples not in Q or {EXTRA_SAMPLE}: {foreign}")


# ---------------------------------------------------------------- counting C5 and verdict

def count(blocks):
    """blocks: {sample: the sample's Evidence block, or None if the JSON/Evidence is missing}. Only Q samples count."""
    judged = 0
    alarms = 0
    not_judged = []
    failures = []
    for sample, ev in blocks.items():
        if sample == EXTRA_SAMPLE:
            continue
        if not isinstance(ev, dict):
            failures.append((sample, "JSON or Evidence missing"))
            continue
        if ev.get("status") == "error":
            failures.append((sample, f"error block: {ev.get('error')}"))
            continue
        row = next((r for r in ev.get("rows", []) if r.get("name") == "zone_D43"), None)
        if row is None:
            failures.append((sample, "no zone_D43 row"))
            continue
        if row.get("judged") is True:
            judged += 1
            if row.get("status") == "does_not_fit":
                alarms += 1
        else:
            not_judged.append((sample, row.get("reason")))
    return {"J": judged, "A": alarms, "not_judged": not_judged, "failures": failures}


def verdict(J, A, p1_ok, p2_ok, controls_ok, failures):
    """Plan section 7. J >= 40, A <= 1 but P1 or P2 false -> "no result": the catch part failing means the rule is broken."""
    if not controls_ok or failures:
        return "no result"
    if J < MIN_J:
        return "inconclusive"
    if A >= 2:
        return "No"
    if p1_ok and p2_ok:
        return "Yes"
    return "no result"


# ---------------------------------------------------------------- P1

def flag_probability(n, share, consts):
    """Exact P(|z'| > cut) for k ~ Binomial(n, share). share is a Fraction; the sum is exact until the final float."""
    tot = Fraction(0)
    for k in range(n + 1):
        if does_not_fit(k, n, consts):
            tot += math.comb(n, k) * share ** k * (1 - share) ** (n - k)
    return float(tot)


def p1(consts):
    """(ok, table rows [(share, n, value)])."""
    rows = []
    ok = True
    for share in P1_SHARES:
        for n in P1_NS:
            v = flag_probability(n, share, consts)
            rows.append((share, n, v))
            if share == Fraction(1, 2):
                ok = ok and v <= P1_HALF_MAX
            else:
                ok = ok and v >= P1_SWAP_MIN
            ok = ok and round(v, 4) == P1_PLAN[(share, n)]
    return ok, rows


# ---------------------------------------------------------------- P2

def build_p2_bams(tmp, seeds=P2_SEEDS):
    """{seed: (swap bam, twin bam)} written in tmp (made-up data)."""
    for p in (str(ZN_TESTS),):
        if p not in sys.path:
            sys.path.insert(0, p)
    import madeup_cohort as mc
    layout = mc.locus_layout(SITE_FILE)
    seg = {4: 1.5, 5: 1.5, 6: 1.5}
    sc = {4: 1 / 3, 5: 1 / 3, 6: 1 / 3}
    out = {}
    for seed in seeds:
        swap = mc.write_locus_sample(tmp, f"p2_swap_{seed}", layout=layout, seed=seed, q=0.75, control_bed=REGION_BED,
                                     control_depth=40, segment_depth=seg, d6_segment_scale=sc)
        twin = mc.write_locus_sample(tmp, f"p2_twin_{seed}", layout=layout, seed=seed, q=0.75, control_bed=REGION_BED,
                                     control_depth=40)
        out[seed] = (swap, twin)
    return out


def d43_numbers(numbers_bin, bam):
    r = subprocess.run([str(numbers_bin), "--made-up", "--bam", str(bam)], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"evidence_numbers failed ({r.returncode}): {r.stderr}")
    c = json.loads(r.stdout)["cells"]["D43"]
    return c["k"], c["n"], c["n_gb"]


def p2(numbers_bin, consts, cut=None, seeds=P2_SEEDS):
    """(ok, rows [(seed, kind, (k,n,n_gb), z', does_not_fit, ok)])."""
    rows = []
    ok = True
    with tempfile.TemporaryDirectory(prefix="d43_p2_") as tmp:
        bams = build_p2_bams(Path(tmp), seeds)
        for seed in seeds:
            for kind, bam, expect in (("swap", bams[seed][0], P2_TABLE[seed][0]), ("twin", bams[seed][1], P2_TABLE[seed][1])):
                got = d43_numbers(numbers_bin, bam)
                zp = z_prime(got[0], got[1], consts["b_ref"], consts["s_star"])
                flagged = does_not_fit(got[0], got[1], consts, cut)
                row_ok = got == expect and flagged == (kind == "swap")
                ok = ok and row_ok
                rows.append((seed, kind, got, zp, flagged, row_ok))
    return ok, rows


# ---------------------------------------------------------------- run

def z_stats(blocks):
    """Mean and sd of z' over the judged Q rows (shown only)."""
    zs = []
    for s, ev in blocks.items():
        if s == EXTRA_SAMPLE or not isinstance(ev, dict):
            continue
        for r in ev.get("rows", []):
            if r.get("name") == "zone_D43" and r.get("judged") is True and "z_prime" in r.get("measured", {}):
                zs.append(r["measured"]["z_prime"])
    if not zs:
        return {"n": 0, "mean": None, "sd": None, "mean_flag": False}
    mean = statistics.fmean(zs)
    sd = statistics.stdev(zs) if len(zs) > 1 else None
    return {"n": len(zs), "mean": mean, "sd": sd, "mean_flag": abs(mean) > 0.5}


def do_run(opts):
    """Returns the exit code. check first; nothing is written before it passes."""
    checks = run_checks(opts.pins, opts.q_samples, opts.ledger, opts.repo, opts.base, opts.q_sha256)
    for name, ok, msg in checks:
        print(f"{name}: {'ok' if ok else 'FAIL'} - {msg}")
    if not all(ok for _, ok, _ in checks):
        print("run stopped: a control failed", file=sys.stderr)
        return 1
    q_rows = read_q(opts.q_samples)
    q_names = [r["sample"] for r in q_rows]
    q_call = {r["sample"]: r["call"] for r in q_rows}
    samples = q_names + [EXTRA_SAMPLE]
    try:
        refuse_foreign(samples, q_names)
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    consts = frozen_constants(opts.frozen)
    binary = Path(opts.binary)
    out = Path(opts.out)
    out.mkdir(parents=True, exist_ok=True)
    ledger = Path(opts.ledger)
    ledger.parent.mkdir(parents=True, exist_ok=True)
    head = git_head(opts.repo)
    with open(ledger, "a") as fh:
        fh.write(f"started\t{head}\t{sha256_file(binary)}\t{utc_now()}\n")
    blocks = {}
    call_changed = {}
    for s in samples:
        bam = Path(opts.bench) / f"{s}_pgx_regions.bam"
        cmd = [str(binary), "-i", str(bam), "-o", str(out), "--id", s] + FLAGS
        r = subprocess.run(cmd, capture_output=True, text=True)
        ev, call = None, None
        if r.returncode == 0:
            try:
                rec = json.loads((out / f"{s}.json").read_text())[s]
                ev, call = rec.get("Evidence"), rec.get("Genotype")
            except (OSError, ValueError, KeyError):
                ev = None
        else:
            print(f"{s}: cyrius-rs exited {r.returncode}: {r.stderr.strip()[:300]}", file=sys.stderr)
        blocks[s] = ev
        call_changed[s] = (call != q_call[s]) if s in q_call else ""
    c = count(blocks)
    p1_ok, p1_rows = p1(consts)
    p2_ok, p2_rows = p2(opts.numbers, consts)
    v = verdict(c["J"], c["A"], p1_ok, p2_ok, True, c["failures"])
    with open(out / "results.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "in_q", "call_changed", "judged", "status", "k", "n", "n_gb", "z_prime", "reason"])
        for s in samples:
            ev = blocks[s]
            row = next((r for r in (ev or {}).get("rows", []) if r.get("name") == "zone_D43"), None) if isinstance(ev, dict) else None
            m = (row or {}).get("measured", {}) or {}
            w.writerow([s, s in q_call, call_changed[s], (row or {}).get("judged", ""), (row or {}).get("status", "missing"),
                        m.get("k", ""), m.get("n", ""), m.get("n_gb", ""), m.get("z_prime", ""), (row or {}).get("reason", "")])
    summary = {
        "J": c["J"], "A": c["A"], "not_judged": c["not_judged"], "failures": c["failures"],
        "HG00423_evidence": blocks.get(EXTRA_SAMPLE),
        "p1": p1_ok, "p2": p2_ok,
        "controls": {name: ok for name, ok, _ in checks},
        "verdict": v, "z_prime": z_stats(blocks),
        "calls_changed": [s for s in q_names if call_changed[s]],
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
    with open(ledger, "a") as fh:
        fh.write(f"finished\t{head}\t{v}\t{utc_now()}\n")
    print(f"J={c['J']} A={c['A']} failures={len(c['failures'])} p1={p1_ok} p2={p2_ok} verdict={v}")
    return 0


# ---------------------------------------------------------------- CLI

def add_common(p):
    p.add_argument("--pins", default=str(HERE / "bam_pins.sha256"))
    p.add_argument("--q-samples", default=str(HERE / "q_samples.tsv"))
    p.add_argument("--q-sha256", default=Q_SHA256)
    p.add_argument("--ledger", default=str(HERE / "ledger.tsv"))
    p.add_argument("--repo", default=str(REPO))
    p.add_argument("--base", default=BASE_COMMIT)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    add_common(sub.add_parser("check"))
    pr = sub.add_parser("run")
    add_common(pr)
    pr.add_argument("--bench", default=str(DEFAULT_BENCH))
    pr.add_argument("--binary", default=str(DEFAULT_BINARY))
    pr.add_argument("--numbers", default=str(DEFAULT_NUMBERS))
    pr.add_argument("--out", default=str(HERE / "out"))
    pr.add_argument("--frozen", default=str(FROZEN_JSON))
    sub.add_parser("p1").add_argument("--frozen", default=str(FROZEN_JSON))
    pp = sub.add_parser("p2")
    pp.add_argument("--frozen", default=str(FROZEN_JSON))
    pp.add_argument("--numbers", default=str(DEFAULT_NUMBERS))
    pp.add_argument("--cut", type=float, default=None, help="override the frozen cut (mutation check only)")
    a = ap.parse_args(argv)

    if a.cmd == "check":
        res = run_checks(a.pins, a.q_samples, a.ledger, a.repo, a.base, a.q_sha256)
        for name, ok, msg in res:
            print(f"{name}: {'ok' if ok else 'FAIL'} - {msg}")
        return 0 if all(ok for _, ok, _ in res) else 1
    if a.cmd == "run":
        return do_run(a)
    consts = frozen_constants(a.frozen)
    if a.cmd == "p1":
        ok, rows = p1(consts)
        print("share\tn\tP(flag)")
        for share, n, v in rows:
            print(f"{float(share):.2f}\t{n}\t{v:.4f}")
        print(f"P1 {'holds' if ok else 'FAILS'}")
        return 0 if ok else 1
    ok, rows = p2(a.numbers, consts, a.cut)
    print("seed\tkind\tk,n,n_gb\tz'\tdoes_not_fit\trow_ok")
    for seed, kind, got, zp, flagged, row_ok in rows:
        print(f"{seed}\t{kind}\t{got[0]},{got[1]},{got[2]}\t{zp:.2f}\t{flagged}\t{row_ok}")
    print(f"P2 {'holds' if ok else 'FAILS'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
