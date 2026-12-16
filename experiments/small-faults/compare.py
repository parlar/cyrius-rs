"""Small faults: run builds of the caller on the benchmark and compare them (PLAN.md, section 3).

    python3 -P -B compare.py run --bin BIN --out DIR [--settings 1] [--workers 16]
    python3 -P -B compare.py compare --old DIR --new DIR --step 1|2|3|4|all [--settings 1] --report FILE

Nothing but names, key names and the values of SHOWN is printed. No read count is printed."""
import argparse
import concurrent.futures
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SIX = os.path.join(HERE, "..", "six-trust")
BENCH = "/home/parlar_ai/dev/pdx_caller/data/benchmark"
NEVER = {"NA07056", "NA21781", "HG00423"}
SHOWN = ("Genotype", "Filter", "Confidence", "Call_info", "CNV_group")
IGNORED = {"Tool_commit"}
INSERTIONS = ("g.42128936-42128937insGGGGCGAAAGGGGCGAAA", "g.42128936-42128937insGGGGCGAAA")
SETTINGS = {
    "1": [],
    "2": ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"],
    "3": ["--candidate-ranking", "--kmer-validation", "--clip-evidence", "--d7-depth", "--het-check", "--phase-disambiguate"],
    "4": ["--strand-bias-all", "--changepoint-hybrid", "--hmm-cnv", "--phase-readpair", "--spacer-cn-check",
          "--consistency-check"],
    "5": ["--no-fuzzy-match", "--no-phase-disambiguate", "--print", "--haplotype-info", "--population-info"],
}


def names():
    with open(os.path.join(SIX, "files_B.txt")) as fh:
        got = [ln.split()[0] for ln in fh if ln.strip() and not ln.startswith("#")]
    keep = [n for n in got if n not in NEVER]
    if len(got) != 117 or len(keep) != 114:
        raise SystemExit(f"expected 117 names and 114 kept, got {len(got)} and {len(keep)}")
    return keep


def run_one(job):
    binary, setting, name, out = job
    d = os.path.join(out, setting, name)
    if os.path.exists(os.path.join(d, "exit")):
        return 0
    os.makedirs(d, exist_ok=True)
    cmd = [binary, "-i", f"{BENCH}/{name}_pgx_regions.bam", "-o", d, "--id", name] + SETTINGS[setting]
    with open(os.path.join(d, "stdout"), "wb") as so, open(os.path.join(d, "stderr"), "wb") as se:
        code = subprocess.run(cmd, stdout=so, stderr=se, timeout=1800).returncode
    with open(os.path.join(d, "exit"), "w") as fh:
        fh.write(str(code))
    return code


def cmd_run(a):
    jobs = [(os.path.abspath(a.bin), s, n, os.path.abspath(a.out)) for s in a.settings.split(",") for n in names()]
    with concurrent.futures.ThreadPoolExecutor(a.workers) as ex:
        codes = list(ex.map(run_one, jobs))
    print(f"{len(codes)} runs, {sum(c != 0 for c in codes)} with an exit status other than 0")
    return int(any(codes))


def load(root, setting, name):
    d = os.path.join(root, setting, name)
    with open(os.path.join(d, "exit")) as fh:
        if fh.read().strip() != "0":
            raise SystemExit(f"{d}: the caller failed")
    found = [f for f in os.listdir(d) if f.endswith(".json")]
    if len(found) != 1:
        raise SystemExit(f"{d}: expected one JSON file, found {found}")
    with open(os.path.join(d, found[0])) as fh:
        rec = json.load(fh)[name]
    tsv = [f for f in os.listdir(d) if f.endswith(".tsv")]
    if len(tsv) != 1:
        raise SystemExit(f"{d}: expected one TSV file, found {tsv}")
    with open(os.path.join(d, tsv[0])) as fh:
        rec["(TSV file)"] = fh.read()
    for k in SHOWN + ("Resolver_posterior", "Variant_raw_count"):
        if k not in rec:
            raise SystemExit(f"{d}: no key {k}; a comparison without it would pass for nothing")
    if not all(v in rec["Variant_raw_count"] for v in INSERTIONS):
        raise SystemExit(f"{d}: the two insertions are not in Variant_raw_count")
    return rec


def could_change(step, old, new):
    """Whether the plan allows this file to change at this step."""
    if step == "1":
        return old["Resolver_posterior"] is not None or new["Resolver_posterior"] is not None
    if step == "2":
        return False
    if step == "3":
        return any(old["Variant_raw_count"][v] != new["Variant_raw_count"][v] for v in INSERTIONS)
    if step == "4":
        return (old["CNV_group"] or "").count("exon9hyb") >= 2
    return any(could_change(s, old, new) for s in "1234")


def cmd_compare(a):
    lines, faults, total = [], 0, 0
    for s in a.settings.split(","):
        n_could = n_diff = n_call = 0
        for name in names():
            total += 1
            old, new = load(a.old, s, name), load(a.new, s, name)
            keys = sorted(k for k in set(old) | set(new) if k not in IGNORED and old.get(k, "-") != new.get(k, "-"))
            could = could_change(a.step, old, new)
            n_could += could
            if not keys:
                continue
            n_diff += 1
            moved = [k for k in SHOWN if old[k] != new[k]]
            n_call += "Genotype" in moved or "Filter" in moved
            faults += not could
            lines.append(f"  {name}: {'allowed' if could else 'NOT ALLOWED'}; keys {', '.join(keys)}")
            lines += [f"      {k}: {old[k]} -> {new[k]}" for k in moved]
        lines.append(f"setting {s}: 114 files; could change {n_could}; differ {n_diff}; Genotype or Filter differs {n_call}")
    head = [f"step {a.step}: {os.path.basename(a.old)} -> {os.path.basename(a.new)}", f"{total} pairs compared",
            f"differences that the plan does not allow: {faults}", ""]
    text = "\n".join(head + lines) + "\n"
    with open(a.report, "w") as fh:
        fh.write(text)
    print(text)
    return int(faults > 0)


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--bin", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--settings", default="1")
    r.add_argument("--workers", type=int, default=16)
    c = sub.add_parser("compare")
    c.add_argument("--old", required=True)
    c.add_argument("--new", required=True)
    c.add_argument("--step", required=True, choices=["1", "2", "3", "4", "all"])
    c.add_argument("--settings", default="1")
    c.add_argument("--report", required=True)
    a = p.parse_args()
    return cmd_run(a) if a.cmd == "run" else cmd_compare(a)


if __name__ == "__main__":
    sys.exit(main())
