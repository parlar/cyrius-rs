"""Small faults: checks beside compare.py, on the outputs it left (RESULT.md, section 3).

    python3 -P -B extra_checks.py OUT_DIR BIN_DIR

OUT_DIR holds old/ and fix1/ to fix5/ (settings 1 to 5 for old, fix4 and fix5, 1 and 3 for the others). fix5 is fix 1 with its
correction after the review. No read count is printed: decisive_reads is cut from the resolver lines, and numbers in console
lines are masked."""
import collections
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import BENCH, INSERTIONS, names  # noqa: E402

OUT, BIN = sys.argv[1], sys.argv[2]


def rec(build, setting, name):
    with open(f"{OUT}/{build}/{setting}/{name}/{name}.json") as fh:
        return json.load(fh)[name]


def console(build, setting, name):
    """What the caller wrote to the console, without time stamps, the build's own folder and the resolver's candidate lines."""
    d = f"{OUT}/{build}/{setting}/{name}"
    lines = []
    for f in ("stdout", "stderr"):
        with open(f"{d}/{f}") as fh:
            lines += [re.sub(r"^\[\S+Z ", "[", ln.rstrip()).replace(d, "DIR") for ln in fh]
    return [ln for ln in lines if "resolver: candidate" not in ln]


def without_qualities(name):
    """Whether any read in the file has no base qualities."""
    p = subprocess.Popen(["samtools", "view", f"{BENCH}/{name}_pgx_regions.bam"], stdout=subprocess.PIPE)
    found, seen = False, 0
    for ln in p.stdout:
        seen += 1
        found |= ln.split(b"\t")[10] == b"*"
    if p.wait() or not seen:
        raise SystemExit(f"{name}: samtools failed or the file is empty")
    return found


moved = elsewhere = 0
for s in "12345":
    for n in names():
        a, b = rec("old", s, n)["Variant_raw_count"], rec("fix5", s, n)["Variant_raw_count"]
        diff = {k for k in set(a) | set(b) if a.get(k) != b.get(k)}
        moved += bool(diff)
        elsewhere += bool(diff - set(INSERTIONS))
print(f"runs where a raw count differs: {moved}; where one other than the two insertions differs: {elsewhere}")

builds = ["old", "fix1", "fix2", "fix3", "fix4", "fix5"]
for p, q in zip(builds, builds[1:]):
    m = [n for n in names() if rec(p, "3", n)["Candidate_ranking"] != rec(q, "3", n)["Candidate_ranking"]]
    print(f"--candidate-ranking block differs, {p} -> {q}: {len(m)} files")

for copies in (2, 3):
    m = [n for n in names() if (rec("old", "1", n)["CNV_group"] or "").count("exon9hyb") == copies]
    named = [n for n in m if re.search(r"\*36\.00[45]", json.dumps(rec("fix5", "1", n)["Raw_star_allele"]))]
    print(f"{copies} converted copies: {len(m)} files {' '.join(m)}; with *36.004 or *36.005 in Raw_star_allele: {len(named)}")

with concurrent.futures.ThreadPoolExecutor(16) as ex:
    print(f"files holding a read without base qualities: {sum(ex.map(without_qualities, names()))} of {len(names())}")

for s in "12345":
    differ, kinds = [], collections.Counter()
    for n in names():
        a, b = console("old", s, n), console("fix5", s, n)
        if a != b:
            differ.append(n)
            kinds.update({re.sub(r"[\d.]+", "#", ln)[:110] for ln in set(a) ^ set(b)})
    print(f"console output differs, setting {s}: {len(differ)} files {' '.join(differ)}")
    for k, c in kinds.most_common(8):
        print(f"      in {c}: {k}")

for n in [n for n in names() if rec("old", "1", n)["Resolver_posterior"] is not None]:
    for b in ("old", "fix1", "fix5"):
        with tempfile.TemporaryDirectory() as d:
            r = subprocess.run([f"{BIN}/{b}.bin", "-i", f"{BENCH}/{n}_pgx_regions.bam", "-o", d, "--id", n],
                               capture_output=True, text=True, env=dict(os.environ, RUST_LOG="info"))
        for ln in (r.stderr + r.stdout).splitlines():
            if "resolver: candidate" in ln:
                print(f"resolver {n} {b}: {re.sub('.*resolver: candidate | decisive_reads=.*', '', ln)}")
