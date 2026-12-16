"""Small faults: checks beside compare.py, on the outputs it left (RESULT.md, section 3).

    python3 -P -B extra_checks.py OUT_DIR BIN_DIR

OUT_DIR holds old/ and fix1/ to fix4/ (setting 1 to 5 for old and fix4, 1 and 3 for the others). No read count is printed."""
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


moved = elsewhere = 0
for s in "12345":
    for n in names():
        a, b = rec("old", s, n)["Variant_raw_count"], rec("fix4", s, n)["Variant_raw_count"]
        diff = {k for k in set(a) | set(b) if a.get(k) != b.get(k)}
        moved += bool(diff)
        elsewhere += bool(diff - set(INSERTIONS))
print(f"runs where a raw count differs: {moved}; where one other than the two insertions differs: {elsewhere}")

builds = ["old", "fix1", "fix2", "fix3", "fix4"]
for p, q in zip(builds, builds[1:]):
    m = [n for n in names() if rec(p, "3", n)["Candidate_ranking"] != rec(q, "3", n)["Candidate_ranking"]]
    print(f"--candidate-ranking block differs, {p} -> {q}: {len(m)} files")

for copies in (2, 3):
    m = [n for n in names() if (rec("old", "1", n)["CNV_group"] or "").count("exon9hyb") == copies]
    print(f"{copies} converted copies: {len(m)} files {' '.join(m)}")

for n in [n for n in names() if rec("old", "1", n)["Resolver_posterior"] is not None]:
    for b in ("old", "fix1"):
        with tempfile.TemporaryDirectory() as d:
            r = subprocess.run([f"{BIN}/{b}.bin", "-i", f"{BENCH}/{n}_pgx_regions.bam", "-o", d, "--id", n],
                               capture_output=True, text=True, env=dict(os.environ, RUST_LOG="info"))
        for ln in (r.stderr + r.stdout).splitlines():
            if "resolver: candidate" in ln:
                print(f"resolver {n} {b}: {re.sub('.*resolver: candidate ', '', ln)}")
