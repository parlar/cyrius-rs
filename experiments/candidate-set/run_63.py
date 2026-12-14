"""Run the caller on the 63 samples of the plan (docs/superpowers/plans/2026-12-11-diplotype-list.md, Task 8). No verdict is read.

    python3 -P -B run_63.py OLD_BIN NEW_BIN OUT_ROOT

Writes OUT_ROOT/old_noflag (the old build), new_noflag, new_flag_a and new_flag_b (the new build, the last two with
--diplotype-list). It prints file counts only.
"""
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
Q_SAMPLES = os.path.join(HERE, "..", "d43-pass", "q_samples.tsv")
BENCH = "/home/parlar_ai/dev/cyrius-rs/benchmark"          # read only
FLAGS = ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"]
NEVER = ("NA07056", "NA21781", "HG00423")                   # never used, in any step
BANNED = ("--evidence-table", "--zone-filter")


def samples():
    with open(Q_SAMPLES) as fh:
        out = [r["sample"] for r in csv.DictReader(fh, delimiter="\t") if r["sample"] != "NA07056"]
    assert len(out) == 63 and len(set(out)) == 63, len(out)
    assert not set(out) & set(NEVER), "a barred sample is in the list"
    return out


def run(binary, out_dir, extra):
    cmd_tail = FLAGS + extra
    assert not set(cmd_tail) & set(BANNED), cmd_tail
    os.makedirs(out_dir, exist_ok=False)                    # a run never writes over an earlier one
    failed = []
    for s in samples():
        bam = os.path.join(BENCH, f"{s}_pgx_regions.bam")
        r = subprocess.run([binary, "-i", bam, "-o", out_dir, "--id", s] + cmd_tail, capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(os.path.join(out_dir, s + ".json")):
            failed.append(s)
    n = len([f for f in os.listdir(out_dir) if f.endswith(".json")])
    print(f"{os.path.basename(out_dir)}: {n} JSON files, {len(failed)} failed {failed}")
    return not failed


def main(argv):
    if len(argv) != 4:
        print(__doc__)
        return 2
    old_bin, new_bin, root = argv[1:]
    ok = run(old_bin, os.path.join(root, "old_noflag"), [])
    ok &= run(new_bin, os.path.join(root, "new_noflag"), [])
    ok &= run(new_bin, os.path.join(root, "new_flag_a"), ["--diplotype-list"])
    ok &= run(new_bin, os.path.join(root, "new_flag_b"), ["--diplotype-list"])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
