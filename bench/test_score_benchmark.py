#!/usr/bin/env python3
"""Tests of bench/score_benchmark.py on hand-written records in a temporary folder.

No benchmark result is used, and the caller is not run.

    python3 -P -B bench/test_score_benchmark.py
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCORER = os.path.join(HERE, "score_benchmark.py")
BASE_COMMIT = "ecbba88"

# The scoring block as it was inside bench/run_benchmark.sh at the base commit (lines 67 to 129 there), pasted
# without a change. The new scorer must print the same report lines and give the same exit status.
OLD_BLOCK = r'''import json, os, re, sys

results_dir, truth_file = sys.argv[1:]

def normalize(diplotype):
    s = re.sub(r"\*[0-9.]+\((\*[0-9.]+)\)", r"\1", diplotype.strip())
    s = re.sub(r"(\*[0-9.]+)x(\d+)", lambda m: "+".join([m.group(1)] * int(m.group(2))), s)
    return "/".join(sorted(s.split("/")))

truth = {}
for line in open(truth_file):
    if line.startswith("#") or not line.strip():
        continue
    fields = line.rstrip("\n").split("\t")
    truth[fields[0]] = fields[1]

rows = []
for sample, expected in truth.items():
    status_path = os.path.join(results_dir, sample + ".status")
    status = open(status_path).read().strip() if os.path.exists(status_path) else "1"
    called = None
    if status == "NO_BAM":
        category = "NO_BAM"
    else:
        try:
            data = json.load(open(os.path.join(results_dir, sample + ".json")))
            called = data[sample].get("Genotype")
            readable = True
        except (OSError, ValueError, KeyError):
            readable = False
        if status != "0" or not readable:
            category = "ERROR"
        elif not called:
            category = "NO_CALL"
        else:
            options = [normalize(o) for o in called.split(";")]
            if normalize(expected) not in options:
                category = "WRONG"
            elif len(options) == 1:
                category = "EXACT"
            else:
                category = "AMBIGUOUS"
    rows.append((sample, called, expected, category))

print(f"{'Sample':<12} {'Called':<34} {'Truth':<26} Status")
print(f"{'------':<12} {'------':<34} {'-----':<26} ------")
for sample, called, expected, category in rows:
    if category != "EXACT":
        print(f"{sample:<12} {str(called):<34} {expected:<26} {category}")

counts = {c: sum(1 for r in rows if r[3] == c) for c in
          ["EXACT", "AMBIGUOUS", "WRONG", "NO_CALL", "ERROR", "NO_BAM"]}
scored = len(rows) - counts["NO_BAM"]
print()
print("=== Summary ===")
print(f"Exact:      {counts['EXACT']} / {scored}")
print(f"Ambiguous:  {counts['AMBIGUOUS']}  (truth is one of several reported genotypes)")
print(f"Wrong:      {counts['WRONG']}")
print(f"No call:    {counts['NO_CALL']}")
print(f"Error:      {counts['ERROR']}")
if counts["NO_BAM"]:
    print(f"No BAM:     {counts['NO_BAM']}")
sys.exit(1 if counts["ERROR"] else 0)
'''


class Folder:
    """A results folder and a truth file, written by hand."""

    def __init__(self, test):
        self.dir = tempfile.mkdtemp(prefix="score_test_")
        test.addCleanup(self.remove)
        self.results = os.path.join(self.dir, "results")
        os.mkdir(self.results)
        self.truth = os.path.join(self.dir, "truth.tsv")
        self.truth_rows = []

    def remove(self):
        for root, dirs, files in os.walk(self.dir, topdown=False):
            for f in files:
                os.unlink(os.path.join(root, f))
            for d in dirs:
                os.rmdir(os.path.join(root, d))
        os.rmdir(self.dir)

    def add(self, sample, truth, record=None, status="0", raw=None):
        """One truth sample. `record` is the sample's JSON record; `raw` is JSON text written as it is."""
        self.truth_rows.append((sample, truth))
        with open(os.path.join(self.results, sample + ".status"), "w") as fh:
            fh.write(status + "\n")
        if raw is not None:
            with open(os.path.join(self.results, sample + ".json"), "w") as fh:
                fh.write(raw)
        elif record is not None:
            with open(os.path.join(self.results, sample + ".json"), "w") as fh:
                json.dump({sample: record}, fh)

    def write_truth(self):
        with open(self.truth, "w") as fh:
            fh.write("# sample\tgenotype\n")
            for sample, truth in self.truth_rows:
                fh.write(f"{sample}\t{truth}\n")

    def new(self):
        self.write_truth()
        return subprocess.run([sys.executable, "-P", "-B", SCORER, self.results, self.truth],
                              capture_output=True, text=True)

    def old(self):
        self.write_truth()
        return subprocess.run([sys.executable, "-P", "-B", "-", self.results, self.truth],
                              input=OLD_BLOCK, capture_output=True, text=True)


def call(genotype, filt="PASS", **more):
    record = {"Genotype": genotype, "Filter": filt}
    record.update(more)
    return record


def table(stdout):
    """The table of outcomes by Filter: the row labels in order, and label -> the five counts."""
    lines = stdout.split("\n")
    start = lines.index("=== Outcomes by Filter ===")
    header = lines[start + 1].split()
    assert header == ["Filter", "EXACT", "AMBIGUOUS", "WRONG", "NO_CALL", "ERROR"], header
    order, rows = [], {}
    for line in lines[start + 2:]:
        if not line.strip():
            break
        parts = line.split()
        order.append(parts[0])
        rows[parts[0]] = [int(x) for x in parts[1:]]
        if parts[0] == "total":
            break
    return order, rows


class WrongPass(unittest.TestCase):
    def test_one_wrong_of_four_pass(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", call("*1/*4"))
        f.add("S3", "*2/*41", call("*2/*41"))
        f.add("S4", "*1/*10", call("*1/*36"))
        f.add("S5", "*1/*17", call("*1/*29", "Fuzzy_match"))
        f.add("S6", "*4/*5", call(None, None))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        lines = r.stdout.split("\n")
        self.assertIn("wrong PASS: 1 of 4 PASS", lines)
        self.assertEqual([l for l in lines if l.startswith("wrong PASS:")], ["wrong PASS: 1 of 4 PASS"])
        self.assertIn("wrong PASS samples: S4", lines)

    def test_every_call_right(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", call("*1/*4"))
        f.add("S3", "*2/*41", call("*2/*41"))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        lines = r.stdout.split("\n")
        self.assertIn("wrong PASS: 0 of 3 PASS", lines)
        self.assertEqual([l for l in lines if l.startswith("wrong PASS samples")], [])

    def test_an_ambiguous_pass_and_a_no_call_are_not_in_n(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", call("*1/*4;*4/*10", "PASS"))
        f.add("S3", "*1/*5", call(None, "PASS"))
        r = f.new()
        self.assertIn("wrong PASS: 0 of 1 PASS", r.stdout.split("\n"))


class Outcomes(unittest.TestCase):
    def test_haplotype_order_and_copies_written_two_ways(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*2/*1"))
        f.add("S2", "*1/*10x2", call("*1/*10+*10"))
        f.add("S3", "*1/*10+*10", call("*10x2/*1"))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("Exact:      3 / 3", r.stdout.split("\n"))

    def test_a_record_without_a_genotype_key_is_a_no_call(self):
        f = Folder(self)
        f.add("S1", "*1/*2", {"Filter": None})
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("No call:    1", r.stdout.split("\n"))
        self.assertIn("Exact:      0 / 1", r.stdout.split("\n"))

    def test_status_1_is_an_error_and_the_scorer_exits_with_1(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", call("*1/*4"), status="1")
        r = f.new()
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("Error:      1", r.stdout.split("\n"))
        self.assertIn("Exact:      1 / 2", r.stdout.split("\n"))

    def test_json_that_cannot_be_read_is_an_error(self):
        f = Folder(self)
        f.add("S1", "*1/*2", raw="{not json")
        f.add("S2", "*1/*4", raw="{}")
        f.add("S3", "*1/*5")
        r = f.new()
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("Error:      3", r.stdout.split("\n"))

    def test_without_an_error_the_scorer_exits_with_0(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*4"))
        f.add("S2", "*1/*4", call(None, None))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)

    def test_a_missing_bam_is_not_in_the_scored_total(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", status="NO_BAM")
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        lines = r.stdout.split("\n")
        self.assertIn("Exact:      1 / 1", lines)
        self.assertIn("No BAM:     1", lines)
        order, rows = table(r.stdout)
        self.assertEqual(rows["total"], [1, 0, 0, 0, 0])


class FilterTable(unittest.TestCase):
    def test_no_filter_key_and_filter_null_share_the_row_null(self):
        f = Folder(self)
        f.add("S1", "*1/*2", {"Genotype": "*1/*2"})
        f.add("S2", "*1/*4", {"Genotype": None, "Filter": None})
        f.add("S3", "*1/*5", call("*1/*5"))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        order, rows = table(r.stdout)
        self.assertEqual(order, ["PASS", "null", "total"])
        self.assertEqual(rows["null"], [1, 0, 0, 1, 0])
        self.assertEqual(rows["PASS"], [1, 0, 0, 0, 0])
        self.assertEqual(rows["total"], [2, 0, 0, 1, 0])

    def test_pass_first_then_null_then_the_rest_sorted_then_the_total(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2", "Zeta_filter"))
        f.add("S2", "*1/*4", call("*1/*5", "Alpha_filter"))
        f.add("S3", "*1/*5", call(None, None))
        f.add("S4", "*1/*6", call("*1/*6"))
        f.add("S5", "*1/*9", call("*1/*9;*9/*10", "More_than_one_possible_genotype"))
        f.add("S6", "*1/*10", call("*1/*10"), status="1")
        r = f.new()
        self.assertEqual(r.returncode, 1, r.stderr)
        order, rows = table(r.stdout)
        self.assertEqual(order, ["PASS", "null", "Alpha_filter", "More_than_one_possible_genotype", "Zeta_filter", "total"])
        self.assertEqual(rows["PASS"], [1, 0, 0, 0, 1])
        self.assertEqual(rows["null"], [0, 0, 0, 1, 0])
        self.assertEqual(rows["Alpha_filter"], [0, 0, 1, 0, 0])
        self.assertEqual(rows["More_than_one_possible_genotype"], [0, 1, 0, 0, 0])
        self.assertEqual(rows["Zeta_filter"], [1, 0, 0, 0, 0])
        self.assertEqual(rows["total"], [2, 1, 1, 1, 1])

    def test_a_filter_value_that_is_not_seen_has_no_row(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2", "Fuzzy_match"))
        order, rows = table(f.new().stdout)
        self.assertEqual(order, ["Fuzzy_match", "total"])


class Repair(unittest.TestCase):
    NOTE = {"kind": "add_one_copy", "variant": "g.42126611C>G", "count_from": 1, "count_to": 2, "alternatives": []}

    def test_three_groups_are_kept_apart(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2", Repair=self.NOTE))
        f.add("S2", "*1/*4", call("*1/*10", Repair=self.NOTE))
        f.add("S3", "*1/*5", call("*1/*5", Repair=None))
        f.add("S4", "*1/*6", call("*1/*6"))
        r = f.new()
        self.assertEqual(r.returncode, 0, r.stderr)
        lines = r.stdout.split("\n")
        self.assertIn("repaired: 2 of 3 records with the Repair key", lines)
        self.assertIn("of the repaired: EXACT 1, AMBIGUOUS 0, WRONG 1", lines)
        self.assertIn("records without the Repair key: 1", lines)

    def test_no_record_has_the_key(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2"))
        f.add("S2", "*1/*4", call("*1/*10"))
        r = f.new()
        lines = r.stdout.split("\n")
        self.assertIn("repaired: not available (no record has the Repair key)", lines)
        self.assertEqual([l for l in lines if l.startswith("repaired: ") and "not available" not in l], [])
        self.assertEqual([l for l in lines if l.startswith("of the repaired")], [])
        self.assertEqual([l for l in lines if l.startswith("records without the Repair key")], [])

    def test_every_record_has_the_key_and_none_is_repaired(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2", Repair=None))
        f.add("S2", "*1/*4", call("*1/*4", Repair=None))
        lines = f.new().stdout.split("\n")
        self.assertIn("repaired: 0 of 2 records with the Repair key", lines)
        self.assertIn("records without the Repair key: 0", lines)


class Provenance(unittest.TestCase):
    def test_the_builds_and_the_flags_seen_are_listed_with_their_counts(self):
        f = Folder(self)
        f.add("S1", "*1/*2", call("*1/*2", Tool_commit="aaaaaaa", Flags={"het_check": True, "fuzzy_match": True}))
        f.add("S2", "*1/*4", call("*1/*4", Tool_commit="aaaaaaa", Flags={"fuzzy_match": True, "het_check": True}))
        f.add("S3", "*1/*5", call("*1/*5", Tool_commit="bbbbbbb-dirty", Flags={"fuzzy_match": False, "het_check": True}))
        f.add("S4", "*1/*6", call("*1/*6"))
        lines = f.new().stdout.split("\n")
        self.assertIn('Tool_commit: "aaaaaaa"  (2 records)', lines)
        self.assertIn('Tool_commit: "bbbbbbb-dirty"  (1 records)', lines)
        self.assertIn("Tool_commit: (no Tool_commit key)  (1 records)", lines)
        self.assertIn('Flags: {"fuzzy_match": true, "het_check": true}  (2 records)', lines)
        self.assertIn('Flags: {"fuzzy_match": false, "het_check": true}  (1 records)', lines)
        self.assertIn("Flags: (no Flags key)  (1 records)", lines)


class OldAndNew(unittest.TestCase):
    def one_of_each(self, with_error):
        f = Folder(self)
        f.add("EXACT1", "*1/*2", call("*2/*1"))
        f.add("AMBIG1", "*1/*4", call("*1/*4;*4/*10", "More_than_one_possible_genotype"))
        f.add("WRONG1", "*1/*10", call("*1/*36"))
        f.add("NOCALL1", "*4/*5", call(None, None))
        f.add("NOBAM1", "*1/*41", status="NO_BAM")
        f.add("PARENT1", "*2(*45)/*17", call("*17/*45"))
        if with_error:
            f.add("ERROR1", "*1/*17", call("*1/*17"), status="1")
            f.add("ERROR2", "*1/*29", raw="{}")
        return f

    def check(self, with_error, status):
        f = self.one_of_each(with_error)
        old, new = f.old(), f.new()
        # The old block must really have run: an empty text is the start of every text.
        self.assertEqual(old.stderr, "")
        self.assertIn("=== Summary ===", old.stdout)
        self.assertIn("No BAM:     1", old.stdout.split("\n"))
        self.assertEqual(old.returncode, status)
        self.assertEqual(new.returncode, old.returncode, new.stderr)
        self.assertTrue(old.stdout.endswith("\n"))
        self.assertEqual(new.stdout[:len(old.stdout)], old.stdout)
        self.assertGreater(len(new.stdout), len(old.stdout))

    def test_the_old_report_lines_and_the_exit_status_with_an_error(self):
        self.check(True, 1)

    def test_the_old_report_lines_and_the_exit_status_without_an_error(self):
        self.check(False, 0)

    def test_the_pasted_block_is_the_block_of_the_base_commit(self):
        try:
            shown = subprocess.run(["git", "-C", HERE, "show", f"{BASE_COMMIT}:bench/run_benchmark.sh"],
                                   capture_output=True, text=True)
        except OSError as e:
            self.skipTest(f"git cannot be run: {e}")
        if shown.returncode != 0:
            self.skipTest(f"git cannot show {BASE_COMMIT}:bench/run_benchmark.sh here")
        lines = shown.stdout.split("\n")
        self.assertEqual(lines[65], "python3 - \"$RESULTS_DIR\" \"$TRUTH_FILE\" <<'EOF' || status=$?")
        self.assertEqual(lines[129], "EOF")
        self.assertEqual("\n".join(lines[66:129]) + "\n", OLD_BLOCK)


if __name__ == "__main__":
    unittest.main()
