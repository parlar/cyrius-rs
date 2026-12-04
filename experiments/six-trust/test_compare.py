"""Tests of compare.py on hand-written records. No caller is run and no real file is read.

    python3 -P -B test_compare.py

Each test builds two small output folders ("old" and "new") in a temporary folder and runs the rule of section 6
on them. Most tests break one thing and assert that the comparison fails: a rule that cannot fail shows nothing."""
import contextlib
import copy
import io
import json
import os
import stat
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare  # noqa: E402

NAMES_B = ["b1", "b2"]
NAMES_S = ["s1", "s2"]
SETTINGS = "1,2"
STAMP_OLD, STAMP_NEW = "aaaaaaa", "bbbbbbb"
SECRET = "3,40"          # stands for a read count: it must never be printed


def record(stamp, genotype="*1/*2"):
    """One sample record with the shape of the caller's output, in key order."""
    return [("Coverage_MAD", 0.05), ("Total_CN", 4), ("Spacer_CN", 2), ("CNV_group", "cn2"), ("Genotype", genotype),
            ("Filter", "PASS"), ("Call_info", "unique_match"), ("Variant_raw_count", [("g.1A>T", SECRET), ("g.2C>G", "0,41")]),
            ("Tool_version", "1.0.5"), ("Tool_commit", stamp), ("Flags", [("fuzzy_match", True), ("het_check", False)])]


def dumps(pairs):
    """JSON text of nested (key, value) lists, keeping the order; a Raw value is written as it is."""
    def enc(v):
        if isinstance(v, Raw):
            return v.text
        if isinstance(v, list) and v and all(isinstance(x, tuple) and len(x) == 2 for x in v):
            return "{" + ",".join(json.dumps(k) + ":" + enc(x) for k, x in v) + "}"
        if isinstance(v, list):
            return "[" + ",".join(enc(x) for x in v) + "]"
        return json.dumps(v)
    return enc(pairs)


class Raw:
    def __init__(self, text):
        self.text = text


def put(path, content):
    with open(path, "wb" if isinstance(content, bytes) else "w") as fh:
        fh.write(content)


def setv(pairs, key, value):
    return [(k, value if k == key else v) for k, v in pairs]


def insert_after(pairs, key, new):
    out = []
    for k, v in pairs:
        out.append((k, v))
        if k == key:
            out.append(new)
    return out


class Tree:
    """One build's output folder: {(set, setting, name): {"rec": pairs, "tsv": bytes, "stdout": bytes, "exit": text}}."""

    def __init__(self, root, label, stamp, sha):
        self.root, self.stamp = os.path.join(root, label), stamp
        self.runs = {}
        for set_, names in (("B", NAMES_B), ("S", NAMES_S)):
            for setting in SETTINGS.split(","):
                for n in names:
                    self.runs[(set_, setting, n)] = {"rec": record(stamp), "tsv": b"Sample\tGenotype\n" + n.encode() + b"\t*1/*2\n",
                                                     "stdout": b"", "exit": "0", "extra": {}}
        self.manifest = {"label": label, "binary": "/x/" + label, "binary sha256": sha, "version text": "BCyrius 1.0.5 (" + stamp + ")",
                         "sets": ["B", "S"], "settings": SETTINGS.split(","), "s part": None, "complete": True}

    def write(self):
        for (set_, setting, n), r in self.runs.items():
            d = os.path.join(self.root, set_, setting, n)
            os.makedirs(d, exist_ok=True)
            if r["rec"] is not None:
                text = r["rec"] if isinstance(r["rec"], str) else "{" + json.dumps(n) + ":" + dumps(r["rec"]) + "}"
                put(os.path.join(d, n + ".json"), text)
            put(os.path.join(d, n + ".tsv"), r["tsv"])
            put(os.path.join(d, "stdout"), r["stdout"])
            if r["exit"] is not None:
                put(os.path.join(d, "exit"), r["exit"])
            for f, content in r["extra"].items():
                put(os.path.join(d, f), content)
        put(os.path.join(self.root, "MANIFEST.json"), json.dumps(self.manifest))
        return self.root


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        t = self.tmp.name
        put(os.path.join(t, "B.txt"), "# test list\n" + "\n".join(NAMES_B) + "\n")
        put(os.path.join(t, "S.tsv"), "# test list\ntag\treads\tproper\n" + "".join(f"{n}\t10\t1.0\n" for n in NAMES_S))
        self._lists = (compare.LIST_B, compare.LIST_S)
        compare.LIST_B, compare.LIST_S = os.path.join(t, "B.txt"), os.path.join(t, "S.tsv")
        self.old = Tree(t, "old", STAMP_OLD, "1" * 64)
        self.new = Tree(t, "new", STAMP_NEW, "2" * 64)

    def tearDown(self):
        compare.LIST_B, compare.LIST_S = self._lists
        self.tmp.cleanup()

    def run_compare(self, new_keys="", expect=8, old_stamp=STAMP_OLD, new_stamp=STAMP_NEW, extra=()):
        argv = ["compare", "--old", self.old.write(), "--new", self.new.write(), "--old-stamp", old_stamp, "--new-stamp", new_stamp,
                "--new-keys", new_keys, "--expect", str(expect), "--sets", "B,S", "--settings", SETTINGS] + list(extra)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = compare.main(argv)
        return rc, buf.getvalue()

    def each_new(self, fn):
        for r in self.new.runs.values():
            r["rec"] = fn(r["rec"])

    def one_new(self, key=("S", "2", "s2")):
        return self.new.runs[key]


class Passes(Base):
    def test_two_builds_with_their_own_stamps_and_nothing_else_different(self):
        rc, out = self.run_compare()
        self.assertEqual(rc, 0, out)
        self.assertIn("runs compared: 8 (the plan gives 8); identical: 8; differing: 0", out)
        self.assertIn("RESULT: no difference", out)

    def test_one_binary_run_twice(self):
        self.new = Tree(self.tmp.name, "again", STAMP_OLD, "1" * 64)
        rc, out = self.run_compare(new_stamp=STAMP_OLD, extra=["--same-binary"])
        self.assertEqual(rc, 0, out)

    def test_a_simulated_file_that_fails_in_both_builds_is_named_in_the_result(self):
        # the plan: listed by name; only on the benchmark files the expected number is 0
        for t in (self.old, self.new):
            t.runs[("S", "1", "s1")]["exit"] = "1"
        rc, out = self.run_compare()
        self.assertEqual(rc, 0, out)
        self.assertIn("exit status other than 0: 1: S/1/s1", out)
        self.assertIn("NOTE: 1 runs end with an exit status other than 0 in both builds", out)

    def test_expected_new_keys_at_the_end_in_order(self):
        self.each_new(lambda rec: rec + [("No_call", None), ("CN_evidence", [("total", [("gate", None), ("cn_source", "gmm")])])])
        self.one_new()["rec"] = setv(setv(self.one_new()["rec"], "Genotype", None), "No_call", [("reason", "total_cn_not_called")])
        self.old.runs[("S", "2", "s2")]["rec"] = setv(self.old.runs[("S", "2", "s2")]["rec"], "Genotype", None)
        rc, out = self.run_compare(new_keys="No_call,CN_evidence")
        self.assertEqual(rc, 0, out)
        self.assertIn("No_call reason = total_cn_not_called: runs [S2:1]; files [S:1]", out)
        self.assertIn("records with a null Genotype seen by the No_call check: 1", out)


    def test_an_old_folder_run_on_all_of_s_is_compared_on_a_part(self):
        # amendment 1: the first OLD output of step 2 (all of S) against a build run on a part of S
        part = os.path.join(self.tmp.name, "part.txt")
        put(part, "# a part\ns2\n")
        for key in [k for k in self.new.runs if k[0] == "S" and k[2] != "s2"]:
            del self.new.runs[key]
        self.new.manifest["s part"] = part
        self.old.runs[("S", "1", "s1")]["rec"] = setv(self.old.runs[("S", "1", "s1")]["rec"], "Genotype", "*4/*4")
        rc, out = self.run_compare(expect=6, extra=["--s-part", part])
        self.assertEqual(rc, 0, out)
        self.assertIn("runs compared: 6 (the plan gives 6); identical: 6; differing: 0", out)
        self.assertIn("RESULT: no difference", out)


class Fails(Base):
    def fails(self, needle, **kw):
        rc, out = self.run_compare(**kw)
        self.assertEqual(rc, 1, out)
        self.assertIn(needle, out)
        self.assertIn("RESULT: FAILED", out)
        self.assertNotIn(SECRET, out, "a read count was printed")
        return out

    def test_wrong_expected_stamp(self):
        self.fails("Tool_commit of the new build", new_stamp="ccccccc")

    def test_stamp_unknown_is_never_accepted(self):
        self.each_new(lambda rec: setv(rec, "Tool_commit", "unknown"))
        self.fails("an expected stamp of unknown is never accepted", new_stamp="unknown")

    def test_wrong_list_of_expected_keys(self):
        self.fails("key list: keys only in new [] (expected ['CN_evidence'])", new_keys="CN_evidence")

    def test_a_changed_genotype_is_shown_with_both_values(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Genotype", "*1/*4")
        out = self.fails('S/2/s2: key Genotype: old "*1/*2", new "*1/*4"')
        self.assertIn("identical: 7; differing: 1", out)

    def test_a_changed_read_count_is_named_but_never_printed(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Variant_raw_count", [("g.1A>T", "9,99"), ("g.2C>G", "0,41")])
        out = self.fails("S/2/s2: key Variant_raw_count: differs")
        self.assertNotIn("9,99", out)

    def test_a_number_written_with_another_text(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Coverage_MAD", Raw("0.050"))
        self.fails("key Coverage_MAD: differs")

    def test_a_number_turned_into_a_string(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Total_CN", "4")
        self.fails('key Total_CN: old 4, new "4"')

    def test_two_keys_swapped(self):
        def swap(rec):
            rec = list(rec)
            rec[1], rec[2] = rec[2], rec[1]
            return rec
        self.one_new()["rec"] = swap(self.one_new()["rec"])
        self.fails("key list: the keys are in another order or place")

    def test_two_keys_swapped_inside_a_block(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Flags", [("het_check", False), ("fuzzy_match", True)])
        self.fails("key Flags: differs")

    def test_a_value_changed_inside_flags(self):
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Flags", [("fuzzy_match", False), ("het_check", False)])
        self.fails("key Flags: differs")

    def test_an_existing_key_dropped(self):
        self.one_new()["rec"] = [(k, v) for k, v in self.one_new()["rec"] if k != "Call_info"]
        self.fails("keys only in old ['Call_info']")

    def test_a_new_key_where_none_is_expected(self):
        self.each_new(lambda rec: rec + [("Extra", 1)])
        self.fails("keys only in new ['Extra'] (expected [])")

    def test_an_expected_new_key_before_flags(self):
        self.each_new(lambda rec: insert_after(rec, "Tool_commit", ("CN_evidence", None)))
        self.fails("key list: the keys are in another order or place", new_keys="CN_evidence")

    def test_expected_new_keys_in_the_wrong_order(self):
        self.each_new(lambda rec: rec + [("CN_evidence", None), ("No_call", None)])
        self.fails("keys only in new ['CN_evidence', 'No_call'] (expected ['No_call', 'CN_evidence'])", new_keys="No_call,CN_evidence")

    def test_an_expected_new_key_missing_in_one_record(self):
        self.each_new(lambda rec: rec + [("CN_evidence", None)])
        self.one_new()["rec"] = self.one_new()["rec"][:-1]
        self.fails("S/2/s2: key list: keys only in new [] (expected ['CN_evidence'])", new_keys="CN_evidence")

    def test_one_more_new_key_than_expected(self):
        self.each_new(lambda rec: rec + [("CN_evidence", None), ("Structure_vote", None)])
        self.fails("keys only in new ['CN_evidence', 'Structure_vote'] (expected ['CN_evidence'])", new_keys="CN_evidence")

    def test_the_old_record_holds_a_new_key(self):
        for r in list(self.old.runs.values()) + list(self.new.runs.values()):
            r["rec"] = r["rec"] + [("Repair", None)]
        self.fails("the old record holds new keys: ['Repair']")

    def test_a_key_written_twice(self):
        self.one_new()["rec"] = self.one_new()["rec"] + [("Filter", "PASS")]
        out = self.fails("S/2/s2: key written twice: the new record holds ['Filter'] more than once")
        self.assertIn("key list", out)

    def test_a_second_stamp_in_both_records_with_different_text(self):
        # the first stamp is right in each record and the key lists are equal: only the rule on double keys sees it
        for t, second in ((self.old, "old text"), (self.new, "new text")):
            for r in t.runs.values():
                r["rec"] = r["rec"] + [("Tool_commit", second)]
        self.fails("key written twice: the old record holds ['Tool_commit'] more than once")

    def test_a_key_named_like_a_new_key_inside_a_block_is_not_taken_out(self):
        for t, v in ((self.old, 1), (self.new, 2)):
            for r in t.runs.values():
                r["rec"] = setv(r["rec"], "Flags", [("fuzzy_match", True), ("No_call", v), ("Tool_commit", str(v))])
        self.each_new(lambda rec: rec + [("No_call", None)])
        self.fails("key Flags: differs", new_keys="No_call")

    def test_old_and_new_are_one_folder(self):
        self.new = self.old
        self.fails("old and new name the same folder", new_stamp=STAMP_OLD)

    def test_two_folders_with_one_label(self):
        self.new.manifest["label"] = "old"
        self.fails("both folders carry the label old")

    def test_a_folder_that_was_run_on_fewer_settings(self):
        self.new.manifest["settings"] = ["1"]
        self.fails("the new folder was run on other sets, settings or another part of S")

    def test_a_folder_that_was_run_on_a_part_of_the_simulated_files(self):
        self.old.manifest["s part"] = "/somewhere/part.txt"
        self.fails("the old folder was run on other sets, settings or another part of S")

    def test_a_folder_that_was_run_on_another_part_than_the_comparison_names(self):
        # amendment 1: a folder run on all of S covers any part, but a folder run on a different part does not
        part = os.path.join(self.tmp.name, "part.txt")
        put(part, "s2\n")
        self.old.manifest["s part"] = "/somewhere/other_part.txt"
        self.new.manifest["s part"] = part
        self.fails("the old folder was run on other sets, settings or another part of S", expect=6, extra=["--s-part", part])

    def test_a_wrong_stamp_that_is_not_a_stamp_is_not_printed(self):
        self.each_new(lambda rec: setv(rec, "Tool_commit", SECRET))
        self.fails("Tool_commit of the new build: it reads (not a stamp), expected " + STAMP_NEW)

    def test_a_wrong_stamp_that_looks_like_a_stamp_is_printed(self):
        self.each_new(lambda rec: setv(rec, "Tool_commit", "ccccccc-dirty"))
        self.fails("Tool_commit of the new build: it reads ccccccc-dirty, expected " + STAMP_NEW)

    def test_tsv_differs(self):
        self.one_new()["tsv"] += b"x"
        self.fails("s2.tsv: bytes differ")

    def test_standard_output_differs(self):
        self.one_new()["stdout"] = b"hello\n"
        self.fails("standard output differs")

    def test_exit_status_differs(self):
        self.one_new()["exit"] = "1"
        self.fails("exit status: old 0, new 1")

    def test_a_run_missing_on_one_side(self):
        self.one_new()["exit"] = None
        self.fails("the new build has no finished run")

    def test_json_missing_on_one_side(self):
        self.one_new()["rec"] = None
        self.fails("output file names differ")

    def test_json_not_readable(self):
        self.one_new()["rec"] = "{not json"
        self.fails("not readable as JSON")

    def test_json_is_not_one_record_under_the_sample_name(self):
        self.one_new()["rec"] = "{}"
        self.fails("the new file is not one record under the sample name")

    def test_one_more_output_file(self):
        self.one_new()["extra"] = {"s2.extra.txt": "x"}
        self.fails("output file names differ")

    def test_the_number_of_runs_is_not_the_plan_s(self):
        self.fails("the grid has 8 runs; the plan gives 9 for this step", expect=9)

    def test_different_stamps_but_one_binary(self):
        self.new.manifest["binary sha256"] = "1" * 64
        self.fails("the expected stamps differ, so the binaries must differ")

    def test_run_twice_but_two_binaries(self):
        self.new = Tree(self.tmp.name, "again", STAMP_OLD, "3" * 64)
        self.fails("one binary run twice", new_stamp=STAMP_OLD, extra=["--same-binary"])

    def test_a_run_folder_that_is_not_complete(self):
        self.new.manifest["complete"] = False
        self.fails("a build has no complete run folder")

    def test_a_benchmark_file_fails_in_both_builds(self):
        for t in (self.old, self.new):
            t.runs[("B", "1", "b1")]["exit"] = "1"
        self.fails("a benchmark file fails in both builds")

    def test_tool_version_differs(self):
        self.each_new(lambda rec: setv(rec, "Tool_version", "1.0.6"))
        self.fails("key Tool_version: differs")


class CountsThatMustBeZero(Base):
    def with_no_call(self, no_call_of_null, genotype_null=True):
        """All records get the key No_call; one record has a null Genotype and the given No_call value."""
        self.each_new(lambda rec: rec + [("No_call", None)])
        if genotype_null:
            for t in (self.old, self.new):
                t.runs[("S", "2", "s2")]["rec"] = setv(t.runs[("S", "2", "s2")]["rec"], "Genotype", None)
        self.one_new()["rec"] = setv(self.one_new()["rec"], "No_call", no_call_of_null)
        return self.run_compare(new_keys="No_call")

    def test_a_reason_passes(self):
        rc, out = self.with_no_call([("reason", "no_star_allele_call")])
        self.assertEqual(rc, 0, out)

    def test_not_recorded(self):
        rc, out = self.with_no_call([("reason", "not_recorded")])
        self.assertEqual(rc, 1, out)
        self.assertIn("not_recorded, or with path not_recorded: 1", out)

    def test_not_recorded_behind_a_missing_contig(self):
        rc, out = self.with_no_call([("reason", "cyp2d6_contig_not_in_header"), ("contig", "chr22"), ("path", "not_recorded")])
        self.assertEqual(rc, 1, out)
        self.assertIn("not_recorded, or with path not_recorded: 1", out)

    def test_null_genotype_without_no_call(self):
        rc, out = self.with_no_call(None)
        self.assertEqual(rc, 1, out)
        self.assertIn("records where No_call is null with a null Genotype, or filled with a Genotype: 1", out)

    def test_no_call_filled_on_a_record_with_a_genotype(self):
        rc, out = self.with_no_call([("reason", "no_star_allele_call")], genotype_null=False)
        self.assertEqual(rc, 1, out)
        self.assertIn("or filled with a Genotype: 1", out)

    def test_no_null_genotype_seen_at_all(self):
        self.each_new(lambda rec: rec + [("No_call", None)])
        rc, out = self.run_compare(new_keys="No_call")
        self.assertEqual(rc, 1, out)
        self.assertIn("saw no record with a null Genotype", out)

    def test_structure_vote_mismatch(self):
        self.each_new(lambda rec: rec + [("Structure_vote", [("tag_source", "vote")])])
        self.one_new()["rec"] = setv(self.one_new()["rec"], "Structure_vote", [("tag_source", "vote"), ("mismatch", True)])
        rc, out = self.run_compare(new_keys="Structure_vote")
        self.assertEqual(rc, 1, out)
        self.assertIn("records with mismatch true in Structure_vote: 1", out)

    def test_a_path_value_that_is_not_a_plain_name_is_not_printed(self):
        rc, out = self.with_no_call([("reason", SECRET), ("path", 3340)])
        self.assertNotIn(SECRET, out)
        self.assertNotIn("3340", out)
        self.assertIn("No_call reason = (other): runs [S2:1]", out)
        self.assertIn("No_call path = (other): runs [S2:1]", out)

    def test_empty_text_as_genotype(self):
        for t in (self.old, self.new):
            t.runs[("B", "1", "b1")]["rec"] = setv(t.runs[("B", "1", "b1")]["rec"], "Genotype", "")
        rc, out = self.run_compare()
        self.assertEqual(rc, 1, out)
        self.assertIn("records whose Genotype is an empty text: 1", out)


class TheGrid(unittest.TestCase):
    def test_the_two_flags_are_never_given_on_a_benchmark_file(self):
        for setting in compare.SETTINGS:
            if "B" in compare.SETTINGS[setting]["sets"]:
                self.assertFalse(set(compare.flags_for("B", setting)) & set(compare.NEVER_ON_B), setting)
        self.assertIn("--evidence-table", compare.flags_for("S", "3"))
        self.assertIn("--evidence-table", compare.flags_for("T", "3"))
        self.assertIn("--zone-filter", compare.flags_for("S", "4"))
        saved = copy.deepcopy(compare.SETTINGS["1"])
        compare.SETTINGS["1"]["flags"] = ["--zone-filter"]
        try:
            with self.assertRaises(SystemExit):
                compare.flags_for("B", "1")
        finally:
            compare.SETTINGS["1"] = saved

    def test_a_benchmark_file_is_never_the_test_s_own_file(self):
        for path in (compare.BENCH + "/NA12878_pgx_regions.bam", "/elsewhere/NA12878_pgx_regions.bam",
                     compare.BENCH + "/sub/x.bam"):
            with self.assertRaises(SystemExit, msg=path):
                compare.grid(["T"], ["3"], None, None, path)
        self.assertEqual(len(compare.grid(["T"], ["3"], None, None, "/nowhere/T.bam")), 1)

    def test_a_setting_or_a_set_named_twice_is_refused(self):
        for sets, settings in ((["T"], ["1", "1"]), (["T", "T"], ["1"])):
            with self.assertRaises(SystemExit):
                compare.grid(sets, settings, None, None, "/nowhere/T.bam")

    def test_the_settings_are_those_of_the_plan(self):
        self.assertEqual(compare.flags_for("B", "2"), ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"])
        self.assertEqual(compare.flags_for("B", "6"), ["-t", "4"])
        self.assertEqual(compare.SETTINGS["6"]["sets"], "BT")
        self.assertEqual(list(compare.SETTINGS), ["1", "2", "3", "4", "5", "6"])

    def test_the_locked_lists_give_the_plan_s_numbers(self):
        step2 = compare.grid(["B", "S"], list(compare.SETTINGS), "/nowhere", None, None)
        self.assertEqual(len(step2), 10952)
        full = compare.grid(["B", "S", "T"], list(compare.SETTINGS), "/nowhere", None, "/nowhere/T.bam")
        self.assertEqual(len(full), 10958)
        quick = compare.grid(["B", "T"], ["1", "2", "4"], None, None, "/nowhere/T.bam")
        self.assertEqual(len(quick), 354)
        self.assertEqual(sum(1 for s, t, n, b in step2 if s == "S" and t == "6"), 0)


class OneRun(unittest.TestCase):
    """run_one with small shell scripts in the place of the caller."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self._timeout = compare.CALLER_TIMEOUT

    def tearDown(self):
        compare.CALLER_TIMEOUT = self._timeout
        self.tmp.cleanup()

    def run_script(self, body):
        script = os.path.join(self.tmp.name, "caller.sh")
        put(script, "#!/bin/sh\n" + body + "\n")
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR)
        out = os.path.join(self.tmp.name, "out")
        result = compare.run_one((script, "T", "1", "t1", "/nowhere/t1.bam", out, None))
        return result, os.path.join(out, "T", "1", "t1")

    def test_a_run_that_ends_well(self):
        (name, rc), d = self.run_script("echo hello")
        self.assertEqual((name, rc), ("t1", 0))
        self.assertEqual(compare.exit_of(d), "0")
        self.assertEqual(compare.read_bytes(os.path.join(d, "stdout")), b"hello\n")

    def test_a_run_that_ends_with_an_error_is_a_finished_run(self):
        (name, rc), d = self.run_script("echo oops >&2; exit 3")
        self.assertEqual((name, rc), ("t1", 3))
        self.assertEqual(compare.exit_of(d), "3")
        self.assertEqual(compare.read_bytes(os.path.join(d, "stderr_tail")), b"oops\n")

    def test_a_run_killed_by_a_signal_is_not_a_finished_run(self):
        (name, rc), d = self.run_script("kill -9 $$")
        self.assertEqual((name, rc), ("t1", "not finished: killed by signal 9"))
        self.assertFalse(os.path.exists(d), "the folder of a killed run was kept")

    def test_a_run_that_takes_too_long_is_not_a_finished_run(self):
        compare.CALLER_TIMEOUT = 0.3
        (name, rc), d = self.run_script("exec sleep 5")
        self.assertEqual((name, rc), ("t1", "not finished: ran out of time"))
        self.assertFalse(os.path.exists(d), "the folder of a run that ran out of time was kept")

    def test_a_finished_run_is_not_run_again(self):
        (_name, rc), d = self.run_script("exit 3")
        self.assertEqual(rc, 3)
        (_name, rc), _d = self.run_script("exit 0")
        self.assertIsNone(rc)
        self.assertEqual(compare.exit_of(d), "3")


if __name__ == "__main__":
    unittest.main()
