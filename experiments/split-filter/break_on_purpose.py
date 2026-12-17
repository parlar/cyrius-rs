"""Break the code on purpose, one place at a time, and see that a test turns red (plan 2026-12-16-split-filter.md, Task 5).

    python3 -P -B break_on_purpose.py WORKTREE WORK_FOLDER [--copies 6]

Works on copies of the last commit of WORKTREE, made in WORK_FOLDER (which must not exist yet); WORKTREE is only read.
Prints one line per case: RED with the tests that failed, or NOT CAUGHT. The first line is the unbroken code, which must
be GREEN. A build whose tests do not end within 15 minutes is a TIMEOUT, which does not count as caught.
"""
import argparse
import concurrent.futures
import os
import queue
import re
import subprocess
import sys

SPLIT, MATCH, CHECKS, MAIN = ("src/caller/split_filter.rs", "src/caller/match_star_allele.rs", "src/caller/consistency.rs", "src/main.rs")
NO_MARK = "MatcherChoices::default()"
CALL = "insert_split_filter(&mut call_json, &cyp2d6_call, &features, header_drops_multimappers, evidence.as_ref());"
# (what is broken, file, text, text in its place, which occurrence of the text); without the last one the text occurs once
CASES = [
    ("PASS in both fields, always", SPLIT, 'if reasons.is_empty() { "PASS"', 'if reasons.len() < 99 { "PASS"'),
    ("Filter copied into both fields", SPLIT, "    let text = call.genotype.as_deref()?;\n", "    if call.genotype.is_some() { return call.filter.clone(); }\n    let text = call.genotype.as_deref()?;\n"),
    ("a no-call gets a Data_filter", SPLIT, "    call.genotype.as_ref()?;\n", ""),
    ("every Call_info counts as known", SPLIT, "let known_info = fuzzy\n", "let known_info = true || fuzzy\n"),
    ("the spacer fact is kept only when the Filter can change", MAIN, "facts.spacer_cn_inconsistent = spacer_misfit;", "facts.spacer_cn_inconsistent = spacer_misfit && checks_may_replace(&filter);"),
    ("the consistency checks run only when the Filter can change", MAIN, "replaces || split_filter)", "replaces || (split_filter && false))"),
    ("the consistency checks are never quiet", MAIN, "run(!replaces);", "run(false);"),
    ("the consistency checks replace every Filter", MAIN, "(true, Some(first)) = (replaces,", "(true, Some(first)) = (replaces || split_filter,"),
    ("the evidence does not reach the fields", MAIN, CALL, CALL.replace("evidence.as_ref()", "None")),
    ("the header result does not reach the fields", MAIN, CALL, CALL.replace("header_drops_multimappers", "Some(false)")),
    ("the evidence counts without --zone-filter", MAIN, "evidence.filter(|_| features.zone_filter);", "evidence;"),
    ("the two keys are written without the flag", MAIN, "if features.split_filter {\n        insert", "if true {\n        insert"),
    ("the unknown-site facts are lost", MAIN, "        unknown_sites_unmatched: star_called.unknown_sites_unmatched,\n        unknown_sites_ambiguous: star_called.unknown_sites_ambiguous,\n        choices", "        choices"),
    ("the marks are lost", MAIN, "        choices: star_called.choices,\n", ""),
    ("the spacer result does not reach the facts", MAIN, "            spacer.is_some(),\n", "            false,\n"),
    ("the flag does not reach the data checks", MAIN, "            features.split_filter,\n            &mut filter_facts,", "            false,\n            &mut filter_facts,"),
    ("Data_filter has another coverage limit than the Filter", MAIN, "split_filter::data_filter(call, MAD_THRESHOLD,", "split_filter::data_filter(call, MAD_THRESHOLD + 0.005,"),
    ("no mark: rare-allele list", MATCH, "MatcherChoices { by_frequency: picked_by_frequency(&matchtag), ..Default::default() }", NO_MARK),
    ("no mark: rare-allele list in one try of *68", MATCH, "matchtag.iter().any(picked_by_frequency);", "false;"),
    ("no mark: rare-allele list, *68 with one try", MATCH, "(matchtag.remove(0), MatcherChoices { by_frequency, ..Default::default() })", "(matchtag.remove(0), " + NO_MARK + ")"),
    ("no mark: rare-allele list behind unique_match in *68", MATCH, "star_call: vec![hap_list[0].clone()],\n        }, MatcherChoices { by_frequency, ..Default::default() }", "star_call: vec![hap_list[0].clone()],\n        }, " + NO_MARK),
    ("no mark: common allele, *68 beside one copy", MATCH, "MatcherChoices { by_frequency: true, ..Default::default() })", NO_MARK + ")", 0),
    ("no mark: common diplotype in *68", MATCH, "MatcherChoices { by_frequency: true, ..Default::default() })", NO_MARK + ")", 1),
    ("no mark: last entry, *68 beside one copy", MATCH, "MatcherChoices { by_rule: true, ..Default::default() }", NO_MARK),
    ("no mark: last entry in *68", MATCH, "MatcherChoices { by_frequency, by_rule: true, ..Default::default() }", "MatcherChoices { by_frequency, ..Default::default() }"),
    ("no mark: rare-allele list behind the last entry in *68", MATCH, "MatcherChoices { by_frequency, by_rule: true, ..Default::default() }", "MatcherChoices { by_rule: true, ..Default::default() }"),
    ("no mark: cn2 phase rule", MATCH, "                choices.by_reads = kept != fcc;\n", ""),
    ("the spacer table is wrong for cn3", CHECKS, '"cn3" => Some(3),', '"cn3" => Some(2),'),
]
TESTS = [["--lib", "--", "split_filter", "consistency::", "each_step_that_chooses"], ["--bins"], ["--test", "output_provenance"],
         ["--test", "whole_output"]]


def reasons_left_out(split_text):
    """One case per reason: its line is taken out."""
    code = split_text[:split_text.index("#[cfg(test)]")].splitlines(keepends=True)
    lines = [x for x in code if x.strip().startswith(("add(", "reasons.extend("))]
    if len(lines) != 18:
        raise SystemExit(f"expected 18 reason lines, got {len(lines)}")
    return [("left out: " + x.strip(), SPLIT, x, "") for x in lines]


def swapped(text, old, new, which=None):
    """`text` with one occurrence of `old` replaced; None when it is not there, or not where the case says."""
    parts = text.split(old)
    if len(parts) < 2 or (which is None and len(parts) != 2) or (which or 0) > len(parts) - 2:
        return None
    k = (which or 0) + 1
    return old.join(parts[:k]) + new + old.join(parts[k:])


def red_tests(crate):
    env = {k: v for k, v in os.environ.items() if k not in ("CARGO_TARGET_DIR", "RUSTFLAGS", "RUSTC_WRAPPER")}
    red = []
    for args in TESTS:
        r = subprocess.run(["cargo", "test", "--no-fail-fast"] + args, cwd=crate, env=env, capture_output=True, text=True, timeout=900)
        if "could not compile" in r.stderr or "test result" not in r.stdout:
            return None
        red += re.findall(r"^test (?:\S+::)?(\S+) \.\.\. FAILED", r.stdout, re.M)
    return red


def main():
    p = argparse.ArgumentParser()
    p.add_argument("worktree")
    p.add_argument("work_folder")
    p.add_argument("--copies", type=int, default=6)
    a = p.parse_args()
    os.makedirs(a.work_folder)
    free = queue.Queue()
    for i in range(a.copies):
        d = os.path.abspath(os.path.join(a.work_folder, str(i)))
        os.makedirs(d)
        tar = subprocess.run(["git", "-C", a.worktree, "archive", "HEAD", "cyrius-rs"], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", d], input=tar, check=True)
        free.put(os.path.join(d, "cyrius-rs"))
    with open(os.path.join(a.work_folder, "0", "cyrius-rs", SPLIT)) as fh:
        cases = [("nothing (the unbroken code)", SPLIT, "", "")] + CASES + reasons_left_out(fh.read())

    def one(case):
        _, name, old, new, *which = case
        crate = free.get()
        path = os.path.join(crate, name)
        with open(path) as fh:
            text = fh.read()
        try:
            broken = swapped(text, old, new, *which) if old else text
            if broken is None:
                return "TEXT NOT FOUND", []
            with open(path, "w") as fh:
                fh.write(broken)
            try:
                red = red_tests(crate)
            except subprocess.TimeoutExpired:
                return "TIMEOUT", []
            return ("DOES NOT COMPILE", []) if red is None else ("RED" if red else "NOT CAUGHT", red)
        finally:
            with open(path, "w") as fh:
                fh.write(text)
            free.put(crate)

    with concurrent.futures.ThreadPoolExecutor(a.copies) as pool:
        got = list(pool.map(one, cases))
    print("GREEN: the unbroken code" if got[0][0] == "NOT CAUGHT" else f"{got[0][0]}: the unbroken code: {got[0][1]}")
    for (what, *_), (verdict, red) in zip(cases[1:], got[1:]):
        print(f"{verdict}: {what}" + (": " + ", ".join(sorted(red)) if red else ""))
    good = got[0][0] == "NOT CAUGHT" and all(v == "RED" for v, _ in got[1:])
    print(f"{len(cases) - 1} broken builds, {sum(v == 'RED' for v, _ in got[1:])} caught; the unbroken code: {len(got[0][1])} red tests")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
