"""--split-filter on real files: the contract of the plan docs/superpowers/plans/2026-12-16-split-filter.md, Task 5.

    python3 -P -B check.py selftest                       the checks must reject broken records
    python3 -P -B check.py noflag --old BIN --new BIN     114 benchmark files, 3 settings, both builds without the flag
    python3 -P -B check.py flag --new BIN                 the 63 spent samples, 3 settings, without and with the flag

It prints how many runs were compared and the name of every check that failed, with the sample. It never prints a
value of the output and keeps no output file: how often a reason fires on real samples needs its own locked plan.
"""
import argparse
import concurrent.futures
import csv
import json
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = "/home/parlar_ai/dev/pdx_caller/data/benchmark"          # 114 files, read only
BENCH_63 = "/home/parlar_ai/dev/cyrius-rs/benchmark"             # the 63 spent samples, read only
NEVER = {"NA07056", "NA21781", "HG00423"}                        # never used, in any step
SETTINGS = {
    "default": [],
    "benchmark": ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"],
    "data checks": ["--strand-bias-all", "--changepoint-hybrid", "--hmm-cnv", "--phase-readpair", "--spacer-cn-check",
                    "--consistency-check"],
}
BANNED = {"--evidence-table", "--zone-filter"}                   # not on real files

DATA = ["LowQ_high_CN", "Unknown_sites_unmatched", "Unknown_sites_resolved", "Copy_added_to_match",
        "Spacer_CN_inconsistent", "Conversion_map_chimeric_in_cn2", "Allele_mismatch_rate", "Allele_balance_deviation",
        "LowQ_coverage_MAD", "Multimapper_depleted", "Upstream_zone_misfit", "Header_unreadable", "Evidence_error"]
GENOTYPE = ["More_than_one_possible_genotype", "Not_assigned_to_haplotypes", "Fuzzy_match", "Chosen_by_frequency",
            "Chosen_by_rule", "Chosen_by_reads"]
HIDDEN_DATA = {"Copy_added_to_match", "Header_unreadable", "Evidence_error"}   # reasons that Filter does not know


def bare(reason):
    """The reason without its number: Allele_mismatch_rate_60pct -> Allele_mismatch_rate."""
    return re.sub(r"_\d+pct$", "", reason)


def broken_rules(r, off=None):
    """The rules of section 7 (T3) of the details page that this record breaks, by name. `off` names a rule to leave out
    (for the selftest)."""
    if "Data_filter" not in r or "Genotype_filter" not in r:
        return ["a: both keys are there"]
    call, flt, d, g = r["Genotype"], r["Filter"], r["Data_filter"], r["Genotype_filter"]
    nulls = {x is None for x in (call, flt, d, g)}
    if len(nulls) != 1:
        return ["b: null together"]
    if call is None:
        return []
    ds = [] if d == "PASS" else d.split(";")
    gs = [] if g == "PASS" else g.split(";")
    info, several = r["Call_info"] or "", ";" in call
    out = []

    def rule(name, holds):
        if not holds and name != off:
            out.append(name)

    known = all(bare(x) in DATA for x in ds) and all(x in GENOTYPE for x in gs)
    rule("g: only known reasons", known)
    if known:
        at_d, at_g = [DATA.index(bare(x)) for x in ds], [GENOTYPE.index(x) for x in gs]
        rule("g: in order, each once", at_d == sorted(set(at_d)) and at_g == sorted(set(at_g)))
    rule("c: PASS has one diplotype", g != "PASS" or ("/" in call and not several))
    rule("d: two PASS means Filter PASS", not (d == g == "PASS") or flt == "PASS")
    if flt == "PASS":
        rule("e: no reason that Filter knows", set(ds) <= HIDDEN_DATA and all(x.startswith("Chosen_by_") for x in gs))
    else:
        rule("f: the Filter reason is in its field", flt in (gs if flt in GENOTYPE else ds))
    rule("h: several diplotypes", several == ("More_than_one_possible_genotype" in gs))
    rule("h: not assigned to haplotypes", (not several and "/" not in call) == ("Not_assigned_to_haplotypes" in gs))
    rule("h: fuzzy match", info.startswith("fuzzy_match") == ("Fuzzy_match" in gs))
    rule("h: a common allele was picked", info != "pick_common_allele" or {"Chosen_by_frequency", "Chosen_by_rule"} & set(gs))
    rule("h: a later step chose", r["Resolved_by"] is None or "Chosen_by_reads" in gs)
    rule("h: only a cn2 phase rule chooses without Resolved_by", "Chosen_by_reads" not in gs or r["Resolved_by"] is not None
         or (r["CNV_group"] == "cn2" and info == "more_than_one_match"))
    rule("h: a copy was added", (r["Repair"] is not None) == ("Copy_added_to_match" in ds))
    rule("h: header", ("Multimapper_depleted" in ds, "Header_unreadable" in ds)
         == (r["Header_drops_multimappers"] is True, r["Header_drops_multimappers"] is None))
    rule("h: coverage MAD", (r["Coverage_MAD"] > 0.11) == ("LowQ_coverage_MAD" in ds))
    return out


def log_lines(text):
    """The log without times, and without the lines that name the flags or the output files."""
    keep = [x for x in text.splitlines() if "Experimental features: " not in x and "Writing to " not in x]
    return [x.split(" ", 1)[1] if x.startswith("[") and " " in x else x for x in keep]


def run(binary, bam, name, flags):
    """(JSON text, TSV, log lines) of one run. The output folder is gone when this returns."""
    if BANNED & set(flags):
        raise SystemExit(f"a flag that is not run on real files: {flags}")
    with tempfile.TemporaryDirectory() as out:
        r = subprocess.run([binary, "-i", bam, "-o", out, "--id", name] + flags, capture_output=True, text=True, timeout=1800)
        if r.returncode != 0:
            raise SystemExit(f"{name}: the caller failed")
        with open(os.path.join(out, name + ".json")) as j, open(os.path.join(out, name + ".tsv")) as t:
            return j.read(), t.read(), log_lines(r.stderr)


def compare_noflag(old, new):
    """What differs between the two builds, by name. Allowed: Tool_commit, and Flags.split_filter = false in the new one."""
    commit = re.compile(r'"Tool_commit":"[^"]*"')
    added = ',"split_filter":false'
    if new[0].count(added) != 1 or len(commit.findall(old[0])) != 1 or len(commit.findall(new[0])) != 1:
        return ["Flags or Tool_commit"]
    same = commit.sub("", old[0]) == commit.sub("", new[0].replace(added, ""))
    return ([] if same else ["JSON"]) + (["TSV"] if old[1] != new[1] else []) + (["log"] if old[2] != new[2] else [])


def compare_flag(plain, flagged, name):
    """What the flag changed apart from its two keys and Flags.split_filter, and the rules the record breaks."""
    rec = json.loads(flagged[0])[name]
    broken = broken_rules(rec)
    if broken == ["a: both keys are there"]:
        return broken
    two = "".join(f'"{k}":{json.dumps(rec[k], ensure_ascii=False)},' for k in ("Data_filter", "Genotype_filter"))
    text = flagged[0].replace(two + '"No_call":', '"No_call":').replace('"split_filter":true', '"split_filter":false')
    return (broken + ([] if text == plain[0] else ["JSON"]) + (["TSV"] if plain[1] != flagged[1] else [])
            + (["log"] if plain[2] != flagged[2] else []))


def benchmark_files():
    with open(os.path.join(HERE, "..", "six-trust", "files_B.txt")) as fh:
        got = [ln.split()[0] for ln in fh if ln.strip() and not ln.startswith("#")]
    keep = [n for n in got if n not in NEVER]
    if len(keep) != 114:
        raise SystemExit(f"expected 114 files, got {len(keep)}")
    return [(n, f"{BENCH}/{n}_pgx_regions.bam") for n in keep]


def spent_samples():
    with open(os.path.join(HERE, "..", "d43-pass", "q_samples.tsv")) as fh:
        keep = [r["sample"] for r in csv.DictReader(fh, delimiter="\t") if r["sample"] not in NEVER]
    if len(keep) != 63:
        raise SystemExit(f"expected 63 samples, got {len(keep)}")
    return [(n, f"{BENCH_63}/{n}_pgx_regions.bam") for n in keep]


def has_call(json_text, name):
    return json.loads(json_text)[name]["Genotype"] is not None


def check_all(files, one, workers):
    """Runs `one(name, bam, flags)`, which gives two runs and what is wrong with them, on every file and setting; prints
    the failed checks by name. Fails also when no run has a call: then nothing was compared."""
    jobs = [(s, name, bam) for s in SETTINGS for name, bam in files]
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        found = list(pool.map(lambda j: one(j[1], j[2], SETTINGS[j[0]]), jobs))
    bad = [(s, name, f) for (s, name, _), (f, _) in zip(jobs, found) if f]
    for s, name, f in bad:
        print(f"FAILED {name}, setting {s}: {', '.join(f)}")
    if not any(called for _, called in found):
        print("FAILED: no run has a call, so nothing was compared")
        return 1
    print(f"{len(jobs)} pairs of runs compared, {len(bad)} with a failed check")
    return int(bool(bad))


def noflag_pair(old, new, name, bam, flags):
    a, b = run(old, bam, name, flags), run(new, bam, name, flags)
    return compare_noflag(a, b), has_call(b[0], name)


def flag_pair(new, name, bam, flags):
    a, b = run(new, bam, name, flags), run(new, bam, name, flags + ["--split-filter"])
    return compare_flag(a, b, name), has_call(b[0], name)


# For the selftest, by hand: a record that keeps every rule, and for each rule one record that breaks this rule alone.
GOOD = {"Genotype": "*1/*2", "Filter": "LowQ_coverage_MAD", "Data_filter": "LowQ_coverage_MAD;Multimapper_depleted",
        "Genotype_filter": "Chosen_by_frequency", "Call_info": "pick_common_allele", "Resolved_by": None, "Repair": None,
        "CNV_group": "cn2", "Header_drops_multimappers": True, "Coverage_MAD": 0.14}
CLEAN = {**GOOD, "Filter": "PASS", "Data_filter": "PASS", "Genotype_filter": "PASS", "Call_info": "unique_match",
         "Coverage_MAD": 0.05, "Header_drops_multimappers": False}
SEVERAL = {**CLEAN, "Genotype": "*1/*2;*34/*39", "Filter": "More_than_one_possible_genotype",
           "Genotype_filter": "More_than_one_possible_genotype", "Call_info": "more_than_one_match"}
KEEP_EVERY_RULE = [GOOD, CLEAN, SEVERAL,
                   {**GOOD, "Genotype": None, "Filter": None, "Data_filter": None, "Genotype_filter": None},
                   {**CLEAN, "Filter": "Allele_mismatch_rate_60pct",
                    "Data_filter": "Allele_mismatch_rate_60pct;Allele_balance_deviation_35pct"},
                   {**CLEAN, "Genotype": "*1_*2_*68", "Filter": "Not_assigned_to_haplotypes", "CNV_group": "star68",
                    "Genotype_filter": "Not_assigned_to_haplotypes"}]
BREAK_ONE_RULE = {
    "g: only known reasons": {**GOOD, "Genotype_filter": "Chosen_by_frequency;Unknown_route"},
    "g: in order, each once": {**GOOD, "Data_filter": "Multimapper_depleted;LowQ_coverage_MAD"},
    "c: PASS has one diplotype": None,                            # cannot be broken alone, see `selftest`
    "d: two PASS means Filter PASS": None,                        # the same
    "e: no reason that Filter knows": {**CLEAN, "Data_filter": "LowQ_high_CN"},
    "f: the Filter reason is in its field": {**CLEAN, "Filter": "LowQ_high_CN", "Genotype_filter": "Chosen_by_frequency"},
    "h: several diplotypes": {**CLEAN, "Filter": "LowQ_high_CN", "Data_filter": "LowQ_high_CN",
                              "Genotype_filter": "More_than_one_possible_genotype"},
    "h: not assigned to haplotypes": {**CLEAN, "Filter": "LowQ_high_CN", "Data_filter": "LowQ_high_CN",
                                      "Genotype_filter": "Not_assigned_to_haplotypes"},
    "h: fuzzy match": {**CLEAN, "Call_info": "fuzzy_match(score=1.0)"},
    "h: a common allele was picked": {**CLEAN, "Call_info": "pick_common_allele"},
    "h: a later step chose": {**CLEAN, "Call_info": "more_than_one_match", "Resolved_by": "resolver"},
    "h: only a cn2 phase rule chooses without Resolved_by": {**CLEAN, "Genotype_filter": "Chosen_by_reads"},
    "h: a copy was added": {**CLEAN, "Repair": {}},
    "h: header": {**CLEAN, "Header_drops_multimappers": None},
    "h: coverage MAD": {**CLEAN, "Coverage_MAD": 0.1101},
}


def selftest():
    """Every rule must reject a record that no other rule rejects, so a rule that is gone or too weak shows here."""
    wrong = [f"a good record breaks {b}" for b in map(broken_rules, KEEP_EVERY_RULE) if b]
    n = len(KEEP_EVERY_RULE)
    for name, record in BREAK_ONE_RULE.items():
        if record is not None:
            n += 1
            if broken_rules(record) != [name] or broken_rules(record, off=name):
                wrong.append(f"{name}: {broken_rules(record)}")
    # Rules c and d repeat what f and the h rules say together, on purpose: they are the contract in its plainest form.
    for name, record in [("c: PASS has one diplotype", {**SEVERAL, "Genotype_filter": "PASS"}),
                         ("d: two PASS means Filter PASS", {**GOOD, "Data_filter": "PASS", "Genotype_filter": "PASS"}),
                         ("a: both keys are there", {k: v for k, v in GOOD.items() if k != "Data_filter"}),
                         ("b: null together", {**GOOD, "Genotype_filter": None})]:
        n += 1
        if name not in broken_rules(record):
            wrong.append(f"{name}: {broken_rules(record)}")
    if not broken_rules({**GOOD, "Data_filter": GOOD["Filter"], "Genotype_filter": GOOD["Filter"]}):
        wrong.append("Filter copied into both fields")

    def whole(record):                                            # (JSON text, TSV, log lines) as `run` gives them
        return json.dumps({"s1": record}, separators=(",", ":"), ensure_ascii=False), "t", ["l"]

    def look(what, got, want):
        nonlocal n
        n += 1
        if got != want:
            wrong.append(f"{what}: {got}")

    flags = {"No_call": None, "Tool_commit": "a", "Flags": {"x": True}}
    old = whole({"Filter": "PASS", **flags})
    new = whole({"Filter": "PASS", **flags, "Tool_commit": "b", "Flags": {"x": True, "split_filter": False}})
    look("noflag: the allowed differences", compare_noflag(old, new), [])
    look("noflag: the JSON", compare_noflag(old, (new[0].replace("PASS", "x"), *new[1:])), ["JSON"])
    look("noflag: an extra key", compare_noflag(old, (new[0].replace('"No_call"', '"Data_filter":"PASS","No_call"'), *new[1:])), ["JSON"])
    look("noflag: the TSV", compare_noflag(old, (new[0], "u", new[2])), ["TSV"])
    look("noflag: the log", compare_noflag(old, (*new[:2], ["m"])), ["log"])
    look("noflag: no split_filter in Flags", compare_noflag(old, old), ["Flags or Tool_commit"])
    two = ("Data_filter", "Genotype_filter")
    tail = {"No_call": None, "Flags": {"split_filter": False}}
    plain = whole({k: v for k, v in GOOD.items() if k not in two} | tail)
    first = {k: v for k, v in GOOD.items() if k not in two} | {k: GOOD[k] for k in two}
    shown = whole(first | {"No_call": None, "Flags": {"split_filter": True}})
    look("flag: the allowed differences", compare_flag(plain, shown, "s1"), [])
    look("flag: another value", compare_flag(plain, (shown[0].replace('"cn2"', '"cn3"'), *shown[1:]), "s1"), ["JSON"])
    look("flag: the keys in another place", compare_flag(plain, whole(GOOD | {"No_call": None, "Flags": {"split_filter": True}}), "s1"), ["JSON"])
    look("flag: the TSV", compare_flag(plain, (shown[0], "u", shown[2]), "s1"), ["TSV"])
    look("flag: the log", compare_flag(plain, (*shown[:2], ["l", "m"]), "s1"), ["log"])
    look("flag: no keys", compare_flag(plain, plain, "s1"), ["a: both keys are there"])
    low = [(t.replace("0.14", "0.05"), *rest) for t, *rest in (plain, shown)]
    look("flag: a broken rule", compare_flag(*low, "s1"), ["h: coverage MAD"])
    look("a call", (has_call(shown[0], "s1"), has_call(whole({"Genotype": None})[0], "s1")), (True, False))
    print(f"selftest: {n} cases, wrong: {wrong}")
    return int(bool(wrong))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["selftest", "noflag", "flag"])
    p.add_argument("--old")
    p.add_argument("--new")
    p.add_argument("--workers", type=int, default=16)
    a = p.parse_args()
    if a.mode == "selftest":
        return selftest()
    if a.mode == "noflag":
        return check_all(benchmark_files(), lambda n, bam, fl: noflag_pair(a.old, a.new, n, bam, fl), a.workers)
    return check_all(spent_samples(), lambda n, bam, fl: flag_pair(a.new, n, bam, fl), a.workers)


if __name__ == "__main__":
    sys.exit(main())
