#!/usr/bin/env python3
"""Score the caller's records against a truth file.

Usage:
    python3 bench/score_benchmark.py RESULTS_DIR TRUTH_FILE

RESULTS_DIR holds, for each truth sample, `<sample>.status` (the caller's exit
status, or the text NO_BAM) and `<sample>.json`. `bench/run_benchmark.sh` fills
it and then calls this script.

Each sample is scored as one of:
    EXACT      a single genotype that matches the truth
    AMBIGUOUS  several ';' genotypes, one of which matches the truth
    WRONG      no reported genotype matches the truth
    NO_CALL    the tool ran but reported no genotype
    ERROR      the tool exited non-zero or wrote no readable JSON
    NO_BAM     no BAM for this truth sample

The first part of the report is the report this benchmark always printed. After
it come: the outcomes by Filter value, the count of wrong calls among PASS
calls, the count of repaired calls, and the builds and flags seen in the
records. Exit status is 1 if any sample is ERROR, else 0.
"""
import json
import os
import re
import sys

OUTCOMES = ["EXACT", "AMBIGUOUS", "WRONG", "NO_CALL", "ERROR"]


def normalize(diplotype):
    s = re.sub(r"\*[0-9.]+\((\*[0-9.]+)\)", r"\1", diplotype.strip())
    s = re.sub(r"(\*[0-9.]+)x(\d+)", lambda m: "+".join([m.group(1)] * int(m.group(2))), s)
    return "/".join(sorted(s.split("/")))


def read_truth(truth_file):
    truth = {}
    with open(truth_file) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            truth[fields[0]] = fields[1]
    return truth


def score(results_dir, truth):
    """One row for each truth sample: its outcome, and its record when one could be read."""
    rows = []
    for sample, expected in truth.items():
        status_path = os.path.join(results_dir, sample + ".status")
        if os.path.exists(status_path):
            with open(status_path) as fh:
                status = fh.read().strip()
        else:
            status = "1"
        called = None
        record = None
        if status == "NO_BAM":
            category = "NO_BAM"
        else:
            try:
                with open(os.path.join(results_dir, sample + ".json")) as fh:
                    data = json.load(fh)
                record = data[sample]
                called = record.get("Genotype")
                readable = True
            except (OSError, ValueError, KeyError):
                record = None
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
        rows.append({"sample": sample, "called": called, "expected": expected,
                     "category": category, "record": record})
    return rows


def old_report(rows):
    """The report lines as they always were. Nothing here may change."""
    out = []
    out.append(f"{'Sample':<12} {'Called':<34} {'Truth':<26} Status")
    out.append(f"{'------':<12} {'------':<34} {'-----':<26} ------")
    for r in rows:
        if r["category"] != "EXACT":
            out.append(f"{r['sample']:<12} {str(r['called']):<34} {r['expected']:<26} {r['category']}")
    counts = {c: sum(1 for r in rows if r["category"] == c) for c in OUTCOMES + ["NO_BAM"]}
    scored = len(rows) - counts["NO_BAM"]
    out.append("")
    out.append("=== Summary ===")
    out.append(f"Exact:      {counts['EXACT']} / {scored}")
    out.append(f"Ambiguous:  {counts['AMBIGUOUS']}  (truth is one of several reported genotypes)")
    out.append(f"Wrong:      {counts['WRONG']}")
    out.append(f"No call:    {counts['NO_CALL']}")
    out.append(f"Error:      {counts['ERROR']}")
    if counts["NO_BAM"]:
        out.append(f"No BAM:     {counts['NO_BAM']}")
    return out, counts


def filter_of(row):
    """The Filter of a row, or None: for JSON null, for a record without the key, and for no record."""
    record = row["record"]
    if not isinstance(record, dict):
        return None
    return record.get("Filter")


def filter_label(value):
    return "null" if value is None else str(value)


def filter_table(rows):
    """Outcomes by Filter value: PASS first, then null, then the rest sorted, then a total."""
    scored = [r for r in rows if r["category"] != "NO_BAM"]
    seen = {filter_label(filter_of(r)) for r in scored}
    order = [v for v in ("PASS", "null") if v in seen] + sorted(seen - {"PASS", "null"})
    width = max([len(v) for v in order] + [len("Filter"), len("total")])
    out = ["", "=== Outcomes by Filter ==="]
    out.append(f"{'Filter':<{width}}  " + "  ".join(f"{c:>9}" for c in OUTCOMES))
    for value in order:
        group = [r for r in scored if filter_label(filter_of(r)) == value]
        out.append(f"{value:<{width}}  " + "  ".join(
            f"{sum(1 for r in group if r['category'] == c):>9}" for c in OUTCOMES))
    out.append(f"{'total':<{width}}  " + "  ".join(
        f"{sum(1 for r in scored if r['category'] == c):>9}" for c in OUTCOMES))
    return out


def wrong_pass(rows):
    """Wrong calls among the single-genotype calls that read PASS."""
    passed = [r for r in rows if filter_of(r) == "PASS" and r["category"] in ("EXACT", "WRONG")]
    wrong = [r["sample"] for r in passed if r["category"] == "WRONG"]
    out = ["", f"wrong PASS: {len(wrong)} of {len(passed)} PASS"]
    if wrong:
        out.append("wrong PASS samples: " + ", ".join(wrong))
    return out


def repair_lines(rows):
    """Repaired calls. A record without the Repair key is never counted as not repaired."""
    records = [r for r in rows if isinstance(r["record"], dict)]
    with_key = [r for r in records if "Repair" in r["record"]]
    without_key = len(records) - len(with_key)
    if not with_key:
        return ["repaired: not available (no record has the Repair key)"]
    repaired = [r for r in with_key if r["record"]["Repair"] is not None]
    out = [f"repaired: {len(repaired)} of {len(with_key)} records with the Repair key"]
    shown = ["EXACT", "AMBIGUOUS", "WRONG"]
    parts = [f"{c} {sum(1 for r in repaired if r['category'] == c)}" for c in shown]
    other = sum(1 for r in repaired if r["category"] not in shown)
    if other:
        parts.append(f"other {other}")
    out.append("of the repaired: " + ", ".join(parts))
    out.append(f"records without the Repair key: {without_key}")
    return out


def provenance_lines(rows):
    """The distinct Tool_commit and Flags values in the records, each with its number of records."""
    records = [r["record"] for r in rows if isinstance(r["record"], dict)]
    out = []
    for key in ("Tool_commit", "Flags"):
        seen = {}
        for record in records:
            text = json.dumps(record[key], sort_keys=True) if key in record else f"(no {key} key)"
            seen[text] = seen.get(text, 0) + 1
        if not seen:
            out.append(f"{key}: no record was read")
        for text in sorted(seen):
            out.append(f"{key}: {text}  ({seen[text]} records)")
    return out


def main(argv):
    results_dir, truth_file = argv[1:]
    rows = score(results_dir, read_truth(truth_file))
    lines, counts = old_report(rows)
    lines += filter_table(rows)
    lines += wrong_pass(rows)
    lines += repair_lines(rows)
    lines += provenance_lines(rows)
    print("\n".join(lines))
    return 1 if counts["ERROR"] else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
