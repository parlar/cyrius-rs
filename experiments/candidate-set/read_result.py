"""The reading of the 63-sample look (plan docs/superpowers/plans/2026-12-11-diplotype-list.md, Task 8 Step 5).

    python3 -P -B read_result.py RUN_DIR TRUTH_TSV CHECK_TXT OUT_TSV

RUN_DIR holds one <sample>.json per sample (run with --diplotype-list). TRUTH_TSV gives the columns `sample` and
`truth`. CHECK_TXT holds the lines of check_list.py. Writes OUT_TSV, one row per sample, and prints the ten counts
of Step 5, and nothing else. It never prints or writes a read count: no `Raw`, `Alt`, `Ref`, `Fit` or
`Variant_raw_count` value, and no `In_words` text.
"""
import csv
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import list_model as lm  # noqa: E402

STATUSES = ("no_list", "none_fits", "one_fits", "several_fit")
COLUMNS = ["sample", "status", "n_fits", "fit_before_caller_sites", "call_on_list", "truth_on_list",
           "n_same_variants_groups", "call_narrowed_by", "phenotype_of_listed", "n_masked", "check"]


def blocks(run_dir):
    out = {}
    for f in sorted(os.listdir(run_dir)):
        if not f.endswith(".json"):
            continue
        s = f[:-5]
        with open(os.path.join(run_dir, f)) as fh:
            doc = json.load(fh)
        if list(doc) != [s]:
            raise ValueError(f"{f} holds {list(doc)}")
        out[s] = doc[s]["Diplotype_list"]
    return out


def truths(path):
    with open(path) as fh:
        return {r["sample"]: r["truth"] for r in csv.DictReader(fh, delimiter="\t")}


def checks(path):
    lines = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line:
                lines.setdefault(line.split("\t", 1)[0], []).append(line)
    return lines


def yes_no(x):
    return "yes" if x else "no"


def count_text(counter_items):
    return ", ".join(f"{k} {v}" for k, v in counter_items) if counter_items else "none"


def tally(values):
    """Counts in the order of first appearance."""
    out = {}
    for v in values:
        out[v] = out.get(v, 0) + 1
    return list(out.items())


def main(argv):
    if len(argv) != 5:
        print(__doc__)
        return 2
    run_dir, truth_tsv, check_txt, out_tsv = argv[1:]
    bl, tr, ck = blocks(run_dir), truths(truth_tsv), checks(check_txt)
    rows = []
    for s, b in bl.items():
        st = b["Status"]
        check = "agree" if len(ck.get(s, [])) == 1 and ck[s][0].endswith("agree") else "DIFFERS"
        if st == "no_list":
            rows.append({"sample": s, "status": st, "n_fits": "-", "fit_before_caller_sites": "-",
                         "call_on_list": "-", "truth_on_list": "-", "n_same_variants_groups": "-",
                         "call_narrowed_by": "-", "phenotype_of_listed": "-", "n_masked": "-", "check": check})
            continue
        if s not in tr:
            raise ValueError(f"no truth for {s}")
        on = lm.genotype_name(lm.genotype_key(tr[s])) in b["Fits"]
        rows.append({"sample": s, "status": st, "n_fits": len(b["Fits"]),
                     "fit_before_caller_sites": b["Fit_before_caller_sites"],
                     "call_on_list": yes_no(b["Call_on_list"]), "truth_on_list": yes_no(on),
                     "n_same_variants_groups": len(b["Same_variants"]), "call_narrowed_by": b["Call_narrowed_by"],
                     "phenotype_of_listed": b["Phenotype_of_listed"], "n_masked": len(b["Sites_masked"]),
                     "check": check})
    with open(out_tsv, "w") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    listed = {s: b for s, b in bl.items() if b["Status"] != "no_list"}
    row = {r["sample"]: r for r in rows}

    # 1
    per = [(st, sum(1 for b in bl.values() if b["Status"] == st)) for st in STATUSES]
    reasons = [f"{s}: {', '.join(b['Reason'])}" for s, b in bl.items() if b["Status"] == "no_list"]
    print(f"1. Status: {count_text(per)}; no_list reasons: {'; '.join(reasons) if reasons else 'none'}")
    # 2
    off = [s for s, b in listed.items() if not b["Call_on_list"]]
    print(f"2. Call_on_list false: {len(off)} {off}")
    # 3
    t_on = [s for s in listed if row[s]["truth_on_list"] == "yes"]
    t_off = [s for s in listed if row[s]["truth_on_list"] == "no"]
    print(f"3. Truth on the list: {len(t_on)} of {len(listed)} samples with a list; not on it: {len(t_off)} {t_off}")
    # 4
    one = [s for s, b in listed.items() if b["Status"] == "one_fits"]
    one_truth = [s for s in one if row[s]["truth_on_list"] == "yes"]
    one_panel = [s for s in one if listed[s]["Fit_before_caller_sites"] == 1]
    print(f"4. one_fits: {len(one)} samples; the one is the truth: {len(one_truth)}; "
          f"Fit_before_caller_sites = 1: {len(one_panel)}")
    # 5
    lens = [len(b["Fits"]) for b in listed.values()]
    if lens:
        print(f"5. Length of Fits ({len(lens)} samples with a list): median {statistics.median(lens):g}, "
              f"largest {max(lens)}, at most ten: {sum(1 for n in lens if n <= 10)}")
    else:
        print("5. Length of Fits (0 samples with a list): median -, largest -, at most ten: 0")
    # 6
    larger = [s for s, b in listed.items() if b["Fit_before_caller_sites"] > len(b["Fits"])]
    fbcs1 = [s for s, b in listed.items() if b["Fit_before_caller_sites"] == 1]
    print(f"6. Fit_before_caller_sites larger than len(Fits): {len(larger)} samples; "
          f"Fit_before_caller_sites = 1: {len(fbcs1)} samples")
    # 7
    grouped = [s for s, b in listed.items() if b["Same_variants"]]
    narrowed = tally(sorted(listed[s]["Call_narrowed_by"] for s in grouped))
    print(f"7. Same_variants: {len(grouped)} samples with a group; Call_narrowed_by among them: "
          f"{count_text(narrowed)}")
    # 8
    pheno = tally(sorted(b["Phenotype_of_listed"] for b in listed.values() if b["Status"] == "several_fit"))
    print(f"8. Phenotype_of_listed among several_fit samples: {count_text(pheno)}")
    # 9
    masked = [s for s, b in listed.items() if b["Sites_masked"]]
    n_sites = sum(len(b["Sites_masked"]) for b in listed.values())
    by = tally(sorted(m["By"] for b in listed.values() for m in b["Sites_masked"]))
    print(f"9. Sites_masked: {len(masked)} samples with a masked site; {n_sites} masked sites in all; "
          f"by: {count_text(by)}")
    # 10
    a = {s for s, b in listed.items() if b["Pairs_fit"] > len(b["Fits"])}
    two = {s for s, b in listed.items() if sum(1 for c in b["Call"] if c["On_list"]) >= 2}
    print(f"10. (a) Pairs_fit larger than len(Fits): {len(a)} samples; (b) two or more call options on the list: "
          f"{len(two)} samples; (c) either: {len(a | two)} samples")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
