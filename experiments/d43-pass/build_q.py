"""Build the frozen quiet list Q of the D43 PASS test from the caller's ordinary JSON output (no Evidence block).

Q = benchmark samples whose call is plain (the predicate of `evidence::plain_call`) and whose truth shape is plain
(TRUTH_NOT_PLAIN does not match), minus the samples of the zone-noise experiment. Reads only calls and truth;
reads no base of any BAM.

Usage: python3 build_q.py <json_dir> <truth.tsv> <experiment_samples.txt> > q_samples.tsv
"""
import json
import os
import re
import sys

TRUTH_NOT_PLAIN = re.compile(r"x|\+|\*(5|13|36|61|63|68|4\.013|4N)\b")
SHOWN_ONLY = ("HG00423",)


def plain(r):
    c = r.get("CNV_consensus")
    parts = c.split(",") if isinstance(c, str) else []
    return (r.get("Total_CN") == 4 and r.get("CNV_group") == "cn2" and r.get("Spacer_CN") == 2
            and len(parts) == 5 and all(p.strip() == "2" for p in parts[1:])
            and r.get("Exon9_CN") in (None, 2) and r.get("Genotype") is not None)


def main(json_dir, truth_tsv, exp_txt):
    truth = {}
    for line in open(truth_tsv):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        truth[f[0]] = f[1]
    exp = {x.strip() for x in open(exp_txt) if x.strip()}
    print("sample\tcall\ttruth\tfilter")
    for name in sorted(os.listdir(json_dir)):
        if not name.endswith(".json"):
            continue
        s = name[:-5]
        r = json.load(open(os.path.join(json_dir, name)))[s]
        if s in exp or s in SHOWN_ONLY or s not in truth or not plain(r):
            continue
        if TRUTH_NOT_PLAIN.search(truth[s]):
            continue
        print(f"{s}\t{r['Genotype']}\t{truth[s]}\t{r.get('Filter')}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
