"""Numbers for the build plan, from made-up counts only. No real sample is read.

usage: python3 -P -B plan_numbers.py <repo>
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import list_model as lm  # noqa: E402

repo = sys.argv[1]
M = lm.Model(repo)
print("panel", len(M.panel), "homology", sum(1 for p in M.panel if p[1]), "star rows", len(M.star),
      "with exon9gc", sum(1 for t in M.star.values() if "exon9gc" in t))
print("LEVEL", repr(M.level))


def record(counts, called, genotype, **over):
    rec = {"Total_CN": 4, "CNV_group": "cn2", "Spacer_CN": 2, "CNV_consensus": "2,2,2,2,2", "Exon9_CN": 2,
           "Genotype": genotype, "Variants_called": called, "Variant_raw_count": counts,
           "Uncallable_target_sites": []}
    rec.update(over)
    return rec


def exact(pair, depth=40, star=None):
    """Counts at the exact share of one pair; the caller-site tokens of the pair as Variants_called."""
    star = M.star if star is None else star
    toks = star[pair[0]] + star[pair[1]]
    counts = {}
    for name, homo in M.panel:
        k, n = toks.count(name), 4 if homo else 2
        alt = depth * k // n
        counts[name] = f"{alt},{depth - alt}"
    return counts, list(toks)


def short(b):
    keys = ("Status", "Pairs_tested", "Pairs_fit", "Fit_before_caller_sites", "Fits", "Call_on_list", "Not_described")
    out = {k: b.get(k) for k in keys if k in b}
    if "Reason" in b:
        out["Reason"] = b["Reason"]
    return out


def brief_sites(recs):
    return [(r["Site"], r["Alt"], r["Ref"], r.get("Copies"), r.get("Copies_call"), r.get("Called")) for r in recs]


# ---- the seven tiny cases on the five-row made-up table, with real site names ----
S100, S1847, S2851, S4181 = "g.42130692G>A", "g.42128945C>T", "g.42127941G>A", "g.42126611C>G"
TINY = {"*1": [], "*2": [S2851, S4181], "*4": [S100, S1847, S4181], "*10": [S100, S4181], "*65": [S100, S2851, S4181]}
CASES = [
    ("C1", "*2/*4", {S100: (15, 15), S1847: (14, 16), S2851: (16, 14), S4181: (30, 0)}, 30),
    ("C2", "*4/*65", {S100: (22, 4), S1847: (14, 13), S2851: (13, 15), S4181: (28, 0)}, 28),
    ("C3", "*4/*65", {S100: (24, 3), S1847: (14, 13), S2851: (13, 15), S4181: (28, 0)}, 28),
    ("C4", "*4/*65", {S100: (154, 28), S1847: (98, 91), S2851: (91, 105), S4181: (196, 0)}, 196),
    ("C5", "*1/*4", {S100: (0, 30), S1847: (15, 15), S2851: (0, 30), S4181: (0, 30)}, 30),
    ("C6", "*1/*2", {S100: (3, 27), S1847: (0, 30), S2851: (15, 15), S4181: (14, 16)}, 30),
    ("C7", "*2/*4", {S100: (64, 306), S1847: (185, 185), S2851: (185, 185), S4181: (370, 0)}, 370),
]
print("\n== tiny cases (five-row table; every other panel entry 0 alt)")
for name, call, reads, depth in CASES:
    counts = {n: f"0,{depth}" for n, _ in M.panel}
    for s, (a, r) in reads.items():
        counts[s] = f"{a},{r}"
    b = M.block(record(counts, [], call), star=TINY)
    print(name, "call", call, json.dumps(short(b)))
    for d in b.get("Described", []):
        w = d["Weakest_site"]
        print("    ", d["Diplotype"], "is_call", d["Is_call"], "weakest", (w["Site"], w["Alt"], w["Ref"], w["Copies"], w["Fit"][w["Copies"]]),
              "differs", None if d["Differs_from_call"] is None else brief_sites(d["Differs_from_call"]), d.get("Separation", ""))
    for c in b.get("Call", []):
        print("     call entry", c["Diplotype"], c["In_table"], c["On_list"], brief_sites(c.get("Fails_at", [])),
              [(x["Site"], x["Copies"], x["Called"]) for x in c.get("Fails_at_caller_sites", [])])

# ---- the simulated sample of tests/whole_output.rs (its pinned record) ----
src = open(os.path.join(repo, "cyrius-rs", "tests", "whole_output.rs")).read()
start = src.index('("Variant_raw_count", concat!(')
end = src.index("))", start)
raw_json = "".join(re.findall(r'r#"(.*?)"#', src[start:end], flags=re.S))
pinned = json.loads(raw_json)
print("\n== simulated sample (pinned record of tests/whole_output.rs):", len(pinned), "count entries")
b = M.block(record(pinned, [], "*1/*1"))
print(json.dumps(short(b)))
print("   described", [(d["Diplotype"], d["Is_call"], d["Weakest_site"]["Site"], d["Weakest_site"]["Fit"][d["Weakest_site"]["Copies"]]) for d in b["Described"]])
print("   same", b["Same_variants"], "caller sites", b["Caller_sites"], "judged", b["Sites_judged"], "no reads", b["Sites_no_reads"])
b0 = M.block(record(pinned, [], "*1/*1"), caller_sites=False)
print("   without the caller-site step:", json.dumps(short(b0)))

# ---- full table, made-up counts ----
print("\n== full table")
c, toks = exact(("*2", "*4"))
b = M.block(record(c, toks, "*2/*4"))
print("K1 *2_*4 exact, depth 40:", json.dumps(short(b)))
print("   weakest of the call:", [(d["Weakest_site"]["Site"], d["Weakest_site"]["Fit"][d["Weakest_site"]["Copies"]]) for d in b["Described"] if d["Is_call"]])
sw = {k: ",".join(reversed(v.split(","))) for k, v in c.items()}
print("K1 swapped:", json.dumps(short(M.block(record(sw, toks, "*2/*4")))))
SITE = "g.42128071C>G"
print("   fixture site", SITE, "count for *2_*4:", c[SITE])
for label, cnt in (("K2 40,0", "40,0"), ("K3 14,26", "14,26"), ("K6 21,79", "21,79")):
    c2 = dict(c)
    c2[SITE] = cnt
    b = M.block(record(c2, toks, "*2/*4"))
    print(label, json.dumps(short(b)), "call:", [(e["On_list"], brief_sites(e.get("Fails_at", []))) for e in b["Call"]])
    if label.startswith("K2"):
        print("    level 0:", M.__class__(repo, level=0.0).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"])
    if label.startswith("K3"):
        print("    rho 0.03:", M.__class__(repo, rho=0.03).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"])
    if label.startswith("K6"):
        print("    mix 0:", M.__class__(repo, mix=0.0).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"])

# K8: the caller-site step. *27 carries only g.42126938C>T.
c, toks = exact(("*1", "*27"))
print("K8 tokens of *1_*27:", toks)
b_with = M.block(record(c, ["g.42126938C>T"], "*1/*27"))
b_none = M.block(record(c, [], "*1/*1"))
b_off = M.block(record(c, [], "*1/*1"), caller_sites=False)
print("K8 called once :", json.dumps(short(b_with)))
print("K8 called never:", json.dumps(short(b_none)))
print("K8 step off    :", json.dumps(short(b_off)))
b_bad = M.block(record(c, [], "*1/*27"))
print("K8 call *1/*27 but the caller counted 0:", json.dumps(short(b_bad)), b_bad["Call"])

# K9: the same variants, split differently. *1_*32 and *27_*41.
c, toks = exact(("*1", "*32"))
b = M.block(record(c, toks, "*1/*32"))
print("K9 *1_*32 exact:", json.dumps(short(b)))
print("   same-variant groups:", b["Same_variants"])
print("   described:", [(d["Diplotype"], d["Is_call"], brief_sites(d["Differs_from_call"]) if d["Differs_from_call"] is not None else None, d.get("Separation", "")) for d in b["Described"]])
b = M.block(record(c, toks, "*1/*32;*27/*41"))
print("K9 both printed:", [(g["Diplotypes"], g["Printed_by_caller"]) for g in b["Same_variants"]], "call on list", b["Call_on_list"])

# scope
print("\n== scope")
c, toks = exact(("*1", "*2"))
print("cn3:", M.block(record(c, toks, "*1/*2x2", Total_CN=5, CNV_group="cn3"))["Reason"])
print("exon9gc:", M.block(record(c, toks + ["exon9gc"], "*1/*4.013"))["Reason"])
print("no call:", M.block(record(None, None, None, Total_CN=None, CNV_group=None, Spacer_CN=None, CNV_consensus=None, Exon9_CN=None))["Reason"])
c3 = dict(c)
c3[SITE] = "many"
print("unreadable:", M.block(record(c3, toks, "*1/*2"))["Reason"])
half = {n: "20,20" for n, _ in M.panel}
b = M.block(record(half, [], "*1/*2"))
print("every site half:", json.dumps(short(b)), "fails_at sites of the call:", len(b["Call"][0].get("Fails_at", [])))
c, toks = exact(("*1", "*1"))
b = M.block(record(c, toks, "*1/*1"))
print("*1_*1 exact:", json.dumps(short(b)))
