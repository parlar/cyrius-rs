"""How big is the limit of choice S5 of the build plan (docs/superpowers/plans/2026-12-11-diplotype-list.md)?
Made-up counts only. It reads no sample file.

`Differs_from_call` lists a site only when the set of copy counts of a listed diplotype and the set of today's
call share no value there. A difference that depends on the sub-allele (on which fitting table pair is the
real one) is not listed. This program counts how often that leaves something out.

A made-up sample: one table pair is the truth, the read counts sit at its exact shares at one depth at every
panel site, and the truth is today's call (one option). For every listed diplotype L other than the call:

  listed    the sites where the set of L and the set of the call share no value (what the block lists)
  several   L or the call has two or more fitting table pairs with different copy counts
  unlisted  EVERY pairing of one fitting table pair of L with one of the call differs at SOME site with reads
            that is not in `listed` (the site may be another one for each pairing)
  bare      unlisted, and no site with reads is in `listed` at all

Three settings: every 359th of the 21,528 table pairs at depth 40; and the 28 pairs of the main rows of seven
common alleles at depth 25 and at depth 15.

Run (about 15 minutes):  python3 -P -B experiments/candidate-set/unlisted_differences.py
The output of the run of 2026-12-11 is kept in unlisted_differences.out.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import list_model as lm  # noqa: E402

M = lm.Model(REPO)
NAMES = [n for n, _ in M.panel]
IDX = {n: i for i, n in enumerate(NAMES)}
ALLELES = sorted(a for a, toks in M.star.items() if "exon9gc" not in toks)
PAIRS = [(a, b) for i, a in enumerate(ALLELES) for b in ALLELES[i:]]
COMMON = ["*1", "*2", "*3", "*4", "*6", "*10", "*41"]


def record(a, b, depth):
    toks = M.star[a] + M.star[b]
    counts = {}
    for name, homo in M.panel:
        k, n = toks.count(name), 4 if homo else 2
        alt = depth * k // n
        counts[name] = f"{alt},{depth - alt}"
    return {"Total_CN": 4, "CNV_group": "cn2", "Spacer_CN": 2, "CNV_consensus": "2,2,2,2,2", "Exon9_CN": 2,
            "Genotype": lm.genotype_name(lm.genotype_key(f"{a}_{b}")), "Variants_called": list(toks),
            "Variant_raw_count": counts, "Uncallable_target_sites": []}


def fitting_vectors(rec):
    """key -> the set of copy-count vectors of its fitting table pairs. The walk of Model.block, once more."""
    raw = rec["Variant_raw_count"]
    cnt = [lm.parse_count(raw[n]) for n in NAMES]
    judged = [i for i, c in enumerate(cnt) if c[0] + c[1] > 0]
    tails = [[M.tail(c[0], c[1], k, 4 if homo else 2) if c[0] + c[1] else 1.0 for k in range(3)]
             for c, (_, homo) in zip(cnt, M.panel)]
    called = {t: rec["Variants_called"].count(t) for t in lm.CALLER_SITES}
    out = {}
    for a, b in PAIRS:
        kvec = [0] * len(NAMES)
        for al in (a, b):
            for t in M.star[al]:
                if t in IDX:
                    kvec[IDX[t]] += 1
        if min(tails[s][kvec[s]] for s in judged) < M.level:
            continue
        if {t: M.star[a].count(t) + M.star[b].count(t) for t in lm.CALLER_SITES} != called:
            continue
        out.setdefault(lm.genotype_key(f"{a}_{b}"), set()).add(tuple(kvec))
    return out, set(judged)


def setting(label, truths, depth):
    tot = dict(samples=0, call_on_list=0, others=0, several=0, unlisted=0, bare=0, samples_with_unlisted=0)
    lengths = []
    for a, b in truths:
        rec = record(a, b, depth)
        blk = M.block(rec)
        tot["samples"] += 1
        if blk["Status"] == "no_list" or not blk["Call_on_list"]:
            continue
        tot["call_on_list"] += 1
        vectors, judged = fitting_vectors(rec)
        assert sorted(lm.genotype_name(k) for k in vectors) == sorted(blk["Fits"]), (a, b)   # the same list
        lengths.append(len(blk["Fits"]))
        call_key = lm.genotype_key(rec["Genotype"])
        call_vectors = vectors[call_key]
        any_unlisted = False
        for key, own in vectors.items():
            if key == call_key:
                continue
            tot["others"] += 1
            tot["several"] += len(own) > 1 or len(call_vectors) > 1
            listed = {s for s in range(len(NAMES)) if not ({v[s] for v in own} & {v[s] for v in call_vectors})}
            if all(any(x[s] != c[s] for s in judged if s not in listed) for x in own for c in call_vectors):
                tot["unlisted"] += 1
                tot["bare"] += not (listed & judged)
                any_unlisted = True
        tot["samples_with_unlisted"] += any_unlisted
    print(label)
    for k, v in tot.items():
        print(f"  {k}\t{v}")
    print(f"  shortest and longest list\t{min(lengths)}\t{max(lengths)}", flush=True)


if __name__ == "__main__":
    assert len(PAIRS) == 21528
    common = [(a, b) for i, a in enumerate(COMMON) for b in COMMON[i:]]
    setting("every 359th table pair, depth 40", PAIRS[::359], 40)
    setting("28 pairs of seven common alleles, depth 25", common, 25)
    setting("28 pairs of seven common alleles, depth 15", common, 15)
