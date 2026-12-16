"""Small faults: what fix 4 does to the tables for two and three converted copies (PLAN.md section 1, RESULT.md section 4).

    python3 -P -B table_checks.py

Built from the star table alone, not with the caller's own code. No sample is read."""
import itertools
import os
from collections import defaultdict

TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "cyrius-rs", "data", "star_table.txt")
OLD = ["*36", "*4.013", "*57", "*83", "*141"]
NEW = ["*36", "*36.004", "*36.005", "*4.013", "*83", "*141"]

rows = {}
with open(TABLE) as fh:
    for line in fh:
        f = line.split()
        if len(f) >= 2:
            rows.setdefault(f[0], tuple(sorted(v for v in f[1:-1] if v != "NA")))


def main_name(allele):
    return allele if allele == "*4.013" else allele.split(".")[0]


def table(converted, copies):
    """Variant pattern -> the sets of star alleles that give it: `copies` converted ones and any two others."""
    out = defaultdict(set)
    for conv in itertools.combinations_with_replacement([a for a in converted if a in rows], copies):
        variants = [v for a in conv for v in rows[a]]
        for pair in itertools.combinations_with_replacement(sorted(rows), 2):
            key = "_".join(sorted(variants + [v for a in pair for v in rows[a]]))
            out[key].add(tuple(sorted(conv + pair)))
    return out


def diplotypes(sets):
    return {tuple(sorted(main_name(a) for a in s)) for s in sets}


print("star-table rows with exon9gc:", " ".join(sorted(a for a in rows if "exon9gc" in rows[a])))
for n in (2, 3):
    old, new = table(OLD, n), table(NEW, n)
    grown = [k for k in old if old[k] != new[k]]
    several = [k for k in grown if len(diplotypes(old[k])) == 1 and len(diplotypes(new[k])) > 1]
    print(f"{n} converted copies: patterns {len(old)} -> {len(new)}; new patterns {sum(k not in old for k in new)}; "
          f"old patterns that lost a set {sum(not old[k] <= new.get(k, set()) for k in old)}; that gained one {len(grown)}; "
          f"of these one diplotype before, several after {len(several)}")
    if n == 2:
        with53 = [k for k in grown if all("*53" in s for s in old[k])]
        print(f"  of the {len(grown)} that gained one: every set known before holds *53 in {len(with53)}")
        rest = sorted({s for k in grown if k not in with53 for s in old[k]})
        print(f"  the others were: {'; '.join('+'.join(s) for s in rest)}")
