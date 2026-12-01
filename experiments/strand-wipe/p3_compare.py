"""Judge P3 of plan 2 (locked 7ff0e47): base build against new build on 2,050 simulated mapped files.
Reads only the records P3 wrote. wrong PASS = class "wrong" with Filter PASS; right PASS = class "right" with Filter PASS."""
import collections, copy, glob, json, os, sys
sys.path.insert(0, "/home/parlar_ai/dev/cyrius-rs-linked-letters/experiments/star-allele-sim")
import sas_run as R          # noqa: E402
OUT = sys.argv[1]
OLD = "run record (f51154b)"
CALL = ("genotype", "filter", "class")


def load(d):
    return {os.path.basename(p)[:-5]: json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, "records", "*.json")))}


def call(r, w):
    return tuple(r[w][k] for k in CALL)


def differ(recs, a, b, keys=CALL):
    return [t for t in sorted(recs) if any(recs[t][a][k] != recs[t][b][k] for k in keys)]


def passes(recs, w, cls):
    return [t for t in sorted(recs) if recs[t][w]["class"] == cls and recs[t][w]["filter"] == "PASS"]


def show(recs, tags, *ws):
    for t in tags:
        r = recs[t]
        print(f"   {t} | truth {r['truth']} | " + " | ".join(f"{w}: {r[w]['genotype']} {r[w]['filter']} ({r[w]['class']})" for w in ws)
              + f" | uncallable base {r['base']['uncallable']} new {r['new']['uncallable']}")


recs = load(OUT)
want = {s[0] for s in R.specs() if s[1] == "written in"}
print(f"looked at {len(recs)} files; planned {len(want)}; missing {len(want - set(recs))}; extra {len(set(recs) - want)}")
if not recs or set(recs) != want:
    sys.exit("FAILURE: the records are not the planned files")
for w in ("base", "new"):
    print(f"{w}: builds {dict(collections.Counter(r[w]['commit'] for r in recs.values()))}")
print("files with fewer than 99% properly paired reads:", sum(r["proper"] < 0.99 for r in recs.values()))
for w in (OLD, "base", "new"):
    print(f"{w}: {dict(sorted(collections.Counter((r[w]['class'], r[w]['filter']) for r in recs.values()).items(), key=str))}")

wp = {w: passes(recs, w, "wrong") for w in ("base", "new")}
print(f"(a) wrong PASS: base {len(wp['base'])}, new {len(wp['new'])} ->", "HOLDS" if not wp["new"] else "FAILS")
show(recs, wp["new"], "base", "new")
d = differ(recs, "base", "new")
print(f"(b) call differs base vs new: {len(d)} of {len(recs)}")
show(recs, d, "base", "new")
lost = [t for t in passes(recs, "base", "right") if t not in set(passes(recs, "new", "right"))]
gain = [t for t in passes(recs, "new", "right") if t not in set(passes(recs, "base", "right"))]
print(f"(c) right PASS: base {len(passes(recs, 'base', 'right'))}, new {len(passes(recs, 'new', 'right'))}; lost {len(lost)}; gained {len(gain)}")
show(recs, lost, "base", "new")
o = differ(recs, OLD, "base")
print(f"(d) base vs run record (f51154b): {len(o)} of {len(recs)} differ")
show(recs, o, OLD, "base")
u = [t for t in differ(recs, "base", "new", ("uncallable",)) if t not in set(d)]
print(f"only Uncallable_target_sites differs, same call: {len(u)} of {len(recs)}")
show(recs, u, "base", "new")
broken = copy.deepcopy(recs)
k = [t for t in sorted(recs) if t not in set(d)][0]
broken[k]["new"]["filter"] = "BROKEN"
bad_class = copy.deepcopy(recs)
k2 = passes(recs, "new", "right")[0]
bad_class[k2]["new"]["class"] = "wrong"
print("broken copy, one Filter changed:", "seen" if len(differ(broken, "base", "new")) == len(d) + 1 else "NOT SEEN")
print("broken copy, one right PASS made wrong:", "seen" if len(passes(bad_class, "new", "wrong")) == len(wp["new"]) + 1 else "NOT SEEN")
