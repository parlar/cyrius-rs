#!/usr/bin/env python3
"""Split rule, final plan. Metadata only. No randomness, no clock.
Half of a unit = parity of the first byte of sha256(FamilyID). Unit = pedigree FamilyID (sample id if no pedigree row).
Depends on the unit alone: adding or removing other samples never moves a unit.
usage: python3 plan_split.py cohort_candidates.tsv > plan_split.tsv"""
import csv, sys, hashlib, collections
rows=[r for r in csv.DictReader(open(sys.argv[1]),delimiter='\t') if r['role']=='plain_usable']
out=[]
for r in sorted(rows,key=lambda r:r['sample']):
    unit=r['family'] or r['sample']
    h=hashlib.sha256(unit.encode()).digest()[0]
    out.append((r['sample'],r['superpop'],unit,'REF' if h%2==0 else 'TEST'))
print("sample\tsuperpop\tunit\thalf")
for o in out: print("\t".join(o))
c=collections.Counter((o[1],o[3]) for o in out)
fam=collections.Counter(o[2] for o in out)
print("# n",len(out),"REF",sum(o[3]=='REF' for o in out),"TEST",sum(o[3]=='TEST' for o in out),file=sys.stderr)
print("# units with 2+ plain:",sum(1 for v in fam.values() if v>1),file=sys.stderr)
for k in sorted(c): print("#",k,c[k],file=sys.stderr)
print("# sha256 of sorted sample list:",hashlib.sha256("\n".join(o[0] for o in out).encode()).hexdigest()[:16],file=sys.stderr)
