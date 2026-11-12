"""Lock stage, after the last verification (verify_round3.md): the numbers quoted in the plan's last section "Unresolved at lock".
Made-up data, arithmetic and the carrier list (sample, cell pairs; counts only are printed). No read data.
 part 1 (V3-M4): for every K_ref that the Q2 cascade can give (A or not; a middle B_P+C_P, B_T+C_T, BC or none; D43 or not), the number m of
         samples that are non-carriers of every K_ref cell (carriers.tsv), and P(A >= 5) for a true alarm rate of 4 % (binomial).
 part 2 (V3-M2): the R6 label "cannot see a deletion" (mean pi below 0.9) under its readings, for a CORRECT pipeline on made-up cohorts
         (constants fitted on the non-carriers of the fit half, as the real cross-fit does; functions of lock3_r6.py):
         dir1 = mean over the TEST plants (REF constants); dir2 = mean over the REF plants (TEST constants); pooled = one mean over all
         planted samples of the row. Shares of cohorts labelled, and the share in which dir1 and dir2 disagree.
 part 3 (V3-M3): the kept fraction of the thinning hash of E1, (FNV1a64(name) >> 32)/2^32 < q, on 5,000 made-up names:
         sequential names against names of 16 random hexadecimal characters, in binomial SD from q.
Run:  python3 lock3_unresolved.py > lock3_unresolved.out   (needs carriers.tsv, plan_split.tsv, gb_*.tsv, lock3_r6.py; seeds fixed below)"""
import numpy as np, csv, itertools
from scipy import stats as st
from multiprocessing import Pool
import lock3_r6 as R

print("== part 1: m = samples that are non-carriers of every K_ref cell (of 147), and P(A >= 5) at a true rate of 4 %")
car = {}
for r in csv.DictReader(open('carriers.tsv'), delimiter='\t'): car.setdefault(r['cell'], set()).add(r['sample'])
rows = []
for a in ((), ('A',)):
    for mid in ((), ('B_P', 'C_P'), ('B_T', 'C_T'), ('BC',)):
        for d in ((), ('D43',)):
            k = a + mid + d
            if not k: continue
            m = 147 - len(set().union(*[car.get(c, set()) for c in k])); rows.append((m, k))
for m, k in sorted(rows, reverse=True):
    print("   K_ref {%s}: m = %d ; P(A >= 5 | 4 %%) = %.3f" % (", ".join(k), m, st.binom.sf(4, m, .04)))
ms = [m for m, _ in rows]
print("   no cell left out (no carrier removed): m = 147 ; P = %.3f" % st.binom.sf(4, 147, .04))
print("   range over the 15 possible K_ref: m %d-%d ; P %.3f-%.3f ; with a middle row in K_ref: m %d-%d" % (min(ms), max(ms), st.binom.sf(4, min(ms), .04), st.binom.sf(4, max(ms), .04),
      min(m for m, k in rows if set(k) & {'B_P', 'C_P', 'B_T', 'C_T', 'BC'}), max(m for m, k in rows if set(k) & {'B_P', 'C_P', 'B_T', 'C_T', 'BC'})))

def label_run(args):
    cell, s, reps, seed = args
    rng = np.random.default_rng(seed)
    n = np.rint(np.array([float(r[cell+'_30']) for r in R.g])*.98).astype(int); nb = n.mean(); sig = np.sqrt(max(s*s - 1, 0)/(4*nb))
    iref = np.where(R.REF)[0]; itest = np.where(~R.REF)[0]
    fits = (iref[:R.NC[cell][0]], itest[:R.NC[cell][1]]); scored = (itest, iref)
    c1 = c2 = cp = ce = cb = dis = 0
    for _ in range(reps):
        f = np.clip(.5 + rng.normal(0, sig, 147), 0, 1); k = rng.binomial(n, f); z = (2*k - n)/np.sqrt(n)
        pis = []
        for d in (0, 1):
            zf = z[fits[d]]; b = np.median(zf); ss = max(1.0, 1.4826*np.median(np.abs(zf - b))); sf = zf.std(ddof=1); c = R.cut(len(fits[d])); sc = scored[d]
            pis.append(R.flagp(((2/3 - 1)*np.sqrt(n[sc] - k[sc]/2) - .23*b)/ss, np.sqrt(max(.889 + .593*(sf*sf - 1), 1e-6))/ss, c))
        l1 = pis[0].mean() < .9; l2 = pis[1].mean() < .9; lp = np.concatenate(pis).mean() < .9
        c1 += l1; c2 += l2; cp += lp; ce += (l1 or l2); cb += (l1 and l2); dis += (l1 != l2)
    return cell, s, reps, c1, c2, cp, ce, cb, dis

def fnv(b):
    h = 0xcbf29ce484222325
    for c in b: h = ((h ^ c)*0x100000001b3) & 0xFFFFFFFFFFFFFFFF
    return h
def kept_z(names, q):
    kept = sum(1 for nm in names if (fnv(nm.encode()) >> 32)/2**32 < q)
    return (kept/len(names) - q)/np.sqrt(q*(1-q)/len(names))

if __name__ == '__main__':
    REPS = 6000
    print("== part 2: R6 label 'cannot see a deletion' by reading, correct pipeline, %d made-up cohorts per (cell, s), non-carrier fits" % REPS)
    print("   cell s | labelled: dir1 (TEST plants) | dir2 (REF plants) | pooled (one mean per row) | either direction | both directions || dir1 and dir2 disagree")
    jobs = [(c, s, REPS, 950000 + 10*i + j) for i, c in enumerate(('C_P', 'D43', 'BC')) for j, s in enumerate((1.0, 1.2, 1.4))]
    with Pool(9) as p: res = p.map(label_run, jobs)
    for cell, s, reps, c1, c2, cp, ce, cb, dis in res:
        print("   %-4s %.1f | %.3f | %.3f | %.3f | %.3f | %.3f || %.3f" % (cell, s, c1/reps, c2/reps, cp/reps, ce/reps, cb/reps, dis/reps))
    print("== part 3: kept fraction of the E1 hash on 5,000 made-up names, distance from q in binomial SD (limit of M7: 4)")
    seqs = {"r0 .. r4999": ["r%d" % i for i in range(5000)], "read_000000 .. read_004999": ["read_%06d" % i for i in range(5000)]}
    for nm, lst in seqs.items():
        print("   sequential %-27s: " % nm + "  ".join("q %.2f: %+.1f SD" % (q, kept_z(lst, q)) for q in (.50, .73, .90)))
    rng = np.random.default_rng(20261118); worst = 0.0; zs = []
    for _ in range(300):
        lst = ["%016x" % int(x) for x in rng.integers(0, 2**63, 5000)]
        for q in (.50, .73, .90):
            zq = kept_z(lst, q); zs.append(zq); worst = max(worst, abs(zq))
    print("   300 lists of 5,000 names of 16 random hexadecimal characters: largest |z| over 900 (list, q) pairs %.2f SD ; SD of z %.2f" % (worst, np.std(zs)))
