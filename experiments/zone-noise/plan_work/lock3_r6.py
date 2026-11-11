"""Round 3 lock stage (answer to verify_round2.md V2-S3, V2-S4, V2-S9): control R6, two descriptive points.
Made-up z only. n = gene-blind FILE COUNTS x 0.98 (no allele data); halves from plan_split.tsv.
 part 1: what the 0.889 of sd_i is. Planted sample: each D6 name dropped with probability 1/2 (f 0.5 -> 1/3), n' = n - (dropped).
         Variance of the planted z around the plan's mean term (2f'-1)*sqrt(n_i') with n_i' = n_i - k_i/2 (the sample's own k_i),
         against 0.889 + 0.593*(s^2-1) (the plan's sd_i^2 at s* = 1) and against 4f'(1-f') = 8/9.
 part 2: how often a CORRECT pipeline lands outside the R6 band (plan formulas, cut c_k for k = 4 at the fit size, level 1-0.95^(1/12)),
         with the constants fitted (i) on all 77 / 70 samples of the fit half, as pw/lock2_r6_kill.py did, and
         (ii) on the NON-CARRIERS of the cell only, as the real cross-fit does (sizes from the carrier counts of section 3;
         which made-up samples are "carriers" does not matter, the first ones of each half are taken). All plain samples of the
         other half are planted and scored. Also: the share of cohorts in which the row is labelled "cannot see a deletion"
         (mean pi below 0.9, direction 1).
 part 3: the 17 made-up positives of R7 (i): mean pi over the 17 at s* = 1.0, 1.2, 1.4 (closed form, k = 4 cut at m = 77).
Run:  python3 lock3_r6.py > lock3_r6.out   (needs gb_plain147.tsv, gb_pos17.tsv, plan_split.tsv in this folder; seeds fixed below)"""
import numpy as np, csv
from scipy import stats as st
from multiprocessing import Pool
g = list(csv.DictReader(open('gb_plain147.tsv'), delimiter='\t')); p17 = list(csv.DictReader(open('gb_pos17.tsv'), delimiter='\t'))
half = {r['sample']: r['half'] for r in csv.DictReader(open('plan_split.tsv'), delimiter='\t')}
REF = np.array([half[r['sample']] == 'REF' for r in g])
LEVEL = 1 - 0.95**(1/12)
NC = {'A': (62, 63), 'C_P': (61, 63), 'D43': (75, 67), 'BC': (61, 62)}      # non-carriers REF, TEST = 77 - carriers, 70 - carriers (section 3)
def cut(m, k=4): return st.t.ppf(1 - (1 - .99**(1/k))/2, .3675*(m-1))*np.sqrt(1 + 1.57/m)
def band(p, level):
    d = np.array([1.0])
    for q in p: d = np.convolve(d, [1-q, q])
    c = np.cumsum(d); return int(np.argmax(c >= level/2)), int(np.argmax(c >= 1 - level/2))
def flagp(mu, sd, c): return st.norm.sf((c - mu)/sd) + st.norm.cdf((-c - mu)/sd)
def run(args):
    cell, s, reps, seed = args
    rng = np.random.default_rng(seed)
    n = np.rint(np.array([float(r[cell+'_30']) for r in g])*.98).astype(int); nb = n.mean(); sig = np.sqrt(max(s*s - 1, 0)/(4*nb))
    iref = np.where(REF)[0]; itest = np.where(~REF)[0]
    fits = {'all': (iref, itest), 'noncarrier': (iref[:NC[cell][0]], itest[:NC[cell][1]])}; scored = (itest, iref)
    dead = {'all': [0, 0, 0], 'noncarrier': [0, 0, 0]}; cannot = {'all': 0, 'noncarrier': 0}
    for _ in range(reps):
        f = np.clip(.5 + rng.normal(0, sig, 147), 0, 1); k = rng.binomial(n, f); z = (2*k - n)/np.sqrt(n)
        kp = rng.binomial(k, .5); npl = n - (k - kp); zp = (2*kp - npl)/np.sqrt(npl)
        for name in fits:
            anyd = False
            for d in (0, 1):
                zf = z[fits[name][d]]; b = np.median(zf); ss = max(1.0, 1.4826*np.median(np.abs(zf - b))); sf = zf.std(ddof=1); c = cut(len(fits[name][d])); sc = scored[d]
                flags = int((np.abs((zp[sc] - b)/ss) > c).sum())
                pi = flagp(((2/3 - 1)*np.sqrt(n[sc] - k[sc]/2) - .23*b)/ss, np.sqrt(max(.889 + .593*(sf*sf - 1), 1e-6))/ss, c)
                lo, hi = band(pi, LEVEL); out = not (lo <= flags <= hi); dead[name][d] += out; anyd |= out
                if d == 0: cannot[name] += pi.mean() < 0.9
            dead[name][2] += anyd
    return cell, s, reps, dead, cannot
if __name__ == '__main__':
    print("== part 1: variance of the planted z around the mean term -(1/3)*sqrt(n - k/2), true b = 0, n = 390, 400,000 made-up samples per s")
    print("   4f'(1-f') at f' = 1/3 = %.4f" % (4*(1/3)*(2/3)))
    rng = np.random.default_rng(20261115)
    for s in (1.0, 1.2, 1.4):
        n = 390; sig = np.sqrt((s*s-1)/(4*n)); f = np.clip(.5 + rng.normal(0, sig, 400000), 0, 1)
        k = rng.binomial(n, f); kp = rng.binomial(k, .5); n2 = n - (k - kp); z2 = (2*kp - n2)/np.sqrt(n2)
        resid = z2 + np.sqrt(n - k/2)/3
        print("   s = %.1f: measured variance %.4f ; plan's sd_i^2 at s* = 1: 0.889 + 0.593*(s^2-1) = %.4f ; measured minus 0.593*(s^2-1) = %.4f" % (s, resid.var(), .889 + .593*(s*s-1), resid.var() - .593*(s*s-1)))
    REPS = 20000
    print("== part 2: a correct pipeline outside the R6 band, %d made-up cohorts per (cell, s); level %.5f; k = 4 cut %.3f at m = 77, %.3f at 70" % (REPS, LEVEL, cut(77), cut(70)))
    jobs = [(c, s, REPS, 900000 + 10*i + j) for i, c in enumerate(('A', 'C_P', 'D43', 'BC')) for j, s in enumerate((1.0, 1.2, 1.4))]
    with Pool(12) as p: res = p.map(run, jobs)
    print("   cell s | constants fitted on all 77/70: dir1 dir2 EITHER, share 'cannot see' | fitted on the non-carriers (sizes, k = 4 cuts): dir1 dir2 EITHER (SE), share 'cannot see'")
    for cell, s, reps, dead, cannot in res:
        a = dead['all']; b = dead['noncarrier']
        print("   %-4s %.1f | %.4f %.4f %.4f, %.3f | (%d/%d, %.3f/%.3f) %.4f %.4f %.4f (%.4f), %.3f" % (cell, s, a[0]/reps, a[1]/reps, a[2]/reps, cannot['all']/reps,
              NC[cell][0], NC[cell][1], cut(NC[cell][0]), cut(NC[cell][1]), b[0]/reps, b[1]/reps, b[2]/reps, np.sqrt(b[2]/reps*(1-b[2]/reps)/reps), cannot['noncarrier']/reps))
    for s in (1.0, 1.2, 1.4):
        v = [d['noncarrier'][2]/r for c, s2, r, d, _ in res if s2 == s and c != 'A']
        print("   s = %.1f, non-carrier fits, rows C_P, D43, BC: EITHER from %.4f to %.4f" % (s, min(v), max(v)))
    print("== part 3: R7 (i), mean pi over the 17 positives (closed form, n = gb_pos17 x 0.98, k = 4 cut at m = 77 = %.3f, d = 0)" % cut(77))
    for sstar in (1.0, 1.2, 1.4):
        row = []
        for c in ('A', 'B_T', 'C_T', 'D43', 'BC', 'C_P'):
            n7 = np.array([float(r[c+'_30']) for r in p17])*.98
            row.append("%s %.3f" % (c, flagp(-np.sqrt(n7)/(3*sstar), np.sqrt(.889 + sstar**2 - 1)/sstar, cut(77)).mean()))
        print("   s* = %.1f (s taken = s*): " % sstar + "  ".join(row))
