"""Round 3 lock stage (answer to verify_round2.md V2-M2, V2-M3, V2-S2, V2-S10a): control M5 and the dead-band table.
Made-up z ~ N(0, s), m = 147 (first 77 = REF, last 70 = TEST). n enters only through U_max = sqrt(1 + n_bar*(1/144 - 1/n_q10)).
n = gene-blind FILE COUNTS of gb_plain147.tsv (no allele data) times a voters/gene-blind ratio.
hard = U <= U_max - 0.03 and the SD of the first 77 and of the last 70 each <= U_max (the full Q2 rule; U_bound of sim_hard.py).
 (a) P(hard) for the 11 M5 bands at ratio 0.88, 0.90, 0.95, 1.00, for two n tables:
       REF-77  = the 77 REF rows (plan_split.tsv): the table control M5 names, used at S1
       ALL-147 = all rows: what pw/lock_m5.py used
     100,000 made-up cohorts per point (SE at most 0.0016).
 (b) P(a correct implementation passes all 11 bands with 2,000 cohorts per setting), per ratio and for the four ratios together,
     taking the 100,000-cohort values of (a) as the truth; the same with 200 cohorts.
 (c) dead-band table, last column: P(refuted) at the printed s (= U_max/0.897) with L = min(chi-square bound, jackknife bound),
     and the s where P(refuted) reaches 50 %; 40,000 cohorts per point, n = ALL-147 x 0.98.
 (d) P(hard) at true s = 1.2 for BC (and C_P, D43, D29), U part only as pw/sim_hard2.py, 40,000 cohorts.
Run:  python3 lock3_m5.py > lock3_m5.out     (needs gb_plain147.tsv, plan_split.tsv, sim_hard.py in this folder; seeds fixed below)"""
import numpy as np, csv
from scipy import stats as st
from multiprocessing import Pool
from sim_hard import U_bound, umax, g
half = {r['sample']: r['half'] for r in csv.DictReader(open('plan_split.tsv'), delimiter='\t')}
REF = np.array([half[r['sample']] == 'REF' for r in g])
def ntab(cell, ref_only):
    v = np.array([float(r[cell+'_30']) for r in g]); return v[REF] if ref_only else v
BANDS = [('C_P', 1.0, '>=', .97, 0), ('C_P', 1.7, '<=', .03, 0), ('B_P', .85, '>=', .60, 0), ('B_P', 1.0, '<=', .20, 0), ('A', .9, '>=', .80, 0), ('A', 1.2, '<=', .05, 0),
         ('BC', 1.5, '>=', .85, 0), ('BC', 1.9, '<=', .12, 0), ('D43', 1.2, '>=', .90, 0), ('D43', 1.6, '<=', .05, 0), ('D29', 1.0, 'in', (.40, .92), 1)]
RATIOS = (0.88, 0.90, 0.95, 1.00)
def L_bound(z):
    """lower one-sided 97.5 % bound of section 2: the smaller of the chi-square bound and the jackknife bound"""
    m = z.shape[-1]; s = z.std(-1, ddof=1)
    S = z.sum(-1, keepdims=True); S2 = (z**2).sum(-1, keepdims=True); mm = m - 1
    mean_j = (S - z)/mm; var_j = ((S2 - z**2) - mm*mean_j**2)/(mm - 1); lj = 0.5*np.log(var_j)
    se = np.sqrt((m-1)/m*((lj - lj.mean(-1, keepdims=True))**2).sum(-1))
    return np.minimum(s*np.sqrt((m-1)/st.chi2.ppf(.975, m-1)), np.exp(np.log(s) - 1.96*se))
def p_hard(args):
    um, s, shift3, reps, seed, halves = args
    rng = np.random.default_rng(seed); hit = 0
    for _ in range(reps//10000):
        z = rng.normal(0, s, (10000, 147))
        if shift3: z[:, :3] += 4
        U, _ = U_bound(z); ok = U <= um - 0.03
        if halves: ok &= (z[:, :77].std(-1, ddof=1) <= um) & (z[:, 77:].std(-1, ddof=1) <= um)
        hit += ok.sum()
    return hit/reps
def p_refuted(args):
    um, s, reps, seed = args
    rng = np.random.default_rng(seed); hit = 0
    for _ in range(reps//10000):
        z = rng.normal(0, s, (10000, 147)); hit += (L_bound(z) > um).sum()
    return hit/reps
def okprob(op, lim, p, n):
    if op == 'in': return st.binom.cdf(np.floor(lim[1]*n + 1e-9), n, p) - st.binom.cdf(np.ceil(lim[0]*n - 1e-9) - 1, n, p)
    return st.binom.sf(np.ceil(lim*n - 1e-9) - 1, n, p) if op == '>=' else st.binom.cdf(np.floor(lim*n + 1e-9), n, p)
if __name__ == '__main__':
    REPS = 100000
    jobs = []; key = []
    for t, ref_only in enumerate((True, False)):
        for i, (cell, s, op, lim, sh) in enumerate(BANDS):
            for j, r in enumerate(RATIOS):
                jobs.append((umax(ntab(cell, ref_only)*r), s, bool(sh), REPS, 300000 + 1000*t + 10*i + j, True)); key.append((ref_only, i, j))
    with Pool(24) as p: out = p.map(p_hard, jobs)
    P = dict(zip(key, out))
    for ref_only in (True, False):
        name = "REF-77 " if ref_only else "ALL-147"
        print("== (a) n table %s x ratio: P(hard), %d made-up cohorts per point, full Q2 rule" % (name, REPS))
        print("   band | ratio 0.88 0.90 0.95 1.00 | inside the band at all four")
        for i, (cell, s, op, lim, sh) in enumerate(BANDS):
            ps = [P[(ref_only, i, j)] for j in range(4)]
            ok = all((p >= lim) if op == '>=' else (p <= lim) if op == '<=' else (lim[0] <= p <= lim[1]) for p in ps)
            print("   %-4s s=%.2f %s %s%s | " % (cell, s, op, lim, ' (3 samples +4 SD)' if sh else '') + "  ".join("%.4f" % p for p in ps) + " | %s" % ('yes' if ok else 'NO'))
        for n in (2000, 200):
            per = []
            for j in range(4):
                pr = 1.0
                for i, (cell, s, op, lim, sh) in enumerate(BANDS): pr *= okprob(op, lim, P[(ref_only, i, j)], n)
                per.append(pr)
            print("   (b) %s, %4d cohorts per setting: P(all 11 bands pass) at ratio 0.88 0.90 0.95 1.00 = " % (name, n) + "  ".join("%.4f" % x for x in per) + " ; all four runs together %.4f" % np.prod(per))
    print("== (c) dead-band table, last column (n = ALL-147 x 0.98, m = 147), 40,000 made-up cohorts per point")
    print("   cell | U_max | printed s = U_max/0.897 | P(refuted) there, L = min(chi-square, jackknife) | s where P(refuted) first reaches 0.50 (grid 0.01) | difference")
    tab = {'A': 1.31, 'B_T': 1.38, 'C_T': 1.73, 'B_P': 1.19, 'C_P': 1.81, 'BC': 2.17, 'D43': 1.77, 'D29': 1.66}
    chi_lo = np.sqrt(146/st.chi2.ppf(.975, 146))
    for ci, (cell, printed) in enumerate(tab.items()):
        um = umax(ntab(cell, False)*.98)
        grid = [round(printed + d, 2) for d in np.arange(0.0, 0.0501, 0.01)]
        with Pool(6) as p: pr = p.map(p_refuted, [(um, s, 40000, 500000 + 100*ci + k) for k, s in enumerate(grid)])
        s50 = next((s for s, q in zip(grid, pr) if q >= 0.5), None)
        print("   %-4s | %.3f | %.2f (U_max/%.4f = %.3f) | %.3f | %s | %s" % (cell, um, printed, chi_lo, um/chi_lo, pr[0], "%.2f" % s50 if s50 else "above grid", "+%.2f" % (s50 - printed) if s50 else "-"))
    print("== (d) P(hard) at true s = 1.2, U part only (as pw/sim_hard2.py), n = ALL-147 x 0.98, 40,000 made-up cohorts")
    cs = ('C_P', 'BC', 'D43', 'D29')
    with Pool(4) as p: pr = p.map(p_hard, [(umax(ntab(c, False)*.98), 1.2, False, 40000, 700000 + k, False) for k, c in enumerate(cs)])
    print("   " + "  ".join("%s %.4f" % (c, q) for c, q in zip(cs, pr)))
