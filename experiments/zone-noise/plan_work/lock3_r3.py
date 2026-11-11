"""Round 3 lock stage (answer to verify_round2.md V2-M1, V2-M6): A4 / R3 healthy-stop chance of the rule AS WRITTEN.
Rule: per cell and half, a sample stops the run if  n_voters/n_gb < r - max(5*sqrt(r(1-r)/n_gb), 0.06),  r = that half's median ratio;
the half's median must lie in [0.88, 1.00].  Healthy run = binomial dispersion only, the same true ratio for every sample.
Made-up ratios only. n_gb = gene-blind FILE COUNTS (gb_plain147.tsv, gb_pos17.tsv: no allele data); halves from plan_split.tsv.
The nine cells are drawn independently (the real cells are nested, so the figures are on the high side).
 (1) pw/lock2_small.py's own function (every sample at the cell mean n_gb) on finer grids: where the old 2.5 % came from
 (2) the rule as written: half median as r, each sample's own n_gb, plain samples only (REF 77 at S3, TEST 70 at S4), 40,000 runs per r
 (3) the median clause near the lower edge 0.88, cell A alone, 200,000 runs per r
 (4) the 17 positives, three readings: left out | lower clause against the REF median | lower clause against their own median
 (5) fragments of a positive relative to a plain sample (gene-blind file counts)
Run:  python3 lock3_r3.py > lock3_r3.out     (needs gb_plain147.tsv, gb_pos17.tsv, plan_split.tsv in this folder; seeds fixed below)"""
import numpy as np, csv
from scipy import stats as st
g = list(csv.DictReader(open('gb_plain147.tsv'), delimiter='\t')); p17 = list(csv.DictReader(open('gb_pos17.tsv'), delimiter='\t'))
half = {r['sample']: r['half'] for r in csv.DictReader(open('plan_split.tsv'), delimiter='\t')}
cells = ['A', 'B_T', 'C_T', 'B_P', 'C_P', 'BC', 'D43', 'D29', 'E']
N = {c: np.array([int(r[c+'_30']) for r in g]) for c in cells}
N17 = {c: np.array([int(r[c+'_30']) for r in p17]) for c in cells}
REF = np.array([half[r['sample']] == 'REF' for r in g])
print("samples: plain %d (REF %d, TEST %d), positives %d" % (len(g), REF.sum(), (~REF).sum(), len(p17)))

print("== (1) the function of pw/lock2_small.py (every sample at the cell mean n_gb, 9 cells x 147), floor 0.06, on finer grids")
nmean = {'A': 218, 'B_T': 238, 'C_T': 364, 'B_P': 184, 'C_P': 398, 'BC': 567, 'D43': 382, 'D29': 337, 'E': 103}
def stop_plan(rr, fl):
    tot = 1.0
    for c, n in nmean.items():
        thr = rr - max(5*np.sqrt(rr*(1-rr)/n), fl)
        pp = st.binom.cdf(int(np.floor(thr*n+1e-9)), n, rr) if thr >= 0 else 0.0
        tot *= (1-pp)**147
    return 1-tot
for step in (0.0025, 0.0005):
    gr = np.arange(0.88, 1.0001, step); v = [(stop_plan(r, .06), r) for r in gr]; mx = max(v)
    print("   grid step %.4f: largest %.4f at r = %.4f ; largest for r <= 0.96: %.4f" % (step, mx[0], mx[1], max(x for x, r in v if r <= 0.96+1e-9)))

def below(x, n, med):
    """the per-sample clause: any sample below its group median by more than max(5 binomial SD, 0.06)"""
    return (x < med - np.maximum(5*np.sqrt(med*(1-med)/n), 0.06) - 1e-12).any(1)

print("== (2) the rule as written, plain samples only: r = the half's median, each sample's own n_gb, 40,000 made-up runs per true r")
print("   true r | per-sample clause stops (either half) | SE | REF 77 alone (S3) | TEST 70 alone (S4) | median clause stops (some cell and half has its median outside [0.88, 1.00])")
REPS = 40000
grid = [0.88, 0.885, 0.89, 0.90, 0.92, 0.94, 0.96] + [round(x, 3) for x in np.arange(0.970, 0.9901, 0.001)] + [0.995, 0.999]
def one_r(args):
    i, r = args
    rng = np.random.default_rng(20270000 + i)           # one fixed seed per grid point
    s_ref = np.zeros(REPS, bool); s_test = np.zeros(REPS, bool); s_med = np.zeros(REPS, bool)
    for c in cells:
        x = rng.binomial(N[c], r, (REPS, 147))/N[c]
        for h, acc in ((REF, s_ref), (~REF, s_test)):
            med = np.median(x[:, h], 1, keepdims=True)
            acc |= below(x[:, h], N[c][h], med)
            s_med |= (med[:, 0] < 0.88) | (med[:, 0] > 1.0)
    return (s_ref | s_test).mean(), s_ref.mean(), s_test.mean(), s_med.mean()
from multiprocessing import Pool
with Pool(15) as pool: out = pool.map(one_r, list(enumerate(grid)))
res = {}
for r, (p, a, b, md) in zip(grid, out):
    res[r] = p
    print("   %.3f | %.4f | %.4f | %.4f | %.4f | %.4f" % (r, p, np.sqrt(p*(1-p)/REPS), a, b, md))
def mx(lo, hi): return max((res[r], r) for r in grid if lo - 1e-9 <= r <= hi + 1e-9)
print("   largest for r in 0.90-0.96: %.4f at r = %.3f" % mx(0.90, 0.96))
print("   largest for r in 0.90-1.00: %.4f at r = %.3f" % mx(0.90, 1.0))
band = [res[r] for r in grid if 0.970 - 1e-9 <= r <= 0.986 + 1e-9]
print("   range for r in 0.970-0.986: %.4f to %.4f" % (min(band), max(band)))
print("   at r = 0.990: %.4f ; at 0.995: %.4f ; at 0.999: %.4f" % (res[0.99], res[0.995], res[0.999]))

print("== (3) median clause near the lower edge, cell A alone: P(median of the half < 0.88), 200,000 made-up runs per true r")
rng = np.random.default_rng(20261112)
for r in (0.88, 0.885, 0.89, 0.90):
    x = rng.binomial(N['A'], r, (200000, 147))/N['A']
    print("   true r %.3f: REF 77 %.4f ; TEST 70 %.4f" % (r, (np.median(x[:, REF], 1) < 0.88).mean(), (np.median(x[:, ~REF], 1) < 0.88).mean()))

print("== (4) the 17 positives, per-sample clause, 40,000 made-up runs per true r (same true r for everyone)")
print("   true r | plain only | + positives against the REF median | + positives against their own median")
rng = np.random.default_rng(20261113)
for r in (0.92, 0.96, 0.975, 0.984, 0.99):
    plain = np.zeros(REPS, bool); vs_ref = np.zeros(REPS, bool); own = np.zeros(REPS, bool)
    for c in cells:
        x = rng.binomial(N[c], r, (REPS, 147))/N[c]; xp = rng.binomial(N17[c], r, (REPS, 17))/N17[c]
        mref = np.median(x[:, REF], 1, keepdims=True)
        plain |= below(x[:, REF], N[c][REF], mref) | below(x[:, ~REF], N[c][~REF], np.median(x[:, ~REF], 1, keepdims=True))
        vs_ref |= below(xp, N17[c], mref); own |= below(xp, N17[c], np.median(xp, 1, keepdims=True))
    a, b, d = plain.mean(), (plain | vs_ref).mean(), (plain | own).mean()
    print("   %.3f | %.4f | %.4f (+%.4f) | %.4f (+%.4f)" % (r, a, b, b - a, d, d - a))

print("== (5) gene-blind fragments of a positive relative to a plain sample (mean n_gb at 30x, file counts)")
print("   " + "  ".join("%s %.2f" % (c, N17[c].mean()/N[c].mean()) for c in cells))
