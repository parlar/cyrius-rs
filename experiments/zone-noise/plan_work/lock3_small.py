"""Round 3 lock stage (answer to verify_round2.md V2-S1, V2-S10c and small arithmetic): made-up data and arithmetic only.
 (1) Q2 top-3 share of sum (z-b)^2 for normal z at m = 147: 99th percentile and median, 100,000 replicates
 (2) Q4 rule (b): the one-sided normal factor, and what M8 gives at block variance 1x and 6x with 1.645 SE and with 1.96 SE
     (same construction as pw/sim_misc.py: z_D43 = sqrt(w) z_D29 + sqrt(1-w) z_E, w = 0.88, s = 1.2, m = 147), 20,000 made-up cohorts
 (3) sums of stored R6 false-kill rates (pw/lock2_r6_kill.out) for rows that can stand in one K_ref
 (4) arithmetic of the R6 plant constants (drop each D6 name with probability 1/2: f' = f/(2-f))
Run:  python3 lock3_small.py > lock3_small.out   (needs lock2_r6_kill.out in this folder; seeds fixed below)"""
import numpy as np, re
from scipy import stats as st
print("== (1) Q2 top-3 share of sum (z-b)^2, normal z, m = 147, 100,000 replicates")
rng = np.random.default_rng(20261116)
z = rng.normal(0, 1, (100000, 147)); r2 = (z - z.mean(1, keepdims=True))**2; sh = np.sort(r2, 1)[:, -3:].sum(1)/r2.sum(1)
print("   99th percentile %.4f ; median %.4f" % (np.percentile(sh, 99), np.median(sh)))
print("== (2) Q4 rule (b): one-sided 95 %% factor norm.ppf(0.95) = %.4f (two-sided 95 %%: norm.ppf(0.975) = %.4f)" % (st.norm.ppf(.95), st.norm.ppf(.975)))
rng = np.random.default_rng(20261117)
w = 0.88; T4 = 1/np.sqrt(w); m = 147; reps = 20000
def lsd(z):
    mm = z.shape[-1] - 1; S = z.sum(-1, keepdims=True); S2 = (z**2).sum(-1, keepdims=True); mean = (S - z)/mm
    return 0.5*np.log(((S2 - z**2) - mm*mean**2)/(mm - 1))
for v in (1, 6):
    z29 = rng.normal(0, 1.2, (reps, m)); zE = rng.normal(0, 1.2*np.sqrt(v), (reps, m)); z43 = np.sqrt(w)*z29 + np.sqrt(1-w)*zE
    ratio = np.log(z43.std(-1, ddof=1)/z29.std(-1, ddof=1)); lj = lsd(z43) - lsd(z29)
    se = np.sqrt((m-1)/m*((lj - lj.mean(-1, keepdims=True))**2).sum(-1))
    print("   block variance %dx: P(rule (b) picks D29) with exp(ln ratio - 1.645 SE) > T4: %.4f ; with 1.96 SE: %.4f   (T4 = %.4f)" % (v, np.mean(np.exp(ratio - st.norm.ppf(.95)*se) > T4), np.mean(np.exp(ratio - st.norm.ppf(.975)*se) > T4), T4))
print("== (3) pw/lock2_r6_kill.out, row killed in either direction, per cell and s (constants fitted on all 77 / 70)")
rate = {}; cell = None
for line in open('lock2_r6_kill.out'):
    mm = re.match(r'cell (\S+):', line)
    if mm: cell = mm.group(1); continue
    mm = re.match(r'([\d.]+) \| [\d.]+\s+[\d.]+ \| ([\d.]+) \|', line)
    if mm and cell: rate[(cell, float(mm.group(1)))] = float(mm.group(2))
for s in (1.0, 1.2, 1.4):
    print("   s = %.1f: " % s + "  ".join("%s %.4f" % (c, rate[(c, s)]) for c in ('A', 'C_P', 'D43', 'BC')) +
          " ; A + C_P + D43 + BC = %.4f ; A + BC + D43 = %.4f ; A + C_P + D43 = %.4f" % (sum(rate[(c, s)] for c in ('A', 'C_P', 'D43', 'BC')), sum(rate[(c, s)] for c in ('A', 'BC', 'D43')), sum(rate[(c, s)] for c in ('A', 'C_P', 'D43'))))
print("== (4) R6 plant constants at f = 0.5: f' = f/(2-f) = %.4f ; df'/df = 2/(2-f)^2 = %.4f ; x sqrt(n'/n) = sqrt(0.75): %.4f ; 1 - that = %.4f ; its square = %.4f ; 4f'(1-f') = %.4f" % (
    .5/1.5, 2/1.5**2, 2/1.5**2*np.sqrt(.75), 1 - 2/1.5**2*np.sqrt(.75), (2/1.5**2*np.sqrt(.75))**2, 4*(1/3)*(2/3)))
