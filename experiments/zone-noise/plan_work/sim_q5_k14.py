"""Lock stage: Q5 null for k = 1..4, fit/test sizes 77/70, true s in S, >= 100,000 replicates per (k, s).
Re-uses crossfit() of sim_q5.py (fitted cut, median/MAD, floor 1, both directions). Chunks of 20,000 replicates, fixed seeds.
Run:  python3 sim_q5_k14.py > sim_q5_k14.out"""
import numpy as np, sim_q5
REPS=100000; CH=20000
print(f"Q5 null, fit/test sizes 77/70, both directions, {REPS} replicates per (k, s), seed 1000*k + 10*chunk + index of s")
worst5=worst8=0
for k in (1,2,3,4):
    for si,R in enumerate((1.0,1.2,1.3,1.5,1.75,2.0)):
        tots=[]
        for ch in range(REPS//CH):
            sim_q5.rng=np.random.default_rng(1000*k+10*ch+si)
            tot,_=sim_q5.crossfit(R,k,77,70,CH); tots.append(tot)
        tot=np.concatenate(tots)
        p5=np.mean(tot>=5); p8=np.mean(tot>=8); worst5=max(worst5,p5); worst8=max(worst8,p8)
        print(f"k {k} s {R}: per-sample rate {tot.mean()/147*100:.3f}%  mean A {tot.mean():.3f}  P(A>=5) {p5:.4f}  P(A>=8) {p8:.5f}  (SE {np.sqrt(p5*(1-p5)/REPS):.4f} / {np.sqrt(max(p8,1e-9)*(1-p8)/REPS):.5f})",flush=True)
print(f"MAX over k = 1..4 and s = 1.0..2.0: P(A>=5) {worst5:.4f}  P(A>=8) {worst8:.5f}")
