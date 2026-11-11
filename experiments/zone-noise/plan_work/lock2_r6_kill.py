"""Round 2 lock stage: how often a CORRECT pipeline fails the R6 / R7 (i) band, with the fitted-constant error included.
Made-up z only (n from the gene-blind table x 0.98; halves from plan_split.tsv). Plan formulas as written in section 8:
 R6  plant: mu_i = ((2f'-1)*sqrt(n_i') - 0.23*b_ref)/s*, sd_i = sqrt(0.889 + 0.593*(s_fit^2-1))/s*, f' = 1/3, n_i' = n_i - k_i/2
 R7(i) no plant: mu_i = -sqrt(n_i)/(3 s*), sd_i = sqrt(0.889 + s_fit^2 - 1)/s*   (positives share the cohort offset, so it cancels in z - b_ref)
 cut c_k = t_{0.3675(m-1)}(1-p_k/2)*sqrt(1+1.57/m), k = 4, m = fit-half size; band level 1-0.95^(1/12) = 0.00427.
 constants b_ref = median, s* = max(1, 1.4826 MAD), s_fit = SD of the fit half, all fitted on the fit half; both directions of the cross-fit.
Usage:  python3 lock2_r6_kill.py CELL REPS > out      (CELL in A, C_P, D43, BC, ...)"""
import numpy as np, csv, sys
from scipy import stats as st
g=list(csv.DictReader(open('gb_plain147.tsv'),delimiter='\t'))
p17=list(csv.DictReader(open('gb_pos17.tsv'),delimiter='\t'))
sp={r['sample']:r['half'] for r in csv.DictReader(open('plan_split.tsv'),delimiter='\t')}
half=np.array([sp[r['sample']]=='REF' for r in g])
def pb(p):
    pm=np.array([1.0])
    for x in p: pm=np.convolve(pm,[1-x,x])
    return pm
def band(p,level):
    c=np.cumsum(pb(p)); return int(np.argmax(c>=level/2)), int(np.argmax(c>=1-level/2))
def ck(m,k=4):
    p=1-.99**(1/k); return st.t.ppf(1-p/2,.3675*(m-1))*np.sqrt(1+1.57/m)
def pi(mu,sd,c): return st.norm.sf((c-mu)/sd)+st.norm.cdf((-c-mu)/sd)
LEVEL=1-.95**(1/12)
cell=sys.argv[1]; reps=int(sys.argv[2])
rng=np.random.default_rng(20261114)
n=np.round(np.array([float(r[cell+'_30']) for r in g])*.98).astype(int); nb=n.mean()
n7=np.round(np.array([float(r[cell+'_30']) for r in p17])*.98).astype(int)
print(f"cell {cell}: n_bar {nb:.0f}; {reps} made-up cohorts per s; level {LEVEL:.5f}; cut at m=77 {ck(77):.3f}, at m=70 {ck(70):.3f}")
print("s_true | R6 false-dead per direction (fit REF/score TEST, fit TEST/score REF) | R6 row killed in either direction | R7(i) false-dead (fit REF, 17 made-up positives)")
for s in (1.0,1.2,1.4):
    sig=np.sqrt((s*s-1)/(4*nb)); f1=[0,0]; fe=0; r7=0
    for _ in range(reps):
        f=np.clip(.5+rng.normal(0,sig,147),0,1); k=rng.binomial(n,f); z=(2*k-n)/np.sqrt(n)
        kk=rng.binomial(k,.5); n2=n-(k-kk); z2=(2*kk-n2)/np.sqrt(n2); bad=False
        for d,(fit,sc) in enumerate(((half,~half),(~half,half))):
            zf=z[fit]; b=np.median(zf); ss=max(1,1.4826*np.median(abs(zf-b))); sd=zf.std(ddof=1); c=ck(fit.sum())
            flag=(abs((z2[sc]-b)/ss)>c).sum(); nn=n[sc]-k[sc]/2
            mu=((2/3-1)*np.sqrt(nn)-0.23*b)/ss; sdi=np.sqrt(.889+.593*(sd*sd-1))/ss
            lo,hi=band(pi(mu,sdi,c),LEVEL); x=not(lo<=flag<=hi); f1[d]+=x; bad|=x
        fe+=bad
        zf=z[half]; b=np.median(zf); ss=max(1,1.4826*np.median(abs(zf-b))); sd=zf.std(ddof=1); c=ck(half.sum())
        f7=np.clip(1/3+rng.normal(0,sig,17),0,1); k7=rng.binomial(n7,f7); z7=(2*k7-n7)/np.sqrt(n7)
        flag=(abs((z7-b)/ss)>c).sum(); mu=(-np.sqrt(n7)/3-0)/ss; sdi=np.sqrt(.889+sd*sd-1)/ss
        lo,hi=band(pi(mu,sdi,c),LEVEL); r7+= not(lo<=flag<=hi)
    print(f"{s} | {f1[0]/reps:.4f}  {f1[1]/reps:.4f} | {fe/reps:.4f} | {r7/reps:.4f}",flush=True)
