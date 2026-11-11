"""Lock stage: R6 / R7 closed forms on made-up data (n from the gene-blind table x 0.98, made-up z).
R6 plant: every D6-voting name is dropped with probability 0.5 (D6 share 1/2 -> 1/3). Corrected closed form (arithmetic audit):
   mu_i = (2f'-1)*sqrt(n_i')/s* - 0.23*b_ref/s*,  sd_i = sqrt(0.889 + 0.593*(s^2-1))/s*,  f' = 1/3, n_i' = n_i - k_i/2, s* = max(1, s).
R7 (i) has no plant: mu_i = -sqrt(n_i)/(3 s*), sd_i = sqrt(0.889 + (s^2-1))/s* (the 0.23 and 0.593 come from the plant and do not arise).
Run:  python3 lock_r6.py > lock_r6.out"""
import numpy as np, csv
from scipy import stats as st
rng=np.random.default_rng(20261113)
g=list(csv.DictReader(open('gb_plain147.tsv'),delimiter='\t')); p17=list(csv.DictReader(open('gb_pos17.tsv'),delimiter='\t'))
C4=3.354   # k = 4 cut at m_fit = 77 (lock_numbers.out)
def pi(mu,sd,c): return st.norm.sf((c-mu)/sd)+st.norm.cdf((-c-mu)/sd)
def r6_old(n,s,b,c):  # form in the draft
    ss=max(1,s); n_=n-n/4; return pi((-1/3*np.sqrt(n_)-b)/ss,np.sqrt(0.889+s*s-1)/ss,c)
def r6_new(n,s,b,c):
    ss=max(1,s); n_=n-n/4; return pi((-1/3*np.sqrt(n_)-0.23*b)/ss,np.sqrt(0.889+0.593*(s*s-1))/ss,c)
print("== R6 power at the bar: mean over the 147 samples of the closed-form flag probability, k = 4 cut 3.354, b_ref = 0")
for cell in ('C_P','C_T','D43','BC'):
    n=np.array([float(r[cell+'_30']) for r in g])*0.98
    print(cell,"n_bar %.0f"%n.mean(),{s:(round(r6_old(n,s,0,C4).mean(),3),round(r6_new(n,s,0,C4).mean(),3)) for s in (1.0,1.2,1.4)},"(draft form, corrected form)")
print("== R6 closed form against a direct simulation of the plant (made-up cohorts of 147, 3000 each; flags/sample)")
def sim_plant(cell,s,b,reps=3000):
    n=np.round(np.array([float(r[cell+'_30']) for r in g])*0.98).astype(int); nb=n.mean()
    sig2=(s*s-1)/(4*nb); d0=b/(2*np.sqrt(nb)); ss=max(1,s); out=[]
    for _ in range(reps):
        f=np.clip(0.5+d0+rng.normal(0,np.sqrt(sig2),n.size),0,1); k=rng.binomial(n,f); z=(2*k-n)/np.sqrt(n)
        kk=rng.binomial(k,0.5); n2=n-(k-kk); z2=(2*kk-n2)/np.sqrt(n2)
        out.append((np.abs((z2-b)/ss)>C4).mean())
    nn=n.astype(float); return np.mean(out), r6_old(nn,s,b,C4).mean(), r6_new(nn,s,b,C4).mean()
for cell,s,b in (('C_P',1.2,0.0),('C_P',1.4,0.0),('C_P',1.2,0.4),('C_P',1.2,-0.4),('D43',1.2,-0.4),('A',1.2,-1.88)):
    a,o,nw=sim_plant(cell,s,b); print(f"{cell} s={s} b={b}: simulated {a:.3f} | draft form {o:.3f} | corrected {nw:.3f}")
print("== R7 (i) predicted misses of 17 (positives NOT flagged), k = 4 cut 3.354, no plant")
for s in (1.0,1.2,1.4):
    row={};row2={}
    for cell in ('A','B_T','C_T','D43'):
        n=np.array([float(r[cell+'_30']) for r in p17])*0.98
        ss=max(1,s); mu=-np.sqrt(n)/3/ss
        row[cell]=round(float((1-pi(mu,np.sqrt(0.889+s*s-1)/ss,C4)).sum()),1)
        row2[cell]=round(float((1-pi(mu,np.sqrt(0.889+0.593*(s*s-1))/ss,C4)).sum()),1)
    print(f"s*={s}: unplanted form {row} | with the plant weight 0.593 (sensitivity only) {row2}")
print("== R7 (i) closed form against a direct simulation: N=3 f=1/3 positives, excess fraction SD as in the N=4 cohort, own offset = b_ref (3000 draws of 17)")
def sim_pos(cell,s,reps=3000):
    n=np.round(np.array([float(r[cell+'_30']) for r in p17])*0.98).astype(int)
    nb=np.array([float(r[cell+'_30']) for r in g]).mean()*0.98; sig2=(s*s-1)/(4*nb); ss=max(1,s); miss=[]
    for _ in range(reps):
        f=np.clip(1/3+rng.normal(0,np.sqrt(sig2),n.size),0,1); k=rng.binomial(n,f); z=(2*k-n)/np.sqrt(n)
        miss.append((np.abs(z/ss)<=C4).sum())
    return np.mean(miss)
for cell in ('C_T','A'):
    for s in (1.2,):
        n=np.array([float(r[cell+'_30']) for r in p17])*0.98; ss=max(1,s)
        print(cell,s,"simulated misses %.1f"%sim_pos(cell,s),"| unplanted form %.1f"%(1-pi(-np.sqrt(n)/3/ss,np.sqrt(0.889+s*s-1)/ss,C4)).sum(),"| weight 0.593 form %.1f"%(1-pi(-np.sqrt(n)/3/ss,np.sqrt(0.889+0.593*(s*s-1))/ss,C4)).sum())
print("== band rule: per-check level 1-0.95^(1/c), c = 3 * K_ref rows; 4 rows -> c = 12:",round(1-0.95**(1/12),5),"; band = [smallest j with P(X<=j) >= level/2, smallest j with P(X<=j) >= 1-level/2]")
