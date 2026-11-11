"""Round 2 lock stage: small numbers for edits 3, 4, 6 (made-up data / arithmetic / file counts only).
Run: python3 lock2_small.py > lock2_small.out   (needs gb_plain147.tsv, gb_pos17.tsv, lock_m5.out in this folder)"""
import numpy as np, csv, re
from scipy import stats as st
print("== M5: probability that a CORRECT implementation passes all 11 bands, given the 2,000-cohort means of lock_m5.out as truth")
rows=[]
for line in open('lock_m5.out'):
    m=re.match(r'(.*?) s=([\d.]+) (>=|<=|in) (.*?) \| ([\d. ]+) \|',line)
    if m: rows.append((m.group(1),m.group(3),m.group(4),[float(x) for x in m.group(5).split()]))
def okprob(op,lim,p,N):
    if op=='in':
        lo,hi=eval(lim); return st.binom.cdf(np.floor(hi*N),N,p)-st.binom.cdf(np.ceil(lo*N)-1,N,p)
    lim=float(lim)
    return st.binom.sf(np.ceil(lim*N)-1,N,p) if op=='>=' else st.binom.cdf(np.floor(lim*N),N,p)
for N in (200,2000):
    out=[]
    for j,r in enumerate((0.88,0.90,0.95,1.00)):
        pr=1.0
        for cell,op,lim,ps in rows: pr*=okprob(op,lim,ps[j],N)
        out.append(round(pr,3))
    print(f"{N} cohorts per setting: P(all 11 bands pass) at voters/gene-blind 0.88 0.90 0.95 1.00 =",out)
print("== A4/R3: per-sample threshold max(5*sqrt(r(1-r)/n_gb), FLOOR); healthy false-stop probability, binomial dispersion only")
print("   (all 9 cells at the same true r, 147 samples each, n_gb = the gene-blind means of section 3; the worst cell is E at r about 0.985)")
nn={'A':218,'B_T':238,'C_T':364,'B_P':184,'C_P':398,'BC':567,'D43':382,'D29':337,'E':103}
def stop(rr,fl):
    tot=1.0
    for c,N in nn.items():
        thr=rr-max(5*np.sqrt(rr*(1-rr)/N),fl)
        pp=st.binom.cdf(int(np.floor(thr*N+1e-9)),N,rr) if thr>=0 else 0.0
        tot*=(1-pp)**147
    return 1-tot
for fl in (0.0,0.03,0.06):
    print(f"floor {fl}:",{rr:round(stop(rr,fl),4) for rr in (0.88,0.92,0.96,0.98,0.99,0.995,0.999)})
grid=np.arange(0.88,1.0001,0.0025)
for fl in (0.06,):
    v=[(stop(rr,fl),rr) for rr in grid]; mx=max(v)
    print(f"floor {fl}: maximum over true r in 0.88-1.00 (step 0.0025): {mx[0]:.4f} at r = {mx[1]:.4f}; at r 0.88-0.96 at most {max(stop(rr,fl) for rr in grid if rr<=0.96):.4f}")
for N in (103,218,567):
    rb=[r for r in np.arange(0.5,1.0,0.0005) if 5*np.sqrt(r*(1-r)/N)<0.06]
    print(f"n_gb {N}: the 0.06 floor binds (5 SD < 0.06) for r >= {min(r for r in rb if r>0.9):.4f}")
print("== R7(i) predicted misses of 17 with an offset difference d = b_pos - b_ref: mu = (-sqrt(n)/3 + d)/s*, k = 4 cut 3.354")
p17=list(csv.DictReader(open('gb_pos17.tsv'),delimiter='\t'))
def pi(mu,sd,c): return st.norm.sf((c-mu)/sd)+st.norm.cdf((-c-mu)/sd)
for cell in ('A','C_T'):
    n=np.array([float(r[cell+'_30']) for r in p17])*0.98; s=1.2; ss=max(1,s)
    print(cell,"s*=1.2:",{d:round(float((1-pi((-np.sqrt(n)/3+d)/ss,np.sqrt(0.889+s*s-1)/ss,3.354)).sum()),1) for d in (-1.88,-0.43,0.0,0.43,1.88)})
