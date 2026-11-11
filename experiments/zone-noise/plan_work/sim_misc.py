import numpy as np
from scipy import stats as st
from sim_cut import cutf, madsd
from sim_q5 import crossfit, fit, alarms
from sim_hard import U_bound
rng=np.random.default_rng(99)
print("== B0 trigger OC (B0 alarms minus cross-fit alarms, same ~147 samples, k=4 rows, 77/70 split)")
for R in (1.0,1.1,1.2,1.3,1.4):
    reps=6000; k=4
    A=rng.normal(0,R,(reps,k,77)); B=rng.normal(0,R,(reps,k,70))
    cal=0
    for fx,tx in ((A,B),(B,A)):
        b,s=fit(fx,'rob'); c=cutf(fx.shape[-1],k,'t_rob'); cal=cal+alarms(tx,b,s,c).sum(1)
    c0=st.norm.ppf(1-(1-(0.99)**(1/k))/2)
    b0=(np.abs(np.concatenate([A,B],-1))>c0).any(1).sum(1)
    d=b0-cal
    print(f"R {R}: mean B0 {b0.mean():.2f} cal {cal.mean():.2f}  P(d>=2) {np.mean(d>=2):.3f}  P(d>=3) {np.mean(d>=3):.3f}  P(d>=4) {np.mean(d>=4):.3f}")
print("== mutants of the cut (single direction, 77 fit/70 test, k=4, R=1.3 and 1.5)")
def rate(R,mref,mte,k,cutkind,scale='rob',floor=True,reps=20000):
    ref=rng.normal(0,R,(reps,k,mref)); te=rng.normal(0,R,(reps,k,mte))
    if scale=='rob': b=np.median(ref,-1); s=madsd(ref)
    else: b=ref.mean(-1); s=ref.std(-1,ddof=1)
    if floor: s=np.maximum(s,1.0)
    if cutkind=='norm': c=cutf(mref,k,'norm')
    elif cutkind=='rob': c=cutf(mref,k,'t_rob')
    elif cutkind=='perrow': c=cutf(mref,1,'t_rob')
    return (np.abs((te-b[...,None])/s[...,None])>c).any(1).mean()*100
for R in (1.3,1.5):
    print(R,"correct",round(rate(R,77,70,4,'rob'),3),"| normal cut w/ robust s",round(rate(R,77,70,4,'norm'),3),"| 1% per row (k=1 cut)",round(rate(R,77,70,4,'perrow'),3),"| no floor",round(rate(R,77,70,4,'rob',floor=False),3))
print("== test side spread x1.18 single direction, correct cut")
ref=rng.normal(0,1.3,(20000,4,77)); te=rng.normal(0,1.3*1.18,(20000,4,70))
b,s=fit(ref,'r'); c=cutf(77,4,'t_rob'); print(round(alarms(te,b,s,c).mean()*100,3))
print("== offset b=0.4: constant shift in test of 0.4 SD (z units)")
te=rng.normal(0.4,1.3,(20000,4,70)); print(round(alarms(te,b,s,c).mean()*100,3))
print("== Q4: block variance multiple v -> P(lower jackknife bound of s43/s29 > T4), m=147, w=n29/n43=0.88, T4=1/sqrt(.88)")
w=0.88; T4=1/np.sqrt(w)
for v in (1,2,4,6,9):
    reps=3000; m=147
    z29=rng.normal(0,1.2,(reps,m)); zE=rng.normal(0,1.2*np.sqrt(v),(reps,m))
    z43=np.sqrt(w)*z29+np.sqrt(1-w)*zE
    ratio=np.log(z43.std(-1,ddof=1)/z29.std(-1,ddof=1))
    # paired delete-one jackknife SE
    def lsd(z,i): 
        mm=z.shape[-1]-1; S=z.sum(-1,keepdims=True); S2=(z**2).sum(-1,keepdims=True); mean=(S-z)/mm; var=((S2-z**2)-mm*mean**2)/(mm-1); return 0.5*np.log(var)
    lj=lsd(z43,0)-lsd(z29,0); se=np.sqrt((m-1)/m*((lj-lj.mean(-1,keepdims=True))**2).sum(-1))
    low=np.exp(ratio-st.norm.ppf(0.95)*se)
    print(f" v={v}: P(D29 by ratio rule) {np.mean(low>T4):.3f}   mean ratio {np.exp(ratio).mean():.3f}")
print("== Q4 carrier rule: one carrier with f-shift 0.25 (z shift 0.5*sqrt(nE)), nE=100 -> z' shift/s*; cut 3.57")
for s_star in (1.0,1.2,1.4):
    sh=0.5*np.sqrt(100)/s_star; print(" s*",s_star,"power",round(st.norm.sf(3.57-sh)+st.norm.cdf(-3.57-sh),3))
print(" family-wise false veto under null (147 samples, cut 3.57):",round(1-(1-2*st.norm.sf(3.57))**147,4))
