import numpy as np
from scipy import stats as st
from sim_cut import cutf, madsd
rng=np.random.default_rng(777)
def fit(z,kind):
    b=np.median(z,-1); s=np.maximum(madsd(z),1.0); return b,s
def alarms(zte,b,s,c):
    return (np.abs((zte-b[...,None])/s[...,None])>c).any(1)
def crossfit(R,k,mA,mB,reps,shift_frac=0.0,shift=4.0,rate_mult=1.0):
    # null: z ~ N(0,R); optional hidden conversions: frac of samples shifted by `shift` in one random row
    A=rng.normal(0,R,(reps,k,mA)); B=rng.normal(0,R,(reps,k,mB))
    if shift_frac>0:
        for X in (A,B):
            m=X.shape[-1]; hit=rng.random((reps,m))<shift_frac; row=rng.integers(0,k,(reps,m))
            for r in range(k): X[:,r,:]+=np.where(hit&(row==r),shift,0)
    out=[]
    for fitX,testX in ((A,B),(B,A)):
        b,s=fit(fitX,'rob'); c=cutf(fitX.shape[-1],k,'t_rob')
        out.append(alarms(testX,b,s,c).sum(1))
    return out[0]+out[1], out
if __name__=='__main__':
    for R in (1.0,1.3,1.5):
        for k in (2,4):
            for (mA,mB) in ((70,60),(77,70)):
                tot,(d1,d2)=crossfit(R,k,mA,mB,20000)
                m=mA+mB
                print(f"R {R} k {k} fit/test sizes {mA},{mB}: per-sample rate {tot.mean()/m*100:.3f}%  mean A {tot.mean():.2f}  P(A>=5) {np.mean(tot>=5):.4f} P(A>=6) {np.mean(tot>=6):.4f} P(A>=7) {np.mean(tot>=7):.4f}")
    print("-- 2% hidden conversions (shift 4), k=4, 70/60")
    tot,_=crossfit(1.2,4,70,60,20000,shift_frac=0.02)
    print("  alarms incl converted samples: mean",tot.mean().round(2),"P(A>=5)",np.mean(tot>=5).round(3),"P(A>=7)",np.mean(tot>=7).round(3))
    print("-- operating curve of the alarm count: test spread inflated (true rate 2,3,4%) approximated by R_test/R_ref")
    for infl in (1.0,1.1,1.18,1.3):
        A=rng.normal(0,1.2,(20000,4,70)); B=rng.normal(0,1.2*infl,(20000,4,60))
        b,s=fit(A,'rob'); c=cutf(70,4,'t_rob'); a1=alarms(B,b,s,c).sum(1)
        b2,s2=fit(B,'rob'); c2=cutf(60,4,'t_rob'); a2=alarms(A,b2,s2,c2).sum(1)
        tot=a1+a2; print(f"  spread x{infl}: rate {a1.mean()/60*100:.2f}% (test side) ; P(A>=5) {np.mean(tot>=5):.3f} P(A>=7) {np.mean(tot>=7):.3f}")
