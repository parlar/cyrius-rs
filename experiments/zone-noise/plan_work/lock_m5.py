"""Lock stage: M5 bands checked at voters / gene-blind = 0.88, 0.90, 0.95, 1.00 (n = gene-blind table, all 147 rows, x ratio). Made-up z ~ N(0, s), m = 147,
hard = U <= U_max - 0.03 and the point estimates of the REF (first 77) and TEST (last 70) samples each <= U_max (the full Q2 rule).
2,000 cohorts per point. Run:  python3 lock_m5.py > lock_m5.out"""
import numpy as np
from sim_hard import U_bound, umax, g
rng=np.random.default_rng(555)
REPS=2000
def ph(cell,ratio,s,shift3=False):
    n=np.array([float(r[cell+'_30']) for r in g])*ratio; um=umax(n)
    z=rng.normal(0,s,(REPS,147))
    if shift3: z[:,:3]+=4
    U,_=U_bound(z); s1=z[:,:77].std(-1,ddof=1); s2=z[:,77:].std(-1,ddof=1)
    return float(((U<=um-0.03)&(s1<=um)&(s2<=um)).mean())
bands=[('C_P',1.0,'>=',0.97,False),('C_P',1.7,'<=',0.03,False),('B_P',0.85,'>=',0.60,False),('B_P',1.0,'<=',0.20,False),
       ('A',0.9,'>=',0.80,False),('A',1.2,'<=',0.05,False),('BC',1.5,'>=',0.85,False),('BC',1.9,'<=',0.12,False),
       ('D43',1.2,'>=',0.90,False),('D43',1.6,'<=',0.05,False),('D29',1.0,'in',(0.40,0.92),True)]
print("cell s band | P(hard) at voters/gb = 0.88 0.90 0.95 1.00 | pass at all four")
for cell,s,op,lim,sh in bands:
    ps=[ph(cell,r,s,sh) for r in (0.88,0.90,0.95,1.00)]
    ok=all((p>=lim) if op=='>=' else (p<=lim) if op=='<=' else (lim[0]<=p<=lim[1]) for p in ps)
    print(f"{cell}{' (3 shifted by 4 SD)' if sh else ''} s={s} {op} {lim} | "+"  ".join(f"{p:.3f}" for p in ps)+f" | {'yes' if ok else 'NO'}",flush=True)
