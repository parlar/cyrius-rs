import numpy as np, csv
from sim_hard import U_bound, umax, g, TIE
rng=np.random.default_rng(31337)
def ph(cell,R,m=147,reps=3000,extra=None):
    n=np.array([float(r[cell+'_30']) for r in g])*TIE
    lim=umax(n)-0.03
    z=rng.normal(0,R,(reps,m)); U,_=U_bound(z); return (U<=lim).mean(), lim
for cell,Rs in (('B_P',(0.85,0.9,1.0,1.2)),('B_T',(0.95,1.0,1.1,1.2,1.3)),('A',(0.95,1.0,1.1,1.2)),('C_P',(1.0,1.2,1.4,1.7)),('BC',(1.0,1.5,1.9,2.2)),('D43',(1.0,1.2,1.4,1.6)),('D29',(1.0,1.2,1.4,1.6))):
    print(cell,[(R,round(ph(cell,R)[0],3)) for R in Rs])
print("-- 3 carriers (z shift 4) in D29, true R 1.0 -> P(hard) with U=max(chi,jackknife) and no tail veto")
n=np.array([float(r['D29_30']) for r in g])*TIE; lim=umax(n)-0.03
z=rng.normal(0,1.0,(3000,147)); z[:,:3]+=4; U,s=U_bound(z); print(" P(hard)",(U<=lim).mean().round(3),"mean s",s.mean().round(3),"bar",round(lim,3))
