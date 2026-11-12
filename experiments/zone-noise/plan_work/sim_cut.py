import numpy as np
from scipy import stats as st
rng=np.random.default_rng(20261111)
def madsd(z): return 1.4826*np.median(np.abs(z-np.median(z[...,:],axis=-1,keepdims=True)),axis=-1)
def cutf(m,k,kind,alpha=0.01):
    p=1-(1-alpha)**(1/k)
    if kind=='t_sd':  return st.t.ppf(1-p/2,m-1)*np.sqrt(1+1/m)
    if kind=='t_rob':
        df=0.3675*(m-1); return st.t.ppf(1-p/2,df)*np.sqrt(1+1.57/m)
    if kind=='norm': return st.norm.ppf(1-p/2)
def rate(R,mref,mtest,k,kind,floor=True,reps=20000):
    ref=rng.normal(0,R,(reps,k,mref)); te=rng.normal(0,R,(reps,k,mtest))
    if kind=='t_sd': b=ref.mean(-1); s=ref.std(-1,ddof=1)
    else: b=np.median(ref,-1); s=madsd(ref)
    if floor: s=np.maximum(s,1.0)
    c=cutf(mref,k,kind)
    zz=np.abs((te-b[...,None])/s[...,None])
    alarm=(zz>c).any(1)   # reps x mtest
    return alarm.mean(), alarm.sum(1)
if __name__=="__main__":
  for kind in ("t_sd","t_rob"):
      for R in (1.0,1.2,1.4):
          for k in (1,4):
              r,_=rate(R,77,70,k,kind)
              print(kind,"R",R,"k",k,"per-sample alarm rate",round(r*100,3),"%")
