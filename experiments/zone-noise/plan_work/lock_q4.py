"""Lock stage: Q4 rule (a) on made-up data. z_E ~ N(0, s) for 147 samples; constants = median and max(1, 1.4826*MAD) of the first 77 (REF);
all 147 are scored; cut c_E = t_{0.3675*(77-1)}(1 - 0.025/147) * sqrt(1 + 1.57/77). Planted carrier: one sample (random position among the 147)
with z shift 0.5*sqrt(100) = 5 (n_E = 100). Run:  python3 lock_q4.py > lock_q4.out"""
import numpy as np
from scipy import stats as st
rng=np.random.default_rng(20261112)
mref=77
cE=st.t.ppf(1-0.025/147,0.3675*(mref-1))*np.sqrt(1+1.57/mref)
print(f"c_E at m_ref=77: {cE:.4f}")
def madsd(z): return 1.4826*np.median(np.abs(z-np.median(z,-1,keepdims=True)),-1)
REPS=40000
print(f"{REPS} made-up cohorts per setting; null = no carrier; 'old rule' = cut 3.58 with the same fitted constants")
for s in (1.0,1.2,1.4,1.5,1.6):
    z=rng.normal(0,s,(REPS,147)); b=np.median(z[:,:mref],-1,keepdims=True); sd=np.maximum(1.0,madsd(z[:,:mref]))[:,None]
    zp=np.abs((z-b)/sd)
    null=(zp>cE).any(1).mean(); old=(zp>3.58).any(1).mean()
    # planted carrier
    pos=rng.integers(0,147,REPS); z2=z.copy(); z2[np.arange(REPS),pos]+=5.0
    b2=np.median(z2[:,:mref],-1,keepdims=True); sd2=np.maximum(1.0,madsd(z2[:,:mref]))[:,None]
    zp2=np.abs((z2-b2)/sd2); own=zp2[np.arange(REPS),pos]>cE
    print(f"s={s}: null fire rate {null:.4f} (old cut 3.58: {old:.4f}); planted carrier: carrier's own |z'|>c_E {own.mean():.3f}; any sample fires {(zp2>cE).any(1).mean():.3f}; closed form 1-Phi(c_E-5/s) {st.norm.sf(cE-5/s)+st.norm.cdf(-cE-5/s):.3f}")
