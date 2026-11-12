"""Lock stage: small closed-form numbers quoted in the locked plan. Made-up data / pure arithmetic only.
Run:  python3 lock_numbers.py > lock_numbers.out   (needs gb_plain147.tsv and plan_split.tsv in this folder)"""
import numpy as np, csv
from scipy import stats as st
print("== R5 band and lower tripwire, 0.1 % per tail")
for m in (77,70,147):
    lo=np.sqrt(st.chi2.ppf(.001,m-1)/(m-1)); hi=np.sqrt(st.chi2.ppf(.999,m-1)/(m-1)); fac=np.sqrt((m-1)/st.chi2.ppf(.001,m-1))
    print(f"m={m}: lo_m {lo:.3f} hi_m {hi:.3f} ; tripwire factor sqrt((m-1)/chi2_(0.001,m-1)) {fac:.3f} (tripwire fires if s*factor < 1.0, i.e. s < {1/fac:.3f})")
print("chi-square bound factors at 0.025 (U and L): m=147", np.sqrt(146/st.chi2.ppf(.025,146)).round(3), np.sqrt(146/st.chi2.ppf(.975,146)).round(3))
print("former edge: P(SD < 0.90 | true s = 1) per cell:",{m:round(float(st.chi2.cdf((m-1)*0.81,m-1)),3) for m in (77,70,147)},"; P(SD > 1.13):",{m:round(float(st.chi2.sf((m-1)*1.13**2,m-1)),3) for m in (77,70,147)})
p=0.001
print("stop probability for a healthy run (true s = 1): any of 9 cells, one statistic, one stage:",round(1-(1-p)**9,4),
      "; both lower-edge statistics (tripwire + R5), 3 stages = 54 checks:",round(1-(1-p)**54,4))
print("== Q5 cut c_k, 1 % per sample, Sidak over k rows")
def ck(m,k,alpha=.01):
    q=1-(1-alpha)**(1/k); return st.t.ppf(1-q/2,0.3675*(m-1))*np.sqrt(1+1.57/m)
for m in (77,70,61,63):
    print(f"m_fit={m}: k=1..4:",[round(ck(m,k),3) for k in (1,2,3,4)])
print("normal Sidak cuts k=1..4:",[round(st.norm.ppf(1-(1-.99**(1/k))/2),3) for k in (1,2,3,4)])
print("== Q4 rule (a) cut c_E = t_{0.3675(m_ref-1)}(1-0.025/147)*sqrt(1+1.57/m_ref)")
for m in (77,):
    cE=st.t.ppf(1-0.025/147,0.3675*(m-1))*np.sqrt(1+1.57/m); print(f"m_ref={m}: df {0.3675*(m-1):.3f}  c_E {cE:.4f}")
print("== R6 / R7 band level, per check 1-0.95^(1/c), c = 3 * rows")
for rows in (1,2,3,4):
    c=3*rows; lev=1-0.95**(1/c); print(f"rows {rows}: c {c}  level {lev:.5f}  per tail {lev/2:.5f}")
print("== M4: per-check pass probability for a correct estimator (per-seed 0.9545 for s within 2 SE and for b within 2 SE)")
p1=2*st.norm.cdf(2)-1
for t in (17,15):
    one=st.binom.sf(t-1,20,p1); print(f">= {t} of 20: one check {one:.4f}; all 12 checks {one**12:.4f}")
print("== counts")
print("P(>=3 of 17) at 1 %:",round(st.binom.sf(2,17,.01),6))
print("zero-alarm bound 1-0.05^(1/n): n=70",round(1-.05**(1/70),4),"n=77",round(1-.05**(1/77),4),"n=147",round(1-.05**(1/147),4),"; n for 1 %:",round(np.log(.05)/np.log(.99),2))
g=list(csv.DictReader(open('gb_plain147.tsv'),delimiter='\t'))
r=np.array([float(x['D29_30'])/float(x['D43_30']) for x in g]); print("rho median",round(float(np.median(r)),4),"T4",round(float(1/np.sqrt(np.median(r))),4),"fewer fragments",round(1-float(np.median(r)),4))
print("== R3 rule: healthy false-stop probability. Per cell, sample ratio ~ Bin(n_gb, r)/n_gb; stop if a sample is below median - 5*sqrt(r(1-r)/n_gb)")
nn={'A':218,'B_T':238,'C_T':364,'B_P':184,'C_P':398,'BC':567,'D43':382,'D29':337,'E':103}
print("normal one-sided tail at 5 SD:",st.norm.sf(5))
for rr in (0.88,0.92,0.96,1.0):
    worst=0
    for c,N in nn.items():
        sd=np.sqrt(rr*(1-rr)/N); thr=rr-5*sd
        pp=st.binom.cdf(int(np.floor(thr*N+1e-9)),N,rr) if rr<1 else 0.0
        worst=max(worst,pp)
    print(f"true r {rr}: worst per-sample-per-cell P(below r-5SD) {worst:.2e}; over 9 cells x 147 samples <= {1-(1-worst)**(9*147):.4f}")
print("== cost: 1.5+17+1.5+3+2+3 =",1.5+17+1.5+3+2+3)
