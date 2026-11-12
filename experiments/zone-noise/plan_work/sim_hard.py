import numpy as np, csv
from scipy import stats as st
rng=np.random.default_rng(4242)
g=list(csv.DictReader(open('gb_plain147.tsv'),delimiter='\t'))
TIE=0.98
cells=['A','B_T','C_T','B_P','C_P','BC','D43','D29']
def umax(n):
    nb=n.mean(); q=np.percentile(n,10); return np.sqrt(1+nb*(1/144-1/q))
def U_bound(z,alpha=0.025):
    m=z.shape[-1]; s=z.std(-1,ddof=1)
    chi=s*np.sqrt((m-1)/st.chi2.ppf(alpha,m-1))
    # delete-one jackknife SE of ln s
    sj=[]
    S=z.sum(-1,keepdims=True); S2=(z**2).sum(-1,keepdims=True)
    mm=m-1
    mean_j=(S-z)/mm; var_j=((S2-z**2)-mm*mean_j**2)/(mm-1)
    lj=0.5*np.log(var_j)   # reps x m
    se=np.sqrt((m-1)/m*((lj-lj.mean(-1,keepdims=True))**2).sum(-1))
    jk=np.exp(np.log(s)+st.norm.ppf(1-alpha)*se)
    return np.maximum(chi,jk), s
if __name__=='__main__':
    print("PREDICTED U_max (n = gene-blind overlap x0.98; 147 samples) and R giving P(hard)=50% at m=147 and m=77")
    for c in cells:
        n=np.array([float(r[c+'_30']) for r in g])*TIE
        um=umax(n); lim=um-0.03
        row=[]
        for m in (147,77):
            Rs=np.arange(0.80,2.0,0.01); ph=[]
            for R in Rs:
                z=rng.normal(0,R,(4000,m)); U,_=U_bound(z); ph.append((U<=lim).mean())
            ph=np.array(ph); r50=Rs[np.argmax(ph<0.5)] if (ph<0.5).any() else None
            r90=Rs[np.argmax(ph<0.9)] if (ph<0.9).any() else None
            row.append((m,r50,r90))
        print(f"{c:4s} nbar {n.mean():6.1f} nq10 {np.percentile(n,10):6.1f} Umax {um:.3f} (bar {lim:.3f}); (m,R50,R90): {row}")
