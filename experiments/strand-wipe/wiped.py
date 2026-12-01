import json,glob,os,re,collections
from scipy.stats import fisher_exact
NOISY="g.42127473C>T g.42129042T>C g.42129174C>A g.42129180A>T g.42127526C>T g.42128325A>G g.42126877G>A g.42127973T>C g.42127556T>C".split()
truth={}
for ln in open('/home/parlar_ai/dev/cyrius-rs/benchmark/getrm_cyp2d6_truth.tsv'):
    if ln.startswith('#') or not ln.strip(): continue
    f=ln.rstrip('\n').split('\t'); truth[f[0]]=f[1]
tab={}
for ln in open('/home/parlar_ai/dev/cyrius-rs/cyrius-rs/data/star_table.txt'):
    f=ln.split()
    if f: tab[f[0]]=set(f[1:-1])
def copies(gt,v):
    n=0
    for a in re.split(r'/|\+',gt.split(';')[0].replace('[','').replace(']','')):
        m=re.match(r'(\*[0-9.A-Z]+?)(?:x(\d+|N))?$',a.strip())
        if not m: return None
        base,k=m.group(1),m.group(2); k=2 if k=='N' else int(k or 1)
        if base=='*5': continue
        if base not in tab: return None
        n+=k*(v in tab[base])
    return n
D='/home/parlar_ai/cyrius-research/strand-wipe/bench/'
res=[]; nsites=0; alt0=0; kept=0
for p in sorted(glob.glob(D+'*.json')):
    s=os.path.basename(p)[:-5]; x=json.load(open(p)); x=x.get(s,x); c=x.get('Variant_raw_count') or {}
    for v in NOISY:
        m=re.match(r'(\d+)\((\d+):(\d+)\),(\d+)',c.get(v,''))
        if not m: continue
        alt,f,r,ref=map(int,m.groups()); nsites+=1
        if alt==0: alt0+=1; continue
        h=int((f+r)/2); pv=fisher_exact([[f,r],[h,h]])[1]
        if pv<0.05 or f<=1 or r<=1:
            res.append((s,v,alt,f,r,ref,round(pv,4),x['Genotype'],x['Filter'],truth.get(s),copies(truth[s],v) if s in truth else None))
        else: kept+=1
print('samples',len(glob.glob(D+'*.json')),'noisy sites read',nsites,'no alt',alt0,'alt kept',kept,'wiped',len(res))
print(collections.Counter(r[1] for r in res))
g=[r for r in res if r[2]>7]; print('wiped with alt over 7:',len(g),'wiped with alt 7 or less:',len(res)-len(g))
for r in sorted(g,key=lambda r:-r[2]): print(r)
print('--- alt<=7, truth expects the variant:')
for r in res:
    if r[2]<=7 and r[10]: print(r)
print(collections.Counter(str(r[10]) for r in res))
