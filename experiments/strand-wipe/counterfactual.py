import sys,json,glob,os,re,collections
sys.path.insert(0,'/home/parlar_ai/dev/cyrius-rs')
from bcyrius.depth_calling import copy_number_call as C
from scipy.stats import fisher_exact
NOISY="g.42127473C>T g.42129042T>C g.42129174C>A g.42129180A>T g.42127526C>T g.42128325A>G g.42126877G>A g.42127973T>C g.42127556T>C".split()
def call(tc,alt,ref):
    p=C.call_reg1_cn(tc,alt,ref,7)
    return C.process_raw_call_denovo([p],0.8,0.65,[tc])[0]
D=sys.argv[1]; n=ch=0; rows=[]
for p in sorted(glob.glob(D+'/*.json')):
    s=os.path.basename(p)[:-5]; x=json.load(open(p)); x=x.get(s,x); c=x.get('Variant_raw_count') or {}
    for v in NOISY:
        m=re.match(r'(\d+)\((\d+):(\d+)\),(\d+)',c.get(v,''))
        if not m: continue
        alt,f,r,ref=map(int,m.groups())
        if alt==0: continue
        h=int((f+r)/2); pv=fisher_exact([[f,r],[h,h]])[1]
        if pv<0.05 or f<=1 or r<=1:
            n+=1
            res=[(tc,call(tc,alt,ref),call(tc,0,ref)) for tc in (2,3,4)]
            diff=[t for t in res if t[1]!=t[2]]
            if diff: ch+=1
            rows.append((s,v,alt,ref,res))
print('wiped',n,'call changes by the wipe for some CN 2-4:',ch)
for r in rows: print(r)
