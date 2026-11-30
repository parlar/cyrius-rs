import json,os,sys,csv,glob
D='/home/parlar_ai/cyrius-research/strand-wipe/p1b/'
IGNORE={'Tool_commit','Tool_version'}
def load(d):
    out={}
    for p in sorted(glob.glob(d+'/*.json')):
        s=os.path.basename(p)[:-5]; x=json.load(open(p)); x=dict(x.get(s,x))
        for k in IGNORE: x.pop(k,None)
        out[s]=x
    return out
def compare(a,b):
    bad=[]
    if set(a)!=set(b): bad.append(('sample list differs',sorted(set(a)^set(b))))
    for s in sorted(set(a)&set(b)):
        for k in sorted(set(a[s])|set(b[s])):
            if a[s].get(k)!=b[s].get(k): bad.append((s,k,a[s].get(k),b[s].get(k)))
    return bad
def tsv(d):
    out={}
    for p in glob.glob(d+'/*.tsv'):
        for r in csv.DictReader(open(p),delimiter='\t'):
            out[r.get('Sample',os.path.basename(p)[:-4])]={k:v for k,v in r.items() if k not in IGNORE}
    return out
a,b=load(D+'base'),load(D+'new')
bad=compare(a,b)
t=compare(tsv(D+'base'),tsv(D+'new'))
n=sum(len(x) for x in a.values())
print('P1 JSON: looked at',len(a),'samples,',n,'fields;','0 differences' if not bad else '%d DIFFERENCES'%len(bad)); print('P1 TSV: looked at',len(tsv(D+'base')),'rows;','0 differences' if not t else '%d DIFFERENCES'%len(t))
for x in (bad+t)[:20]: print('  ',x)
# broken copy
import copy
c=copy.deepcopy(b); k=sorted(c)[0]; c[k]['Filter']='BROKEN'
print('broken on purpose (one Filter changed in one sample):','goes red' if len(compare(a,c))==1+len(bad) else 'DOES NOT GO RED')
print('Uncallable_target_sites, base not empty:',sum(1 for s in a if a[s].get('Uncallable_target_sites')),'new not empty:',sum(1 for s in b if b[s].get('Uncallable_target_sites')))
