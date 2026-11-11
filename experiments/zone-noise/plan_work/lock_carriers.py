"""Lock stage: carrier recount with the E6 definition of the lock edit: a sample is a carrier of a cell if the HPRC VCF has, at a
site of that cell (single base: the position; k-mer sites 7 and 8: any position inside the k-mer), an ALT allele in either haplotype
that is not itself an accepted D6 allele of the site file (the record that turns one accepted D6 16-mer of site 7 into the other is skipped).
VCF genotypes only; no read data. Run:  python3 lock_carriers.py > lock_carriers.out   (needs plan_split.tsv in this folder)
Writes carriers.tsv (the carrier list of E6: one row per (sample, cell) pair, the 147 plain samples only) into this folder."""
import gzip, csv, collections, hashlib
R='/home/parlar_ai/cyrius-research'; D='/home/parlar_ai/dev/cyrius-rs/cyrius-rs/'
sp={r['sample']:r['half'] for r in csv.DictReader(open('plan_split.tsv'),delimiter='\t')}
sites=[l.rstrip('\n').split('\t') for l in open(D+'data/CYP2D6_SNP_38.txt') if l.strip() and not l.startswith('#')]
span={}
for i,x in enumerate(sites):
    L=max(len(a) for a in x[2].split(','))
    for p in range(int(x[1]),int(x[1])+L): span[p]=i
cells={'A':range(3,9),'B_T':range(9,40),'C_T':range(40,74),'B_P':range(9,38),'C_P':range(38,74),'BC':range(9,74),'D43':range(74,117),'D29':list(range(74,83))+list(range(97,117)),'E':range(83,97)}
car=collections.defaultdict(set); hdr=None; hits=collections.Counter(); at_pos=0
for l in gzip.open(R+'/representation/hprc_vcf/hprc_r2_cyp2d.vcf.gz','rt'):
    if l.startswith('##'): continue
    f=l.rstrip('\n').split('\t')
    if l.startswith('#'): hdr=f; continue
    p=int(f[1])
    if p not in span: continue
    i=span[p]; hits[i]+=1
    if p==int(sites[i][1]): at_pos+=1
    acc=[a.upper() for a in sites[i][2].split(',')]
    if len(acc[0])>1 and p==int(sites[i][1]) and len(f[3])==1 and len(f[4])==1:
        refk=[a for a in acc if a[0]==f[3].upper()]
        if refk and (f[4].upper()+refk[0][1:]) in acc: hits[('accepted',i)]+=1; continue
    for si,smp in enumerate(hdr[9:]):
        gt=f[9+si].split(':')[0].replace('|','/').split('/')
        if any(a.isdigit() and int(a)>0 for a in gt): car[i].add(smp)
print("VCF records at a diagnostic site (per site index):",dict(sorted(hits.items(),key=str)),"; total",sum(v for k,v in hits.items() if not isinstance(k,tuple)))
print("sites with a carrier among the 147 (site: n):",{i:len(v&set(sp)) for i,v in sorted(car.items())})
for c,r in cells.items():
    u=set().union(*[car[i] for i in r if i in car])&set(sp)
    print(f"carriers (any ALT) of cell {c}: {len(u)}  REF {sum(sp[x]=='REF' for x in u)}  TEST {sum(sp[x]=='TEST' for x in u)}")
# added at lock round 3: the carrier list itself (E6), and the count of records that sit exactly on a site position
rows=[]
for c,r in cells.items():
    u=set().union(*[car[i] for i in r if i in car])&set(sp)
    rows+=[(x,c) for x in u]
order=list(cells)
rows.sort(key=lambda t:(t[0],order.index(t[1])))
txt="sample\tcell\n"+"".join(f"{x}\t{c}\n" for x,c in rows)
open('carriers.tsv','w').write(txt)
print("VCF records whose position is the listed position of a site (single-base sites, and the first base of the k-mer sites 7 and 8):",at_pos)
print("carriers.tsv written:",len(rows),"rows (sample, cell);",len({x for x,_ in rows}),"distinct samples; sha256[:16]",hashlib.sha256(txt.encode()).hexdigest()[:16])
