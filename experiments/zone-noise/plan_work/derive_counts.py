#!/usr/bin/env python3
"""Re-derives every count and measured number quoted in PLAN_DRAFT.md. Metadata, headers, VCF records, depth and gene-blind overlap
counts only. Never prints a base, a D6 fraction, a per-site D6/D7 count or a d67_snp_raw value.
Run from this folder:  python3 derive_counts.py > derive_counts.out
Needs plan_split.tsv (python3 plan_split.py ../cohort_candidates.tsv > plan_split.tsv), gb_plain147.tsv and gb_pos17.tsv
(python3 gene_blind_counts.py plan_split.tsv gb_plain147.tsv ; python3 gene_blind_counts.py pos17.tsv gb_pos17.tsv)."""
import json,csv,collections,os,gzip,hashlib,subprocess,numpy as np
R='/home/parlar_ai/cyrius-research'; D='/home/parlar_ai/dev/cyrius-rs/cyrius-rs/'
print("== [C1] folders / BAMs / JSONs in exp-H8/runs")
runs=os.listdir(R+'/exp-H8/runs'); print(len(runs),sum(os.path.exists(f"{R}/exp-H8/runs/{s}/{s}_pgx_regions.bam") for s in runs),sum(os.path.exists(f"{R}/exp-H8/runs/{s}/out/{s}.json") for s in runs))
e=json.load(open(R+'/representation/hprc_vcf/hprc_expected.json')); s_=json.load(open(R+'/representation/hprc_vcf/hprc_struct_per_sample.json'))
rows=[l.rstrip('\n').split('\t') for l in open(R+'/exp-H8/data/heldout_list.tsv') if not l.startswith('#')]; sup={r[0]:r[3] for r in rows}
plain=[x for x in sup if x in e and x in s_ and e[x]['d6_genes']==2 and e[x]['d7ex9_units']==0 and s_[x]==['ref-like','ref-like']]
use=[x for x in plain if os.path.exists(f"{R}/exp-H8/runs/{x}/{x}_pgx_regions.bam") and os.path.exists(f"{R}/exp-H8/runs/{x}/out/{x}.json")]
print("== [C2] plain by label",len(plain),"; with BAM+JSON",len(use),dict(collections.Counter(sup[x] for x in use)),"; missing",sorted(set(plain)-set(use)))
print("== [C3] non-plain by (d6_genes,d7ex9_units)",dict(collections.Counter((e[x]['d6_genes'],e[x]['d7ex9_units']) for x in sup if x not in plain and x in e)))
sp={}
for r in csv.DictReader(open('plan_split.tsv'),delimiter='\t'): sp[r['sample']]=r
print("== [C4] split: REF",sum(r['half']=='REF' for r in sp.values()),"TEST",sum(r['half']=='TEST' for r in sp.values()),
      dict(collections.Counter((r['superpop'],r['half']) for r in sp.values())))
print("   units with 2+ plain:",sum(1 for v in collections.Counter(r['unit'] for r in sp.values()).values() if v>1),
      "; sha256(plan_split.tsv)[:16] =",hashlib.sha256(open('plan_split.tsv','rb').read()).hexdigest()[:16],
      "; sha256(cohort_candidates.tsv)[:16] =",hashlib.sha256(open('../cohort_candidates.tsv','rb').read()).hexdigest()[:16])
h=lambda u: hashlib.sha256(u.encode()).digest()[0]%2
ok=all(('REF' if h(r['unit'])==0 else 'TEST')==r['half'] for r in sp.values()); print("   half = parity of sha256(unit)[0] for every sample:",ok,"; removing any one sample moves 0 others (the half depends on the unit alone)")
sites=[l.rstrip('\n').split('\t') for l in open(D+'data/CYP2D6_SNP_38.txt') if l.strip() and not l.startswith('#')]
cells={'A':range(3,9),'B_T':range(9,40),'C_T':range(40,74),'B_P':range(9,38),'C_P':range(38,74),'BC':range(9,74),'D43':range(74,117),'D29':list(range(74,83))+list(range(97,117)),'E':range(83,97)}
print("== [C5] sites in file",len(sites),"; sites per cell",{c:len(list(r)) for c,r in cells.items()})
print("== [C6] probe sites -> cells")
for i in [2,3,8,9,37,38,39,40,73,74,82,83,96,97,116]: print("  ",i,sites[i][1],[c for c,r in cells.items() if i in r] or ['none'])
print("== [C7] positives (1,0) with BAM:",len([l for l in open('pos17.tsv')])-1)
# carriers
V=R+'/representation/hprc_vcf/hprc_r2_cyp2d.vcf.gz'; pos6={int(x[1]):(i,x[4].upper()) for i,x in enumerate(sites)}
car=collections.defaultdict(set); hdr=None; nrec=0; tract=0; intr=0
tp=[42131016,42131023,42131058,42131059,42131063,42131066,42131067,42131111,42131112,42131118,42131119,42131122,42131125,42131145]
for l in gzip.open(V,'rt'):
    if l.startswith('##'): continue
    f=l.rstrip('\n').split('\t')
    if l.startswith('#'): hdr=f; continue
    nrec+=1; p=int(f[1]); tract+=p in tp; intr+=42131016<=p<=42131222
    if p in pos6 and len(pos6[p][1])==1:
        i,b7=pos6[p]; alts=f[4].split(',')
        for si,smp in enumerate(hdr[9:]):
            gt=f[9+si].split(':')[0].replace('|','/').split('/')
            if any(a.isdigit() and int(a)>0 and alts[int(a)-1].upper()==b7 for a in gt): car[i].add(smp)
print("== [C8] VCF records",nrec,"; samples",len(hdr)-9,"; records at the 14 tract positions:",tract,"; records inside 42131016-42131222:",intr)
print("   single-base sites with a D7-base ALT carrier (site: total, in147):",{i:(len(v),len(v&set(sp))) for i,v in sorted(car.items())})
for c,r in cells.items():
    u=set().union(*[car[i] for i in r if i in car])&set(sp)
    print("   carriers of a D7-type allele in cell",c,":",len(u),"REF",sum(sp[x]['half']=='REF' for x in u),"TEST",sum(sp[x]['half']=='TEST' for x in u))
print("== [C9] control depth D_s (counter's flags) and gene-blind overlap counts, 147 plain, 30x-thinned")
g=list(csv.DictReader(open('gb_plain147.tsv'),delimiter='\t')); Dv=np.array([float(r['D']) for r in g])
print("   D_s min %.2f p10 %.2f median %.2f max %.2f ; below 30: %d"%(Dv.min(),np.percentile(Dv,10),np.median(Dv),Dv.max(),(Dv<30).sum()))
for half in ('REF','TEST'):
    sel=[r for r in g if sp[r['sample']]['half']==half]; print("   ",half,len(sel))
    for c in cells:
        v=np.array([float(r[c+'_30']) for r in sel]); nat=np.array([float(r[c+'_nat']) for r in sel])
        print("     %-4s n30 mean %6.1f q10 %6.1f CV %.3f | native CV %.3f"%(c,v.mean(),np.percentile(v,10),v.std(ddof=1)/v.mean(),nat.std(ddof=1)/nat.mean()))
p17=list(csv.DictReader(open('gb_pos17.tsv'),delimiter='\t')); print("   (1,0) positives: D_s min %.2f max %.2f"%(min(float(r['D']) for r in p17),max(float(r['D']) for r in p17)))
print("== [C10] constants in cnv_hybrid.rs"); print(subprocess.run(['grep','-n','POSITION: usize = ',D+'src/caller/cnv_hybrid.rs'],capture_output=True,text=True).stdout.strip().split('\n')[:4])
print("== [C11] identity checks on headers and read names (no base looked at)")
import pysam
cand={r['sample']:r['bam'] for r in csv.DictReader(open('../cohort_candidates.tsv'),delimiter='\t')}
S=list(sp)+[l.strip() for l in open('pos17.tsv')][1:]
bad=0
for smp in S:
    hd=subprocess.run(['samtools','view','-H',cand[smp]],capture_output=True,text=True).stdout
    sm={f.split(':',1)[1] for l in hd.split('\n') if l.startswith('@RG') for f in l.split('\t') if f.startswith('SM:')}
    bad+= sm!={smp}
print("   BAMs checked",len(S),"; @RG SM != sample id:",bad)
owner=collections.defaultdict(set)
for smp in S:
    for r in pysam.AlignmentFile(cand[smp],'rb').fetch('chr22',42127600,42130500): owner[r.query_name].add(smp)
print("   read names in chr22:42127600-42130500:",len(owner),"; names present in more than one sample:",sum(len(v)>1 for v in owner.values()))
