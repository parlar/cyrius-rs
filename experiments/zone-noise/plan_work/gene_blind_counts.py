#!/usr/bin/env python3
"""GENE-BLIND counts only (design stage). For each sample: control depth D_s (counter's flags) and, per cell, the number of distinct
fragments (read names) whose passing reads cover >=1 site of the cell at either locus. Never looks at a base."""
import sys, csv, subprocess, statistics, multiprocessing as mp, pysam
R='/home/parlar_ai/dev/cyrius-rs/cyrius-rs/data/'
sites=[l.rstrip('\n').split('\t') for l in open(R+'CYP2D6_SNP_38.txt') if l.strip() and not l.startswith('#')]
P6=[int(s[1]) for s in sites]; P7=[int(s[3]) for s in sites]
CELLS={'A':range(3,9),'B_T':range(9,40),'C_T':range(40,74),'B_P':range(9,38),'C_P':range(38,74),'BC':range(9,74),
       'D43':range(74,117),'D29':list(range(74,83))+list(range(97,117)),'E':range(83,97)}
norm=[l for l in open(R+'CYP2D6_region_38.bed') if l.split('\t')[4]=='norm']
open('/tmp/claude-1066/norm.bed','w').write(''.join(norm))
def fnv(b):
    h=0xcbf29ce484222325
    for c in b: h=((h^c)*0x100000001b3)&0xFFFFFFFFFFFFFFFF
    return h
def one(a):
    sm,bam=a
    out=subprocess.run(['samtools','bedcov','-g','0x200','-G','0x800','/tmp/claude-1066/norm.bed',bam],capture_output=True,text=True).stdout
    d=[float(l.split('\t')[-1])/2000 for l in out.strip().split('\n')]
    D=statistics.median(d)
    q=min(1.0,30.0/D)
    f=pysam.AlignmentFile(bam,'rb')
    persite=[set() for _ in sites]
    for i in range(len(sites)):
        for pos in (P6[i],P7[i]):
            for col in f.pileup('chr22',pos-1,pos,truncate=True,stepper='nofilter',min_base_quality=0,max_depth=10**8,ignore_overlaps=False,ignore_orphans=False,flag_filter=0):
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.query_position is None: continue
                    r=pr.alignment
                    if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
                    persite[i].add(r.query_name)
    res={'sample':sm,'D':round(D,2),'q':round(q,4)}
    for c,idx in CELLS.items():
        u=set().union(*[persite[i] for i in idx])
        res[c+'_nat']=len(u)
        res[c+'_30']=sum(1 for nme in u if (fnv(nme.encode())>>32)/2**32<q)
    return res
if __name__=='__main__':
    lst=sys.argv[1]; rows=[l.rstrip('\n').split('\t') for l in open(lst)][1:]
    cand={r['sample']:r['bam'] for r in csv.DictReader(open('/home/parlar_ai/cyrius-research/structure-review/noise/cohort_candidates.tsv'),delimiter='\t')}
    jobs=[(r[0],cand[r[0]]) for r in rows]
    with mp.Pool(36) as p: res=p.map(one,jobs)
    w=csv.DictWriter(open(sys.argv[2],'w'),fieldnames=list(res[0]),delimiter='\t'); w.writeheader(); w.writerows(res)
