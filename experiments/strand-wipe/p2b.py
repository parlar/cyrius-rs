import sys,os,json,glob
sys.path.insert(0,'/home/parlar_ai/dev/cyrius-rs-linked-letters/experiments/star-allele-sim')
import sas_sim as S
NEW='/home/parlar_ai/cyrius-research/strand-wipe/bin/new2'
R='/home/parlar_ai/cyrius-research/star-allele-sim/diag131/'
out=[]
for t in sorted(d for d in os.listdir(R) if d.endswith(('s131','s136','s170','s53')) and os.path.isdir(R+d)):
    for w in ('mapped','oracle'):
        b=R+t+'/work/'+t+('/'+t+'.bam' if w=='mapped' else '/oracle/'+t+'.bam')
        d='/home/parlar_ai/cyrius-research/strand-wipe/p2b/%s_%s'%(t,w); os.makedirs(d,exist_ok=True)
        g,f,js=S.run_caller(t,b,d,NEW,())
        rec=json.load(open(R+t+'/records/'+t+'.json'))
        old=rec['caller'][w]; out.append((t,w,old['genotype'],old['filter'],g,f,js.get('Uncallable_target_sites')))
for x in out: print(*x)
