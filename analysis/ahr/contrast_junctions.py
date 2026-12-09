"""Summarize all complete FASTQs and test between-group changes in isoform evidence."""
import csv
import itertools
import json
import math
import statistics
import sys
from pathlib import Path

base=Path(__file__).parent
out=Path('results/ahr')
seqdir=Path(sys.argv[1])
rows=[]
def write(file,rows):
    with (out/file).open('w') as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

expected = {r['run']:int(r['spots']) for r in csv.DictReader((base/'expected_spots.tsv').open(),delimiter='\t')}
for m in csv.DictReader((base/'fastq.tsv').open(), delimiter='\t'):
    run=m['run_accession']
    rec=json.loads((seqdir/(run+'.json')).read_text())
    assert rec['fragments']==expected[run], run
    cl=rec['classes']
    assert rec['run']==run and rec['sample']==m['sample_alias']
    if run.startswith('ERR'):
        study,group='E-MTAB-17266','unidentified'
    else:
        study='GSE315350'
        group='TAPI' if 'tapinarof' in m['sample_title'] else 'ACNE'
    row=dict(study=study,sample=rec['sample'],run=run,group=group,layout=rec['layout'],fragments=rec['fragments'],**cl)
    row.update({key+'_per_million':val*1e6/rec['fragments'] for key,val in cl.items()})
    row['log2_c_over_p']=math.log2((cl['cGSN']+.5)/(cl['pGSN']+.5))
    rows.append(row)
assert len(rows)==12
write('fastq_samples.tsv',rows)

def bh(ps):
    n=len(ps)
    order=sorted(range(n),key=ps.__getitem__,reverse=True)
    adjusted=[1.]*n
    q=1.
    for i,idx in enumerate(order):
        q=min(q,ps[idx]*n/(n-i))
        adjusted[idx]=q
    return adjusted

# Pairing is not documented for these six libraries. Swap full biological-library labels.
a=[r for r in rows if r['study']=='GSE315350']
treated={i for i,r in enumerate(a) if r['group']=='TAPI'}
assert len(a)==6 and len(treated)==3
res=[]
for feat in ['cGSN','pGSN','shared','log2_c_over_p']:
    y=[r[feat] if feat=='log2_c_over_p' else math.log2((r[feat]+.5)*1e6/r['fragments']) for r in a]
    def delta(indices):
        return statistics.mean(y[i] for i in range(6) if i in indices)-statistics.mean(y[i] for i in range(6) if i not in indices)
    observed=delta(treated)
    distribution=[delta(set(ix)) for ix in itertools.combinations(range(6),3)]
    p=sum(abs(v)>=abs(observed)-1e-12 for v in distribution)/len(distribution)
    res.append(dict(feature=feat,treated=3,control=3,log2FC=observed,fold=2**observed,p_exact=p))
for r,q in zip(res,bh([r['p_exact'] for r in res])):r['q_BH']=q
write('acne_junction_contrasts.tsv',res)
# Within a library, the c:p support ratio cancels the mapped-read denominator.
skin=list(csv.DictReader((out/'skin_junction_totals.tsv').open(),delimiter='\t'))
pairs=[]
for tissue in sorted({r['tissue'] for r in skin}):
    d={(r['donor'],r['treatment'],r['feature']):int(r['support']) for r in skin if r['tissue']==tissue}
    donors=sorted({k[0] for k in d})
    def log_ratio(donor,tr):
        return math.log2((d[donor,tr,'cGSN']+.5)/(d[donor,tr,'pGSN']+.5))
    for tr in ['Agonist','Antagonist']:
        diffs=[log_ratio(i,tr)-log_ratio(i,'Culture/DMSO') for i in donors]
        observed=statistics.mean(diffs)
        p=sum(abs(sum(a*b for a,b in zip(signs,diffs)))>=abs(sum(diffs))-1e-12 for signs in itertools.product([-1,1],repeat=len(donors)))/2**len(donors)
        pairs.append(dict(tissue=tissue,treatment=tr,donors=len(donors),log2_change_c_over_p=observed,p_exact=p))
for r,q in zip(pairs,bh([r['p_exact'] for r in pairs])):r['q_BH']=q
write('skin_ratio_contrasts.tsv',pairs)
