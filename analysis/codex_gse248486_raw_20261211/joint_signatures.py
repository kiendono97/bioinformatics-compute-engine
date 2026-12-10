"""Joint paired-query junction signatures; no full-length phasing claim."""
import pathlib,json,gzip,csv,collections
from common import CANONICAL,samples,save
out=pathlib.Path('signature_report');out.mkdir(exist_ok=True)
rows=[];design=None;details=[]
for s in samples():
    p=pathlib.Path('samples')/s['sample_alias'];qc=json.load(open(p/'qc.json'))
    assert qc['whole_genome_input_pair_names']==int(s['read_count'])
    targets=json.load(open(p/'GSN_junction_support.json'));ts={x['junction_id']:set(x['transcripts'])for x in targets}
    if design is None:design=ts
    else:assert ts==design
    pairs=collections.defaultdict(set)
    with gzip.open(p/'GSN_supporting_query_names.tsv.gz','rt')as f:
        for x in csv.DictReader(f,delimiter='\t'):pairs[x['query_name']].add(x['junction_id'])
    count=collections.Counter();hist=collections.Counter()
    for name,js in pairs.items():
        compatible=set.intersection(*(ts[j]for j in js))
        endpoint={CANONICAL.get(t,'unclassified')for t in compatible}
        hist['annotated_junction_query_names']+=1
        if not compatible:hist['incompatible_with_any_single_annotated_GSN_transcript']+=1
        elif len(endpoint)==1 and 'unclassified'not in endpoint:
            ep=next(iter(endpoint));count[ep]+=1
            if len(js)>1:hist[ep+'_multi_junction_queries']+=1
            details.append(dict(sample=s['sample_alias'],query_name=name,endpoint=ep,junctions=';'.join(sorted(js)),compatible_transcripts=';'.join(sorted(compatible))))
    rows.append(dict(sample=s['sample_alias'],condition=s['condition'],genome_unique_pair_names=qc['whole_genome_unique_pair_names'],**{ep:count[ep]for ep in CANONICAL.values()},**hist))
    save(dict(sample=s['sample_alias'],observed_annotated_GSN_queries=len(pairs),counts=dict(count),diagnostics=dict(hist),scope='Intersection of annotated GSN junction-compatible transcript sets for the same paired query name. Primary NH1 MAPQ20 anchor8; not full-length or PCR-deduplicated molecules; unannotated contradictory junctions are not available in this saved query-name table.'),out/(s['sample_alias']+'_audit.json'))
keys=list(dict.fromkeys(k for row in rows for k in row))
with open(out/'joint_signature_counts.csv','w')as f:
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
with gzip.open(out/'joint_signature_query_names.tsv.gz','wt')as f:
    w=csv.DictWriter(f,fieldnames=['sample','query_name','endpoint','junctions','compatible_transcripts'],delimiter='\t');w.writeheader();w.writerows(details)
a='9:121268219-121281469:+';b='9:121281562-121301962:+'
assert design[a]&design[b]=={'ENST00000432226.7'}
save(dict(P1_two_junction_signature=[a,b],P1_compatible_transcripts=sorted(design[a]&design[b]),predeclared_before_observed_alignment_counts=True,RNA_model_unchanged=True,signature_model='Supplemental exploratory three-endpoint family, genome-wide junction median-ratio normalization; not substitute for transcript RNA FDR.'),out/'signature_design.json')
print('JOINT_SIGNATURE_COUNTS',json.dumps(rows),flush=True)
