"""Fresh sequence audit, full transcriptome index and annotation-specific evidence targets."""
import pathlib,hashlib,gzip,re,collections,csv,gc,json
from common import *
p=pathlib.Path('reference');p.mkdir(exist_ok=True)
expected={'transcripts.fa.gz':'cffa0e4c05569bc7741f8c2f9cf3147ae4962151173ab5ee45abc07c52659060','pc_translations.fa.gz':'7599db960a59e6bada98ff4676c1243d5b0d66b6f40c9c2cc6cc3314cc4588cc','annotation.gtf.gz':'df11938c66d2b39f8ebbdb5f1720919321f9cf9d58f02b019753f6a24ca3db24'}
sources=[]
for name,sha in expected.items():
    url='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.'+name
    f=download(url,p/name);assert digest(f)==sha,name;sources.append(dict(url=url,sha256=sha,bytes=f.stat().st_size))
genes={};symbols={};gsn=set()
for h,seq in fasta(p/'transcripts.fa.gz'):
    a=h.split('|');genes[a[0]]=a[1];symbols[a[0]]=a[5]
    if a[5]=='GSN':gsn.add(a[0])
protein_hash={'cGSN':'39f060b451831ec21a1d7f8be354667cc427c7899e2862545938a847de7d7e49','pGSN':'b13f1564c054f946fde347fba7bbbbac5e63b0ac47361b165d7dae0d63362dbf'}
cls={t:'unclassified'for t in gsn};proteins={}
for h,seq in fasta(p/'pc_translations.fa.gz'):
    t=next((a for a in h.split('|')if a.startswith('ENST')),None)
    if t not in gsn:continue
    sha=hashlib.sha256(seq.encode()).hexdigest();proteins[t]=dict(length=len(seq),sha256=sha)
    cls[t]=next((k for k,v in protein_hash.items()if v==sha),'unclassified')
prior=dict(line.strip().split('\t')for line in (ROOT/'validated_classification.tsv').read_text().splitlines())
assert cls==prior and len(cls)==16
assert {t for t,k in cls.items()if k!='unclassified'}==set(CANONICAL)
endpoints={t:CANONICAL.get(t,'unclassified')for t in gsn}
with open(p/'tx2gene.tsv','w')as f:
    f.write('transcript\tgene\tsymbol\tendpoint\n')
    for t,g in genes.items():f.write(f'{t}\t{g}\t{symbols[t]}\t{endpoints.get(t,"")}\n')
(p/'classification.tsv').write_text(''.join(t+'\t'+cls[t]+'\n'for t in sorted(gsn)))
exons=collections.defaultdict(list);previous={};sites=set()
for line in gzip.open(p/'annotation.gtf.gz','rt'):
    if line.startswith('#'):continue
    a=line.rstrip().split('\t')
    if a[2]!='exon':continue
    attrs=dict(re.findall(r'(\w+) "([^"]+)"',a[8]));t=attrs['transcript_id'];e=(a[0].removeprefix('chr'),int(a[3])-1,int(a[4]),a[6])
    match=re.search(r'\bexon_number\s+"?([0-9]+)"?',a[8]);assert match is not None,(t,a[8]);n=int(match.group(1))
    if t in previous:
        prev,pn=previous[t]
        assert abs(n-pn)==1,(t,n,pn)
        left,right=sorted([prev,e],key=lambda x:x[1])
        if left[2]<right[1]:sites.add((e[0],left[2]-1,right[1],e[3]))
    previous[t]=(e,n)
    if t in gsn:exons[t].append(e)
with open(p/'known_splicesites.tsv','w')as f:
    for x in sorted(sites):f.write('\t'.join(map(str,x))+'\n')
del previous,sites;gc.collect()
junctions=collections.defaultdict(set);tss={};first={}
for t,es in exons.items():
    es.sort(key=lambda x:x[1]);assert all(e[3]=='+'for e in es)
    tss[t]=es[0][1];first[t]=es[0]
    for left,right in zip(es,es[1:]):junctions[(left[0],left[2],right[1],left[3])].add(t)
assert {t:tss[t]for t in CANONICAL}=={'ENST00000373823.7':121207799,'ENST00000432226.7':121268161,'ENST00000373818.8':121299792}
family={}
for t,start in tss.items():
    near=[CANONICAL[k]for k in CANONICAL if abs(start-tss[k])<=250]
    family[t]=near[0]if len(near)==1 else'other_origin'
targets=[]
for (chrom,start,end,strand),ts in sorted(junctions.items()):
    ep={endpoints[t]for t in ts};classes={cls[t]for t in ts};origins={family[t]for t in ts}
    targets.append(dict(junction_id=f'{chrom}:{start}-{end}:{strand}',chrom=chrom,start0=start,end0=end,strand=strand,transcripts=sorted(ts),canonical_endpoints=sorted(ep),protein_classes=sorted(classes),origin_families=sorted(origins),strict_canonical_endpoint=next(iter(ep))if len(ep)==1 and next(iter(ep))!='unclassified'else'',strict_protein_class=next(iter(classes))if len(classes)==1 and next(iter(classes))!='unclassified'else'',origin_specific=next(iter(origins))if len(origins)==1 and next(iter(origins))!='other_origin'else'',origin_note='TSS cluster within 250 bp; may include unclassified proteins. Origin support does not establish the canonical protein.'))
save(targets,p/'junction_targets.json');save({t:dict(tss0=tss[t],endpoint=endpoints[t],protein_class=cls[t],first_exon=first[t],origin_family=family[t])for t in gsn},p/'GSN_transcript_annotation.json')
audit=dict(reference='GENCODE v47 GRCh38, whole transcriptome',reference_files=sources,protein_exact_sequence_sha256=protein_hash,protein_details=proteins,classification=cls,prior_classification_identical=True,canonical_endpoints=CANONICAL,annotation_junctions=len(targets),strict_junction_counts={k:sum(x['strict_canonical_endpoint']==k for x in targets)for k in CANONICAL.values()},nomenclature='User convention P0=cGSN upstream, P1=cGSN NM_198252-like, P2=pGSN NM_000177-like. Older cGSN_P1/cGSN_P2 names are retired.',hg19_mapping_note='Locus names/coordinates audited separately against UCSC GENCODE19 and RefSeq hg19. Read quantification and alignment use matched GRCh38 references; no hg19 coordinates are mixed into alignment.',limitations=['Transcriptome-only Salmon index without genome decoys; orthogonal full-genome alignment used for junction evidence.','Exact-protein bins do not merge alternative proteins merely because they share a promoter.'])
save(audit,p/'reference_audit.json')
del genes,symbols,exons;gc.collect()
run(['salmon','index','-t',str(p/'transcripts.fa.gz'),'-i',str(p/'index'),'--gencode','-p','4'])
for name in expected:(p/name).unlink()
print('REFERENCE_COMPLETE',json.dumps(audit['strict_junction_counts']),flush=True)
