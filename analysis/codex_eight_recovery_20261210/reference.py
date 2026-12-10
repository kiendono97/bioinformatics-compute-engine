"""Audit the previous exact-protein classifier against GENCODE v47 and RefSeq."""
import collections,gzip,pathlib,re,json
from common import *
p=pathlib.Path('reference');p.mkdir(exist_ok=True)
base='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/'
files={}
checks=download(base+'MD5SUMS',p/'MD5SUMS')
expected={l.split()[-1].lstrip('*').removeprefix('./'):l.split()[0] for l in checks.read_text().splitlines() if len(l.split())>=2}

for name in ['transcripts.fa.gz','pc_translations.fa.gz','annotation.gtf.gz']:
 f=p/name;download(base+'gencode.v47.'+name,f);assert digest(f,'md5')==expected['gencode.v47.'+name],name;files[name]=digest(f)
refs={}
for k,acc in [('cGSN','NP_937895.1'),('pGSN','NP_000168.1')]:
 f=p/(acc+'.fa');download(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={acc}&rettype=fasta&retmode=text',f)
 h,s=next(fasta(f));assert acc in h and len(s)>700
 refs[k]=s;files[acc]=digest(f)
assert refs['cGSN']!=refs['pGSN']
genes={h.split('|')[0]:h.split('|')[5] for h,s in fasta(p/'transcripts.fa.gz')}
gsn={t for t,g in genes.items() if g=='GSN'};cls={t:'unclassified' for t in gsn};protein={}
for h,s in fasta(p/'pc_translations.fa.gz'):
 t=next((v for v in h.split('|') if v.startswith('ENST')),None)
 if t in gsn:
  protein[t]=dict(length=len(s),sha256=hashlib.sha256(s.encode()).hexdigest())
  cls[t]=next((k for k,v in refs.items() if s==v),'unclassified')
assert set(ISO)<=set(cls.values()),cls
prior_path=pathlib.Path(__file__).with_name('validated_classification.tsv')
prior=dict(l.strip().split('\t') for l in open(prior_path))
assert prior==cls,{'previous':prior,'current':cls}
(p/'classification.tsv').write_text(''.join(f'{t}\t{k}\n' for t,k in sorted(cls.items())))
save(genes,p/'genes.json');save(dict(method='exact full protein sequence equality only; alternate proteins/noncoding retained unclassified',reference='GENCODE v47 GRCh38',checksums=files,classification=cls,protein=protein,prior_run=48448412089,prior_identical=True,versioned_classifier_sha256=digest(prior_path)),p/'audit.json')
exons={};tss={};junctions={}
for l in gzip.open(p/'annotation.gtf.gz','rt'):
 if l.startswith('#'):continue
 a=l.rstrip().split('\t')
 if a[2]!='exon':continue
 attrs=dict(re.findall(r'(\w+) "([^"]+)"',a[8]));t=attrs.get('transcript_id')
 if t in gsn:exons.setdefault(t,[]).append((a[0],int(a[3])-1,int(a[4]),a[6]))
for t,ex in exons.items():
 ex.sort();tss[t]=ex[0][1] if ex[0][3]=='+' else ex[-1][2]-1
 for x,y in zip(ex,ex[1:]):junctions.setdefault((x[0].removeprefix('chr'),x[2],y[1]),set()).add(t)
j=[]
for (chrom,start,end),ts in junctions.items():
 classes={cls[t] for t in ts};j.append(dict(chrom=chrom,start=start,end=end,classes=sorted(classes),class_specific=len(classes)==1,transcripts=sorted(ts)))
save(j,p/'junctions.json');save({t:dict(tss=tss[t],iso=cls[t]) for t in tss},p/'tss.json')
# Whole human transcriptome, never a GSN-only index. No genome decoys: disclose this.
run(['salmon','index','-t',str(p/'transcripts.fa.gz'),'-i',str(p/'index'),'--gencode','-p','2'])
print(json.dumps(cls),flush=True)
