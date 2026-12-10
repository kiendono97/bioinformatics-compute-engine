import sys,gzip,re,csv,urllib.parse,pathlib
from common import *
a=sys.argv[1];cfg=config(a);p=pathlib.Path('metadata');p.mkdir(exist_ok=True)
f=download(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/soft/{a}_family.soft.gz',p/'family.soft.gz')
soft=gzip.decompress(f.read_bytes()).decode();live={b.splitlines()[0]:b for b in soft.split('^SAMPLE = ')[1:]}
rows=[]
for s in cfg['samples']:
 b=live[s['gsm']];assert '!Sample_title = '+s['title']+'\n' in b
 assert '!Sample_organism_ch1 = Homo sapiens\n' in b
 live_characteristics={}
 for value in re.findall(r'^!Sample_characteristics_ch1 = (.*)$',b,re.M):
  if ':' in value:
   key,val=value.split(':',1);live_characteristics[key.strip()]=val.strip()
 for key,val in s['characteristics'].items():assert live_characteristics.get(key)==val,(s['gsm'],'changed GEO characteristic',key,val,live_characteristics.get(key))
 assert set(re.findall(r'SRX\d+',b))==set(s['srx'])
 assert '!Sample_library_strategy = '+s['assay']+'\n' in b
 if s['assay']!='RNA-Seq':continue
 for x in s['srx']:
  fields='run_accession,experiment_accession,sample_accession,library_strategy,library_layout,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5'
  u='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode(dict(accession=x,result='read_run',fields=fields,format='tsv'))
  f=download(u,p/(x+'.tsv'));r=list(csv.DictReader(f.read_text().splitlines(),delimiter='\t'))
  if not r:
   # ENA filereport can return header-only for valid older SRX accessions.
   u='https://www.ebi.ac.uk/ena/portal/api/search?'+urllib.parse.urlencode(dict(result='read_run',query='experiment_accession="'+x+'"',fields=fields,format='tsv',limit=0))
   f=download(u,p/(x+'_search.tsv'));r=list(csv.DictReader(f.read_text().splitlines(),delimiter='\t'))
  if not r:
   f=download('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(dict(db='sra',id=x,rettype='runinfo',retmode='text')),p/(x+'_sra.csv'))
   sr=list(csv.DictReader(f.read_text().splitlines()));assert sr and all(v['Experiment']==x and v['LibraryStrategy']=='RNA-Seq' for v in sr)
   for rr in sr:
    u='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode(dict(accession=rr['Run'],result='read_run',fields=fields,format='tsv'))
    f=download(u,p/(rr['Run']+'.tsv'));r.extend(csv.DictReader(f.read_text().splitlines(),delimiter='\t'))
  assert r and all(v['library_strategy']=='RNA-Seq' and v['experiment_accession']==x and v['fastq_ftp'] for v in r),(x,'unresolved run/assay/FASTQ mapping')
  rows.extend(dict(gsm=s['gsm'],**v) for v in r)
assert {r['gsm'] for r in rows}=={s['gsm'] for s in cfg['samples']}
save(rows,p/'runs.json');save(cfg,p/'curated.json');save(dict(geo_soft_sha256=digest(p/'family.soft.gz'),expected_snapshot=cfg['soft_sha256'],samples=len(cfg['samples']),runs=len(rows)),p/'verification.json')
print('Verified',a,len(rows),'runs',flush=True)
