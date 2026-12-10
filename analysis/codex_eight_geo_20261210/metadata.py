import sys,gzip,re,csv,urllib.parse,pathlib
from common import *
a=sys.argv[1];cfg=config(a);p=pathlib.Path('metadata');p.mkdir(exist_ok=True)
f=download(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/soft/{a}_family.soft.gz',p/'family.soft.gz')
soft=gzip.decompress(f.read_bytes()).decode();live={b.splitlines()[0]:b for b in soft.split('^SAMPLE = ')[1:]}
rows=[]
for s in cfg['samples']:
 b=live[s['gsm']];assert '!Sample_title = '+s['title']+'\n' in b
 assert set(re.findall(r'SRX\d+',b))==set(s['srx'])
 assert '!Sample_library_strategy = '+s['assay']+'\n' in b
 if s['assay']!='RNA-Seq':continue
 for x in s['srx']:
  fields='run_accession,experiment_accession,sample_accession,library_strategy,library_layout,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5'
  u='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode(dict(accession=x,result='read_run',fields=fields,format='tsv'))
  f=download(u,p/(x+'.tsv'));r=list(csv.DictReader(f.read_text().splitlines(),delimiter='\t'))
  assert r and all(v['library_strategy']=='RNA-Seq' for v in r)
  rows.extend(dict(gsm=s['gsm'],**v) for v in r)
assert {r['gsm'] for r in rows}=={s['gsm'] for s in cfg['samples']}
save(rows,p/'runs.json');save(cfg,p/'curated.json');save(dict(geo_soft_sha256=digest(p/'family.soft.gz'),expected_snapshot=cfg['soft_sha256'],samples=len(cfg['samples']),runs=len(rows)),p/'verification.json')
print('Verified',a,len(rows),'runs',flush=True)
