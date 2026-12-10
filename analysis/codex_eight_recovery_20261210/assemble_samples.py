"""Select complete sample artifacts from explicitly pinned prior and repair runs."""
import sys,pathlib,json,shutil,hashlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'codex_eight_geo_20261210'))
from common import config
acc=sys.argv[1];cfg=config(acc);expected={s['gsm']:s for s in cfg['samples']};selected={};ignored=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for label in ['source','new']:
 for f in pathlib.Path(label).glob('**/quant/quant.sf'):
  p=f.parent.parent;gsm=p.name
  if gsm not in expected:raise ValueError('Unexpected sample '+gsm)
  required=[p/'qc.json',p/'metadata.json',p/'transfers.json']
  if not all(x.exists() for x in required):ignored.append(dict(gsm=gsm,path=str(p),reason='incomplete sample artifact'));continue
  meta=json.load(open(p/'metadata.json'));assert meta['gsm']==gsm and meta['title']==expected[gsm]['title']
  q=json.load(open(p/'qc.json'));assert q['salmon']['num_processed']>0
  selected[gsm]=dict(path=p,source=label,quant_sha256=sha(f),qc_sha256=sha(p/'qc.json'))
pathlib.Path('samples').mkdir(exist_ok=True);pathlib.Path('report').mkdir(exist_ok=True)
for gsm,v in selected.items():shutil.copytree(v['path'],pathlib.Path('samples')/gsm,dirs_exist_ok=True)
out=dict(accession=acc,selected={k:{x:str(y) for x,y in v.items()} for k,v in selected.items()},ignored=ignored,missing=sorted(set(expected)-set(selected)))
pathlib.Path('report/assembly_provenance.json').write_text(json.dumps(out,indent=2)+'\n')
print('Selected complete sample artifacts',len(selected),'/',len(expected),flush=True)
