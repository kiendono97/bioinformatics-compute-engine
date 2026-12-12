import pathlib, requests, re, gzip, io, tarfile, hashlib, json, time
import pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
P=pathlib.Path('out');P.mkdir(exist_ok=True)
D=pathlib.Path('data');D.mkdir(exist_ok=True)
s=requests.Session();s.mount('https://',HTTPAdapter(max_retries=Retry(total=5,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
def get(url,fn):
 p=D/fn
 if not p.exists():
  r=s.get(url,timeout=(30,120));r.raise_for_status();p.write_bytes(r.content)
 return p
def base(acc):return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/'
def meta(acc):
 p=get(base(acc)+'soft/'+acc+'_family.soft.gz',acc+'.soft.gz')
 rows=[];row=None;series=[]
 for line in gzip.open(p,'rt',errors='replace'):
  line=line.rstrip('\n')
  if line.startswith('^SAMPLE = '):
   if row:rows.append(row)
   row={'gsm':line.split(' = ',1)[1]}
  elif line.startswith('^'): 
   if row:rows.append(row);row=None
  elif line.startswith('!Series_supplementary_file = '):series.append(line.split(' = ',1)[1])
  elif row is not None and line.startswith('!Sample_') and ' = ' in line:
   k,v=line.split(' = ',1);k=k[8:]
   if k=='characteristics_ch1' and ': ' in v:
    a,b=v.split(': ',1);k='char_'+a.lower();v=b
   if k in row:row[k]+=' | '+v
   else:row[k]=v
 if row:rows.append(row)
 m=pd.DataFrame(rows);m.to_csv(P/(acc+'_metadata.csv'),index=False)
 (P/(acc+'_series_suppl.txt')).write_text('\n'.join(series))
 return m,series
def sg():
 a,ss=meta('GSE173953');assert len(a)==25
 p=get(base('GSE173953')+'suppl/GSE173953_RAW.tar','GSE173953.tar')
 cols={}
 with tarfile.open(p) as t:
  for f in t.getmembers():
   if not f.isfile():continue
   h=re.search(r'GSM\d+',f.name)
   if not h:continue
   z=t.extractfile(f).read()
   if f.name.endswith('.gz'):z=gzip.decompress(z)
   x=pd.read_csv(io.BytesIO(z),sep='\t',header=None)
   assert x.shape[1]==2 and not x[0].duplicated().any(),f.name
   x=x.set_index(0)[1];x=x[~x.index.astype(str).str.startswith('__')]
   cols[h.group()]=pd.to_numeric(x,errors='raise')
 assert set(cols)==set(a.gsm),set(a.gsm)-set(cols)
 x=pd.DataFrame(cols);assert not x.isna().any().any()
 x.to_csv(P/'sg_counts.csv')
 print(a[[c for c in a if c in ['gsm','title','char_cell line','char_genotype','char_treatment','char_replicate','source_name_ch1']]].to_string(index=False))
def rn():
 for acc in ['GSE244125','GSE244176']:
  a,ss=meta(acc)
  print(acc,a[[c for c in a if c in ['gsm','title','description','char_genotype','char_treatment','char_cell line']]].to_string(index=False))
  urls=[u for u in ss if re.search(r'\.(csv|tsv|txt)(\.gz)?$',u,re.I)]
  if not urls:
   page=s.get(base(acc)+'suppl/',timeout=60);page.raise_for_status()
   urls=[base(acc)+'suppl/'+x for x in re.findall(r'href="([^"]+\.(?:csv|tsv|txt)(?:\.gz)?)"',page.text,re.I)]
  for url in sorted(set(urls)):
   url=url.replace('ftp://','https://');fn=url.rsplit('/',1)[-1]
   p=get(url,fn)
   d=pd.read_csv(p,sep='\t' if '.tsv' in fn or '.txt' in fn else ',')
   print(fn,d.shape,list(d.columns),d.head(2).to_string(index=False))
   d.to_csv(P/(fn.removesuffix('.gz')+'.csv'),index=False)
   (P/(fn+'.sha256')).write_text(hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':
 import sys
 {'sg':sg,'rn':rn}[sys.argv[1]]()
