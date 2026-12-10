"""Public-data transfers and provenance; never execute metadata as code."""
import hashlib,json,pathlib,subprocess,time,urllib.request
ROOT=pathlib.Path(__file__).resolve().parent
CANDIDATES='ZNF750 KLF4 AHR SRF YBX1 YBX3 BACH1 NME2 EHF ZNF302'.split()
MARKERS='KRT14 KRT10 IVL FLG LOR'.split()
ISO=['cGSN','pGSN','unclassified']
def config(acc): return json.loads((ROOT/(acc+'.json')).read_text())
def run(args,**kw):
 print('EXEC',args,flush=True);return subprocess.run(args,check=True,**kw)
def download(url,path):
 path=pathlib.Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 run(['curl','-fL','--retry','6','--retry-all-errors','--retry-delay','5','--connect-timeout','30','--max-time','1800',url.replace('ftp://','https://'),'-o',str(path)])
 return path
def digest(path,algorithm='sha256'):
 h=hashlib.new(algorithm)
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def fasta(path):
 import gzip
 opener=gzip.open if str(path).endswith('.gz') else open
 with opener(path,'rt') as f:
  head=None;seq=[]
  for l in f:
   if l.startswith('>'):
    if head:yield head,''.join(seq).rstrip('*')
    head=l[1:].strip();seq=[]
   else:seq.append(l.strip())
  if head:yield head,''.join(seq).rstrip('*')
def save(obj,path):pathlib.Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
