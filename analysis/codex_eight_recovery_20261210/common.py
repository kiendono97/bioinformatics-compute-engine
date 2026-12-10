"""Public-data transfers and provenance; never execute metadata as code."""
import hashlib,json,pathlib,subprocess,time,urllib.request,shutil
ROOT=pathlib.Path(__file__).resolve().parents[1]/'codex_eight_geo_20261210'
CANDIDATES='ZNF750 KLF4 AHR SRF YBX1 YBX3 BACH1 NME2 EHF ZNF302'.split()
MARKERS='KRT14 KRT10 IVL FLG LOR'.split()
ISO=['cGSN','pGSN','unclassified']
def config(acc): return json.loads((ROOT/(acc+'.json')).read_text())
def run(args,**kw):
 print('EXEC',args,flush=True);return subprocess.run(args,check=True,**kw)
def download(url,path,expected_bytes=None,expected_md5=None):
 path=pathlib.Path(path);path.parent.mkdir(parents=True,exist_ok=True);url=url.replace('ftp://','https://')
 resume=path.suffix=='.sra' or any(url.lower().split('?')[0].endswith(x) for x in ('.gz','.bw','.bigwig','.tar','.sra'))
 if resume and shutil.which('aria2c'):
  # Validate transport bytes inside the retry loop, including false-success HTML redirects.
  attempts=6 if expected_bytes is not None else 1
  for outer in range(attempts):
   candidate=url
   if expected_bytes is not None:
    candidate=('http://' if outer%2==0 else 'https://')+url.split('://',1)[1]
   cmd=['aria2c','--continue=true','--max-connection-per-server=2','--split=2','--min-split-size=16M','--file-allocation=none','--max-tries=100','--retry-wait=5','--timeout=45','--connect-timeout=30','--auto-file-renaming=false','--allow-overwrite=true','--summary-interval=60','--console-log-level=warn','--download-result=hide','--dir='+str(path.parent),'--out='+path.name]
   if expected_md5:cmd+=['--checksum=md5='+expected_md5,'--check-integrity=true']
   print('VERIFIED_TRANSFER',candidate,'attempt',outer+1,flush=True);result=subprocess.run(cmd+[candidate])
   if result.returncode==0 and (expected_bytes is None or path.stat().st_size==int(expected_bytes)) and (expected_md5 is None or digest(path,'md5')==expected_md5):return path
   # A complete response with the wrong bytes is not accepted or resumed as data.
   if result.returncode==0 or path.exists() and path.stat().st_size<1024*1024:
    path.unlink(missing_ok=True);pathlib.Path(str(path)+'.aria2').unlink(missing_ok=True)
  raise RuntimeError('Transfer failed validation: '+url)
 for attempt in range(120):
  if not resume:path.unlink(missing_ok=True)
  cmd=['curl','-fLsS','--connect-timeout','30','--max-time','1800','--speed-time','45','--speed-limit','100']
  if resume and path.exists() and path.stat().st_size:cmd+=['--continue-at','-']
  cmd+=[url,'-o',str(path)];print('TRANSFER',attempt+1,url,'resume_bytes',path.stat().st_size if path.exists() else 0,flush=True)
  r=subprocess.run(cmd)
  if r.returncode==0:return path
  time.sleep(min(5*(attempt+1),30))
 raise RuntimeError('Transfer failed after resumable retries: '+url)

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
