import pathlib,json,hashlib,gzip,subprocess,time,urllib.request,shutil
ROOT=pathlib.Path(__file__).resolve().parent
CANONICAL={'ENST00000373823.7':'cGSN_P0','ENST00000432226.7':'cGSN_P1','ENST00000373818.8':'pGSN_P2'}
def save(x,p):
    p=pathlib.Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def run(args,**kwargs):
    print('EXEC',args,flush=True);return subprocess.run(args,check=True,**kwargs)
def digest(p,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with open(p,'rb')as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
def download(url,p,size=None,md5=None,max_seconds=2100):
    p=pathlib.Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    for attempt in range(8):
        print('DOWNLOAD',url,'attempt',attempt+1,flush=True)
        args=['curl','-fL','--retry','2','--retry-delay','3','--retry-all-errors','--connect-timeout','25','--max-time',str(min(900,max_seconds)),'--speed-time','45','--speed-limit','1000','--continue-at','-','-o',str(p),url]
        code=subprocess.run(args).returncode
        if code==0 and(size is None or p.stat().st_size==int(size))and(md5 is None or digest(p,'md5')==md5):return p
        if code==0 or(p.exists()and p.stat().st_size<10000):p.unlink(missing_ok=True)
        if time.monotonic()-start>max_seconds:break
        time.sleep(3)
    raise RuntimeError('Download or checksum failed: '+url)
def fasta(p):
    op=gzip.open if str(p).endswith('.gz')else open
    with op(p,'rt')as f:
        head=None;seq=[]
        for line in f:
            if line.startswith('>'):
                if head is not None:yield head,''.join(seq).rstrip('*')
                head=line[1:].strip();seq=[]
            else:seq.append(line.strip())
        if head is not None:yield head,''.join(seq).rstrip('*')
def samples():return json.loads((ROOT/'samples.json').read_text())
