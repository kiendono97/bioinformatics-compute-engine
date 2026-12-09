"""Download a large public file in verified, restartable HTTP byte ranges."""
import concurrent.futures
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

def download(url,target):
    target=Path(target)
    size=int(subprocess.check_output(['curl','-fsSL','--retry','4','--retry-all-errors','--range','0-0','-o',os.devnull,'-w','%header{content-range}',url],text=True).rsplit('/',1)[1])
    chunk=16*1024*1024
    with tempfile.TemporaryDirectory(dir=target.parent) as work:
        def piece(i):
            start=i*chunk
            end=min(size-1,start+chunk-1)
            dst=Path(work)/str(i)
            for attempt in range(4):
                p=subprocess.run(['curl','-fsSL','--connect-timeout','20','--max-time','140','-r',f'{start}-{end}','-w','%{http_code} %header{content-range}',url,'-o',str(dst)],text=True,stdout=subprocess.PIPE)
                if p.returncode==0 and p.stdout.strip()==f'206 bytes {start}-{end}/{size}' and dst.stat().st_size==end-start+1:
                    return dst
            raise RuntimeError(f'Incomplete range {start}-{end} of {size}')
        with concurrent.futures.ThreadPoolExecutor(6) as pool, target.open('wb') as f:
            for part in pool.map(piece,range((size+chunk-1)//chunk)):
                with part.open('rb') as src:shutil.copyfileobj(src,f)
                part.unlink()
    assert target.stat().st_size==size

if __name__=='__main__':
    download(*sys.argv[1:])
