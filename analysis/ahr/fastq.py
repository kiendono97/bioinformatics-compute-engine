"""Count fragments carrying an exact splice junction with 16-base anchors on both sides."""
import ahocorasick
import csv
import dnaio
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

base = Path(__file__).parent
run = sys.argv[1]
meta = next(r for r in csv.DictReader((base/'fastq.tsv').open(),delimiter='\t') if r['run_accession']==run)
markers = list(csv.DictReader((base/'markers.tsv').open(), delimiter='\t'))
automaton = ahocorasick.Automaton()
for r in markers:
    motif = r['motif']
    for s in [motif, motif.translate(str.maketrans('ACGT','TGCA'))[::-1]]:
        assert s not in automaton
        automaton.add_word(s,(r['class'],r['donor']+'-'+r['acceptor']))
automaton.make_automaton()
files = []
for i,(url,checksum) in enumerate(zip(meta['fastq_ftp'].split(';'),meta['fastq_md5'].split(';'),strict=True)):
    f = Path(f'{run}.{i}.fastq.gz')
    subprocess.run(['curl','-fsSL','--retry','5','--retry-all-errors','--connect-timeout','25','--max-time','900','https://'+url,'-o',str(f)],check=True)
    with f.open('rb') as stream:
        assert hashlib.file_digest(stream,'md5').hexdigest()==checksum
    files.append(f)
assert len(files)==(2 if meta['library_layout']=='PAIRED' else 1)
totals=Counter({r['class']:0 for r in markers})
sites=Counter({r['donor']+'-'+r['acceptor']:0 for r in markers})
n=0
with dnaio.open(*files) as reads:
    for fragment in reads:
        n+=1
        mates = fragment if len(files)==2 else (fragment,)
        hits = {h for mate in mates for _,h in automaton.iter(mate.sequence)}
        for label in {x[0] for x in hits}:
            totals[label]+=1
        for _,j in hits:
            sites[j]+=1
assert n>0
result=dict(run=run,sample=meta['sample_alias'],layout=meta['library_layout'],fragments=n,classes=totals,sites=sites)
print('RESULT',json.dumps(result))
Path(run+'.json').write_text(json.dumps(result,indent=2))
