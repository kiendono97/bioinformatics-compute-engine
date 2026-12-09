"""Align every Gsn 25-mer exactly to both strands of all curated mm39 Gsn cDNAs."""
import csv
import gzip
import json
import sys
from pathlib import Path
raw,out=Path('raw'),Path('results/ahr')
seq=json.loads((raw/'mouse_seq').read_text())
offset=seq['start']
dna=seq['dna'].upper()
models={}
for r in csv.reader(gzip.open(raw/'mouse_ref','rt'),delimiter='\t'):
    if r[12]=='Gsn' and r[2:4]==['chr2','+']:
        exons=list(zip(map(int,r[9].strip(',').split(',')),map(int,r[10].strip(',').split(','))))
        assert all(offset<=a<b<=offset+len(dna) for a,b in exons)
        models[r[1]]=''.join(dna[a-offset:b-offset] for a,b in exons)
assert len(models)>=2
with (out/'mouse_probe_mapping.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['probe_set','probe_sequence','transcripts_matched','n_matches','total_curated','interpretation'])
    for row in csv.DictReader((raw/'Gsn_probes.tsv').open(),delimiter='\t'):
        s=row['sequence']
        rc=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
        hits=[t for t,v in models.items() if s in v or rc in v]
        status='shared_all' if len(hits)==len(models) else 'subset_or_unmapped'
        w.writerow([row['Probe.Set.Name'],s,','.join(hits),len(hits),len(models),status])
