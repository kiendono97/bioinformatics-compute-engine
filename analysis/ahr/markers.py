"""Derive GRCh38 junctions using exact coding-exon chains from two annotations."""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

folder = Path(sys.argv[1])
models = {}
for file in ['ref', 'ucscgen']:
    for r in csv.reader(gzip.open(folder / file, 'rt'), delimiter='\t'):
        if r[12] != 'GSN' or r[2:4] != ['chr9', '+']:
            continue
        exons = list(zip(map(int, r[9].rstrip(',').split(',')), map(int, r[10].rstrip(',').split(','))))
        start, end = map(int, r[6:8])
        coding = tuple((max(a, start), min(b, end)) for a,b in exons if max(a,start)<min(b,end))
        models[r[1]] = (coding, list(zip([b for a,b in exons[:-1]], [a for a,b in exons[1:]])))
classes = {models['NM_198252.3'][0]: 'cGSN', models['NM_000177.5'][0]: 'pGSN'}
observed = defaultdict(set)
for transcript, (coding, junctions) in models.items():
    for j in junctions:
        observed[j].add(classes.get(coding, 'other'))
seq = json.loads((folder/'gsnseq').read_text())
dna, offset = seq['dna'].upper(), seq['start']
writer = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
writer.writerow(['class','donor','acceptor','motif','transcripts'])
for (d,a), labels in sorted(observed.items()):
    if a in [121301962,121301970] and labels in [{'cGSN'},{'pGSN'}]:
        label = next(iter(labels))
    elif (d,a)==(121302167,121302910):
        label='shared'
    else:
        continue
    ids = [t for t,(_,js) in models.items() if (d,a) in js]
    writer.writerow([label,d,a,dna[d-offset-16:d-offset]+dna[a-offset:a-offset+16],','.join(sorted(ids))])
