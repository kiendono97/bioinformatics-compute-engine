"""Check the specificity of each marker against GRCh38 primary DNA and GENCODE v47 cDNA."""
import ahocorasick
import csv
import gzip
from collections import defaultdict
from pathlib import Path

base=Path(__file__).parent
markers=list(csv.DictReader((base/'markers.tsv').open(),delimiter='\t'))
ac=ahocorasick.Automaton()
for r in markers:
    s=r['motif']
    for motif in [s,s.translate(str.maketrans('ACGT','TGCA'))[::-1]]:
        ac.add_word(motif,s)
ac.make_automaton()
hits=defaultdict(set)
for source,name in [('genome','genome.fa.gz'),('tx','tx.fa.gz')]:
    with gzip.open(Path('raw')/name,'rt') as f:
        # Preserve 31 nt of overlap across buffer boundaries.
        chunk=[]
        def scan():
            sequence=''.join(chunk).upper()
            for _,s in ac.iter(sequence): hits[source,s].add(record)
            chunk[:]=[sequence[-31:]]
        record=''
        for line in f:
            if line.startswith('>'):
                scan()
                chunk=[]
                record=line[1:].split()[0].split('|')[0]
            else:
                chunk.append(line.strip())
                if len(chunk)>=2048: scan()
        scan()
with open('results/ahr/human_specificity.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['class','donor','acceptor','genome_contigs','gencode_transcripts','unexpected_transcripts','pass'])
    for r in markers:
        s=r['motif']
        tx=hits['tx',s]
        off=tx-set(r['transcripts'].split(','))
        passed=not (off or hits['genome',s])
        w.writerow([r['class'],r['donor'],r['acceptor'],','.join(sorted(hits['genome',s])),','.join(sorted(tx)),','.join(sorted(off)),passed])
