import csv
import gzip
import hashlib
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from collections import defaultdict, Counter

base=Path(__file__).parent
raw=Path('raw')
out=Path('results/ahr')
raw.mkdir(exist_ok=True)
out.mkdir(parents=True,exist_ok=True)
def write(name,rows):
    with (out/name).open('w') as f:
        writer=csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

for row in csv.DictReader((base/'downloads.tsv').open(),delimiter='\t'):
    f=raw/row['name']
    if not f.exists():
        subprocess.run(['curl','-fsSL','--retry','4','--retry-all-errors','--max-time','480',row['url'],'-o',str(f)],check=True)
    with f.open('rb') as fh:
        assert hashlib.file_digest(fh,'sha256').hexdigest()==row['sha256'], f

def geo(file):
    meta={}
    for r in csv.reader(gzip.open(raw/file,'rt'),delimiter='\t'):
        if r and r[0].startswith('!Sample_'):
            if r[0]=='!Sample_characteristics_ch1':
                k=r[1].split(': ',1)[0]
                if all(x.startswith(k+': ') for x in r[1:]):
                    meta[k]=[x.split(': ',1)[1] for x in r[1:]]
            else:
                meta[r[0][8:]]=r[1:]
        if r and r[0]=='!series_matrix_table_begin':
            break
    return meta

s=geo('skinmeta')
design=[dict(gsm=gsm,column='Sample_'+desc,donor=donor,tissue=tissue,treatment=tr) for gsm,desc,donor,tissue,tr in zip(*[s[k] for k in ['geo_accession','description','patient','tissue','treatment']],strict=True)]
write('skin_design.tsv',design)
m=geo('mouse')
write('mouse_design.tsv',[dict(gsm=g,title=t) for g,t in zip(m['geo_accession'],m['title'])])

def next_table(path,start):
    handle=gzip.open(raw/path,'rt')
    for line in handle:
        if line.startswith(start): break
    return handle
with next_table('gpl','!platform_table_begin') as f:
    probes=[{'probe':r['ID'],'symbol':r['Gene symbol']} for r in csv.DictReader(f,delimiter='\t') if r['Gene symbol'] in ['Gsn','Cyp1a1','Cyp1b1','Ahrr']]
write('mouse_probes.tsv',probes)

# A junction spans intronic bases donor+1 through acceptor in the 1-based recount file.
markers={(int(r['donor'])+1,int(r['acceptor'])):r['class'] for r in csv.DictReader((base/'markers.tsv').open(),delimiter='\t')}
sites={}
with gzip.open(raw/'s3RR','rt') as f:
    for i,r in enumerate(csv.DictReader(f,delimiter='\t'),1):
        if r['chromosome']=='chr9' and r['strand']=='+' and (coord:=(int(r['start']),int(r['end']))) in markers:
            sites[i]=(markers[coord],coord)
assert {'cGSN','pGSN','shared'}=={value[0] for value in sites.values()}
ids=[r['rail_id'] for r in csv.DictReader(gzip.open(raw/'s3ID','rt'),delimiter='\t')]
counts=defaultdict(Counter)
with gzip.open(raw/'s3MM','rb') as f:
    for line in f:
        if not line.startswith(b'%'):
            nr,nc,nnz=map(int,line.split())
            break
    assert nc==len(ids) and max(sites)<=nr
    low,high=min(sites),max(sites)
    for line in f:
        i,col,n=map(int,line.split())
        if low<=i<=high and i in sites:
            counts[ids[col-1]][sites[i][1]]+=n
def byid(name):
    return {r['rail_id']:r for r in csv.DictReader(gzip.open(raw/name,'rt'),delimiter='\t')}
md,qc=byid('md'),byid('mmon')
lookup={r['gsm']:r for r in design}
rows=[]
for i in ids:
    gsm=md[i]['sample_name']
    for coord,group in markers.items():
        rows.append(dict(**lookup[gsm],run=md[i]['external_id'],mapped=int(float(qc[i]['star.all_mapped_reads_both'])),feature=group,donor0=coord[0]-1,acceptor0=coord[1],support=counts[i][coord]))
assert len(set(r['gsm'] for r in rows))==len(design)==84
write('skin_junctions.tsv',rows)

with zipfile.ZipFile(raw/'spring') as z:
    strings=[''.join(si.itertext()) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    sheets=ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')
    rows=[]
    for i,sheet in enumerate(sheets,1):
        data=ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).findall('.//{*}row')
        found={}
        for row in data[1:]:
            cells=row.findall('{*}c')
            val=lambda c: strings[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v')
            if cells and val(cells[0]) in ['GSN','CYP1A1','CYP1B1','AHRR']:
                found[val(cells[0])]=(val(cells[1]),val(cells[2]))
        for gene in ['GSN','CYP1A1','CYP1B1','AHRR']:
            effect,q=found.get(gene,('NA','NA'))
            rows.append(dict(sheet=sheet.get('name'),listed_rows=len(data)-1,gene=gene,log2FC=effect,p_adjust=q,status='listed' if gene in found else 'absent_from_filtered_table'))
write('hartung.tsv',rows)
