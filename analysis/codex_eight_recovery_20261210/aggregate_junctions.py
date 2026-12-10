import pathlib,json,csv,sys,shutil
from common import config,save
acc=sys.argv[1];cfg=config(acc);out=pathlib.Path('report');out.mkdir(exist_ok=True);rows=[];found=[]
for sample in cfg['samples']:
 gsm=sample['gsm'];files=list(pathlib.Path('samples').glob('**/'+gsm+'/junction_read_support.json'))
 if len(files)!=1:continue
 f=files[0];status=json.load(open(f.parent/'status.json'));assert status['status']=='complete';found.append(gsm)
 for row in json.load(open(f)):
  row.update(accession=acc,gsm=gsm,group=sample['group'],treatment=sample['treatment'],archived_reads=status['archived_reads'],coordinate_system='GRCh38 zero-based intron start/end',support_per_million_reads=1e6*row['unique_read_names']/status['archived_reads']);rows.append(row)
 shutil.copytree(f.parent,out/'samples'/gsm,dirs_exist_ok=True)
if rows:
 with open(out/'GSN_junction_support.csv','w') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
missing=sorted({s['gsm'] for s in cfg['samples']}-set(found));save(dict(accession=acc,expected=len(cfg['samples']),observed=len(found),missing=missing,status='partial' if missing else 'complete',limitations=['Annotation-specific junctions within GSN; shared junctions do not distinguish classes.','Whole-genome unique alignment does not establish full-length isoform phasing, protein localization or secretion.','Per-junction query-name counts are not molecular/PCR deduplication and are not additive distinct molecules.','FASTA input avoids using uncertain archived base-quality values. Source BAM preprocessing may have removed reads.']),out/'junction_validation_status.json')
print('JUNCTION_AGGREGATE',acc,len(found),'/',len(cfg['samples']),flush=True)
if missing:sys.exit(2)
