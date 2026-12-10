"""GSE84662 ChIP bigWig locus analysis in native hg19 coordinates."""
import gzip,re,sys,pathlib,numpy as np,pandas as pd,pyBigWig
from common import *
p=pathlib.Path('report');p.mkdir(exist_ok=True);cfg=config('GSE84662')
f=download('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz','refGene.txt.gz')
refs={}
for l in gzip.open(f,'rt'):
 a=l.rstrip().split('\t')
 if a[1].split('.')[0] in ['NM_198252','NM_000177'] and a[2]=='chr9':refs[a[1].split('.')[0]]=a
assert len(refs)==2
windows=[]
for acc,iso in [('NM_198252','cGSN'),('NM_000177','pGSN')]:
 a=refs[acc];assert a[12]=='GSN';tss=int(a[4]) if a[3]=='+' else int(a[5])-1
 windows.append(dict(chrom=a[2],start=max(0,tss-1000),end=tss+1001,isoform=iso,refseq=acc,tss=tss,strand=a[3]))
start=min(int(a[4]) for a in refs.values())-100000;end=max(int(a[5]) for a in refs.values())+100000
save(dict(assembly='hg19',refgene_sha256=digest(f),promoters=windows,locus_start=start,locus_end=end,warning='Promoter windows may overlap; do not infer isoform specificity from a shared interval'),p/'coordinates.json')
rows=[];bins=[];sources=[];excluded=[]
for s in cfg['samples']:
 if s['assay']!='ChIP-Seq':excluded.append(dict(gsm=s['gsm'],assay=s['assay'],reason='separate assay; not a ChIP signal track'));continue
 assert any('hg19' in v for v in s['processing']),s
 urls=[u for u in s['supplementary'] if u.lower().endswith(('.bw','.bigwig'))];assert len(urls)==1,s['gsm']
 f=download(urls[0],s['gsm']+'.bw');sources.append(dict(gsm=s['gsm'],url=urls[0],sha256=digest(f),bytes=f.stat().st_size))
 with pyBigWig.open(str(f)) as bw:
  assert 'chr9' in bw.chroms();header=bw.header()
  def metrics(lo,hi):
   iv=bw.intervals('chr9',lo,hi) or [];total=sum((min(y,hi)-max(x,lo))*v for x,y,v in iv);covered=sum(min(y,hi)-max(x,lo) for x,y,v in iv)
   return total/(hi-lo),covered/(hi-lo)
  background,_=metrics(start,end)
  for w in windows:
   signal,cov=metrics(w['start'],w['end']);rows.append(dict(gsm=s['gsm'],title=s['title'],target=s['target'],donor=s['donor'],group=s['group'],treatment=s['treatment'],isoform=w['isoform'],mean_signal_missing_as_zero=signal,coverage_fraction=cov,local_background=background,promoter_to_local_background=signal/background if background>0 else None,global_mean=header['sumData']/header['nBasesCovered'] if header['nBasesCovered'] else None))
  for lo in range(start,end,2000):
   hi=min(lo+2000,end);signal,cov=metrics(lo,hi);bins.append(dict(gsm=s['gsm'],target=s['target'],start=lo,end=hi,signal=signal,coverage=cov))
 f.unlink()
pd.DataFrame(rows).to_csv(p/'GSN_promoter_signals_hg19.csv',index=False);pd.DataFrame(bins).to_csv(p/'GSN_locus_bins_hg19.csv',index=False);save(sources,p/'sources_checksums.json');save(excluded,p/'excluded_other_assays.json')
limits=['Publisher processed hg19 ChIP signal tracks; not new raw-read alignment, peak calls, FRiP, input-normalized enrichment or IDR.','Signal scale/coverage and two-donor H3K27ac are descriptive. Local promoter/background is not a ChIP/input fold enrichment.','EHF has one track; no replicated binding significance. Most candidates have no matching ChIP target in this series.','Hi-C, promoter capture Hi-C, UMI-4C and RNA-seq are inventoried and excluded from the ChIP quantification.','Overlapping promoter windows and chromatin signal do not prove cGSN/pGSN-specific regulation.']
save(dict(status='complete',tracks=len(sources),excluded=len(excluded),assembly='hg19',limitations=limits),p/'status.json')
(p/'BAO_CAO_VI.md').write_text('# GSE84662\n\nĐã đo tín hiệu ChIP-seq tại promoter GSN và vùng lân cận theo hg19. Dữ liệu này chỉ hỗ trợ mô tả hoạt tính chromatin.\n\n'+'\n'.join('- '+x for x in limits)+'\n')
print('COMPLETE GSE84662',len(sources),'ChIP tracks',flush=True)
