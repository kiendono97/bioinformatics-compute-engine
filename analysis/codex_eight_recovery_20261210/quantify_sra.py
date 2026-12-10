"""Complete FASTQ quantification, QC, and optional genome-wide split-read support."""
import sys,os,json,pathlib,csv,collections,gzip,shutil,subprocess
from common import *
a,gsm=sys.argv[1:];s=next(s for s in config(a)['samples'] if s['gsm']==gsm)
out=pathlib.Path('sample')/gsm;out.mkdir(parents=True,exist_ok=True)
runs=[r for r in json.load(open('metadata/runs.json')) if r['gsm']==gsm];assert runs
layouts={r['library_layout'] for r in runs};assert len(layouts)==1
paired=layouts=={'PAIRED'};declared_layout=next(iter(layouts));archive_layout_mismatch=False
if paired and all(len(r['fastq_ftp'].split(';'))==1 for r in runs):
 for r in runs:
  f=download('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id='+r['run_accession']+'&rettype=runinfo&retmode=text',out/(r['run_accession']+'_SRA_runinfo.csv'))
  rr=list(csv.DictReader(f.read_text().splitlines()));assert len(rr)==1 and rr[0]['Experiment']==r['experiment_accession'] and rr[0]['LibraryStrategy']=='RNA-Seq'
  assert int(rr[0]['spots_with_mates'])==0,'Cannot assume single-end: SRA reports mates'
 paired=False;archive_layout_mismatch=True
left=[];right=[];qcs=[];transfers=[];mean_lengths=[]
for r in runs:
 urls=r['fastq_ftp'].split(';');md5=r['fastq_md5'].split(';');sizes=r['fastq_bytes'].split(';')
 # ENA may provide an additional orphan file: select named mate files, preserve manifest.
 if paired and len(urls)>2:
  chosen=[i for i,u in enumerate(urls) if u.endswith(('_1.fastq.gz','_2.fastq.gz'))]
 else:chosen=list(range(len(urls)))
 assert len(chosen)==(2 if paired else 1),(gsm,urls)
 assert sum(int(sizes[i]) for i in chosen)<shutil.disk_usage('.').free-3*1024**3,'insufficient disk for complete sample'
 paths=[]
 for i in chosen:
  assert a=='GSE201094' and not paired,'SRA route currently validated for single-read GSE201094 archive'
  import urllib.request
  aws_url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+r['run_accession']+'/'+r['run_accession']
  head=urllib.request.urlopen(urllib.request.Request(aws_url,method='HEAD'),timeout=60)
  expected_bytes=int(head.headers['Content-Length']);sra=pathlib.Path(r['run_accession']+'.sra')
  download(aws_url,sra,expected_bytes=expected_bytes);assert sra.stat().st_size==expected_bytes
  sha=digest(sra);run(['vdb-validate',str(sra)])
  f=pathlib.Path(r['run_accession']+'.fq.gz')
  with open(f,'wb') as dest,open(out/(r['run_accession']+'_fastq_dump.log'),'w') as err:
   p1=subprocess.Popen(['fastq-dump','--stdout','--skip-technical','--readids',str(sra)],stdout=subprocess.PIPE,stderr=err)
   p2=subprocess.Popen(['pigz','-p',str(min(4,os.cpu_count() or 2)),'-c'],stdin=p1.stdout,stdout=dest);p1.stdout.close()
   assert p2.wait()==0 and p1.wait()==0,'SRA extraction failed'
  paths.append(str(f));transfers.append(dict(run=r['run_accession'],source='NCBI full-quality SRA public AWS',url=aws_url,archive_sha256=sha,archive_bytes=expected_bytes,archive_integrity='vdb-validate passed',generated_fastq_sha256=digest(f),note='Generated FASTQ is not byte-identical to ENA formatting; no ENA MD5 claim'))
  sra.unlink()
 left.append(paths[0])
 if paired:right.append(paths[1])
 qc=out/(r['run_accession']+'.fastp.json')
 cmd=['fastp','-i',paths[0],'--disable_adapter_trimming','--disable_quality_filtering','--disable_length_filtering','--dont_eval_duplication','--thread','2','--json',str(qc),'--html',str(qc.with_suffix('.html'))]
 if paired:cmd+=['-I',paths[1]]
 run(cmd);q=json.load(open(qc));assert q['summary']['before_filtering']['total_reads']==int(r['read_count']),'Incomplete or unexpected read count';assert q['summary']['before_filtering']['total_bases']==int(r['base_count']),'Unexpected base count';qcs.append(q['summary']['before_filtering']);mean_lengths.append(q['summary']['before_filtering']['read1_mean_length'])
cmd=['salmon','quant','-i','reference/index','-l','A','-p',str(min(4,os.cpu_count() or 2)),'--validateMappings','--seqBias','--gcBias','--numBootstraps',str(int(os.environ.get('SALMON_BOOTSTRAPS','20'))),'-o',str(out/'quant')]
if paired:cmd+=['-1',','.join(left),'-2',','.join(right)]
else:cmd+=['-r',','.join(left),'--fldMean','200','--fldSD','80']
run(cmd)
meta=json.load(open(out/'quant/aux_info/meta_info.json'));qc=dict(gsm=gsm,layout='PAIRED' if paired else 'SINGLE',declared_layout=declared_layout,archive_layout_mismatch=archive_layout_mismatch,salmon=meta,raw_qc=qcs,mean_read1_length=mean_lengths,low_mapping=meta['percent_mapped']<50,low_depth=meta['num_processed']<1000000,reference='GENCODE v47 full transcriptome without genome decoys',single_end_fragment_distribution='assumed mean=200 sd=80; isoform uncertainty' if not paired else 'estimated by Salmon')
save(qc,out/'qc.json');save(transfers,out/'transfers.json');save(s,out/'metadata.json')
# Read-level support: full genome HISAT2 alignment for the paired primary dataset.
# Annotation-only junction files are never called read-level evidence.
if a=='GSE201094':
 import pysam
 f=download('https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz','hisat.tar.gz')
 save(dict(url='https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz',archive_sha256=digest(f),reference='GRCh38 full-genome HISAT2 index; GENCODE v47 GRCh38 junction coordinates'),out/'junction_reference.json')
 run(['tar','-xzf',str(f)]);f.unlink()
 idx=next(pathlib.Path('.').glob('grch38*/genome.1.ht2')).as_posix().removesuffix('.1.ht2')
 cmd=['hisat2','-x',idx,'-p',str(min(4,os.cpu_count() or 2)),'--summary-file',str(out/'hisat2_summary.txt')]
 cmd+=['-1',','.join(left),'-2',','.join(right)] if paired else ['-U',','.join(left)]
 targets=json.load(open('reference/junctions.json'));keys={(x['chrom'],x['start'],x['end']):x for x in targets};support=collections.defaultdict(set)
 with open(out/'hisat2.stderr.log','w') as err:
  proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=err)
  with pysam.AlignmentFile(proc.stdout,'r') as sam:
   for read in sam:
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality<20:continue
    if not read.has_tag('NH') or read.get_tag('NH')!=1:continue
    chrom=read.reference_name.removeprefix('chr')
    if chrom!='9' or not read.cigartuples:continue
    pos=read.reference_start;cig=read.cigartuples
    for i,(op,n) in enumerate(cig):
     if op==3:
      key=(chrom,pos,pos+n)
      anchor=lambda x:x[1] if x[0] in (0,7,8) else 0
      if key in keys and i>0 and i+1<len(cig) and min(anchor(cig[i-1]),anchor(cig[i+1]))>=8:support[key].add(read.query_name)
     if op in (0,2,3,7,8):pos+=n
  assert proc.wait()==0,'HISAT2 failed'
 save([dict(**x,unique_fragments=len(support[(x['chrom'],x['start'],x['end'])]),minimum_anchor=8,nh=1,mapq_min=20) for x in targets],out/'junction_read_support.json')
else:save(dict(status='not_run',reason='Full genome split-read alignment prioritized for paired GSE201094; Salmon estimates alone do not validate junctions'),out/'junction_status.json')
print('COMPLETE',a,gsm,meta['percent_mapped'],flush=True)
