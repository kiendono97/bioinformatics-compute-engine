"""Complete FASTQ quantification, QC, and optional genome-wide split-read support."""
import sys,os,json,pathlib,csv,collections,gzip,shutil,subprocess
from common import *
import xml.etree.ElementTree as ET
a,gsm=sys.argv[1:];assert a=='GSE76647';s=next(s for s in config(a)['samples'] if s['gsm']==gsm)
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
left=[];right=[];qcs=[];transfers=[];mean_lengths=[];randomization=[];archive_sources=[]
assert not paired,'BAM-derived audit is single-end only'
for r in runs:
 xml=download('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id='+r['run_accession']+'&rettype=full&retmode=xml',out/(r['run_accession']+'_source.xml'))
 tree=ET.parse(xml).getroot();assert tree.find('.//EXPERIMENT').get('accession')==r['experiment_accession']
 original=[{k:x.get(k) for k in ['filename','size','md5','semantic_name']} for x in tree.findall('.//SRAFile') if x.get('supertype')=='Original']
 archive_sources.append(dict(run=r['run_accession'],original_files=original,note='BAM-derived archive may already reflect alignment and preprocessing; original raw-library completeness is not established'))
 urls=r['fastq_ftp'].split(';');md5=r['fastq_md5'].split(';');sizes=r['fastq_bytes'].split(';')
 # ENA may provide an additional orphan file: select named mate files, preserve manifest.
 if paired and len(urls)>2:
  chosen=[i for i,u in enumerate(urls) if u.endswith(('_1.fastq.gz','_2.fastq.gz'))]
 else:chosen=list(range(len(urls)))
 assert len(chosen)==(2 if paired else 1),(gsm,urls)
 assert sum(int(sizes[i]) for i in chosen)<shutil.disk_usage('.').free-3*1024**3,'insufficient disk for complete sample'
 paths=[]
 for i in chosen:
  f=pathlib.Path(f'{r["run_accession"]}_{i}.fq.gz');download('https://'+urls[i].removeprefix('ftp://'),f,expected_bytes=int(sizes[i]),expected_md5=md5[i])
  assert f.stat().st_size==int(sizes[i]);assert digest(f,'md5')==md5[i]
  paths.append(str(f));transfers.append(dict(run=r['run_accession'],url=urls[i],md5=md5[i],bytes=int(sizes[i])))
 left.append(paths[0])
 if paired:right.append(paths[1])
 qc=out/(r['run_accession']+'.fastp.json')
 cmd=['fastp','-i',paths[0],'--disable_adapter_trimming','--disable_quality_filtering','--disable_length_filtering','--dont_eval_duplication','--thread','2','--json',str(qc),'--html',str(qc.with_suffix('.html'))]
 if paired:cmd+=['-I',paths[1]]
 run(cmd);q=json.load(open(qc));assert q['summary']['before_filtering']['total_reads']==int(r['read_count'])*(2 if paired else 1),'Incomplete library read count';assert q['summary']['before_filtering']['total_bases']==int(r['base_count']),'Unexpected total bases';qcs.append(q['summary']['before_filtering']);mean_lengths.append(q['summary']['before_filtering']['read1_mean_length'])
# Randomize BAM-derived records before online bias learning; all sequences retained.
for i,path in enumerate(left):
 acc=runs[i]['run_accession'];fa=pathlib.Path(acc+'.fa');shuffled=pathlib.Path(acc+'.shuffled.fa')
 run(['seqkit','fq2fa','--threads','4',path,'-o',str(fa)])
 run(['seqkit','shuffle','--threads','4','--two-pass','--update-faidx','--rand-seed','20261210',str(fa),'-o',str(shuffled)])
 table=subprocess.check_output(['seqkit','stats','--tabular',str(shuffled)],text=True)
 row=next(csv.DictReader(table.splitlines(),delimiter='\t'))
 n=int(row['num_seqs'].replace(',',''));bases=int(row['sum_len'].replace(',',''))
 assert n==int(runs[i]['read_count']) and bases==int(runs[i]['base_count']),'Shuffle did not preserve the complete library'
 randomization.append(dict(run=acc,seed=20261210,tool=subprocess.check_output(['seqkit','version'],text=True).strip(),source_fasta_sha256=digest(fa),shuffled_fasta_sha256=digest(shuffled),records=n,bases=bases,format='FASTA',reason='Sorted-BAM-derived archive; enforce random input order for Salmon online learning without depending on uncertain Phred encoding'))
 left[i]=str(shuffled);fa.unlink()
save(randomization,out/'shuffle_provenance.json');save(archive_sources,out/'archive_source_provenance.json')
cmd=['salmon','quant','-i','reference/index','-l','A','-p',str(min(4,os.cpu_count() or 2)),'--validateMappings','--seqBias','--gcBias','--numBootstraps',str(int(os.environ.get('SALMON_BOOTSTRAPS','0'))),'-o',str(out/'quant')]
if paired:cmd+=['-1',','.join(left),'-2',','.join(right)]
else:cmd+=['-r',','.join(left),'--fldMean','200','--fldSD','80']
run(cmd)
meta=json.load(open(out/'quant/aux_info/meta_info.json'));qc=dict(gsm=gsm,layout='PAIRED' if paired else 'SINGLE',declared_layout=declared_layout,archive_layout_mismatch=archive_layout_mismatch,salmon=meta,raw_qc=qcs,mean_read1_length=mean_lengths,low_mapping=meta['percent_mapped']<50,low_depth=meta['num_processed']<1000000,reference='GENCODE v47 full transcriptome without genome decoys',single_end_fragment_distribution='assumed mean=200 sd=80; isoform uncertainty' if not paired else 'estimated by Salmon')
qc.update(input_order_randomized=True,salmon_input_format='FASTA',quality_score_status='archive encoding unresolved; encoded fastp quality values are not interpreted as empirical instrument QC')
save(qc,out/'qc.json');save(transfers,out/'transfers.json');save(s,out/'metadata.json')
# Read-level support: full genome HISAT2 alignment for the paired primary dataset.
# Annotation-only junction files are never called read-level evidence.
if a=='GSE201094':
 import pysam
 f=download('https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz','hisat.tar.gz')
 run(['tar','-xzf',str(f)]);f.unlink()
 idx=next(pathlib.Path('.').glob('grch38*/genome.1.ht2')).as_posix().removesuffix('.1.ht2')
 cmd=['hisat2','-x',idx,'-p','2','--summary-file',str(out/'hisat2_summary.txt')]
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
