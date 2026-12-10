"""Independent whole-genome split-read validation for BAM-derived single-end archives."""
import sys,pathlib,json,csv,subprocess,collections,os
from common import *
import pysam
acc,gsm=sys.argv[1:];assert acc=='GSE76647';cfg=config(acc);sample=next(x for x in cfg['samples'] if x['gsm']==gsm)
out=pathlib.Path('junction_sample')/gsm;out.mkdir(parents=True,exist_ok=True)
runs=[r for r in json.load(open('metadata/runs.json')) if r['gsm']==gsm];assert runs and all(r['library_layout']=='SINGLE' for r in runs)
inputs=[];reads=[]
for r in runs:
 urls=r['fastq_ftp'].split(';');assert len(urls)==1
 fq=pathlib.Path(r['run_accession']+'.fq.gz');download('https://'+urls[0].removeprefix('ftp://'),fq,expected_bytes=int(r['fastq_bytes']),expected_md5=r['fastq_md5'])
 fa=pathlib.Path(r['run_accession']+'.fa');run(['seqkit','fq2fa','--threads','4',str(fq),'-o',str(fa)])
 row=next(csv.DictReader(subprocess.check_output(['seqkit','stats','--tabular',str(fa)],text=True).splitlines(),delimiter='\t'))
 n=int(row['num_seqs'].replace(',',''));bases=int(row['sum_len'].replace(',',''));assert n==int(r['read_count']) and bases==int(r['base_count'])
 inputs.append(dict(run=r['run_accession'],url=urls[0],fastq_bytes=fq.stat().st_size,fastq_md5=digest(fq,'md5'),fasta_sha256=digest(fa),reads=n,bases=bases));reads.append(str(fa));fq.unlink()
save(inputs,out/'input_checks.json');save(sample,out/'metadata.json')
url='https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz';archive=download(url,'hisat.tar.gz');sha=digest(archive);run(['tar','-xzf',str(archive)]);archive.unlink()
save(dict(url=url,archive_sha256=sha,assembly='GRCh38',input='FASTA sequences; uncertain archived Phred values not used',parameters='NH=1; MAPQ>=20; anchor>=8; primary nonsupplementary alignments; query-name dedup within each junction; no molecular/PCR dedup'),out/'junction_reference.json')
index=next(pathlib.Path('.').glob('grch38*/genome.1.ht2')).as_posix().removesuffix('.1.ht2')
cmd=['hisat2','-f','-x',index,'-p',str(min(4,os.cpu_count() or 2)),'-U',','.join(reads),'--summary-file',str(out/'hisat2_summary.txt')]
targets=json.load(open('reference/junctions.json'));keys={(x['chrom'],x['start'],x['end']):x for x in targets};support=collections.defaultdict(set)
with open(out/'hisat2.stderr.log','w') as error:
 process=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=error)
 with pysam.AlignmentFile(process.stdout,'r') as sam:
  for read in sam:
   if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality<20 or not read.has_tag('NH') or read.get_tag('NH')!=1:continue
   chrom=read.reference_name.removeprefix('chr')
   if chrom!='9' or not read.cigartuples:continue
   pos=read.reference_start;cigar=read.cigartuples
   for i,(op,n) in enumerate(cigar):
    if op==3:
     key=(chrom,pos,pos+n);anchor=lambda x:x[1] if x[0] in (0,7,8) else 0
     if key in keys and i>0 and i+1<len(cigar) and min(anchor(cigar[i-1]),anchor(cigar[i+1]))>=8:support[key].add(read.query_name)
    if op in (0,2,3,7,8):pos+=n
 assert process.wait()==0,'Whole-genome alignment failed'
rows=[dict(**x,unique_read_names=len(support[(x['chrom'],x['start'],x['end'])]),count_unit='unique_archived_single_read_names',minimum_anchor=8,mapq_min=20,nh=1) for x in targets]
save(rows,out/'junction_read_support.json');save(dict(gsm=gsm,status='complete',archived_reads=sum(x['reads'] for x in inputs),note='BAM-derived deposited sequences; original raw-library completeness not established. Counts are per junction and cannot be summed into distinct molecules; RNA junctions do not phase a full-length protein isoform.'),out/'status.json')
print('COMPLETE_JUNCTIONS',acc,gsm,flush=True)
