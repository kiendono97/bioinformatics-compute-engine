"""Full-quality SRA extraction with identity, archive and whole-library checks."""
import pathlib,urllib.request,csv,subprocess,shutil,os
from common import download,digest,run

def prepare_sra(r,paired,out):
 acc=r['run_accession'];f=download('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id='+acc+'&rettype=runinfo&retmode=text',out/(acc+'_SRA_runinfo.csv'))
 rr=list(csv.DictReader(f.read_text().splitlines()));assert len(rr)==1
 meta=rr[0];assert meta['Experiment']==r['experiment_accession'] and meta['LibraryStrategy']=='RNA-Seq' and meta['TaxID']=='9606'
 assert int(meta['spots'])==int(r['read_count']) and int(meta['bases'])==int(r['base_count'])
 assert int(meta['spots_with_mates'])==(int(meta['spots']) if paired else 0),'Mixed or missing mate layout is not silently discarded'
 url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+acc+'/'+acc
 with urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=60) as h:expected=int(h.headers['Content-Length'])
 archive=pathlib.Path(acc+'.sra');download(url,archive,expected_bytes=expected);assert archive.stat().st_size==expected
 archive_sha=digest(archive);run(['vdb-validate',str(archive)])
 reads=pathlib.Path('reads')/acc;reads.mkdir(parents=True,exist_ok=True);tmp=pathlib.Path('sra_tmp')/acc
 threads=str(min(4,os.cpu_count() or 2));base=['fasterq-dump',str(archive),'--split-files','-e',threads,'-O',str(reads),'-t',str(tmp)]
 if not paired:
  # A normalized SRA record can contain two read slots with only one nonempty biological
  # read. fasterq --split-files then emits two files even though spots_with_mates=0.
  # Stream all biological reads as unassociated single reads; never infer mate pairing
  # from the number of output files. Whole-library reads/bases are checked by fastp.
  output=reads/(acc+'.fastq.gz')
  with open(output,'wb') as dest,open(out/(acc+'_fastq_dump.log'),'w') as err:
   p1=subprocess.Popen(['fastq-dump','--stdout','--split-spot','--skip-technical','--readids',str(archive)],stdout=subprocess.PIPE,stderr=err)
   p2=subprocess.Popen(['pigz','-p',threads,'-c'],stdin=p1.stdout,stdout=dest);p1.stdout.close()
   assert p2.wait()==0 and p1.wait()==0,'Complete single-read SRA extraction failed'
 else:
  probe=subprocess.run(base+['--size-check','only'])
  result=subprocess.run(base) if probe.returncode==0 else None
  if result is None or result.returncode!=0:
   shutil.rmtree(reads);reads.mkdir(parents=True);shutil.rmtree(tmp,ignore_errors=True)
   run(['fastq-dump','--gzip','--split-files','--skip-technical','-O',str(reads),str(archive)])
  else:
   for path in reads.glob('*.fastq'):run(['pigz','-p',threads,str(path)])
 paths=sorted(reads.glob('*.fastq.gz'));assert len(paths)==(2 if paired else 1),(acc,paths)
 if paired:assert paths[0].name.endswith('_1.fastq.gz') and paths[1].name.endswith('_2.fastq.gz')
 record=dict(run=acc,source='NCBI full-quality normalized SRA public AWS',url=url,archive_bytes=expected,archive_sha256=archive_sha,archive_integrity='vdb-validate passed',generated_fastq_sha256={str(p):digest(p) for p in paths},note='Generated FASTQ bytes are not asserted to match ENA formatting; complete reads/bases checked by fastp')
 archive.unlink();shutil.rmtree(tmp,ignore_errors=True)
 return [str(p) for p in paths],record
