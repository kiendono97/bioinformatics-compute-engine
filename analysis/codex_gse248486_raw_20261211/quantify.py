"""All source read pairs, explicit checksums and independent genome-wide split-read counts."""
import sys,os,pathlib,json,subprocess,shutil,collections,gzip,csv,urllib.request
import pysam
from common import *
stage=sys.argv[2]if len(sys.argv)>2 else'all'
assert stage in['all','prepare','quantify','align']
sid=sys.argv[1];s=next(x for x in samples()if x['sample_alias']==sid);acc=s['run_accession'];out=pathlib.Path('samples')/sid;out.mkdir(parents=True,exist_ok=True)
if stage in['quantify','align']:
    cache=json.load(open(out/'raw_preparation.json'));paths=cache['paths'];transfers=cache['transfers'];raw=cache['raw']
else:
    assert s['library_layout']=='PAIRED';paths=[];transfers=[]
    try:
        if os.environ.get('RAW_SOURCE')=='sra':raise RuntimeError('Full-quality SRA selected; ENA transport failed in prior attempt')
        for i,(u,size,md5)in enumerate(zip(s['fastq_ftp'].split(';'),s['fastq_bytes'].split(';'),s['fastq_md5'].split(';'))):
            p=pathlib.Path(f'{acc}_{i+1}.fastq.gz');url='https://'+u.removeprefix('ftp://')
            download(url,p,size,md5,max_seconds=1600);paths.append(str(p));transfers.append(dict(url=url,md5=md5,bytes=int(size),sha256=digest(p)))
        assert len(paths)==2
    except Exception as exc:
        print('SRA_SOURCE',str(exc),flush=True)
        for p in pathlib.Path('.').glob(acc+'*.fastq.gz'):p.unlink()
        paths=[];transfers=[];url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}'
        with urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=60)as h:expected=int(h.headers['Content-Length'])
        archive=download(url,acc+'.sra',size=expected,max_seconds=2100);sha=digest(archive);run(['vdb-validate',str(archive)])
        reads=pathlib.Path('raw')/acc;reads.mkdir(parents=True,exist_ok=True)
        with open(out/'fastq_dump.log','w')as log:run(['fastq-dump','--gzip','--split-files','--skip-technical','-O',str(reads),str(archive)],stdout=log,stderr=subprocess.STDOUT)
        paths=[str(reads/(acc+f'_{i}.fastq.gz'))for i in [1,2]];assert all(pathlib.Path(x).is_file()for x in paths)
        assert len(list(reads.glob('*.fastq.gz')))==2
        transfers=[dict(source='full-quality normalized SRA, not SRA Lite',url=url,archive_bytes=expected,archive_sha256=sha,vdb_validate='passed',generated_fastq_sha256={p:digest(p)for p in paths})];archive.unlink()
    run(['fastp','-i',paths[0],'-I',paths[1],'--disable_adapter_trimming','--disable_quality_filtering','--disable_length_filtering','--thread','4','--json',str(out/'fastp.json'),'--html',str(out/'fastp.html')])
    q=json.load(open(out/'fastp.json'));raw=q['summary']['before_filtering'];assert raw['total_reads']==2*int(s['read_count']),(raw,s)
    assert raw['total_bases']==int(s['base_count']),(raw,s)
    save(dict(paths=paths,transfers=transfers,raw=raw),out/'raw_preparation.json')
    save(transfers,out/'transfers.json')
if stage=='prepare':
    print('RAW_PREPARATION_COMPLETE',sid,raw['total_reads'],'reads',flush=True);sys.exit(0)
if stage!='align':
    run(['salmon','quant','-i','reference/index','-l','A','-1',paths[0],'-2',paths[1],'-p','4','--validateMappings','--seqBias','--gcBias','--numBootstraps','50','-o',str(out/'quant')])
    salmon=json.load(open(out/'quant/aux_info/meta_info.json'));assert salmon['num_processed']==int(s['read_count'])
else:
    salmon=json.load(open(out/'quant/aux_info/meta_info.json'))
if stage=='quantify':
    save(dict(sample=sid,raw_pairs=int(s['read_count']),mapping=salmon['percent_mapped'],complete=True),out/'quantification_complete.json')
    print('QUANTIFICATION_COMPLETE',sid,salmon['percent_mapped'],flush=True);sys.exit(0)
archive=download('https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz','hisat.tar.gz',max_seconds=2100)
hisat_sha=digest(archive);run(['tar','-xzf',str(archive)]);archive.unlink();index=next(pathlib.Path('.').glob('grch38*/genome.1.ht2')).as_posix().removesuffix('.1.ht2')
names=subprocess.check_output(['hisat2-inspect','-n',index],text=True).splitlines();assert '9'in names or'chr9'in names
ss=pathlib.Path('known_splicesites_index_names.tsv');applied_sites=0;valid_names=set(names)
with open('reference/known_splicesites.tsv')as f,open(ss,'w')as w:
    for line in f:
        a=line.rstrip().split('\t');c=a[0]
        choices=[c,'chr'+c,'MT'if c=='M'else c,'chrM'if c in['M','MT']else c]
        c=next((x for x in choices if x in valid_names),None)
        if c is None:continue
        a[0]=c;w.write('\t'.join(a)+'\n');applied_sites+=1
assert applied_sites>100000
cmd=['hisat2','-x',index,'-p','4','--reorder','--known-splicesite-infile',str(ss),'-1',paths[0],'-2',paths[1],'--summary-file',str(out/'hisat2_summary.txt')]
targets=json.load(open('reference/junction_targets.json'));keys={(x['chrom'],x['start0'],x['end0'],x['strand']):x for x in targets}
annotation=json.load(open('reference/GSN_transcript_annotation.json'));firsts={t:annotation[t]['first_exon']for t in CANONICAL}
counts=collections.Counter();gsn_names=collections.defaultdict(list);first_counts=collections.Counter();current=None;pending=set();first_pending=set();unique=False;unique_fragments=0;read_pairs_seen=0
def flush():
    global unique_fragments,read_pairs_seen
    if current is None:return
    read_pairs_seen+=1
    if unique:unique_fragments+=1
    for k in pending:
        counts[k]+=1
        if k in keys:gsn_names[k].append(current)
    for t in first_pending:first_counts[t]+=1
with open(out/'hisat2.stderr.log','w')as error:
    proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=error)
    with pysam.AlignmentFile(proc.stdout,'r')as sam:
        for read in sam:
            if read.query_name!=current:
                flush();current=read.query_name;pending=set();first_pending=set();unique=False
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality<20 or not read.has_tag('NH')or read.get_tag('NH')!=1:continue
            unique=True;chrom=read.reference_name.removeprefix('chr');strand=read.get_tag('XS')if read.has_tag('XS')else'.'
            if chrom=='9':
                blocks=read.get_blocks()
                for t,e in firsts.items():
                    if any(min(b,e[2])-max(a,e[1])>=8 for a,b in blocks):first_pending.add(t)
            pos=read.reference_start;cig=read.cigartuples or[]
            for i,(op,n)in enumerate(cig):
                if op==3 and i>0 and i+1<len(cig):
                    anchor=lambda c:c[1]if c[0]in(0,7,8)else 0
                    if min(anchor(cig[i-1]),anchor(cig[i+1]))>=8:pending.add((chrom,pos,pos+n,strand))
                if op in(0,2,3,7,8):pos+=n
    flush();assert proc.wait()==0,'HISAT2 failed'
assert read_pairs_seen==int(s['read_count']),(read_pairs_seen,s['read_count'])
with gzip.open(out/'genome_junction_counts.tsv.gz','wt')as f:
    f.write('junction_id\tchrom\tstart0\tend0\tstrand\tunique_pair_names\n')
    for (c,a,b,st),n in sorted(counts.items()):f.write(f'{c}:{a}-{b}:{st}\t{c}\t{a}\t{b}\t{st}\t{n}\n')
support=[dict(**x,unique_pair_names=counts.get((x['chrom'],x['start0'],x['end0'],x['strand']),0),minimum_anchor=8,NH=1,MAPQ_min=20)for x in targets]
save(support,out/'GSN_junction_support.json')
with gzip.open(out/'GSN_supporting_query_names.tsv.gz','wt')as f:
    f.write('junction_id\tquery_name\n')
    for k,ns in gsn_names.items():
        for name in ns:f.write(keys[k]['junction_id']+'\t'+name+'\n')
save({CANONICAL[t]:dict(count=first_counts[t],transcript=t,exon=firsts[t],note='First-exon coverage may be shared by unclassified transcript models; not a canonical-protein-specific molecule count.')for t in CANONICAL},out/'first_exon_coverage.json')
qc=dict(sample=s,raw=raw,salmon=salmon,whole_genome_unique_pair_names=unique_fragments,whole_genome_input_pair_names=read_pairs_seen,paired_name_grouping='HISAT2 --reorder; per-query union across mates; one count per junction per query name',reference=dict(assembly='GRCh38',HISAT2_index_archive_sha256=hisat_sha,known_splicesites='GENCODE v47',Salmon='whole GENCODE v47 transcriptome, no genome decoys'),junction_count_unit='unique primary NH=1 MAPQ>=20 paired query names, anchor>=8; not PCR/UMI molecule deduplication',no_raw_read_subsampling=True)
save(qc,out/'qc.json');save(transfers,out/'transfers.json')
for tool in ['salmon','hisat2','fastp']:
    with open(out/(tool+'_version.txt'),'w')as f:subprocess.run([tool,'--version'],stdout=f,stderr=subprocess.STDOUT)
print('SAMPLE_COMPLETE',sid,'raw_pairs',read_pairs_seen,'Salmon_mapping',salmon['percent_mapped'],'unique_genome_pairs',unique_fragments,flush=True)
