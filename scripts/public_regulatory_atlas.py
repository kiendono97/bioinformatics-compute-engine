"""Bounded, genome-wide processed regulatory atlas. No candidate-gene inputs.
Coordinates are BED 0-based, half-open. Preserve author files and sample metadata.
BigWig summaries are descriptive, not differential binding tests.
"""
import csv, gzip, hashlib, io, json, pathlib, re, subprocess, sys, tarfile
from urllib.parse import urlparse
ROOT=pathlib.Path("results")
ROOT.mkdir(exist_ok=True)
TMP=pathlib.Path("work")
TMP.mkdir(exist_ok=True)
BASE="https://ftp.ncbi.nlm.nih.gov/geo/"
status=[]
def geo(a,folder,name):
    return BASE+("series/" if a.startswith("GSE") else "samples/")+a[:-3]+"nnn/"+a+"/"+folder+"/"+name
def get(url,limit=100_000_000):
    u=urlparse(url)
    if u.scheme!="https" or u.hostname not in {"ftp.ncbi.nlm.nih.gov","hgdownload.soe.ucsc.edu","www.encodeproject.org","encodeproject.org"}:
        raise ValueError("unapproved source")
    p=TMP/pathlib.PurePosixPath(u.path).name
    if not p.exists():
        subprocess.run(["curl","-fLsS","--retry","1","--connect-timeout","15","--max-time","240","--max-filesize",str(limit),url,"-o",str(p)],check=True)
    if p.stat().st_size==0 or p.stat().st_size>limit: raise ValueError("size limit")
    with p.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    status.append({"source":url,"bytes":p.stat().st_size,"sha256":digest,"status":"downloaded"})
    return p
def copy(p):
    import shutil
    shutil.copy2(p,ROOT/p.name)
def task(name,f):
    try:
        d=f()
        status.append({"task":name,"status":"completed","details":d})
    except Exception as e:
        status.append({"task":name,"status":"failed","error":str(e)})
def series_file(a,name,limit=100_000_000):
    return get(geo(a,"suppl",name),limit)
def soft(a):
    p=get(geo(a,"soft",a+"_family.soft.gz"),50_000_000)
    data={}
    current=None
    with gzip.open(p,"rt",errors="strict") as f:
        for line in f:
            if line.startswith("^SAMPLE = "):
                current=line.strip().split(" = ",1)[1];data[current]={}
            elif line.startswith("^"):
                current=None
            elif current and line.startswith("!Sample_") and " = " in line:
                k,v=line.rstrip("\n").split(" = ",1);data[current].setdefault(k,[]).append(v)
    if not data: raise ValueError("no sample metadata")
    (ROOT/(a+"_metadata.json")).write_text(json.dumps(data,indent=2))
    return data
def supplementary(meta,pattern):
    files=[v for k,vs in meta.items() if k.startswith("!Sample_supplementary_file") for v in vs if re.search(pattern,v,re.I)]
    if len(files)!=1: raise ValueError("expected one supplementary file: "+repr(files))
    return files[0].replace("ftp://","https://",1)
def validate_bed(p):
    count=0
    with gzip.open(p,"rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("#","track","browser")):continue
            c=line.split()
            if len(c)<3 or not c[0].startswith("chr") or int(c[1])<0 or int(c[2])<=int(c[1]): raise ValueError("invalid BED")
            count+=1
    if not count: raise ValueError("empty BED")
    return count
def cage():
    m=soft("GSE64297"); out=[]
    for a,meta in m.items():
        if "promoters" not in " ".join(meta.get("!Sample_title",[])).lower():continue
        p=get(supplementary(meta,r"\.bed\.gz$")); n=validate_bed(p);copy(p)
        out.append({"sample":a,"title":meta.get("!Sample_title"),"rows":n})
    if not out: raise ValueError("no validated CAGE promoter sample")
    for record in out:
        record["interpretation"] = "single reference promoter map; no differentiation or disease contrast" if len(out)==1 else "reference promoter maps; validate biological comparability before inference"
    return out
def rna():
    soft("GSE84661")
    p=series_file("GSE84661","GSE84661_GV19_TSS_RNAseq_RSEM_counts.bed.gz");copy(p)
    with gzip.open(p,"rt") as f: preview=[next(f).strip() for _ in range(3)]
    return {"format_preview":preview,"interpretation":"author RSEM counts; transcript ID and sample columns must be validated before inference"}
def contacts():
    soft("GSE84660");soft("GSE95098")
    out=[]
    for name in ("GSE84660_CHiC_contacts_b2b.bed.gz","GSE84660_CHiC_contacts_b2g.bed.gz"):
        p=series_file("GSE84660",name);copy(p)
        with gzip.open(p,"rt") as f:
            preview=[next(f).strip() for _ in range(3)]
        out.append({"file":name,"format_preview":preview})
    return out
def atac():
    m=soft("GSE67382");out=[]
    for a in ("GSM1645706","GSM1645707","GSM1645708","GSM1645709"):
        meta=m[a]
        p=get(supplementary(meta,r"\.narrowPeak\.gz$"));n=validate_bed(p);copy(p)
        out.append({"sample":a,"title":meta.get("!Sample_title"),"description":meta.get("!Sample_description"),"rows":n})
    return out
def intervals():
    p=get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz",30_000_000)
    reg=set()
    with gzip.open(p,"rt") as f:
        for line in f:
            x=line.rstrip().split("\t")
            if len(x)<13 or x[3] not in ("+","-"):raise ValueError("refGene schema")
            t=int(x[4]) if x[3]=="+" else int(x[5])-1
            reg.add(("TSS",x[2],max(0,t-1000),t+1001))
    p=series_file("GSE57702","GSE57702_RAW.tar",10_000_000)
    with tarfile.open(p) as tar:
        found=set()
        for member in tar:
            a=pathlib.PurePosixPath(member.name).name
            if not member.isfile() or not a.endswith(".gz"):continue
            sample=a.split("_")[0]
            if sample not in ("GSM1387027","GSM1387028","GSM1387029","GSM1387030"):continue
            raw=gzip.decompress(tar.extractfile(member).read()).decode()
            found.add(sample)
            for line in raw.splitlines():
                if not line.strip() or line.startswith(("#","track","browser")):continue
                c,s,e=line.split()[:3];s,e=int(s),int(e)
                if s<0 or e<=s:raise ValueError("invalid peak")
                reg.add((sample,c,s,e))
        if len(found)!=4:raise ValueError("missing TF peaks")
    return sorted(reg,key=lambda r:(r[1],r[2],r[3],r[0]))
def motif():
    import py2bit
    regs=[r for r in intervals() if r[0] in ("GSM1387027","GSM1387028")]
    p=get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit",1_000_000_000)
    tb=py2bit.open(str(p));n=0;missing=0
    # CCNNAGGC and reverse complement; overlapping matches, zero-based coordinates
    pat=re.compile(r"(?=(CC[ACGT]{2}AGGC|GCCT[ACGT]{2}GG))",re.I)
    with gzip.open(ROOT/"motif_hits.tsv.gz","wt") as f, gzip.open(ROOT/"motif_peak_summary.tsv.gz","wt") as g:
        w=csv.writer(f,delimiter="\t");v=csv.writer(g,delimiter="\t")
        w.writerow(["peak_set","chrom","peak_start","peak_end","motif_start","motif_end","sequence"])
        v.writerow(["peak_set","chrom","peak_start","peak_end","motif_count","status"])
        chroms=tb.chroms()
        for tag,c,s,e in regs:
            if c not in chroms or e>chroms[c]:
                v.writerow([tag,c,s,e,"NA","missing_reference"]);missing+=1;continue
            seq=tb.sequence(c,s,e)
            hits=list(pat.finditer(seq))
            v.writerow([tag,c,s,e,len(hits),"tested"])
            for m in hits:
                w.writerow([tag,c,s,e,s+m.start(),s+m.start()+8,m.group(1)]);n+=1
    tb.close()
    return {"peaks":len(regs),"hits":n,"missing_reference":missing,"method":"exact degenerate consensus on both strands; no enrichment test"}
def histone(sample):
    import pyBigWig
    meta=soft("GSE84657")[sample]
    title=" ".join(meta.get("!Sample_title",[]))
    if "H3K27ac" not in title or "Primary Epidermal Keratinocyte" not in title:raise ValueError("unexpected sample")
    build=" ".join(meta.get("!Sample_genome_build",[])).lower()
    if build and "hg19" not in build:raise ValueError("genome mismatch")
    p=get(supplementary(meta,r"\.(bw|bigwig)$"),650_000_000)
    regs=intervals()
    bw=pyBigWig.open(str(p));chroms=bw.chroms();n=0;missing=0
    # chr1/chr9 lengths are sanity checks, not substitutes for metadata.
    if chroms.get("chr1")!=249250621 or chroms.get("chr9")!=141213431:raise ValueError("hg19 length mismatch")
    with gzip.open(ROOT/(sample+"_region_signal.tsv.gz"),"wt") as f:
        w=csv.writer(f,delimiter="\t")
        w.writerow(["region_type","chrom","start0","end0","mean_covered","coverage_fraction","mean_zero_filled","status"])
        for tag,c,s,e in regs:
            if c not in chroms or e>chroms[c]:
                w.writerow([tag,c,s,e,"NA","NA","NA","missing_reference"]);missing+=1;continue
            mean=bw.stats(c,s,e,type="mean",exact=True)[0]
            cov=bw.stats(c,s,e,type="coverage",exact=True)[0]
            if mean is None or cov is None:
                w.writerow([tag,c,s,e,"NA",0,"NA","no_coverage"]);missing+=1;continue
            w.writerow([tag,c,s,e,mean,cov,mean*cov,"tested"]);n+=1
    hdr=bw.header();bw.close()
    return {"sample":sample,"title":title,"regions":len(regs),"tested":n,"missing":missing,"bigwig_header":hdr,"caution":"author signal, not replicate-aware count-based DE; uncovered values remain NA"}
def finish():
    (ROOT/"status.json").write_text(json.dumps(status,indent=2))
    print(json.dumps(status,indent=2))
    with (ROOT/"SHA256SUMS").open("w") as f:
        for p in sorted(ROOT.iterdir()):
            if p.is_file() and p.name!="SHA256SUMS":
                with p.open("rb") as q:d=hashlib.file_digest(q,"sha256").hexdigest()
                f.write(d+"  "+p.name+"\n")
    if any(x["status"]=="failed" for x in status):sys.exit(1)
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="reference":
        for name,fn in [("CAGE",cage),("RNA",rna),("contacts",contacts),("ATAC",atac)]:task(name,fn)
    elif mode=="motif":task("motif",motif)
    elif mode=="histone":task(sys.argv[2],lambda:histone(sys.argv[2]))
    else:raise ValueError("unknown task")
    finish()
