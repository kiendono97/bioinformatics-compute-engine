#!/usr/bin/env python3
"""Public-data ZNF750–KLF4–GSN locus audit. No synthetic scientific results."""
import csv, gzip, hashlib, io, json, math, pathlib, re, statistics, subprocess, tarfile
from collections import defaultdict

ROOT=pathlib.Path("results/znf750_gsn"); ROOT.mkdir(parents=True,exist_ok=True)
URLS={
 "chip":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE57nnn/GSE57702/suppl/GSE57702_RAW.tar",
 "refgene":"https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz",
 "matrix":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE32nnn/GSE32685/matrix/GSE32685_series_matrix.txt.gz",
 "annotation":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
}
TFS={"GSM1387027":"ZNF750","GSM1387028":"KLF4","GSM1387029":"RCOR1","GSM1387030":"KDM1A"}
status={}
def download(key,required=True):
    dest=ROOT/(key+".download")
    command=["curl","-fL","-sS","--retry","3","--connect-timeout","15","--max-time","150","--max-filesize","30000000",URLS[key],"-o",str(dest)]
    r=subprocess.run(command,text=True,capture_output=True)
    if r.returncode!=0 or not dest.exists() or dest.stat().st_size==0:
        status[key]={"status":"failed","reason":r.stderr[-350:]}
        if required: raise RuntimeError(key+": "+r.stderr[-350:])
        return None
    raw=dest.read_bytes(); dest.unlink()
    status[key]={"status":"ok","bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"url":URLS[key]}
    return raw

def writer(name,rows):
    if not rows:return
    with (ROOT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def parse_chips(raw):
    peaks={}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:*") as t:
        for m in t:
            if not m.isfile():continue
            sid=next((s for s in TFS if s in m.name),None)
            if not sid:continue
            b=t.extractfile(m).read()
            if b[:2]==b"\x1f\x8b":b=gzip.decompress(b)
            records=[]
            for line in b.decode("utf-8-sig").splitlines():
                s=line.split()
                if len(s)<3 or not s[0].startswith("chr"):continue
                try: a,z=int(s[1]),int(s[2])
                except ValueError:continue
                if z<=a:raise RuntimeError("Invalid peak BED coordinate "+line[:100])
                records.append((s[0],a,z))
            if not records:raise RuntimeError("Empty BED "+m.name)
            peaks[TFS[sid]]=records
            status[TFS[sid]]={"accession":sid,"n_genome_peaks":len(records),"file":m.name}
    if set(peaks)!=set(TFS.values()):raise RuntimeError("Missing required samples "+str(set(TFS.values())-set(peaks)))
    return peaks

def parse_tss(raw):
    tss=[]
    for line in gzip.decompress(raw).decode("utf-8").splitlines():
        x=line.split("\t")
        if len(x)<13 or x[12]!="GSN":continue
        strand=x[3]; start=int(x[4]);end=int(x[5])
        tss.append({"transcript":x[1],"chrom":x[2],"strand":strand,"start0":start,"end0":end,
                    "tss0":start if strand=="+" else end-1})
    if not tss:raise RuntimeError("GSN not found in hg19 refGene")
    chroms=set(x["chrom"] for x in tss)
    if chroms!={"chr9"}:raise RuntimeError("Unexpected GSN chromosomes "+str(chroms))
    return tss

def distance(site,transcript):
    center=(site[1]+site[2]-1)/2
    return round((center-transcript["tss0"])*(1 if transcript["strand"]=="+" else -1))
def main_chip():
    chips=parse_chips(download("chip"))
    trans=parse_tss(download("refgene"))
    writer("gsn_hg19_refgene_transcripts.csv",trans)
    lo=min(x["start0"] for x in trans)-100000
    hi=max(x["end0"] for x in trans)+100000
    around={tf:[p for p in peaks if p[0]=="chr9" and p[1]<hi and p[2]>lo] for tf,peaks in chips.items()}
    rows=[]; details=[]
    for tf,sites in around.items():
        for peak in sites:
            for tr in trans:
                d=distance(peak,tr)
                if abs(d)>100000:continue
                details.append({"tf":tf,"chrom":peak[0],"start0":peak[1],"end0":peak[2],"transcript":tr["transcript"],
                                "tss0":tr["tss0"],"distance_directional_bp":d,
                                "promoter_minus2000_plus500":-2000<=d<=500,
                                "within5kb":abs(d)<=5000,"within20kb":abs(d)<=20000})
        rows.append({"tf":tf,"total_peaks":len(chips[tf]),"locus_plusminus100kb":len(sites),
                     "proximal_any_tss":sum(any(-2000<=distance(p,t)<=500 for t in trans) for p in sites),
                     "within5kb_any_tss":sum(any(abs(distance(p,t))<=5000 for t in trans) for p in sites),
                     "within20kb_any_tss":sum(any(abs(distance(p,t))<=20000 for t in trans) for p in sites)})
    writer("gsn_peak_tss.csv",details)
    writer("tf_peak_summary.csv",rows)
    pairs=[]
    for name in ("KLF4","RCOR1","KDM1A"):
        for a in around["ZNF750"]:
            for b in around[name]:
                gap=max(0,a[1]-b[2],b[1]-a[2])
                if gap>250:continue
                nearest=min(trans,key=lambda t:abs(distance(a,t)))
                pairs.append({"partner":name,"znf_start0":a[1],"znf_end0":a[2],"partner_start0":b[1],
                              "partner_end0":b[2],"interval_gap_bp":gap,"nearest_tss0":nearest["tss0"],
                              "znf_distance_tss_bp":distance(a,nearest),"near_tss_20kb":abs(distance(a,nearest))<=20000})
    writer("znf750_partner_pairs.csv",pairs)
    # Print unique locus-level observations so GitHub job logs remain independently auditable.
    near=[]; seen=set()
    for d in details:
        if not d["within20kb"]:continue
        key=(d["tf"],d["start0"],d["end0"],d["tss0"])
        if key in seen:continue
        seen.add(key)
        near.append({k:d[k] for k in ("tf","start0","end0","tss0","distance_directional_bp","transcript","promoter_minus2000_plus500")})
    print("=== UNIQUE PEAK–TSS PAIRS within20kb ===",json.dumps(sorted(near,key=lambda x:(x["tf"],x["start0"],x["tss0"])),indent=2),flush=True)
    print("=== CLOSE ZNF750 PARTNER PAIRS near TSS20kb ===",json.dumps([p for p in pairs if p["near_tss_20kb"]],indent=2),flush=True)
    output={"study":"GSE57702","build":"hg19","gene":"GSN","n_refgene_transcripts":len(trans),
            "transcript_tss":[x["tss0"] for x in trans],
            "peak_summary":rows,
            "partner_pairs_250bp":{"partner":{p:sum(x["partner"]==p for x in pairs) for p in ("KLF4","RCOR1","KDM1A")},
                                   "near_TSS20kb":{p:sum(x["partner"]==p and x["near_tss_20kb"] for x in pairs) for p in ("KLF4","RCOR1","KDM1A")}},
            "interpretation":"Summit proximity is not simultaneous occupancy. ChIP peaks are gene-level, not cGSN isoform-specific."}
    (ROOT/"chip_summary.json").write_text(json.dumps(output,indent=2))
    print("=== REAL ChIP-seq: GSE57702 ===",flush=True)
    print(json.dumps(output,indent=2),flush=True)
    return output

def parse_gpl(raw):
    ids=[]
    text=gzip.decompress(raw).decode("utf-8-sig",errors="replace")
    reader=csv.reader(io.StringIO(text),delimiter="\t")
    header=None
    for row in reader:
        if not row or row[0].startswith(("#","!","^")):continue
        if header is None:
            maybe=[x.strip().lower().replace("_"," ") for x in row]
            if "id" in maybe and any("gene symbol" in h for h in maybe):
                header=maybe
            continue
        if len(row)!=len(header):continue
        data=dict(zip(header,row))
        symbol=next((data[k] for k in data if "gene symbol" in k),"")
        if re.search(r"(^|[^A-Za-z0-9])GSN($|[^A-Za-z0-9])",symbol):
            ids.append(data["id"])
    return sorted(set(ids))

def parse_matrix(raw):
    lines=gzip.decompress(raw).decode("utf-8-sig",errors="replace").splitlines()
    titles=None; accessions=None; probes={}
    table=False; samples=[]
    for line in lines:
        if line.startswith("!Sample_title"):
            titles=next(csv.reader([line],delimiter="\t"))[1:]
        elif line.startswith("!Sample_geo_accession"):
            accessions=next(csv.reader([line],delimiter="\t"))[1:]
        elif line.startswith("!series_matrix_table_begin"):
            table=True
        elif line.startswith("!series_matrix_table_end"):
            break
        elif table:
            row=next(csv.reader([line],delimiter="\t"))
            if row and row[0]=="ID_REF":samples=row[1:];continue
            if not row or len(row)<2:continue
            try:probes[row[0]]=[float(v) for v in row[1:]]
            except ValueError:continue
    if not samples or not titles or len(samples)!=len(titles):raise RuntimeError("Invalid GSE32685 series matrix metadata")
    return samples,titles,accessions,probes

def group_title(s):
    s=s.lower()
    if "znf750i" in s or ("znf750" in s and ("si" in s or "kd" in s)):return "ZNF750_KD"
    if "klf4i" in s or ("klf4" in s and ("si" in s or "kd" in s)):return "KLF4_KD"
    return "CONTROL"

def expression():
    a=download("matrix",False);b=download("annotation",False)
    if a is None or b is None:return {"status":"unavailable_download"}
    ids=parse_gpl(b)
    samples,titles,accessions,probes=parse_matrix(a)
    rows=[]; perprobe=[]
    for pid in ids:
        if pid not in probes:continue
        vals=probes[pid]
        for i,v in enumerate(vals):
            perprobe.append({"probe":pid,"sample":samples[i],"accession":accessions[i] if accessions else "",
                             "title":titles[i],"group":group_title(titles[i]),"expression":v})
        groups=defaultdict(list)
        for i,v in enumerate(vals):groups[group_title(titles[i])].append(v)
        ctr=groups.get("CONTROL",[])
        for name in ("ZNF750_KD","KLF4_KD"):
            tx=groups.get(name,[])
            if ctr and tx:
                rows.append({"probe":pid,"contrast":name+"_vs_CONTROL","control_n":len(ctr),"treatment_n":len(tx),
                             "mean_control":statistics.mean(ctr),"mean_treatment":statistics.mean(tx),
                             "difference_on_matrix_scale":statistics.mean(tx)-statistics.mean(ctr),
                             "interpretation":"log2FC only if GEO series matrix is log2-normalized"})
    writer("gsn_expression_samples.csv",perprobe)
    writer("gsn_expression_contrasts.csv",rows)
    report={"study":"GSE32685","platform":"GPL570","GSN_probe_ids_annotation":ids,
            "n_probes_present":len(set(x["probe"] for x in perprobe)),"samples":[{"accession":accessions[i] if accessions else "", "title":t, "group":group_title(t)} for i,t in enumerate(titles)],
            "contrasts":rows,
            "limitations":"Microarray is gene/probe-level, not cGSN vs pGSN isoform resolving; n=2 per condition expected; do not infer causality or statistical significance."}
    (ROOT/"expression_summary.json").write_text(json.dumps(report,indent=2))
    print("=== REAL GSE32685 GSN expression ===",flush=True)
    print(json.dumps(report,indent=2),flush=True)
    return report

if __name__=="__main__":
    try:
        peak=main_chip()
        try: exp=expression()
        except Exception as e: exp={"status":"error","reason":str(e)};print("expression_error",repr(e),flush=True)
        (ROOT/"provenance.json").write_text(json.dumps({"source_status":status,"expression_status":exp.get("status","computed"),"assembly":"hg19"},indent=2))
        print("=== FINAL STATUS ===",json.dumps({"chip":"computed","expression":exp.get("status","computed")}),flush=True)
    except Exception as e:
        (ROOT/"failure.json").write_text(json.dumps({"error":repr(e),"status":status},indent=2))
        raise
