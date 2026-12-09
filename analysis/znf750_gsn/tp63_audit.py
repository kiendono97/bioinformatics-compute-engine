#!/usr/bin/env python3
"""Independent TP63 check from differentiated primary keratinocytes (GSE33571).
Assembly is checked using GEO sample metadata; do not claim overlap if unknown.
"""
import csv,gzip,json,pathlib,re,subprocess
P=pathlib.Path("results/znf750_gsn");P.mkdir(parents=True,exist_ok=True)
def grab(url,name):
 p=P/name
 z=subprocess.run(["curl","-fLsS","--retry","2","--connect-timeout","15","--max-time","90",url,"-o",str(p)],capture_output=True,text=True)
 if z.returncode:raise RuntimeError(z.stderr[-300:])
 return p.read_bytes()
def main():
 b="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM830nnn/GSM830122/"
 meta=grab("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33571/soft/GSE33571_family.soft.gz","gse33571_family.soft.gz")
 s=gzip.decompress(meta).decode("utf-8-sig",errors="replace")
 lines=[l for l in s.splitlines() if re.search(r"(reference|assembly|hg19|hg18|GRCh37|GRCh36|genome|bowtie|alignment|mapped|process)",l,re.I)]
 (P/"tp63_metadata_relevant.txt").write_text("\n".join(lines)+"\n")
 assembly="hg19" if re.search(r"hg19|GRCh37",s,re.I) and not re.search(r"hg18|GRCh36",s,re.I) else "unresolved_or_mixed"
 raw=grab(b+"suppl/GSM830122_d3_p63_peaks.bed.gz","gsm830122_d3_p63_peaks.bed.gz")
 rows=[]
 for line in gzip.decompress(raw).decode().splitlines():
  f=line.split()
  if len(f)<3 or f[0]!="chr9":continue
  try:a,c=int(f[1]),int(f[2])
  except ValueError:continue
  if a<124195120 and c>123863760:rows.append({"tf":"TP63","start0":a,"end0":c})
 znf={}
 with (P/"gsn_peak_tss.csv").open() as f:
  for d in csv.DictReader(f):
   if d["tf"] not in ("ZNF750","KLF4"):continue
   znf.setdefault(d["tf"],set()).add((int(d["start0"]),int(d["end0"])))
 events=[]
 tss0=[123963760,124030439,124032202,124048382,124048826,124061713,124061937,124062108]
 for r in rows:
  pair={}
  for t,peaks in znf.items():
   pair[t]=sum(max(0,a-r["end0"],r["start0"]-b)<=250 for a,b in peaks)
  events.append({**r,"nearest_tss_distance_abs_bp":min(abs((r["start0"]+r["end0"])//2-t) for t in tss0),
   "znf750_peak_proximity_250bp":pair["ZNF750"],"klf4_peak_proximity_250bp":pair["KLF4"]})
 with (P/"tp63_gsn_locus.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=["tf","start0","end0","nearest_tss_distance_abs_bp","znf750_peak_proximity_250bp","klf4_peak_proximity_250bp"])
  w.writeheader();w.writerows(events)
 report={"source":"GSM830122 p63 differentiated keratinocytes, GSE33571",
         "assembly_from_soft":assembly,"n_tp63_chr9_locus_peaks":len(rows),
         "n_tp63_within_20kb_any_tss":sum(e["nearest_tss_distance_abs_bp"]<=20000 for e in events),
         "n_tp63_with_znf750_near250bp":sum(e["znf750_peak_proximity_250bp"]>0 for e in events),
         "n_tp63_with_klf4_near250bp":sum(e["klf4_peak_proximity_250bp"]>0 for e in events),
         "events":events,
         "caution":"If assembly unresolved, comparisons of chromosomal coordinates across datasets are NOT validated."}
 (P/"tp63_summary.json").write_text(json.dumps(report,indent=2))
 print("=== TP63 exploratory screen ===",json.dumps(report,indent=2),flush=True)
if __name__=="__main__":
 try:main()
 except Exception as e:
  (P/"tp63_failure.json").write_text(json.dumps({"error":str(e)},indent=2))
  print("TP63 screen unavailable:",repr(e),flush=True)
