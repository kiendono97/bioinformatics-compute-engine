import urllib.request as u,gzip,csv,json,re,pathlib,concurrent.futures
P=pathlib.Path("results/gsn_isoform");P.mkdir(parents=True,exist_ok=True)
def get(url):
 with u.urlopen(url,timeout=45) as r:return r.read()
def run(name,fn):
 try:
  a=fn(); (P/(name+".json")).write_text(json.dumps(a,indent=2));print(name,json.dumps(a)[:24000],flush=True)
 except Exception as e:print(name,"FAILED",repr(e),flush=True);(P/(name+".error")).write_text(repr(e))
def ref():
 a=gzip.decompress(get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz")).decode()
 rows=[]
 for l in a.splitlines():
  x=l.split("\t")
  if len(x)>12 and x[12]=="GSN" and x[2]=="chr9":
   rows.append(dict(transcript=x[1],strand=x[3],tss=int(x[4]),first_exon_end=int(x[10].split(",")[0]),cds_start=int(x[6])))
 return rows
def matrix(acc,file):
 url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/suppl/{file}"
 a=gzip.decompress(get(url)).decode(errors="replace").splitlines()
 return {"header":a[:3],"GSN_rows":[l for l in a if re.search(r'(^|[\t, "])(GSN|ENSG00000148180|2934)([.\t, "]|$)',l)][:50]}
def meta(acc):
 url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
 a=gzip.decompress(get(url)).decode(errors="replace")
 return [l for l in a.splitlines() if l.startswith(("!Series_title","!Series_supplementary_file","!Sample_title","!Sample_geo_accession","!Sample_supplementary_file")) or (l.startswith("!Sample_data_processing") and re.search("hg19|hg38|GRCh",l))][:500]
def atac():
 url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1645nnn/GSM1645709/suppl/GSM1645709_BB2_default_peaks.narrowPeak.gz"
 a=gzip.decompress(get(url)).decode()
 return [l for l in a.splitlines() if l.startswith("chr9\t") and int(l.split("\t")[1])<124065000 and int(l.split("\t")[2])>123960000]
tasks={"refgene":ref,"ATAC_GSM1645709":atac,"Liu_ZNF750_KD":lambda:matrix("GSE248486","GSE248486_Ye-ZNF750i-Normalized_counts.txt.gz"),"differentiation_RNA":lambda:matrix("GSE78725","GSE78725_RNA-seq_rpkm.txt.gz")}
for acc in ["GSE59827","GSE67382","GSE135675","GSE135676","GSE316224","GSE316225"]:
 tasks[acc]=lambda acc=acc:meta(acc)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda kv:run(*kv),tasks.items()))
