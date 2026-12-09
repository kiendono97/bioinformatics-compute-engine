import urllib.request,urllib.parse,gzip,re,csv,json,pathlib
P=pathlib.Path("results/isoform_raw");P.mkdir(parents=True,exist_ok=True)
def get(u):
 with urllib.request.urlopen(u,timeout=60) as r:return r.read()
for acc in ["GSE248486","GSE78725","GSE59827"]:
 try:
  s=gzip.decompress(get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz")).decode()
  rows=[]
  for block in s.split("^SAMPLE = ")[1:]:
   gsm=block.splitlines()[0]; title=re.search(r"!Sample_title = (.*)",block)
   if not title:continue
   for sr in sorted(set(re.findall(r"SRX\d+",block))):
    q=urllib.parse.urlencode(dict(accession=sr,result="read_run",fields="run_accession,library_strategy,library_layout,fastq_ftp,fastq_bytes,fastq_md5",format="tsv"))
    data=get("https://www.ebi.ac.uk/ena/portal/api/filereport?"+q).decode()
    for r in csv.DictReader(data.splitlines(),delimiter="\t"):
     if r["library_strategy"]=="RNA-Seq":rows.append(dict(gsm=gsm,title=title.group(1),**r))
  (P/(acc+".json")).write_text(json.dumps(rows,indent=2));print(acc,json.dumps(rows),flush=True)
 except Exception as e:print(acc,repr(e),flush=True)
