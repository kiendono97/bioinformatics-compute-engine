import csv, pathlib, sys, math, statistics, itertools
root,out=map(pathlib.Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
def write(name, rows):
    if not rows:
        (out/name).write_text("No eligible rows\n");return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def read(p):
    with p.open(newline="") as f:return list(csv.DictReader(f))
def source(p):return p.relative_to(root).as_posix()
all_ids="GSE18115 GSE69800 GSE248013 GSE36588 GSE305928 GSE273599 GSE273600 GSE273601 GSE78028 GSE275775".split()
statuses=[];targets=[];panels=[];corrs=[];vectors={}
for a in all_ids:
    dirs=list(root.glob("actin-isr-"+a+"-*"))
    if not dirs:statuses.append(dict(accession=a,status="NO_ARTIFACT"));continue
    for d in dirs:
        fs=list(d.rglob("status.csv"))
        if not fs:statuses.append(dict(accession=a,status="NO_STATUS",blockers="; ".join(p.read_text()[:500] for p in d.rglob("BLOCKER.txt"))))
        for p in fs:
            for r in read(p):statuses.append(dict(accession=a,source=source(p),**r))
        for name,dest in [("DE_targets.csv",targets),("signature_camera.csv",panels),("GSN_correlations.csv",corrs)]:
            for p in d.rglob(name):
                for r in read(p):dest.append(dict(accession=a,source=source(p),**r))
        for p in d.rglob("DE_targets.csv"):
            for r in read(p):
                try:
                    g=r["gene"];v=float(r["logFC"])
                    if math.isfinite(v):vectors.setdefault((a,source(p),r["contrast"],r["test"],r["ref"]),{})[g]=v
                except (KeyError,ValueError):continue
write("dataset_status.csv",statuses);write("target_DE.csv",targets);write("pathway_CAMERA.csv",panels);write("GSN_correlations.csv",corrs)
def ranks(xs):
    order=sorted(range(len(xs)),key=xs.__getitem__);out=[0.]*len(xs);i=0
    while i<len(order):
        j=i+1
        while j<len(order) and xs[order[j]]==xs[order[i]]:j+=1
        for k in order[i:j]:out[k]=(i+j+1)/2
        i=j
    return out
similar=[]
# Descriptive targeted-panel effect-size similarity, exclude GSN itself; no cross-species causal inference,
# no significance p-value, no pooling across assays. Full orthology mapping is not performed.
for (k,x),(l,y) in itertools.combinations(vectors.items(),2):
    if k[0]==l[0]:continue
    genes=sorted((x.keys()&y.keys())-{"GSN"})
    if len(genes)<10:continue
    try:r=statistics.correlation(ranks([x[g] for g in genes]),ranks([y[g] for g in genes]))
    except statistics.StatisticsError:continue
    similar.append(dict(dataset_a=k[0],contrast_a=k[3]+" vs "+k[4],dataset_b=l[0],contrast_b=l[3]+" vs "+l[4],n_shared_symbols=len(genes),spearman_rho=r,caveat="Descriptive targeted panels; uppercase symbols not verified orthologs; direction and design require audit"))
write("target_panel_effect_similarity.csv",similar)
(out/"README.txt").write_text("Screening only. Consult per-dataset metadata and contrast plans before interpreting. Mixed RNA/Ribo/TRAP datasets require assay-specific counts and matched sample map for translational efficiency. GADD34 mRNA, actin transcript abundance, and pathway signatures do not measure PP1 activity, free G-actin, or p-eIF2alpha. Correlations are exploratory; adjusted rho is descriptive. Cross-study targeted panel similarity is not a causal test.\n")
print("Dataset statuses:",statuses);print("Target DE rows",len(targets),"Pathway rows",len(panels),"Correlation rows",len(corrs),"Similarity rows",len(similar))
