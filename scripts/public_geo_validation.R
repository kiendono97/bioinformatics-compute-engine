# Public GEO reanalysis; no private inputs or targeted gene panels.
source("R/common.R")
source("R/bulk.R")
source("R/gsea.R")
source("R/microarray.R")
options(timeout=180)
dir.create("results",showWarnings=FALSE)
root <- "results"
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
base <- "https://ftp.ncbi.nlm.nih.gov/geo"
fetch <- function(url,dest) {
  message(url); download.file(url,dest,mode="wb",method="libcurl")
  message("MD5: ",tools::md5sum(dest))
  dest
}
tab <- function(p) read.delim(p,check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
put <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
qc <- function(x,grp,out) {
  p <- prcomp(t(x),center=TRUE,scale.=FALSE)
  put(data.frame(sample=colnames(x),group=grp,PC1=p$x[,1],PC2=p$x[,2]),file.path(out,"pca.tsv"))
  put(data.frame(sample=colnames(x),cor(x),check.names=FALSE),file.path(out,"correlation.tsv"))
  writeLines(as.character(summary(p)$importance[2,1:2]),file.path(out,"pca_variance.txt"))
}
lim <- function(x,d,coef,out,trend=FALSE) {
  stopifnot(all(is.finite(x)),qr(d)$rank==ncol(d),nrow(d)>ncol(d))
  fit <- limma::eBayes(limma::lmFit(x,d),trend=trend)
  z <- limma::topTable(fit,coef=coef,number=Inf,sort.by="none")
  outtab <- data.frame(gene_id=rownames(z),log2FC=z$logFC,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val)
  put(outtab,file.path(out,"differential.tsv"))
  invisible(outtab)
}
map_ids <- function(ids) {
  ids <- as.character(ids)
  key <- if(mean(grepl("^ENSG",ids))>.8) "ENSEMBL" else if(mean(grepl("^[0-9]+$",ids))>.8) "ENTREZID" else "SYMBOL"
  k <- if(key=="ENSEMBL") sub("\\.[0-9]+$","",ids) else ids
  valid <- intersect(unique(k),AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,keytype=key))
  if(length(valid)<100) return(ids)
  m <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,valid,"SYMBOL",keytype=key,multiVals="asNA")
  unname(m[k])
}
enrich <- function(z,out,symbol=NULL) {
  if(is.null(symbol)) symbol <- map_ids(z$gene_id)
  z$symbol <- symbol
  put(z,file.path(out,"mapped_differential.tsv"))
  keep <- is.finite(z$stat)&!is.na(symbol)&nzchar(symbol)
  z <- z[keep,]; z <- z[order(abs(z$stat),decreasing=TRUE),]; z <- z[!duplicated(z$symbol),]
  if(nrow(z)<100) stop("Insufficient mapped genes")
  s <- setNames(z$stat,z$symbol)
  h <- msigdbr::msigdbr(species="Homo sapiens",collection="H")
  sets <- split(h$gene_symbol,h$gs_name)
  re <- msigdbr::msigdbr(species="Homo sapiens",collection="C2",subcollection="CP:REACTOME")
  sets <- c(sets,split(re$gene_symbol,re$gs_name))
  writeLines(unique(c(h$db_version,re$db_version)),file.path(out,"msigdb_version.txt"))
  set.seed(42)
  rr <- as.data.frame(fgsea::fgseaMultilevel(sets,sort(s,decreasing=TRUE),minSize=10,maxSize=500,eps=1e-8,BPPARAM=BiocParallel::SerialParam()))
  rr$leadingEdge <- vapply(rr$leadingEdge,paste,character(1),collapse=";")
  put(rr,file.path(out,"gsea.tsv"))
}
safe_enrich <- function(z,out,symbol=NULL) tryCatch(enrich(z,out,symbol),error=function(e) writeLines(conditionMessage(e),file.path(out,"gsea_error.txt")))
run248 <- function(out) {
  f <- fetch(paste0(base,"/series/GSE248nnn/GSE248486/suppl/GSE248486_Ye-ZNF750i-Normalized_counts.txt.gz"),tempfile(fileext=".gz"))
  a <- tab(f); message("Columns: ",paste(names(a),collapse=" | ")); print(head(a,2))
  cols <- grep("CTLi|ZNF750i|GSM79158",names(a),ignore.case=TRUE)
  stopifnot(length(cols)==6,all(vapply(a[cols],is.numeric,logical(1))))
  ctl <- grepl("CTLi|GSM7915839|GSM7915840|GSM7915841",names(a)[cols],ignore.case=TRUE)
  kd <- grepl("ZNF750i|GSM7915842|GSM7915843|GSM7915844",names(a)[cols],ignore.case=TRUE)
  stopifnot(sum(ctl)==3,sum(kd)==3,all(xor(ctl,kd)))
  ids <- as.character(a[[1]])
  stopifnot(!anyDuplicated(ids),all(nzchar(ids)))
  x <- as.matrix(a[cols]); rownames(x)<-ids
  stopifnot(all(is.finite(x)),min(x)>=0,max(x)>50)
  print(quantile(x)); print(colSums(x))
  g <- factor(ifelse(ctl,"control","KD"),levels=c("control","KD"))
  put(data.frame(sample=colnames(x),condition=g),file.path(out,"metadata.tsv"))
  # Author file labelled normalized counts; exploratory log2-normalized limma, not DESeq2.
  x <- x[rowSums(x>=1)>=3,,drop=FALSE]
  d <- model.matrix(~g)
  writeLines("Author labelled normalized counts; log2(x+1) limma-trend, scale assumption; log2(x+0.5) sensitivity; both arms poly(I:C).",file.path(out,"method.txt"))
  qc(log2(x+1),g,out)
  z <- lim(log2(x+1),d,2,out,TRUE)
  alt <- file.path(out,"pseudocount05");dir.create(alt)
  lim(log2(x+.5),d,2,alt,TRUE)
  safe_enrich(z,out)
}
run201 <- function(out) {
  td <- tempfile();dir.create(td)
  f <- fetch(paste0(base,"/series/GSE201nnn/GSE201094/suppl/GSE201094_RAW.tar"),file.path(td,"data.tar"))
  listing <- untar(f,list=TRUE);print(listing)
  stopifnot(!any(grepl("(^/|\\.\\.)",listing)))
  untar(f,exdir=td)
  gsm <- paste0("GSM",6050574:6050579)
  mats <- lapply(gsm,function(g) {
    path<-list.files(td,pattern=paste0("^",g,".*counts.*"),full.names=TRUE,recursive=TRUE,ignore.case=TRUE)
    stopifnot(length(path)==1)
    print(readLines(path,n=3))
    a<-tab(path);message("Columns: ",paste(names(a),collapse=" | "))
    ic<-grep("^(gene[._ ]?id|gene|ensembl[._ ]?id|id)$",names(a),ignore.case=TRUE)
    if(length(ic)!=1) ic<-1
    cc<-grep("^(count|counts|raw[._ ]?count[s]?|read[._ ]?count[s]?)$",names(a),ignore.case=TRUE)
    if(length(cc)!=1) cc<-setdiff(which(vapply(a,is.numeric,logical(1))),ic)
    stopifnot(length(cc)==1,!anyDuplicated(a[[ic]]),all(is.finite(a[[cc]])),all(a[[cc]]>=0),all(a[[cc]]==floor(a[[cc]])))
    setNames(a[[cc]],as.character(a[[ic]]))
  })
  ids<-names(mats[[1]]);stopifnot(all(vapply(mats,function(m)setequal(names(m),ids),logical(1))),length(ids)>100)
  x<-sapply(mats,function(m) m[ids]);colnames(x)<-gsm
  # Matched source labels Alpha/Golf/Hotel; pairing assumption noted.
  md <- data.frame(sample=gsm,condition=rep(c("progenitor","differentiated"),each=3),batch=rep(c("Alpha","Golf","Hotel"),2))
  m<-file.path(tempdir(),"counts.tsv");p<-file.path(tempdir(),"samples.tsv")
  put(data.frame(gene_id=ids,x,check.names=FALSE),m);put(md,p);put(md,file.path(out,"metadata.tsv"))
  z<-run_bulk(m,p,"progenitor","differentiated","deseq2",out)
  file.remove(file.path(out,"normalized_log_expression.tsv"))
  safe_enrich(z,out)
}
run136 <- function(out) {
  es<-GEOquery::getGEO("GSE136375",GSEMatrix=TRUE,getGPL=TRUE)[[1]]
  x<-Biobase::exprs(es); meta<-Biobase::pData(es); gsm<-paste0("GSM",4047590:4047601)
  stopifnot(all(gsm%in%colnames(x)),all(gsm%in%rownames(meta)))
  x<-x[,gsm]; titles<-as.character(meta[gsm,"title"])
  stopifnot(identical(titles,paste0(rep(c("0906","1905","2306","3005"),3),"_",rep(c("Control","3d","7d"),each=4))))
  print(quantile(x,na.rm=TRUE)); print(colnames(Biobase::fData(es)))
  # Do not assume scale silently: GEO processed LIMMA values; if positive linear intensity, log2.
  q<-quantile(x,c(.01,.5,.99),na.rm=TRUE)
  if(q[3]>100 && q[1]>=0) {x<-log2(pmax(x,1));scale<-"log2(max(linear intensity,1))"} else if(q[3]<35 && q[1]>-30) {scale<-"assumed already log2 based on value range"} else stop("Ambiguous array intensity scale")
  x<-x[apply(x,1,function(y)all(is.finite(y))),,drop=FALSE]
  donor<-factor(rep(c("0906","1905","2306","3005"),3))
  time<-factor(rep(c("h0","h72","h168"),each=4),levels=c("h0","h72","h168"))
  d<-model.matrix(~donor+time)
  put(data.frame(sample=gsm,donor,time),file.path(out,"metadata.tsv"))
  writeLines(scale,file.path(out,"scale_assumption.txt"));qc(x,time,out)
  fd<-Biobase::fData(es);fd<-fd[rownames(x),,drop=FALSE]
  scol<-grep("gene.?symbol|^symbol$",names(fd),ignore.case=TRUE)
  sy<-if(length(scol)==1) trimws(as.character(fd[[scol]])) else rep(NA_character_,nrow(x))
  sy[grepl("///|;|,",sy)]<-NA
  # Select one probe per mapped symbol by highest average expression before DE; retain all probe results.
  for(k in 2:3) {
    o<-file.path(out,levels(time)[k]);dir.create(o)
    z<-lim(x,d,k+3,o)
    put(data.frame(gene_id=rownames(x),symbol=sy),file.path(o,"probe_mapping.tsv"))
    idx<-order(rowMeans(x),decreasing=TRUE);idx<-idx[!is.na(sy[idx])&nzchar(sy[idx])];idx<-idx[!duplicated(sy[idx])]
    if(length(idx)>100) safe_enrich(z[match(rownames(x)[idx],z$gene_id),],o,sy[idx]) else writeLines("Missing unambiguous GPL symbol column",file.path(o,"gsea_error.txt"))
  }
}
run733 <- function(out) {
  f<-fetch(paste0(base,"/series/GSE73nnn/GSE73305/suppl/GSE73305_All_genes_plus_gene_names.txt.gz"),tempfile(fileext=".gz"))
  a<-tab(f); print(head(a,2));message("Columns: ",paste(names(a),collapse=" | "))
  put(a,file.path(out,"author_expression.tsv"))
  writeLines("RPKM descriptive only: one sample per time point, no inferential FDR.",file.path(out,"method.txt"))
}
status<-list()
for(acc in c("GSE248486","GSE201094","GSE136375","GSE73305")){
  out<-file.path(root,acc);dir.create(out,showWarnings=FALSE)
  fun<-switch(acc,GSE248486=run248,GSE201094=run201,GSE136375=run136,GSE73305=run733)
  s<-tryCatch({fun(out);"completed"},error=function(e)paste("ERROR",conditionMessage(e)))
  status[[acc]]<-s; message(acc,": ",s)
  put(data.frame(dataset=names(status),status=unlist(status)),file.path(root,"status.tsv"))
}
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
