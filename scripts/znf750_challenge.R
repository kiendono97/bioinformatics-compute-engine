suppressPackageStartupMessages({library(limma)})
dir.create("out",showWarnings=FALSE)
d<-read.delim(gzfile("source.tsv.gz"),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
writeLines(names(d),"out/supplement_columns.txt")
print(dim(d));print(names(d));print(head(d,3))
meta<-read.csv("metadata.csv",check.names=FALSE)
stopifnot(nrow(meta)==6,all(grepl("4 hours",meta[["treatment:ch1"]],fixed=TRUE)))
canon<-function(s)tolower(gsub("[^a-zA-Z0-9]","",s))
cn<-canon(names(d))
expected<-canon(meta$title)
j<-sapply(seq_along(expected),function(i){
 hits<-which(cn==expected[i]|cn==canon(meta$geo_accession[i]))
 if(!length(hits)) {
  simple<-gsub("rnaseq","",expected[i],fixed=TRUE)
  cleaned<-gsub("normalizedcounts|normalizedcount|normalized|rawcounts|rpkm|log2|rnaseq|counts|count","",cn)
  hits<-which(cleaned==simple)
 }
 if(length(hits)!=1)stop(paste("Ambiguous/missing column",meta$title[i],paste(hits,collapse=",")))
 hits
})
stopifnot(!anyDuplicated(j))
write.csv(data.frame(title=meta$title,GSM=meta$geo_accession,column=names(d)[j],treatment=meta[["treatment:ch1"]]),"out/sample_map.csv",row.names=FALSE)
symcol<-which(cn=="genesymbol")
if(length(symcol)!=1)stop("Expected explicit Gene Symbol column")
if("gene_name"%in%names(d))stopifnot(all(d[[symcol]]==d[["gene_name"]]))
stopifnot(length(symcol)==1)
sym<-toupper(trimws(as.character(d[[symcol]])))
x<-as.matrix(d[,j,drop=FALSE]);storage.mode(x)<-"double";stopifnot(all(is.finite(x)))
q<-quantile(x,c(0,.01,.25,.5,.75,.95,.99,1));print(q);print(mean(x==round(x)));print(colSums(x))
write.csv(data.frame(quantile=names(q),value=as.numeric(q)),"out/matrix_quantiles.csv",row.names=FALSE)
valid<-!is.na(sym)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sym)&!grepl("^[0-9]+$",sym)
group<-factor(ifelse(grepl("^ZNF750i",meta$title),"KD","control"),levels=c("control","KD"));stopifnot(all(table(group)==3))
des<-model.matrix(~group)
fit<-function(m,valid,label){
 keep<-valid&rowSums(is.finite(m))==6
 # One row per symbol selected by highest mean expression, not p.
 i<-which(keep);i<-i[order(rowMeans(m[i,,drop=FALSE]),decreasing=TRUE)];i<-i[!duplicated(sym[i])]
 m<-m[i,,drop=FALSE];rownames(m)<-sym[i];colnames(m)<-meta$geo_accession
 f<-eBayes(lmFit(m,des),trend=TRUE,robust=TRUE)
 tab<-topTable(f,coef=2,number=Inf,sort.by="none",confint=TRUE);tab$gene<-rownames(tab)
 write.csv(tab,paste0("out/",label,"_all.csv"),row.names=FALSE)
 write.csv(m,paste0("out/",label,"_expression.csv"))
}
if(any(x<0)){
 # GEO processing describes log2(RPKM+1e-6); negative values imply non-count scale.
 stopifnot(min(x)>=-30,max(x)<40)
 fit(x,valid&rowSums(x > -5)>=3,"primary")
 fit(x,valid&rowSums(x > -2)>=3,"sensitivity")
 scope<-"Already log-scale normalized expression inferred from negative values; metadata describes log2 RPKM. limma-trend, unpaired, detectable in >=3 samples; sensitivity higher threshold."
}else{
 # Source filename normalized counts; metadata inconsistent about scale. Never assume raw integers.
 fit(log2(x+1),valid&rowSums(x>=1)>=3,"primary")
 fit(log2(x+.1),valid&rowSums(x>=1)>=3,"sensitivity")
 scope<-"Nonnegative author-labelled normalized expression; exploratory log2(x+1) limma-trend (not raw-count model); sensitivity offset .1. Source metadata also describes log2 RPKM; scale uncertainty retained."
}
writeLines(scope,"out/method.txt");print(scope);capture.output(sessionInfo(),file="out/sessionInfo.txt")
