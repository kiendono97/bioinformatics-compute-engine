suppressPackageStartupMessages({library(GEOquery);library(limma)})
options(timeout=180)
dir.create("out",showWarnings=FALSE)
e<-getGEO("GSE21260",GSEMatrix=TRUE,getGPL=TRUE)[[1]]
p<-pData(e);x<-exprs(e);fd<-fData(e)
stopifnot(annotation(e)=="GPL6104",ncol(x)==24,all(colnames(x)==rownames(p)),all(is.finite(x)))
write.csv(p,"out/metadata.csv")
writeLines(unique(p$data_processing),"out/normalization.txt")
title<-as.character(p$title);keep<-!grepl("HPV",title,ignore.case=TRUE)
x<-x[,keep];p<-p[keep,];title<-title[keep]
time<-factor(ifelse(grepl("unstimulated",title),"zero",ifelse(grepl("24 hr",title),"h24",ifelse(grepl("4 hr",title),"h4",NA))),levels=c("zero","h4","h24"))
culture<-factor(trimws(sub(",.*$","",title)))
stopifnot(ncol(x)==12,!anyNA(time),nlevels(culture)==4,all(table(culture,time)==1))
write.csv(data.frame(gsm=colnames(x),title,culture,time),"out/sample_map.csv",row.names=FALSE)
j<-grep("^gene.?symbol$|^symbol$|^gene symbol",names(fd),ignore.case=TRUE)[1]
stopifnot(!is.na(j),all(rownames(fd)==rownames(x)))
sym<-toupper(trimws(as.character(fd[[j]])));sym[grepl("///|;|,",sym)]<-NA
valid<-!is.na(sym)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sym)&!grepl("^[0-9]+$",sym)
write.csv(data.frame(probe=rownames(x),gene=sym,valid=valid),"out/probe_map.csv",row.names=FALSE)
write.csv(data.frame(probe=rownames(x),gene=sym,x,check.names=FALSE),"out/probe_expression.csv",row.names=FALSE)
# Submitted VST + robust spline normalized intensities; preserve scale, do NOT log again.
print(summary(as.vector(x)));print(table(culture,time));write.csv(cor(x),"out/sample_cor.csv")
design<-model.matrix(~0+time+culture)
colnames(design)<-sub("^time","",colnames(design))
colnames(design)<-make.names(colnames(design),unique=TRUE)
stopifnot(all(c("zero","h4","h24")%in%colnames(design)),qr(design)$rank==ncol(design))
ct<-makeContrasts(h4-zero,h24-zero,h24-h4,levels=design)
f<-eBayes(contrasts.fit(lmFit(x,design),ct),trend=TRUE,robust=TRUE)
# choose highest mean expression probe once across all 12 samples
idx<-which(valid);idx<-idx[order(rowMeans(x[idx,,drop=FALSE]),decreasing=TRUE)];idx<-idx[!duplicated(sym[idx])]
m<-x[idx,,drop=FALSE];rownames(m)<-sym[idx];write.csv(m,"out/gene_expression.csv")
for(i in 1:3){
 nm<-c("h4","h24","h24_vs_h4")[i]
 t<-topTable(f,coef=i,number=Inf,sort.by="none",confint=TRUE);t$probe<-rownames(t);t$gene<-sym[match(t$probe,rownames(x))]
 write.csv(t,file.path("out",paste0(nm,"_probes.csv")),row.names=FALSE)
 tt<-t[match(rownames(x)[idx],t$probe),];write.csv(tt,file.path("out",paste0(nm,"_all.csv")),row.names=FALSE)
}
# paired changes by culture, all probes for target audit, no extra p-values
genes<-c("IL36G","IL23A","IL12B","IL12A","IL36A","IL36B","IL36RN","IL1RL2","IL6","TNF","CXCL8","CXCL10","IL1B","CXCL1","TNFAIP3","IFNB1","IFIT1","IFIT2","IFIT3","ISG15","MX1","IFIH1","DDX58","TLR3","EIF2AK2","PPP1R15A","PPP1R15B","PPP1R12C","ATF4","ATF3","DDIT3","GSN","ZNF750","KLF4","KDM1A","FLG","KRT1","KRT10")
res<-list()
for(k in which(valid&sym%in%genes)) for(c in levels(culture)){
 z<-x[k,culture==c];t<-time[culture==c];a<-z[t=="zero"];b<-z[t=="h4"];d<-z[t=="h24"]
 res[[length(res)+1]]<-data.frame(gene=sym[k],probe=rownames(x)[k],representative=k%in%idx,culture=c,zero=a,h4=b,h24=d,delta4=b-a,delta24=d-a)
}
write.csv(do.call(rbind,res),"out/target_culture_effects.csv",row.names=FALSE)
capture.output(sessionInfo(),file="out/sessionInfo.txt")
