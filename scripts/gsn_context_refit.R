suppressPackageStartupMessages({library(GEOquery);library(limma)})
options(timeout=180)
dir.create("inputs/refit",recursive=TRUE,showWarnings=FALSE)
o <- "inputs/refit"
log <- function(...) cat(...,"\n")
retry <- function(f){for(i in 1:3){z<-tryCatch(f(),error=function(e)e);if(!inherits(z,"error"))return(z);log(conditionMessage(z));Sys.sleep(2^i)};stop(conditionMessage(z))}
get <- function(acc) retry(function() getGEO(acc,GSEMatrix=TRUE,AnnotGPL=FALSE,getGPL=FALSE)[[1]])
fit <- function(x,gene,group,ref,test,name){
  group<-factor(group,levels=c(ref,test));stopifnot(!anyNA(group),all(table(group)>=2),ncol(x)==length(group),length(gene)==nrow(x))
  z<-model.matrix(~group);f<-eBayes(lmFit(x,z),trend=TRUE,robust=TRUE)
  t<-topTable(f,coef=2,number=Inf,sort.by="none");t$gene<-gene[match(rownames(t),rownames(x))]
  write.csv(t,file.path(o,paste0(name,"_all.csv")),row.names=FALSE)
}
run <- function(name,fn){tryCatch({fn();log("COMPLETE",name)},error=function(e){writeLines(conditionMessage(e),file.path(o,paste0(name,"_BLOCKER.txt")));log("BLOCKED",name,conditionMessage(e))})}
run("GSE36588",function(){
 e<-get("GSE36588");p<-pData(e);x<-exprs(e);stopifnot(annotation(e)=="GPL6104",all(is.finite(x)))
 write.csv(p,file.path(o,"GSE36588_metadata.csv"))
 g<-Table(retry(function() getGEO(annotation(e))));names(g)<-gsub("[ _.-]+","_",tolower(names(g)))
 j<-which(names(g)%in%c("gene_symbol","symbol","gene_assignment","gene_symbols"));stopifnot(length(j)>=1)
 sy<-g[[j[1]]][match(rownames(x),g$id)];if(names(g)[j[1]]=="gene_assignment")sy<-sub("^.*? // ([^ ]+) //.*$","\\1",sy,perl=TRUE)
 sy<-toupper(trimws(as.character(sy)));sy[sy=="CYR61"]<-"CCN1";sy[sy=="CTGF"]<-"CCN2"
 ok<-!is.na(sy)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sy)&!grepl("^[0-9]+$",sy)
 x<-avereps(x[ok,,drop=FALSE],ID=sy[ok])
 cl<-sub("_replica[tr]e [0-9]+$","",tolower(p$title))
 stopifnot(length(unique(cl))==6,all(grepl("^clone [0-9]+$|^empty vector control[0-9]+$",cl)),all(x>0),median(x)>.5,median(x)<2)
 write.csv(data.frame(gsm=rownames(p),clone=cl),file.path(o,"GSE36588_clone_map.csv"),row.names=FALSE)
 x<-log2(x);lev<-unique(cl);y<-sapply(lev,function(k)rowMeans(x[,cl==k,drop=FALSE]));rownames(y)<-rownames(x)
 write.csv(y,file.path(o,"clone_expression.csv"))
 fit(y,rownames(y),ifelse(grepl("^clone",lev),"OE","vector"),"vector","OE","cGSN_OE_refit")
 # Explicit alternative collapsing: select the highest average-expression probe BEFORE gene-level testing (not by p).
 raw<-exprs(e);stopifnot(all(raw>0));raw<-log2(raw)
 idx<-which(ok);idx<-idx[order(rowMeans(raw[idx,,drop=FALSE]),decreasing=TRUE)];idx<-idx[!duplicated(sy[idx])]
 q<-raw[idx,,drop=FALSE];rownames(q)<-sy[idx];q<-sapply(lev,function(k)rowMeans(q[,cl==k,drop=FALSE]));rownames(q)<-sy[idx]
 fit(q,rownames(q),ifelse(grepl("^clone",lev),"OE","vector"),"vector","OE","cGSN_OE_highest_probe")
})
run("GSE32685",function(){
 e<-get("GSE32685");p<-pData(e);x<-exprs(e);stopifnot(annotation(e)=="GPL570",all(is.finite(x)))
 write.csv(p,file.path(o,"GSE32685_metadata.csv"))
 g<-Table(retry(function()getGEO(annotation(e))));names(g)<-gsub("[ _.-]+","_",tolower(names(g)))
 j<-which(names(g)%in%c("gene_symbol","symbol","gene_assignment","gene_symbols"));stopifnot(length(j)>=1)
 sy<-as.character(g[[j[1]]][match(rownames(x),g$id)]);sy[grepl("///|;",sy)]<-NA
 group<-ifelse(grepl("control",p$title,ignore.case=TRUE),"control",ifelse(grepl("znf750",p$title,ignore.case=TRUE),"ZNF750_KD",ifelse(grepl("klf4",p$title,ignore.case=TRUE),"KLF4_KD",NA)))
 stopifnot(!anyNA(group),all(table(group)==2),quantile(x,.99)<50)
 # Fit all groups together with limma and use the same control in separate contrasts.
 z<-model.matrix(~0+factor(group,levels=c("control","ZNF750_KD","KLF4_KD")));colnames(z)<-c("control","ZNF750_KD","KLF4_KD")
 f<-eBayes(contrasts.fit(lmFit(x,z),makeContrasts(ZNF750_KD-control,KLF4_KD-control,levels=z)),trend=TRUE,robust=TRUE)
 for(i in 1:2){t<-topTable(f,coef=i,number=Inf,sort.by="none");t$gene<-sy[match(rownames(t),rownames(x))];write.csv(t,file.path(o,paste0(c("ZNF750_KD_refit","KLF4_KD")[i],"_all.csv")),row.names=FALSE)}
})
writeLines(capture.output(sessionInfo()),file.path(o,"R_sessionInfo.txt"))
