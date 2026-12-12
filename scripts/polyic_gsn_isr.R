#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(GEOquery);library(limma);library(edgeR)})
options(timeout=300)
id <- commandArgs(TRUE)[1]
out <- file.path("results/polyic",id); dir.create(out,recursive=TRUE,showWarnings=FALSE)
writecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE)
sets <- list(ISR_ATF4=c("ATF4","DDIT3","ASNS","TRIB3","CHAC1","ATF3","PPP1R15A","SLC7A11","PSAT1","PHGDH"),
IRE1_XBP1=c("DNAJB9","EDEM1","EDEM2","SEC61A1","HERPUD1","PDIA6","XBP1"),
ATF6_ER_chaperones=c("HSPA5","HSP90B1","CALR","CANX","PDIA4","HERPUD1","MANF"),
IFN=c("IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","OAS1A","OAS2","RSAD2","IRF7","STAT1"),
Inflammation=c("IL6","IL1B","TNF","CCL20","CXCL1","CXCL2","CXCL8","IL36G","IL23A","NFKBIA","PTGS2"),
Differentiation=c("KRT1","KRT10","IVL","FLG","LOR","TGM1","ZNF750","KLF4","GRHL3"),
dsRNA_sensing=c("EIF2AK2","IFIH1","DDX58","TLR3","MAVS","IFNB1"))
targets <- unique(c("GSN","EIF2AK1","EIF2AK2","EIF2AK3","EIF2AK4","EIF2S1","ERN1","ATF6","PPP1R15B","BAX","BCL2",unlist(sets)))
fetch <- function(url){f<-tempfile(fileext=".gz");download.file(url,f,mode="wb",quiet=TRUE);f}
clean <- function(x) toupper(trimws(as.character(x)))
mapmat <- function(x,sym){sym<-clean(sym); valid<-!is.na(sym)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sym); x<-x[valid,,drop=FALSE]; sym<-sym[valid]; writecsv(data.frame(feature=rownames(x),symbol=sym),"feature_map.csv"); limma::avereps(x,ID=sym)}
fitout <- function(x,meta,group,contrast,block=NULL,counts=FALSE){
  stopifnot(ncol(x)==nrow(meta),length(group)==ncol(x),!anyNA(group))
  group<-factor(group); design<-model.matrix(~0+group);colnames(design)<-levels(group)
  if(!is.null(block)){block<-factor(block);if(nlevels(block)>1){design<-cbind(design,model.matrix(~block)[,-1,drop=FALSE]);if(qr(design)$rank<ncol(design))stop("Non-estimable blocking design")}}
  if(counts){stopifnot(all(x>=0),all(abs(x-round(x))<1e-6));y<-DGEList(x);keep<-filterByExpr(y,design=design);y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]); v<-voom(y,design,plot=FALSE); expr<-v$E; fit<-lmFit(v,design)}
  else {expr<-x;fit<-lmFit(x,design)}
  cmat<-makeContrasts(contrasts=unname(contrast),levels=design); colnames(cmat)<-names(contrast)
  ff<-eBayes(contrasts.fit(fit,cmat),trend=!counts,robust=TRUE)
  de<-do.call(rbind,lapply(seq_along(contrast),function(j){t<-topTable(ff,coef=j,number=Inf,sort.by="none");data.frame(contrast=names(contrast)[j],gene=rownames(t),t,check.names=FALSE)}))
  writecsv(de,"DE_all.csv");writecsv(de[de$gene%in%targets,],"DE_targets.csv")
  if(!"GSN"%in%rownames(expr))stop("GSN absent or low-expression filtered; see DE")
  idx<-lapply(sets,function(s) which(rownames(expr)%in%s))
  z<-t(scale(t(expr)));z[!is.finite(z)]<-NA
  scores<-sapply(idx,function(i) if(length(i)>=3)colMeans(z[i,,drop=FALSE],na.rm=TRUE) else rep(NA,ncol(expr)))
  samp<-data.frame(meta,group=group,GSN=expr["GSN",],scores,check.names=FALSE);writecsv(samp,"sample_signatures.csv")
  corr<-function(y,x){ok<-is.finite(x)&is.finite(y);if(sum(ok)<4||sd(x[ok])==0||sd(y[ok])==0)return(c(n=sum(ok),rho=NA,p=NA));t<-cor.test(x[ok],y[ok],method="spearman",exact=FALSE);c(n=sum(ok),rho=unname(t$estimate),p=t$p.value)}
  # Pooled associations are descriptive; group-adjusted residual correlations are sensitivity only.
  associations<-do.call(rbind,lapply(colnames(scores),function(k){s<-scores[,k];g<-expr["GSN",];ok<-is.finite(s)&is.finite(g);a<-corr(s,g);b<-c(n=0,rho=NA,p=NA);if(sum(ok)>ncol(design)+3 && qr(design[ok,,drop=FALSE])$rank==ncol(design))b<-corr(lm.fit(design[ok,,drop=FALSE],s[ok])$residuals,lm.fit(design[ok,,drop=FALSE],g[ok])$residuals);data.frame(signature=k,n_genes=length(idx[[k]]),n=a[1],rho=a[2],p=a[3],adjusted_n=b[1],adjusted_rho=b[2],adjusted_p=b[3])}))
  associations$FDR<-p.adjust(associations$p,"BH");associations$adjusted_FDR<-p.adjust(associations$adjusted_p,"BH");writecsv(associations,"GSN_signature_correlations.csv")
  camerares<-do.call(rbind,lapply(seq_along(contrast),function(j){ii<-idx[lengths(idx)>=3];ct<-camera(expr,ii,design,contrast=cmat[,j]);data.frame(contrast=names(contrast)[j],signature=rownames(ct),ct)}));writecsv(camerares,"signature_camera.csv")
  writecsv(data.frame(sample=colnames(expr),t(expr[intersect(targets,rownames(expr)),,drop=FALSE]),check.names=FALSE),"target_expression.csv")
  writecsv(data.frame(sample=colnames(expr),design,check.names=FALSE),"design.csv")
  writecsv(data.frame(coef=rownames(cmat),cmat,check.names=FALSE),"contrasts.csv")
  print(de[de$gene=="GSN",]);print(camerares)
}
loadgeo<-function(id){
  e<-getGEO(id,GSEMatrix=TRUE,AnnotGPL=FALSE,getGPL=FALSE);stopifnot(length(e)==1);e[[1]]
}
meta<-function(e){m<-pData(e);data.frame(gsm=rownames(m),title=as.character(m$title),m,check.names=FALSE)}
arrayexpr<-function(e,mouse=FALSE){
  x<-exprs(e); p<-Table(getGEO(annotation(e))); names(p)<-tolower(names(p)); j<-grep("^(gene[ _]symbol|symbol|gene_symbol)$",names(p));if(!length(j))stop(paste("No symbol field:",paste(names(p),collapse=",")))
  sym<-as.character(p[[j[1]]][match(rownames(x),p$id)]);# reject ambiguous multi-gene probes
  if(quantile(x,.99,na.rm=TRUE)>100)x<-log2(pmax(x,1))
  mapmat(x,sym)
}
countsgeo<-function(id,m,mouse=FALSE){
  builds<-if(mouse)c("GRCm39","GRCm39.p6","GRCm38.p6") else c("GRCh38.p13","GRCh38")
  for(b in builds){u<-paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=",id,"&format=file&file=",id,"_raw_counts_",b,"_NCBI.tsv.gz")
    d<-tryCatch(read.delim(gzfile(fetch(u)),check.names=FALSE),error=function(e)NULL)
    if(!is.null(d)&&all(m$gsm%in%names(d)))break;d<-NULL}
  if(is.null(d))stop("No validated NCBI count matrix; inspect supplementary files rather than substituting another organism")
  tax<-if(mouse)"Mus_musculus" else "Homo_sapiens";a<-read.delim(gzfile(fetch(paste0("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/",tax,".gene_info.gz"))),check.names=FALSE)
  sym<-clean(a$Symbol[match(as.character(d[[1]]),as.character(a$GeneID))]);x<-as.matrix(d[,m$gsm,drop=FALSE]);rownames(x)<-d[[1]]
  valid<-!is.na(sym)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sym)
  writecsv(data.frame(feature=rownames(x),symbol=sym),"feature_map.csv")
  # sum raw counts only where unambiguous gene identifiers share a symbol
  rowsum(x[valid,,drop=FALSE],sym[valid],reorder=FALSE)
}
tryCatch({
 e<-loadgeo(id);m<-meta(e);writecsv(m,"metadata.csv"); print(m[,1:2]);t<-tolower(m$title)
 if(id=="GSE129346"){
  g<-ifelse(grepl("control|untreated",t),"Ctrl",ifelse(grepl("poly|treated|stimulat",t),"PIC",NA))
  stopifnot(sum(g=="Ctrl",na.rm=TRUE)==3,sum(g=="PIC",na.rm=TRUE)==3)
  donor<-sub(".*?([0-9]+)\\s*$","\\1",t,perl=TRUE)
  stopifnot(length(unique(donor))==3,all(table(donor,g)==1))
  x<-countsgeo(id,m);fitout(x,m,g,c(PIC_2h="PIC-Ctrl"),donor,TRUE)
 } else if(id=="GSE21260"){
  # Titles identify cultures; retain uninfected cultures only if HPV status can be resolved.
  g<-ifelse(grepl("24\\s*(h|hr)",t),"H24",ifelse(grepl("4\\s*(h|hr)",t),"H4",ifelse(grepl("unstim|untreat|control|0\\s*(h|hr)",t),"Ctrl",NA)))
  culture<-trimws(sub(",.*$","",t))
  print(data.frame(t,g,culture))
  stopifnot(!anyNA(g),all(table(culture,g)==1))
  # fit separately by HPV status from title/characteristics. Reject unknown assignment.
  cc<-m[,grepl("^characteristics",names(m)),drop=FALSE]; hp<-apply(cc,1,paste,collapse="; ")
  pos<-grepl("hpv[ -]*(16|18|31|positive|\\+)|hpv.*positive",paste(t,hp),ignore.case=TRUE)
  neg<-grepl("uninfected|hpv[ -]*(negative|free|none|-)|hpv.*negative",paste(t,hp),ignore.case=TRUE)
  # if status unavailable explicitly, use known culture title convention only if documented in metadata; otherwise report pooled paired effect
  x<-arrayexpr(e); if(sum(neg)==12 && sum(pos)==12 && !any(neg&pos)){for(s in c("negative","positive")){k<-if(s=="negative")neg else pos;old<-out;out<-file.path(out,s);dir.create(out,recursive=TRUE);fitout(x[,k],m[k,],g[k],c(PIC_4h="H4-Ctrl",PIC_24h="H24-Ctrl"),culture[k]);out<-old}}else{writeLines("HPV status not reliably parsed; pooled paired culture analysis only, no HPV-specific inference",file.path(out,"LIMITATION.txt"));fitout(x,m,g,c(PIC_4h="H4-Ctrl",PIC_24h="H24-Ctrl"),culture)}
 } else if(id=="GSE17721"){
  ligand<-sub(",.*","",t);ligand<-gsub("[^a-z]","",ligand);hour<-as.numeric(sub(".*?,\\s*([0-9.]+)_hours.*","\\1",t,perl=TRUE));stopifnot(!anyNA(hour));g<-paste0(ligand,"_h",gsub("\\.","p",hour));g<-make.names(g)
  contrasts<-c();for(l in setdiff(unique(ligand),"control"))for(h in sort(unique(hour[ligand==l]))){a<-make.names(paste0(l,"_h",gsub("\\.","p",h)));b<-make.names(paste0("control_h",gsub("\\.","p",h)));if(b%in%g)contrasts[paste0(a,"_vs_time_matched")]<-paste0(a,"-",b)}
  stopifnot(length(contrasts)>0)
  x<-arrayexpr(e,TRUE);fitout(x,m,g,contrasts)
  writecsv(data.frame(gsm=m$gsm,ligand,hour,group=g),"time_map.csv")
 } else if(id=="GSE180803"){
  # Match controls within sorted subsets using explicit sample titles.
  tr<-ifelse(grepl("saline|pbs|control|untreated|naive",t),"Ctrl",ifelse(grepl("poly|\\bpic\\b",t),"PIC",NA))
  sub<-gsub("poly\\s*[:(]?i[:)]?c\\)?|polyic|\\bpic\\b|saline|pbs|control|untreated|naive","",t)
  sub<-gsub("rep(licate)?\\s*[0-9]+|[0-9]+$","",sub);sub<-gsub("[^a-z0-9]","",sub)
  g<-make.names(paste(sub,tr,sep="_"));print(data.frame(t,tr,sub,g));stopifnot(!anyNA(tr))
  ct<-c();for(s in unique(sub)){a<-make.names(paste(s,"PIC",sep="_"));b<-make.names(paste(s,"Ctrl",sep="_"));if(sum(g==a)>=2&&sum(g==b)>=2)ct[s]<-paste0(a,"-",b)}
  stopifnot(length(ct)>0);x<-countsgeo(id,m,TRUE);fitout(x,m,g,ct,counts=TRUE)
 } else if(id=="GSE300261"){
  # Submitter's mouse-mapped FPKM tables (GEO species field is inconsistent).
  root<-"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE300nnn/GSE300261/suppl/"
  for(k in c("WT","KO","RES")){
   fn<-paste0(id,"_DE_",k,"_CTRL_vs_",k,"_pIC_log2_FPKM_all.csv.gz")
   d<-read.csv(gzfile(fetch(paste0(root,fn))),check.names=FALSE);print(names(d));writecsv(head(d,3),paste0(k,"_schema.csv"))
   old<-out;out<-file.path(out,k);dir.create(out,recursive=TRUE)
   tryCatch({
    nm<-tolower(names(d));j<-which(nm%in%c("gene_name","gene name","gene_symbol","gene symbol","symbol","gene","genename"));stopifnot(length(j)>0);sym<-d[[j[1]]]
    # sample columns must have explicit CTRL/pIC label and replicate suffix; never use aggregate means or fold changes
    ctrl<-which(grepl("ctrl|control|mock",nm)&grepl("[1-4]$",nm)&!grepl("mean|avg|fold|logfc|pvalue|fdr",nm));pic<-which(grepl("pic|poly",nm)&grepl("[1-4]$",nm)&!grepl("mean|avg|fold|logfc|pvalue|fdr",nm));stopifnot(length(ctrl)>=3,length(pic)>=3,length(intersect(ctrl,pic))==0)
    x<-as.matrix(d[,c(ctrl,pic)]);rownames(x)<-seq_len(nrow(x));x<-mapmat(x,sym);mm<-data.frame(sample=colnames(x));fitout(x,mm,c(rep("Ctrl",length(ctrl)),rep("PIC",length(pic))),c(PIC_6h="PIC-Ctrl"))
   },error=function(e){writeLines(conditionMessage(e),file.path(out,"ERROR.txt"));# preserve author rows without inventing sample-level results
    writecsv(d[apply(d[,seq_len(min(6,ncol(d))),drop=FALSE],1,function(z)any(clean(z)%in%targets)),], "author_target_rows.csv")
   });out<-old
  }
 }
 capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
},error=function(e){writeLines(conditionMessage(e),file.path(out,"ERROR.txt"));message(conditionMessage(e));quit(status=1)})
