suppressPackageStartupMessages({library(edgeR);library(limma);library(org.Hs.eg.db);library(AnnotationDbi)})
options(stringsAsFactors=FALSE)
out<-"out"
readm<-function(f)read.csv(f,check.names=FALSE)
syms<-function(ids){
 ids<-sub("\\.[0-9]+$","",ids)
 if(mean(grepl("^ENSG[0-9]+$",ids))>.8) return(unname(mapIds(org.Hs.eg.db,keys=ids,keytype="ENSEMBL",column="SYMBOL",multiVals="first")))
 if(mean(grepl("^[0-9]+$",ids))>.8) return(unname(mapIds(org.Hs.eg.db,keys=ids,keytype="ENTREZID",column="SYMBOL",multiVals="first")))
 if(mean(grepl("^[A-Za-z][A-Za-z0-9.-]*$",ids))>.8)return(toupper(ids))
 stop("unrecognized gene identifiers")
}
panels<-list(IFN=c("IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","OAS2","OAS3","RSAD2","STAT1","STAT2","IRF7","CXCL10"),PRR=c("TLR3","DDX58","IFIH1","EIF2AK2","MAVS","TICAM1","TBK1","IRF3"),ISR=c("ATF4","DDIT3","ASNS","TRIB3","CHAC1","ATF3","SLC7A11","PSAT1","PHGDH","PPP1R15A"),NFkB=c("NFKBIA","TNFAIP3","IL6","CXCL8","CCL20","CXCL1","CXCL2","CCL5","IL36G","TNF","ICAM1","PTGS2"),RSR=c("MAP3K20","MAPK14","MAPK8","MAPK9","JUN","FOS","ATF3","DUSP1","DUSP10","GADD45A","GADD45B"),PP1=c("PPP1R12C","PPP1R15A","PPP1R15B","PPP1CA","PPP1CB","PPP1CC","EIF2S1","EIF2AK2","EIF2AK3","EIF2AK4","EIF2AK1"),SG=c("G3BP1","G3BP2","TIA1","TIAL1","UBAP2L","CAPRIN1","DDX3X","PABPC1"))
target<-unique(c(unlist(panels),"GSN","IFNB1","IL23A","IL12B","IL36RN","IL1B","RNASEL","XBP1","HSPA5","ATF6","ERN1","CASP3","CASP8","BAX","BCL2","ZNF750","KLF4","KDM1A","CFL1"))
fit<-function(x,m,design,cs,prefix){
 stopifnot(nrow(m)==ncol(x),all(m$gsm==colnames(x)),all(is.finite(x)),all(x>=0),qr(design)$rank==ncol(design),nrow(design)-ncol(design)>=2)
 gene<-syms(rownames(x))
 y<-DGEList(x,genes=data.frame(gene=gene))
 keep<-filterByExpr(y,design=design)
 y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);v<-voom(y,design,plot=FALSE)
 f<-eBayes(contrasts.fit(lmFit(v,design),cs),robust=TRUE)
 write.csv(m,file.path(out,paste0(prefix,"_samples.csv")),row.names=FALSE)
 write.csv(data.frame(gsm=m$gsm,library=y$samples$lib.size,norm_factor=y$samples$norm.factors),file.path(out,paste0(prefix,"_qc.csv")),row.names=FALSE)
 write.csv(v$E,file.path(out,paste0(prefix,"_logCPM.csv")))
 for(k in seq_len(ncol(cs))){
  nm<-paste(prefix,colnames(cs)[k],sep="_")
  t<-topTable(f,coef=k,number=Inf,sort.by="none",confint=TRUE);t$id<-rownames(t)
  write.csv(t,file.path(out,paste0(nm,"_all.csv")),row.names=FALSE)
  tt<-t[!is.na(t$gene)&nzchar(t$gene),];tt<-tt[order(tt$AveExpr,decreasing=TRUE),];tt<-tt[!duplicated(tt$gene),]
  write.csv(tt[tt$gene%in%target,],file.path(out,paste0(nm,"_targets.csv")),row.names=FALSE)
  stat<-setNames(tt$t,tt$gene);idx<-lapply(panels,function(g)which(names(stat)%in%g));idx<-idx[lengths(idx)>=3]
  if(length(idx))write.csv(cameraPR(stat,idx,use.ranks=TRUE),file.path(out,paste0(nm,"_camera.csv")))
 }
}
safe<-function(label,fn){tryCatch(fn(),error=function(e){cat(label,conditionMessage(e),"\n");writeLines(conditionMessage(e),file.path(out,paste0(label,"_BLOCKER.txt")))})}
sg<-function(){
 m<-readm("out/GSE173953_metadata.csv");d<-readm("out/sg_counts.csv")
 x<-as.matrix(d[,-1]);rownames(x)<-d[[1]]
 stopifnot(nrow(m)==25,all(m$gsm%in%colnames(x)))
 cell<-toupper(m[["char_cell line"]]);gt<-toupper(m[["char_genotype"]]);tr<-tolower(m[["char_treatment"]])
 m$genotype<-ifelse(grepl("MAVS.*KO",gt),"TKO",ifelse(grepl("G3BP1.*KO.*G3BP2.*KO",gt),"DKO",ifelse(grepl("^WT$|wild.type",gt),"WT",NA)))
 m$stim<-ifelse(grepl("mock",tr),"mock",ifelse(grepl("dsrna",tr),"dsRNA",NA))
 m$hour<-ifelse(grepl("24\\s*h",tr),24,ifelse(grepl("6\\s*h",tr),6,ifelse(grepl("4\\s*h",tr),4,NA)))
 m$batch<-ifelse(grepl("^A_|^B_",m$title),"late","early")
 m$cell<-cell
 write.csv(m[,c("gsm","title","cell","genotype","stim","hour","batch","char_treatment","char_genotype")],file.path(out,"sg_classification.csv"),row.names=FALSE)
 for(cl in unique(cell)){
  for(b in unique(m$batch)){
   q<-m[m$cell==cl&m$batch==b&!is.na(m$genotype)&!is.na(m$stim),]
   if(!nrow(q))next
   # Primary: contrast genotypes at each explicit time, avoid assuming missing mock times or cross-batch longitudinal equivalence.
   for(h in unique(na.omit(q$hour))){
    safe(paste("SG",cl,b,h,sep="_"),function(){
     z<-q[q$stim=="dsRNA"&q$hour==h&!is.na(q$hour)&q$genotype%in%c("WT","DKO"),]
     if(!all(c("WT","DKO")%in%z$genotype)||any(table(z$genotype)<2))return()
     z$group<-factor(z$genotype,levels=c("WT","DKO"))
     de<-model.matrix(~0+group,z);colnames(de)<-levels(z$group)
     fit(x[,z$gsm,drop=FALSE],z,de,makeContrasts(DKOvsWT=DKO-WT,levels=de),paste("SG",cl,b,h,sep="_"))
    })
   }
   safe(paste("SG",cl,b,"factorial",sep="_"),function(){
    z<-q[q$genotype%in%c("WT","DKO"),];hs<-unique(na.omit(z$hour[z$stim=="dsRNA"]))
    if(length(hs)!=1)return()
    z<-z[z$stim=="mock"|(!is.na(z$hour)&z$hour==hs),]
    z$group<-factor(paste(z$genotype,z$stim,sep="_"))
    need<-c("WT_mock","WT_dsRNA","DKO_mock","DKO_dsRNA")
    if(!all(need%in%z$group)||any(table(z$group)<2))return()
    de<-model.matrix(~0+group,z);colnames(de)<-levels(z$group)
    cs<-makeContrasts(WTresponse=WT_dsRNA-WT_mock,DKOresponse=DKO_dsRNA-DKO_mock,basal=DKO_mock-WT_mock,challenged=DKO_dsRNA-WT_dsRNA,interaction=(DKO_dsRNA-DKO_mock)-(WT_dsRNA-WT_mock),levels=de)
    fit(x[,z$gsm,drop=FALSE],z,de,cs,paste("SG",cl,b,"factorial",sep="_"))
   })
  }
 }
 safe("SG_U2OS_late_MAVS_and_time",function(){
 z<-m[m$cell=="U2OS"&m$batch=="late"&m$stim=="dsRNA",];z$group<-factor(paste0(z$genotype,z$hour));stopifnot(all(table(z$group)==3),setequal(levels(z$group),c("DKO6","DKO24","TKO6")))
 de<-model.matrix(~0+group,z);colnames(de)<-levels(z$group)
 fit(x[,z$gsm,drop=FALSE],z,de,makeContrasts(MAVSloss6=TKO6-DKO6,latevs6=DKO24-DKO6,levels=de),"SG_U2OS_late")
 })
}
rn<-function(acc){
 m<-readm(file.path(out,paste0(acc,"_metadata.csv")))
 # Match sample columns only by exact GSM or explicit lab description, never column order.
 canon<-function(s)tolower(gsub("[^a-zA-Z0-9]","",s))
 fs<-list.files(out,pattern=paste0("^",acc,"_.*\\.csv\\.csv$"),full.names=TRUE)
 if(!length(fs))stop("no author count CSV found")
 for(f in fs){
  safe(basename(f),function(){
   d<-readm(f);cn<-canon(names(d))
   ids<-lapply(seq_len(nrow(m)),function(i){
    v<-c(m$gsm[i],if("description"%in%names(m))sub(" \\|.*$","",m$description[i]) else "",m$title[i])
    v<-canon(v[!is.na(v)&nzchar(v)]);which(cn%in%v)
   })
   ok<-lengths(ids)==1
   if(sum(ok)<4)stop(paste("Insufficient exact sample-column matches",sum(ok),paste(names(d),collapse="|")))
   z<-m[ok,];j<-unlist(ids[ok]);stopifnot(!anyDuplicated(j))
   idcol<-which(cn%in%c("geneid","gene","ensemblgeneid","ensembl","geneidentifier","unnamed0","id","x"))
   if(length(idcol)!=1){idcol<-which(vapply(d,function(v)mean(grepl("^ENSG[0-9]+(\\.[0-9]+)?$",as.character(v)))>.8,logical(1)))}
   if(length(idcol)!=1)stop("Ambiguous gene identifier column")
   x<-as.matrix(d[,j,drop=FALSE]);storage.mode(x)<-"double";rownames(x)<-as.character(d[[idcol]]);colnames(x)<-z$gsm
   stopifnot(!anyDuplicated(rownames(x)),all(is.finite(x)),all(x>=0))
   t<-tolower(z$title)
   z$genotype<-ifelse(grepl("rnase.?l.?ko",t),"KO",ifelse(grepl("\\bwt\\b",t),"WT",NA))
   z$stim<-ifelse(grepl("poly.?i.?c",t),"PIC",ifelse(grepl("none|untreated|lipofectamine",t),"mock",ifelse(grepl("25a|2-5a",t),"A25",NA)))
   write.csv(z,file.path(out,paste0(basename(f),"_matched.csv")),row.names=FALSE)
   z<-z[!is.na(z$genotype)&!is.na(z$stim),]
   z$group<-factor(paste(z$genotype,z$stim,sep="_"))
   z<-z[z$stim%in%c("mock","PIC"),];z$group<-droplevels(z$group)
   need<-c("WT_mock","WT_PIC","KO_mock","KO_PIC")
   if(!all(need%in%z$group)||any(table(z$group)<2)){
     z<-z[z$genotype=="WT",];z$group<-droplevels(z$group)
     if(!all(c("WT_mock","WT_PIC")%in%z$group)||any(table(z$group)<2))stop("No replicated PolyIC contrast in this count table")
     de<-model.matrix(~0+group,z);colnames(de)<-levels(z$group)
     fit(x[,z$gsm,drop=FALSE],z,de,makeContrasts(WTresponse=WT_PIC-WT_mock,levels=de),sub("\\.csv\\.csv$","",basename(f)))
     return()
   }
   de<-model.matrix(~0+group,z);colnames(de)<-levels(z$group)
   cs<-makeContrasts(WTresponse=WT_PIC-WT_mock,KOresponse=KO_PIC-KO_mock,basal=KO_mock-WT_mock,challenged=KO_PIC-WT_PIC,interaction=(KO_PIC-KO_mock)-(WT_PIC-WT_mock),levels=de)
   fit(x[,z$gsm,drop=FALSE],z,de,cs,sub("\\.csv\\.csv$","",basename(f)))
  })
 }
}
arg<-commandArgs(TRUE)[1];if(arg=="sg")sg() else rn(arg)
writeLines(capture.output(sessionInfo()),file.path(out,paste0(arg,"_sessionInfo.txt")))
