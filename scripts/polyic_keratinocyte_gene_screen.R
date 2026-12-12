library(GEOquery)
library(limma)
library(edgeR)
library(AnnotationDbi)
library(org.Hs.eg.db)
acc <- commandArgs(TRUE)[1]
dir.create("results",showWarnings=FALSE)
p <- pData(getGEO(acc,GSEMatrix=TRUE,getGPL=FALSE)[[1]])
write.csv(p,"results/metadata.csv")
title <- as.character(p$title)
names(title) <- rownames(p)
panels <- list(GSN=c("GSN","ZNF750","KLF4","KDM1A","RCOR1","YBX1"),PRR=c("TLR3","IFIH1","DDX58","EIF2AK2","AIM2","CGAS","TMEM173","MAVS","TICAM1"),IFN=c("IFNB1","IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","STAT1","STAT2","IRF7","CXCL10","RSAD2"),inflammation=c("IL6","CXCL8","IL15","IL23A","IL36G","IL1B","TNF","CCL5","CCL20","CXCL1","NFKBIA","TNFAIP3","PTGS2"),ISR=c("ATF4","DDIT3","PPP1R15A","ASNS","TRIB3","CHAC1","ATF3","SESN2","SLC7A11","CEBPB","PSAT1","PHGDH","EIF2AK2","EIF2AK3","EIF2S1","PPP1R15B"),UPR=c("HSPA5","HSP90B1","DNAJB9","EDEM1","HERPUD1","PDIA4","PDIA6","CANX","CALR","XBP1","ERN1","ATF6","SEL1L","DERL1"),differentiation=c("KRT5","KRT14","KRT1","KRT10","IVL","FLG","LOR","DSG1","TGM1","SPINK5","ZNF750","KLF4"),actin=c("GSN","CFL1","PFN1","ACTB","ACTG1","CAPG","LIMK1","SSH1","ARPC2","VASP"))
if(acc=="GSE248486"){
  file <- "GSE248486_Ye-ZNF750i-Normalized_counts.txt.gz"
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE248nnn/GSE248486/suppl/",file),file,mode="wb")
  d <- read.delim(gzfile(file),check.names=FALSE)
  print(names(d)); print(head(d)); print(p[,grep("title|description|data_processing|characteristics",names(p)),drop=FALSE])
  write.csv(data.frame(column=names(d)), "results/supplement_columns.csv",row.names=FALSE)
  canon <- function(z) tolower(gsub("[^a-zA-Z0-9]","",z))
  j <- match(canon(title),canon(names(d)))
  if(anyNA(j)) j <- match(canon(rownames(p)),canon(names(d)))
  stopifnot(!anyNA(j),!anyDuplicated(j),nrow(d)>1000)
  x <- as.matrix(d[,j,drop=FALSE]); storage.mode(x)<-"double"
  stopifnot(all(is.finite(x)),all(x>=0))
  colnames(x)<-rownames(p)
  ids <- as.character(d[[1]])
  rownames(x)<-make.unique(ids)
  if(mean(grepl("^ENSG",ids))>.8) symbols <- mapIds(org.Hs.eg.db,keys=sub("\\..*$","",ids),keytype="ENSEMBL",column="SYMBOL",multiVals="first")
  else if(mean(grepl("^[0-9]+$",ids))>.8) symbols <- mapIds(org.Hs.eg.db,keys=ids,keytype="ENTREZID",column="SYMBOL",multiVals="first")
  else symbols <- ids
  print(summary(as.vector(x)))
  g <- factor(ifelse(grepl("^ZNF750i",title),"treated",ifelse(grepl("^CTLi",title),"control",NA)),levels=c("control","treated"))
  stopifnot(!anyNA(g),all(table(g)==3))
  # Exploratory log-normalized-count analysis only; never treat as raw counts.
  keep <- rowSums(x>=1)>=3
  m <- log2(x[keep,,drop=FALSE]+1); symbols <- symbols[keep]
  design <- model.matrix(~g)
  fits <- list(primary=list(fit=eBayes(lmFit(m,design),trend=TRUE,robust=TRUE),coef=2))
  writeLines("Exploratory limma-trend on author-labelled normalized counts, log2(x+1); verify author normalization and scale before interpreting.", "results/method_warning.txt")
} else if(acc=="GSE129346"){
  file <- paste0(acc,"_raw_counts_GRCh38.p13_NCBI.tsv.gz")
  if(acc=="GSE248486") { print(p[,intersect(c("title","supplementary_file","characteristics_ch1"),names(p)),drop=FALSE]); print(getGEOSuppFiles(acc,fetch_files=FALSE)); }
  download.file(paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=",acc,"&format=file&file=",file),file,mode="wb",quiet=TRUE)
  d <- read.delim(gzfile(file),check.names=FALSE)
  stopifnot(nrow(d)>1000,all(rownames(p) %in% names(d)))
  x <- as.matrix(d[,rownames(p)])
  stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)))
  rownames(x)<-as.character(d[[1]])
  symbols <- mapIds(org.Hs.eg.db,keys=rownames(x),keytype="ENTREZID",column="SYMBOL",multiVals="first")
  if(acc=="GSE129346") {
    g <- ifelse(grepl("^Control",title,ignore.case=TRUE),"control",ifelse(grepl("^PLC",title,ignore.case=TRUE),"treated",NA))
  } else {
    g <- ifelse(grepl("ZNF750",title,ignore.case=TRUE),"treated",ifelse(grepl("CTL|CTR|control",title,ignore.case=TRUE),"control",NA))
  }
  stopifnot(!anyNA(g),all(table(g)==3))
  g <- factor(g,levels=c("control","treated"))
  design <- model.matrix(~g)
  y <- DGEList(x)
  y <- calcNormFactors(y[filterByExpr(y,design),,keep.lib.sizes=FALSE])
  v <- voom(y,design,plot=FALSE)
  m <- v$E
  symbols <- symbols[rownames(m)]
  fit <- eBayes(lmFit(v,design),robust=TRUE)
  fits <- list(primary=list(fit=fit,coef=2))
  if(acc=="GSE129346"){
    donor <- sub(".*([123])$","\\1",title)
    if(all(donor %in% c("1","2","3")) && all(table(donor,g)==1)){
      des <- model.matrix(~factor(donor)+g)
      vv <- voom(y,des,plot=FALSE)
      fits$label_matched_sensitivity <- list(fit=eBayes(lmFit(vv,des),robust=TRUE),coef=ncol(des))
    }
  }
} else {
  es <- getGEO(acc,GSEMatrix=TRUE,getGPL=TRUE)[[1]]
  m <- exprs(es)
  fd <- fData(es)
  col <- grep("^gene.?symbol$|^symbol$|^gene symbol",names(fd),ignore.case=TRUE,value=TRUE)[1]
  if(is.na(col)) stop(paste("No symbol field:",paste(names(fd),collapse=";")))
  symbols <- trimws(as.character(fd[[col]]))
  symbols[grepl("///|;",symbols)] <- NA
  if(acc=="GSE32685"){
    g <- ifelse(grepl("ZNF750",title,ignore.case=TRUE),"treated",ifelse(grepl("control",title,ignore.case=TRUE),"control",NA))
    keep <- !is.na(g)
    m <- m[,keep,drop=FALSE]; g <- factor(g[keep],levels=c("control","treated"))
    stopifnot(all(table(g)==2))
    if(quantile(m,.99,na.rm=TRUE)>50) m <- log2(pmax(m,1))
    design <- model.matrix(~g)
    fits <- list(primary=list(fit=eBayes(lmFit(m,design),robust=TRUE),coef=2))
  } else {
    keep <- !grepl("HPV",title,ignore.case=TRUE)
    m <- m[,keep,drop=FALSE]; t <- title[keep]
    g <- ifelse(grepl("unstimulated",t,ignore.case=TRUE),"zero",ifelse(grepl("24 hr",t,ignore.case=TRUE),"h24",ifelse(grepl("4 hr",t,ignore.case=TRUE),"h4",NA)))
    donor <- trimws(sub(",.*$","",t))
    stopifnot(!anyNA(g),length(unique(donor))==4,all(table(donor,g)==1))
    design <- model.matrix(~0+factor(g)+factor(donor))
    colnames(design)[1:3] <- levels(factor(g))
    colnames(design) <- make.names(colnames(design),unique=TRUE)
    fit <- contrasts.fit(lmFit(m,design),makeContrasts(h4-zero,h24-zero,levels=design))
    fit <- eBayes(fit,robust=TRUE)
    fits <- list(h4=list(fit=fit,coef=1),h24=list(fit=fit,coef=2))
  }
}
print(data.frame(sample=colnames(m),group=g)); print(summary(as.vector(m))); print(cor(m,use="pairwise.complete.obs")); print(summary(prcomp(t(m),scale.=FALSE)))
write.csv(data.frame(id=rownames(m),symbol=as.character(symbols),m,check.names=FALSE),"results/expression.csv",row.names=FALSE)
for(nm in names(fits)){
  z <- fits[[nm]]
  tab <- topTable(z$fit,coef=z$coef,number=Inf,sort.by="none")
  tab$symbol <- as.character(symbols[match(rownames(tab),rownames(m))])
  write.csv(tab,paste0("results/",nm,"_all.csv"))
  target <- tab[!is.na(tab$symbol)&tab$symbol %in% unlist(panels),]
  write.csv(target,paste0("results/",nm,"_panel.csv"))
  print(target[,c("symbol","logFC","P.Value","adj.P.Val")])
  # Choose the highest average-expression representative, not the most significant probe.
  tt <- tab[!is.na(tab$symbol)&nzchar(tab$symbol)&is.finite(tab$t),]
  tt <- tt[order(tt$AveExpr,decreasing=TRUE),]; tt <- tt[!duplicated(tt$symbol),]
  stat <- setNames(tt$t,tt$symbol)
  idx <- lapply(panels,function(a) which(names(stat)%in%a))
  idx <- idx[lengths(idx)>=3]
  cam <- cameraPR(stat,idx,use.ranks=TRUE)
  write.csv(cam,paste0("results/",nm,"_pathways.csv"))
  print(cam)
}
capture.output(sessionInfo(),file="results/sessionInfo.txt")
