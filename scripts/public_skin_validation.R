# Genome-wide public data analyses. No study-specific candidate lists.
source("R/common.R"); source("R/bulk.R")
options(timeout=600)
root<-"results";dir.create(root,showWarnings=FALSE)
put<-function(a,p)write.table(a,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
getfile<-function(acc,file){
  u<-paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",sub("[0-9]{3}$","nnn",acc),"/",acc,"/suppl/",file)
  p<-file.path(tempdir(),file);message(u);download.file(u,p,mode="wb",method="libcurl")
  message("MD5 ",tools::md5sum(p));p
}
canon<-function(x)tolower(gsub("[^a-zA-Z0-9]","",x))
gene_map<-function(ids){
  k<-if(mean(grepl("^ENSG",ids))>.8)"ENSEMBL" else if(mean(grepl("^[0-9]+$",ids))>.8)"ENTREZID" else "SYMBOL"
  if(k=="SYMBOL")return(ids)
  ids<-if(k=="ENSEMBL")sub("\\.[0-9]+$","",ids) else ids
  db<-org.Hs.eg.db::org.Hs.eg.db
  valid<-intersect(unique(ids),AnnotationDbi::keys(db,keytype=k))
  if(!length(valid))return(rep(NA_character_,length(ids)))
  m<-AnnotationDbi::mapIds(db,valid,"SYMBOL",keytype=k,multiVals="asNA")
  unname(m[ids])
}
enrich<-function(z,out,sy){
  z$symbol<-sy;put(z,file.path(out,"mapped_differential.tsv"))
  tryCatch({
    a<-z[is.finite(z$stat)&!is.na(z$symbol)&nzchar(z$symbol),]
    # exclude ambiguous duplicated symbols rather than select on outcome
    a<-a[!duplicated(a$symbol)&!duplicated(a$symbol,fromLast=TRUE),]
    stopifnot(nrow(a)>100)
    h<-msigdbr::msigdbr(species="Homo sapiens",collection="H")
    re<-msigdbr::msigdbr(species="Homo sapiens",collection="C2",subcollection="CP:REACTOME")
    sets<-c(split(h$gene_symbol,h$gs_name),split(re$gene_symbol,re$gs_name))
    set.seed(42)
    g<-as.data.frame(fgsea::fgseaMultilevel(sets,sort(setNames(a$stat,a$symbol),decreasing=TRUE),minSize=10,maxSize=500,eps=1e-8,BPPARAM=BiocParallel::SerialParam()))
    g$leadingEdge<-vapply(g$leadingEdge,paste,character(1),collapse=";")
    put(g,file.path(out,"gsea.tsv"));writeLines(unique(c(h$db_version,re$db_version)),file.path(out,"msigdb_version.txt"))
  },error=function(e)writeLines(conditionMessage(e),file.path(out,"gsea_error.txt")))
}
qc<-function(x,group,out){
  p<-prcomp(t(x),center=TRUE,scale.=FALSE)
  put(data.frame(sample=colnames(x),group,PC1=p$x[,1],PC2=p$x[,2]),file.path(out,"pca.tsv"))
  put(data.frame(sample=colnames(x),cor(x),check.names=FALSE),file.path(out,"correlation.tsv"))
  writeLines(as.character(summary(p)$importance[2,1:2]),file.path(out,"pca_variance.txt"))
}
geo_meta<-function(acc){
  es<-GEOquery::getGEO(acc,GSEMatrix=TRUE,getGPL=FALSE)[[1]]
  Biobase::pData(es)
}
readcounts<-function(acc,file,gsm,titles,out){
  f<-getfile(acc,file)
  a<-data.table::fread(f,data.table=FALSE,check.names=FALSE)
  writeLines(c(paste("MD5",tools::md5sum(f)),paste("columns",paste(names(a),collapse=" | "))),file.path(out,"input.txt"))
  print(names(a));print(utils::head(a,2))
  meta<-tryCatch(geo_meta(acc),error=function(e)NULL)
  if(!is.null(meta)&&all(gsm%in%rownames(meta)))meta<-meta[gsm,,drop=FALSE] else meta<-NULL
  cn<-canon(names(a))
  idx<-vapply(seq_along(gsm),function(i){
    al<-c(gsm[i],titles[i])
    if(!is.null(meta))for(k in intersect(c("title","description","geo_accession"),names(meta)))al<-c(al,as.character(meta[i,k]))
    if(acc=="GSE171170")al<-c(al,paste0(sub("^[0-9]+_","",titles[i]),"_S",i),paste0("S",i))
    al<-unique(canon(al[!is.na(al)&nzchar(al)]))
    # remove standard extensions/path from count column names
    clean<-canon(sub("\\.(bam|sam|txt|tsv)(\\.gz)?$","",basename(names(a)),ignore.case=TRUE))
    hits<-which(cn%in%al|clean%in%al)
    if(length(hits)!=1L)stop("Unresolved count header for ",gsm[i],": ",paste(al,collapse=" | "))
    hits
  },integer(1))
  stopifnot(!anyDuplicated(idx))
  ic<-grep("^(geneid|gene_id|gene|ensembl_gene_id|id|gene_id_version)$",names(a),ignore.case=TRUE)
  if(length(ic)!=1)ic<-setdiff(1L,idx)
  stopifnot(length(ic)==1)
  ids<-as.character(a[[ic]])
  x<-as.matrix(a[,idx,drop=FALSE]);stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0),all(x==floor(x)),!anyDuplicated(ids),all(nzchar(ids)))
  colnames(x)<-gsm;rownames(x)<-ids
  put(data.frame(sample=gsm,title=titles,count_column=names(a)[idx]),file.path(out,"sample_mapping.tsv"))
  x
}
fit_counts<-function(x,group,out,ref,contrasts,block=NULL){
  group<-factor(group,levels=c(ref,setdiff(unique(as.character(group)),ref)))
  d<-data.frame(group,row.names=colnames(x));if(!is.null(block))d$block<-factor(block)
  f<-if(is.null(block))~group else ~block+group
  design<-model.matrix(f,d);stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
  put(data.frame(sample=rownames(d),d),file.path(out,"metadata.tsv"))
  y<-edgeR::DGEList(x);keep<-edgeR::filterByExpr(y,design=design);stopifnot(sum(keep)>100)
  y<-edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
  put(data.frame(sample=colnames(x),raw_library=colSums(x),detected=colSums(x>0)),file.path(out,"library_qc.tsv"))
  v<-limma::voom(y,design,plot=FALSE);qc(v$E,group,out)
  fit<-limma::lmFit(v,design)
  for(g in contrasts){
    o<-file.path(out,g);dir.create(o,showWarnings=FALSE)
    z<-limma::topTable(limma::eBayes(fit),coef=match(paste0("group",g),colnames(design)),number=Inf,sort.by="none",confint=TRUE)
    zz<-data.frame(gene_id=rownames(z),log2FC=z$logFC,CI_low=z$CI.L,CI_high=z$CI.R,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val,mean=z$AveExpr)
    put(zz,file.path(o,"differential.tsv"));enrich(zz,o,gene_map(zz$gene_id))
  }
  put(data.frame(gene_id=rownames(v$E),v$E,check.names=FALSE),file.path(out,"log_expression.tsv"))
}
run274<-function(out){
  gsm<-paste0("GSM",8452907:8452922);titles<-paste(rep(c("Healthy","Psoriasis"),each=8),rep(1:8,2),sep=", ")
  x<-readcounts("GSE274560","GSE274560_merged_gene_counts.txt.gz",gsm,titles,out)
  fit_counts(x,rep(c("healthy","psoriasis"),each=8),out,"healthy","psoriasis")
}
run171<-function(out){
  gsm<-paste0("GSM",5220261:5220278)
  titles<-c(paste0(1:3,"_C",1:3,"_",1:3),paste0(4:6,"_TW",1:3,"_",4:6),paste0(7:9,"_TNF_",1:3,"_",7:9),paste0(10:12,"_IL_17_",1:3,"_",10:12),paste0(13:15,"_TWposTNF_",1:3,"_",13:15),paste0(16:18,"_TWposIL_17_",1:3,"_",16:18))
  x<-readcounts("GSE171170","GSE171170_All_Counts.tsv.gz",gsm,titles,out)
  groups<-c("control","TWEAK","TNF","IL17","TWEAK_TNF","TWEAK_IL17")
  writeLines("Triplicates are cultures, donor independence not established; exploratory condition-only fit.",file.path(out,"design_caveat.txt"))
  fit_counts(x,rep(groups,each=3),out,"control",groups[-1])
}
run326<-function(out){
  es<-GEOquery::getGEO("GSE32685",GSEMatrix=TRUE,getGPL=FALSE)[[1]]
  x<-Biobase::exprs(es);md<-Biobase::pData(es);gsm<-paste0("GSM",811193:811198)
  stopifnot(all(gsm%in%colnames(x)),all(gsm%in%rownames(md)))
  titles<-as.character(md[gsm,"title"]);stopifnot(identical(titles,paste0("Keratinocytes_",rep(c("control","Klf4i","ZNF750i"),each=2),"_rep",rep(1:2,3))))
  x<-x[,gsm];stopifnot(all(is.finite(x)),max(x)<35)
  group<-factor(rep(c("control","KLF4_KD","ZNF750_KD"),each=2),levels=c("control","KLF4_KD","ZNF750_KD"))
  d<-model.matrix(~group);qc(x,group,out)
  put(data.frame(sample=gsm,title=titles,group),file.path(out,"metadata.tsv"))
  db<-hgu133plus2.db::hgu133plus2.db
  sy<-AnnotationDbi::mapIds(db,rownames(x),"SYMBOL",keytype="PROBEID",multiVals="asNA")
  ix<-order(rowMeans(x),decreasing=TRUE);ix<-ix[!is.na(sy[ix])&nzchar(sy[ix])];ix<-ix[!duplicated(sy[ix])]
  fit<-limma::eBayes(limma::lmFit(x,d),trend=TRUE)
  for(i in 2:3){
    o<-file.path(out,levels(group)[i]);dir.create(o)
    z<-limma::topTable(fit,coef=i,number=Inf,sort.by="none",confint=TRUE)
    zz<-data.frame(gene_id=rownames(z),symbol=unname(sy[rownames(z)]),log2FC=z$logFC,CI_low=z$CI.L,CI_high=z$CI.R,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val,mean=z$AveExpr)
    put(zz,file.path(o,"all_probes.tsv"))
    zz<-zz[match(rownames(x)[ix],zz$gene_id),];zz$padj<-p.adjust(zz$pvalue,"BH")
    put(zz,file.path(o,"differential.tsv"));enrich(zz,o,zz$symbol)
  }
  writeLines("Author RMA log2; biological duplicate per group, no verified pairing. Highest average expression probe chosen before contrast; all probes retained.",file.path(out,"method.txt"))
}
run173<-function(out){
  f<-getfile("GSE173706","GSE173706_RAW.tar")
  ls<-untar(f,list=TRUE);stopifnot(!any(grepl("(^/|\\.\\.)",ls)))
  td<-tempfile();dir.create(td);untar(f,exdir=td)
  fs<-list.files(td,pattern="\\.csv(\\.gz)?$",recursive=TRUE,full.names=TRUE);stopifnot(length(fs)==33)
  # Provisional marker-based labeling, independent of downstream outcome genes.
  marks<-list(basal=c("KRT5","KRT14","TP63","COL17A1","ITGA6"),spinous=c("KRT1","KRT10","DSG1","DSC1"),granular=c("LOR","FLG","FLG2","KLK7","CASP14"))
  epi<-unique(unlist(marks));other<-c("PTPRC","CD3D","COL1A1","DCN","PECAM1","VWF","PMEL","MLANA")
  pb<-list();met<-list();qcrows<-list()
  for(p in fs){
    nm<-sub("^GSM[0-9]+_","",basename(p));nm<-sub("\\.csv(\\.gz)?$","",nm)
    cond<-sub("-.*","",nm);donor<-sub("^[^-]+-","",nm)
    stopifnot(cond%in%c("NS","PN","PP"))
    a<-data.table::fread(p,data.table=FALSE,check.names=FALSE)
    ids<-as.character(a[[1]]);x<-as.matrix(a[,-1,drop=FALSE]);rm(a)
    stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0),all(x==floor(x)),!anyDuplicated(ids))
    rownames(x)<-ids
    stopifnot(sum(epi%in%ids)>=10)
    lib<-colSums(x);det<-colSums(x>0);mt<-colSums(x[grepl("^MT-",ids),,drop=FALSE])/pmax(lib,1)
    ok<-lib>=500&det>=200&mt<=.2
    score<-function(g){g<-intersect(g,ids);stopifnot(length(g)>=2);colMeans(log1p(sweep(x[g,,drop=FALSE],2,pmax(lib,1),"/")*1e4))}
    sc<-sapply(marks,score);ep<-apply(sc,1,max);non<-score(other)
    state<-colnames(sc)[max.col(sc,ties.method="first")]
    sorted<-t(apply(sc,1,sort,decreasing=TRUE))
    valid<-ok&ep>1&ep>non+.5&(sorted[,1]-sorted[,2]>.25)
    for(s in names(marks)){
      j<-which(valid&state==s);id<-paste(nm,s,sep="_")
      qcrows[[id]]<-data.frame(sample=nm,donor=donor,condition=cond,state=s,n_cells=length(j),total_cells=ncol(x),pass_qc=sum(ok))
      if(length(j)>=30){
        pb[[id]]<-rowSums(x[,j,drop=FALSE]);met[[id]]<-data.frame(sample=id,donor=donor,condition=cond,state=s,n_cells=length(j))
      }
    }
    rm(x);gc()
  }
  md<-do.call(rbind,met);put(do.call(rbind,qcrows),file.path(out,"cell_composition.tsv"));put(md,file.path(out,"pseudobulk_metadata.tsv"))
  ids<-Reduce(intersect,lapply(pb,names));stopifnot(length(ids)>1000)
  x<-sapply(pb,function(z)z[ids])
  # Repeated biopsies with apparent related donor labels: exclude ambiguous duplicate suffixes, no inferred patient identity.
  amb<-c("30696V3","6215A","6215B")
  md<-md[!md$donor%in%amb,];x<-x[,md$sample,drop=FALSE]
  put(data.frame(gene_id=rownames(x),x,check.names=FALSE),file.path(out,"pseudobulk_counts.tsv"))
  writeLines("Exploratory marker-based states, not author annotation; possible misclassification and doublets; excludes ambiguous repeated IDs 30696V3, 6215A/B. No per-cell tests. NS healthy, PP lesional, PN nonlesional. State-specific contrasts, not a formal disease-by-state test.",file.path(out,"method.txt"))
  status<-list()
  for(s in names(marks))for(pair in c(FALSE,TRUE)){
    o<-file.path(out,paste0(s,if(pair)"_PP_vs_PN" else "_PP_vs_NS"));dir.create(o)
    status[[basename(o)]]<-tryCatch({
      m<-md[md$state==s&md$condition%in%if(pair)c("PP","PN") else c("PP","NS"),]
      if(pair){t<-table(m$donor,m$condition);d<-rownames(t)[rowSums(t==1)==2];m<-m[m$donor%in%d,]}
      stopifnot(length(unique(m$condition))==2,min(table(m$condition))>=3,!anyDuplicated(paste(m$donor,m$condition)))
      fit_counts(x[,m$sample,drop=FALSE],m$condition,o,if(pair)"PN" else "NS","PP",if(pair)m$donor else NULL)
      "completed"
    },error=function(e)paste("ERROR",conditionMessage(e)))
  }
  put(data.frame(contrast=names(status),status=unlist(status)),file.path(out,"contrast_status.tsv"))
  if(!any(unlist(status)=="completed"))stop("No valid pseudobulk contrasts")
}
run254<-function(out){
  # This series deliberately includes physical cell multiplets. Inventory the author metadata first,
  # do not assign donor or singlet status from cell titles or FACS values alone.
  f<-getfile("GSE254707","GSE254707_geo_sub_scRNAseq_FACS_data.tsv.gz")
  h<-data.table::fread(f,nrows=5,data.table=FALSE);writeLines(c(paste("MD5",tools::md5sum(f)),paste("FACS columns",paste(names(h),collapse=" | "))),file.path(out,"metadata_schema.txt"))
  g<-getfile("GSE254707","GSE254707_geo_sub_scRNAseq_HLA_counts_final.tsv.gz")
  hh<-data.table::fread(g,nrows=1,data.table=FALSE);writeLines(c(paste("MD5",tools::md5sum(g)),paste("count columns",ncol(hh)),paste("first headers",paste(head(names(hh),20),collapse=" | "))),file.path(out,"count_schema.txt"))
  stop("Metadata inventory only: author singlet/multiplet and donor-to-cell mapping need manual validation before state-level pseudobulk")
}
status<-list()
accs<-c("GSE274560","GSE171170","GSE32685","GSE173706","GSE254707")
for(acc in accs){
  out<-file.path(root,acc);dir.create(out,showWarnings=FALSE)
  f<-switch(acc,GSE274560=run274,GSE171170=run171,GSE32685=run326,GSE173706=run173,GSE254707=run254)
  status[[acc]]<-tryCatch({f(out);"completed"},error=function(e)paste("ERROR",conditionMessage(e)))
  message(acc,": ",status[[acc]])
  put(data.frame(dataset=names(status),status=unlist(status)),file.path(root,"status.tsv"))
}
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
