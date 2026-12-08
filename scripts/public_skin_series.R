# Genome-wide public data analysis. No private targets or research notes.
source("R/common.R")
source("R/bulk.R")
options(timeout=240)
base <- "https://ftp.ncbi.nlm.nih.gov/geo"
root <- "results"; dir.create(root,showWarnings=FALSE)
put <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
getfile <- function(acc,file) {
  p<-tempfile(fileext=if(grepl("\\.gz$",file))".gz" else ".tar")
  url<-paste0(base,"/series/",sub("[0-9]{3}$","nnn",acc),"/",acc,"/suppl/",file)
  download.file(url,p,mode="wb",method="libcurl");message(url," MD5 ",tools::md5sum(p));p
}
meta <- function(acc) Biobase::pData(GEOquery::getGEO(acc,GSEMatrix=TRUE,getGPL=FALSE)[[1]])
canonical <- function(s) tolower(gsub("[^a-zA-Z0-9]","",s))
idsymbol <- function(ids) {
 db<-org.Hs.eg.db::org.Hs.eg.db
 key<-if(mean(grepl("^ENSG",ids))>.8)"ENSEMBL" else if(mean(grepl("^[0-9]+$",ids))>.8)"ENTREZID" else "SYMBOL"
 k<-if(key=="ENSEMBL")sub("\\.[0-9]+$","",ids) else ids
 valid<-intersect(k,AnnotationDbi::keys(db,keytype=key))
 m<-AnnotationDbi::mapIds(db,valid,"SYMBOL",keytype=key,multiVals="asNA")
 y<-unname(m[k])
 if(key=="SYMBOL"){
  miss<-is.na(y); aliases<-intersect(k[miss],AnnotationDbi::keys(db,keytype="ALIAS"))
  if(length(aliases)) {a<-AnnotationDbi::mapIds(db,aliases,"SYMBOL",keytype="ALIAS",multiVals="asNA");y[miss]<-unname(a[k[miss]])}
 }
 y
}
gsets<-NULL
enrich <- function(z,out,symbol,meanexp=NULL){
 z$symbol<-symbol
 put(z,file.path(out,"mapped_differential.tsv"))
 tryCatch({
  k<-is.finite(z$stat)&!is.na(symbol)&nzchar(symbol)
  a<-z[k,]; if(!is.null(meanexp)) a<-a[order(meanexp[k],decreasing=TRUE),] else a<-a[order(abs(a$stat),decreasing=TRUE),]
  a<-a[!duplicated(a$symbol),];stopifnot(nrow(a)>100)
  if(is.null(gsets)){
   h<-msigdbr::msigdbr(species="Homo sapiens",collection="H")
   re<-msigdbr::msigdbr(species="Homo sapiens",collection="C2",subcollection="CP:REACTOME")
   gsets<<-c(split(h$gene_symbol,h$gs_name),split(re$gene_symbol,re$gs_name),list(CUSTOM_ISR_TRANSCRIPTIONAL_PROXY=isr_signature))
   writeLines(unique(c(h$db_version,re$db_version)),file.path(root,"msigdb_version.txt"))
  }
  set.seed(42);r<-as.data.frame(fgsea::fgseaMultilevel(gsets,sort(setNames(a$stat,a$symbol),decreasing=TRUE),minSize=10,maxSize=500,eps=1e-8,BPPARAM=BiocParallel::SerialParam()))
  r$leadingEdge<-vapply(r$leadingEdge,paste,character(1),collapse=";")
  put(r,file.path(out,"gsea.tsv"))
 },error=function(e)writeLines(conditionMessage(e),file.path(out,"gsea_error.txt")))
}
countmatrix <- function(acc,file,gsm,group,out){
 p<-getfile(acc,file);a<-read.delim(p,check.names=FALSE,quote="",comment.char="")
 print(names(a));print(head(a,2))
 md<-meta(acc); stopifnot(all(gsm%in%rownames(md)))
 md<-md[gsm,,drop=FALSE]
 n<-canonical(names(a))
 strip<-function(x)canonical(gsub("Aligned.sortedByCoord.out.bam|\\.bam$|\\.counts$","",x,ignore.case=TRUE))
 cols<-vapply(seq_along(gsm),function(i){
  vals<-c(gsm[i],as.character(md$title[i]),if("description"%in%names(md))as.character(md$description[i]))
  vals<-unique(c(canonical(vals),strip(vals)));vals<-vals[nchar(vals)>1]
  hit<-which(n%in%vals|strip(names(a))%in%vals)
  if(length(hit)!=1 && acc=="GSE171170"){
   # File may use sample title or exact GEO description with sequencing suffix.
   pref<-sub("^[0-9]+_","",as.character(md$title[i]))
   hit<-which(n%in%c(canonical(pref),canonical(sub("_[0-9]+$","",pref))))
  }
  if(length(hit)!=1) stop("No unique verified column for ",gsm[i]," title=",md$title[i]," description=",if("description"%in%names(md))md$description[i])
  hit
 },integer(1))
 stopifnot(!anyDuplicated(cols),all(vapply(a[cols],is.numeric,logical(1))))
 ic<-setdiff(grep("^gene[._ ]?id$|^geneid$|^gene$|^ensembl|^id$|^symbol$",names(a),ignore.case=TRUE),cols)
 if(length(ic)!=1) ic<-setdiff(which(vapply(a,function(v) is.character(v)&&!anyDuplicated(v),logical(1))),cols)
 if(length(ic)!=1) stop("Ambiguous gene ID: ",paste(names(a)[ic],collapse="|"))
 x<-as.matrix(a[cols]);rownames(x)<-as.character(a[[ic]]);colnames(x)<-gsm
 stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)),!anyDuplicated(rownames(x)),all(colSums(x)>0))
 put(data.frame(sample=gsm,condition=group,source_column=names(a)[cols]),file.path(out,"sample_mapping.tsv"))
 x
}
fitcounts <- function(x,group,ref,out,block=NULL,contrasts=NULL){
 group<-factor(group); design<-if(is.null(block))model.matrix(~0+group) else model.matrix(~0+group+factor(block))
 colnames(design)[seq_len(nlevels(group))]<-levels(group)
 colnames(design)<-make.names(colnames(design),unique=TRUE)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
 y<-edgeR::DGEList(x);keep<-edgeR::filterByExpr(y,design=design)
 stopifnot(sum(keep)>100);y<-edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
 v<-limma::voom(y,design,plot=FALSE)
 matrix_qc(v$E,out,group)
 put(data.frame(sample=colnames(x),group,library_size=colSums(x),detected=colSums(x>0)),file.path(out,"library_qc.tsv"))
 if(is.null(contrasts))contrasts<-setNames(paste0(setdiff(levels(group),ref),"-",ref),setdiff(levels(group),ref))
 cm<-limma::makeContrasts(contrasts=unname(contrasts),levels=design)
 f<-limma::eBayes(limma::contrasts.fit(limma::lmFit(v,design),cm))
 sym<-idsymbol(rownames(v$E))
 for(i in seq_along(contrasts)){
  o<-file.path(out,names(contrasts)[i]);dir.create(o,showWarnings=FALSE)
  z<-limma::topTable(f,coef=i,number=Inf,sort.by="none",confint=TRUE)
  z<-data.frame(gene_id=rownames(z),log2FC=z$logFC,CI_L=z$CI.L,CI_R=z$CI.R,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val,mean_expression=z$AveExpr)
  put(z,file.path(o,"differential.tsv"));enrich(z,o,sym,z$mean_expression)
 }
 writeLines(c("edgeR TMM + limma-voom",paste("Design",paste(colnames(design),collapse=",")),paste("Contrasts",paste(contrasts,collapse=";"))),file.path(out,"method.txt"))
}
run274 <- function(out) {
 gsm<-paste0("GSM",8452907:8452922);g<-rep(c("healthy","lesional"),each=8)
 x<-countmatrix("GSE274560","GSE274560_merged_gene_counts.txt.gz",gsm,g,out)
 fitcounts(x,g,"healthy",out)
}
run171 <- function(out) {
 gsm<-paste0("GSM",5220261:5220278);g<-rep(c("control","TWEAK","TNF","IL17","TWEAK_TNF","TWEAK_IL17"),each=3)
 x<-countmatrix("GSE171170","GSE171170_All_Counts.tsv.gz",gsm,g,out)
 fitcounts(x,g,"control",out,contrasts=c(TWEAK="TWEAK-control",TNF="TNF-control",IL17="IL17-control",TWEAK_TNF="TWEAK_TNF-control",TWEAK_IL17="TWEAK_IL17-control",TNF_interaction="TWEAK_TNF-TNF-TWEAK+control",IL17_interaction="TWEAK_IL17-IL17-TWEAK+control"))
 writeLines("Triplicate wells; independent donors not established; unblocked exploratory analysis.",file.path(out,"replication.txt"))
}
run326 <- function(out){
 es<-GEOquery::getGEO("GSE32685",GSEMatrix=TRUE,getGPL=FALSE)[[1]]
 x<-Biobase::exprs(es);gsm<-paste0("GSM",811193:811198)
 stopifnot(all(gsm%in%colnames(x)),all(is.finite(x)),max(x)<35)
 x<-x[,gsm];g<-factor(rep(c("control","KLF4_KD","ZNF750_KD"),each=2))
 d<-model.matrix(~0+g);colnames(d)<-levels(g)
 fit<-limma::eBayes(limma::contrasts.fit(limma::lmFit(x,d),limma::makeContrasts(KLF4_KD-control,ZNF750_KD-control,levels=d)))
 sym<-AnnotationDbi::mapIds(hgu133plus2.db::hgu133plus2.db,rownames(x),"SYMBOL",keytype="PROBEID",multiVals="asNA")
 put(data.frame(sample=gsm,group=g),file.path(out,"sample_mapping.tsv"));matrix_qc(x,out,g)
 for(i in 1:2){
  o<-file.path(out,c("KLF4_KD","ZNF750_KD")[i]);dir.create(o)
  z<-limma::topTable(fit,coef=i,number=Inf,sort.by="none",confint=TRUE)
  z<-data.frame(gene_id=rownames(z),log2FC=z$logFC,CI_L=z$CI.L,CI_R=z$CI.R,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val,mean_expression=z$AveExpr)
  put(z,file.path(o,"differential.tsv"));enrich(z,o,unname(sym[z$gene_id]),z$mean_expression)
 }
 writeLines("Author RMA-normalized log2 expression; limma probe-level inference; gene set rank uses highest mean expression probe, not largest effect.",file.path(out,"method.txt"))
}
# Explicit marker-based exploratory annotation when author labels not available.
# Broad epithelial and competing lineage markers, no disease-response target panels.
markers<-list(basal=c("KRT5","KRT14","KRT15","COL17A1","ITGA6"),spinous=c("KRT1","KRT10","DSG1","DSC1"),granular=c("FLG","LOR","IVL","TGM1","CASP14"),immune=c("PTPRC","CD3D","LST1","CD74"),fibro=c("COL1A1","COL1A2","DCN","LUM"),endo=c("PECAM1","VWF","KDR"),melanocyte=c("PMEL","MLANA","TYR"))
annotate <- function(x,min_reads=500,min_features=200){
 stopifnot(is.matrix(x)||inherits(x,"Matrix"),!anyDuplicated(rownames(x)),all(x>=0),all(x==floor(x)))
 total<-colSums(x);det<-colSums(x>0)
 qc<-total>=min_reads&det>=min_features
 if(sum(grepl("^MT-",rownames(x)))>0)qc<-qc & colSums(x[grepl("^MT-",rownames(x)),,drop=FALSE])/pmax(total,1)<.2
 scores<-sapply(markers,function(g){
  k<-intersect(g,rownames(x));if(length(k)<2)stop("Too few annotation markers: ",paste(g,collapse=","))
  colMeans(log1p(sweep(as.matrix(x[k,,drop=FALSE]),2,pmax(total,1)/1e4,"/")))
 })
 winner<-max.col(scores,ties.method="first"); margin<-apply(scores,1,function(z)diff(tail(sort(z),2)))
 label<-colnames(scores)[winner];label[!qc|margin<.3|apply(scores,1,max)<1]<-"excluded"
 label
}
# Use data.table to load one sample at a time, avoiding full multi-donor dense matrix.
readsc <- function(path){
 a<-data.table::fread(path,check.names=FALSE,data.table=FALSE)
 ids<-as.character(a[[1]])
 if(anyDuplicated(ids))stop("Duplicated row identifiers")
 x<-as.matrix(a[-1]);rownames(x)<-ids
 if(sum(unlist(markers)%in%rownames(x))<10 && sum(unlist(markers)%in%colnames(x))>=10)x<-t(x)
 if(sum(unlist(markers)%in%rownames(x))<10)stop("No verified gene-symbol axis")
 stopifnot(is.numeric(x));x
}
aggregate_sc <- function(x,label,sample,out){
 states<-c("basal","spinous","granular")
 n<-table(factor(label,levels=c(states,"immune","fibro","endo","melanocyte","excluded")))
 # Don't publish cell-level metadata, only aggregate counts and QC.
 put(data.frame(state=names(n),n=as.integer(n)),file.path(out,paste0(sample,"_composition.tsv")))
 keep<-states[n[states]>=20]
 if(!length(keep))return(NULL)
 y<-sapply(keep,function(k)rowSums(x[,label==k,drop=FALSE]))
 if(is.null(dim(y)))y<-matrix(y,ncol=1)
 rownames(y)<-rownames(x);colnames(y)<-paste(sample,keep,sep="__")
 list(x=y,md=data.frame(sample=sample,state=keep,n_cells=as.integer(n[keep]),row.names=colnames(y)))
}
sc_fit <- function(parts,md,out){
 parts<-Filter(Negate(is.null),parts);stopifnot(length(parts)>0)
 genes<-Reduce(intersect,lapply(parts,function(p)rownames(p$x)));stopifnot(length(genes)>100)
 x<-do.call(cbind,lapply(parts,function(p)p$x[genes,,drop=FALSE]));m<-do.call(rbind,lapply(parts,function(p)p$md))
 m$donor<-md$donor[match(m$sample,md$sample)];m$disease<-md$disease[match(m$sample,md$sample)]
 stopifnot(!anyNA(m$donor),!anyNA(m$disease),identical(colnames(x),rownames(m)))
 # Aggregate multiple biopsies/technical libraries from same donor, disease, state.
 keys<-paste(m$donor,m$disease,m$state,sep="__")
 y<-sapply(unique(keys),function(k)rowSums(x[,keys==k,drop=FALSE]));rownames(y)<-genes
 m2<-m[match(unique(keys),keys),c("donor","disease","state")];m2$n_cells<-as.integer(tapply(m$n_cells,keys,sum)[unique(keys)])
 rownames(m2)<-unique(keys);colnames(y)<-unique(keys)
 put(data.frame(id=rownames(m2),m2),file.path(out,"pseudobulk_metadata.tsv"))
 put(data.frame(gene_id=rownames(y),y,check.names=FALSE),file.path(out,"pseudobulk_counts.tsv"))
 put(as.data.frame(table(m2$disease,m2$state)),file.path(out,"donor_state_coverage.tsv"))
 for(st in unique(m2$state)){
  for(pair in list(c("NS","PP"),c("PN","PP"))){
   o<-file.path(out,paste(st,pair[2],pair[1],sep="_"));dir.create(o)
   tryCatch({
    sel<-m2$state==st&m2$disease%in%pair
    if(pair[1]=="PN"){
      n<-table(m2$donor[sel]);sel<-sel&m2$donor%in%names(n[n==2])
    }
    stopifnot(all(table(factor(m2$disease[sel],levels=pair))>=3))
    fitcounts(y[,sel,drop=FALSE],m2$disease[sel],pair[1],o,if(pair[1]=="PN")m2$donor[sel] else NULL)
   },error=function(e)writeLines(conditionMessage(e),file.path(o,"error.txt")))
  }
 }
 # formal paired within-donor difference-in-differences: PP-PN contrasts across state.
 for(st in c("spinous","granular")){
  o<-file.path(out,paste0("interaction_",st,"_basal"));dir.create(o)
  tryCatch({
   sel<-m2$state%in%c("basal",st)&m2$disease%in%c("PN","PP")
   n<-table(m2$donor[sel]);sel<-sel&m2$donor%in%names(n[n==4]);stopifnot(sum(sel)>=12)
   g<-paste(m2$disease[sel],m2$state[sel],sep="_")
   fitcounts(y[,sel,drop=FALSE],g,"PN_basal",o,m2$donor[sel],c(interaction=paste0("PP_",st,"-PN_",st,"-PP_basal+PN_basal")))
  },error=function(e)writeLines(conditionMessage(e),file.path(o,"error.txt")))
 }
 writeLines("Exploratory marker-based annotations, not author clusters; min 20 cells per biopsy/state; donor-level aggregate; paired contrasts only with complete matched donors; unpaired healthy comparison.",file.path(out,"method.txt"))
}
run173 <- function(out){
 acc<-"GSE173706";f<-getfile(acc,"GSE173706_RAW.tar");lst<-untar(f,list=TRUE)
 stopifnot(!any(grepl("(^/|\\.\\.)",lst)));td<-tempfile();dir.create(td);untar(f,exdir=td)
 gsm<-paste0("GSM",5277170:5277202)
 names0<-c("NS-AR001","NS-AR003","NS-AR004","NS-AR005","NS-AR006","NS-AR007","NS-AR008","NS-AR009","PN-30696","PN-30696V3","PN-31170","PN-31277","PN-369PC","PN-5851","PN-7802ED","PN-8659ED","PN-8940","PN-929","PN-9709PC","PP-30696","PP-30696V3","PP-31170","PP-31277","PP-31499","PP-369PC","PP-5851","PP-6215A","PP-6215B","PP-7802ED","PP-8659ED","PP-8940","PP-929","PP-9709PC")
 # Conservatively collapse likely repeat visit/biopsy identifiers; no visit-specific inference.
 donors<-sub("^(NS|PN|PP)-","",names0);donors<-sub("30696V3$","30696",donors);donors<-sub("6215[AB]$","6215",donors)
 md<-data.frame(sample=gsm,donor=donors,disease=substr(names0,1,2));put(md,file.path(out,"library_mapping.tsv"))
 parts<-lapply(seq_along(gsm),function(i){
  p<-list.files(td,pattern=paste0("^",gsm[i],".*csv.gz$"),full.names=TRUE,recursive=TRUE)
  tryCatch({stopifnot(length(p)==1);x<-readsc(p);lab<-annotate(x);aggregate_sc(x,lab,gsm[i],out)},error=function(e){writeLines(conditionMessage(e),file.path(out,paste0(gsm[i],"_error.txt")));NULL})
 })
 sc_fit(parts,md,out)
}
run254 <- function(out){
 acc<-"GSE254707";f<-getfile(acc,"GSE254707_geo_sub_scRNAseq_FACS_data.tsv.gz");g<-getfile(acc,"GSE254707_geo_sub_scRNAseq_HLA_counts_final.tsv.gz")
 # Inspect schema before any donor/state analysis; do not infer donor from per-condition cell number.
 a<-data.table::fread(f,data.table=FALSE,check.names=FALSE)
 writeLines(c(paste("FACS dimensions",paste(dim(a),collapse=" x ")),paste("FACS columns",paste(names(a),collapse=" | "))),file.path(out,"schema.txt"))
 h<-readLines(gzfile(g),n=1)
 writeLines(paste("Count header (first 500 characters)",substr(h,1,500)),file.path(out,"count_schema.txt"))
 # Only accept explicit unambiguous fields; do not use partial dissociation multiplets as single cells.
 pick<-function(pattern){j<-grep(pattern,names(a),ignore.case=TRUE);if(length(j)!=1)stop("Missing or ambiguous FACS field: ",pattern);j}
 cid<-pick("^(cell_id|cellid|cell|barcode|gsm|geo_accession)$")
 did<-pick("^(donor_id|donor|patient_id|patient|subject_id|subject)$")
 cond<-pick("^(condition|disease|tissue_type|sample_type|status)$")
 sing<-pick("^(singlet|is_singlet|multiplet_status|cell_type_sort|cell_type)$")
 cval<-tolower(as.character(a[[sing]]));is_sing<-cval%in%c("singlet","true","1","single")
 if(sum(is_sing)<100)stop("No explicit verified singlet labels; CIM-seq multiplets cannot be included")
 disease<-toupper(as.character(a[[cond]]));disease[disease%in%c("HEALTHY","NORMAL","HC")]<-"NS";disease[disease%in%c("LESIONAL","PSORIASIS_PP")]<-"PP";disease[disease%in%c("NONLESIONAL","NON-LESIONAL","PSORIASIS_PN")]<-"PN"
 stopifnot(all(disease[is_sing]%in%c("NS","PP","PN")),!anyDuplicated(a[[cid]]),all(nzchar(as.character(a[[did]][is_sing]))))
 x<-readsc(g);stopifnot(all(a[[cid]][is_sing]%in%colnames(x)))
 a<-a[is_sing,,drop=FALSE];disease<-disease[is_sing];x<-x[,a[[cid]],drop=FALSE]
 # Published Smart-seq2 QC thresholds differ from UMI datasets.
 lab<-annotate(x,50000,1500)
 donor<-as.character(a[[did]]);sample<-paste(donor,disease,sep="__")
 md<-unique(data.frame(sample,donor,disease))
 parts<-lapply(seq_len(nrow(md)),function(i){sel<-sample==md$sample[i];aggregate_sc(x[,sel,drop=FALSE],lab[sel],paste0("library",i),out)})
 md$sample<-paste0("library",seq_len(nrow(md)))
 sc_fit(parts,md,out)
}
source("R/public_skin_repair.R")
tasks<-list(GSE274560=run274,GSE171170=run171,GSE32685=run326,GSE173706=run173,GSE254707=run254,
 GSE316224=function(out)run_mouse(out,"GSE316224"),GSE316225=function(out)run_mouse(out,"GSE316225"))
if(Sys.getenv("SKIN_FUNCTIONS_ONLY")!="1") {
 sel<-Sys.getenv("SERIES");stopifnot(sel%in%names(tasks))
 out<-file.path(root,sel);dir.create(out,showWarnings=FALSE)
 status<-tryCatch({value<-tasks[[sel]](out);if(is.character(value)&&length(value)==1&&startsWith(value,"missing:"))value else "completed"},error=function(e)paste("failed:",conditionMessage(e)))
 put(data.frame(dataset=sel,status),file.path(root,"status.tsv"));message(sel,": ",status)
 writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
 if(startsWith(status,"failed:"))quit(status=1)
}
