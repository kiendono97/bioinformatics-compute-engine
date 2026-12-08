# Dataset-specific validation. Source after the original functions, before dispatch.
panel <- c("GSN","ZNF750","KLF4","KRT10","FLG","IL36G","CCL20","DEFB4A","S100A7","S100A8","NFKBIZ","TRAF3IP2","HSPA5","DDIT3","ATF4","PPP1R15A","CGAS","STING1","MKI67","KRT16","EIF2AK3","EIF2S1","PPP1R15B","ERN1","XBP1","DNAJB9","EDEM1","ATF6","HSP90B1")
isr_signature<-c("ATF4","DDIT3","ASNS","TRIB3","CHAC1","PPP1R15A","DDIT4","ATF3","CEBPB","SESN2","PCK2","SLC7A11","SLC7A5","SLC3A2")
clean_id <- function(x) gsub('^["\047]+|["\047]+$',"",trimws(as.character(x)))
parsed_ids <- function(ids) {
 ids<-clean_id(ids); data.frame(original=ids,key=sub("\\.[0-9]+$","",sub("\\|.*$","",ids)),supplied_symbol=ifelse(grepl("\\|",ids),sub("^[^|]*\\|","",ids),NA_character_))
}
symbol_cache<-new.env(parent=emptyenv())
idsymbol <- function(ids) {
 cache_key<-digest::digest(ids,algo="sha256")
 if(exists(cache_key,envir=symbol_cache,inherits=FALSE))return(get(cache_key,envir=symbol_cache,inherits=FALSE))
 p<-parsed_ids(ids);k<-p$key;db<-org.Hs.eg.db::org.Hs.eg.db
 key<-if(mean(grepl("^ENSG[0-9]+$",k))>.8)"ENSEMBL" else if(mean(grepl("^[0-9]+$",k))>.8)"ENTREZID" else "SYMBOL"
 valid<-intersect(k,AnnotationDbi::keys(db,keytype=key));y<-rep(NA_character_,length(k))
 if(length(valid)) {m<-AnnotationDbi::mapIds(db,valid,"SYMBOL",keytype=key,multiVals="asNA");y<-unname(m[k])}
 if(key=="SYMBOL") {
  miss<-is.na(y);v<-intersect(k[miss],AnnotationDbi::keys(db,keytype="ALIAS"))
  if(length(v)){m<-AnnotationDbi::mapIds(db,v,"SYMBOL",keytype="ALIAS",multiVals="asNA");y[miss]<-unname(m[k[miss]])}
 }
 # Never silently replace a conflicting supplied symbol with an unverified one.
 assign(cache_key,y,envir=symbol_cache);y
}
input_manifest<-data.frame(url=character(),file=character(),bytes=numeric(),sha256=character())
fetch_public <- function(url,file=basename(url)) {
 cache<-Sys.getenv("PUBLIC_DATA_CACHE","data-cache");dir.create(cache,recursive=TRUE,showWarnings=FALSE);p<-file.path(cache,file)
 if(!file.exists(p)) download.file(url,p,mode="wb",method="libcurl")
 input_manifest<<-rbind(input_manifest,data.frame(url,file,bytes=file.info(p)$size,sha256=digest::digest(file=p,algo="sha256")))
 put(unique(input_manifest),file.path(root,"input_manifest.tsv"));p
}
getfile <- function(acc,file) fetch_public(paste0(base,"/series/",sub("[0-9]{3}$","nnn",acc),"/",acc,"/suppl/",file),file)
read_geo_matrix_metadata <- function(p) {
 con<-gzfile(p);on.exit(close(con));l<-readLines(con,warn=FALSE);l<-l[startsWith(l,"!Sample_")]
 r<-lapply(l,function(s)clean_id(strsplit(s,"\t",fixed=TRUE)[[1]]));n<-unique(lengths(r));stopifnot(length(n)==1,n>1)
 m<-data.frame(row.names=seq_len(n-1))
 for(v in r){
  key<-sub("^!Sample_","",v[1]);val<-v[-1]
  if(key=="characteristics_ch1") {
   keys<-unique(sub(": .*$","",val));stopifnot(length(keys)==1)
   key<-keys;val<-sub("^[^:]+: ?","",val)
  }
  if(key%in%names(m))key<-make.unique(c(names(m),key))[ncol(m)+1]
  m[[key]]<-val
 }
 unique_ids(m$geo_accession,"GEO sample accessions");rownames(m)<-m$geo_accession;m
}
meta <- function(acc) read_geo_matrix_metadata(fetch_public(paste0(base,"/series/",sub("[0-9]{3}$","nnn",acc),"/",acc,"/matrix/",acc,"_series_matrix.txt.gz"),paste0(acc,"_series_matrix.txt.gz")))
sample_key <- function(x,acc) {
 x<-clean_id(x)
 if(acc=="GSE274560")x<-sub("^[0-9]+-(?=UH-)","",x,perl=TRUE)
 canonical(gsub("Aligned.sortedByCoord.out.bam|\\.bam$|\\.counts$","",x,ignore.case=TRUE))
}
sample_bijection <- function(columns,md,acc) {
 keys<-sample_key(columns,acc);unique_ids(keys,"Normalized count column identifiers")
 hit<-vapply(seq_len(nrow(md)),function(i){
  vals<-unlist(md[i,intersect(c("geo_accession","title","description"),names(md)),drop=FALSE],use.names=FALSE)
  h<-which(keys%in%sample_key(vals,acc));if(length(h)!=1)stop("No unique sample column for ",rownames(md)[i]);h
 },integer(1))
 if(anyDuplicated(hit)||!setequal(hit,seq_along(columns)))stop("Sample mapping is not a complete bijection")
 hit
}
countmatrix <- function(acc,file,gsm,group,out) {
 a<-read.delim(getfile(acc,file),check.names=FALSE,quote='"',comment.char="")
 md<-meta(acc);stopifnot(setequal(gsm,rownames(md)));md<-md[gsm,,drop=FALSE]
 # featureCounts annotation columns are not sample libraries.
 libs<-if(acc=="GSE274560")grep("\\.bam$",names(a),ignore.case=TRUE) else seq.int(2,ncol(a))
 stopifnot(length(libs)==length(gsm));cols<-libs[sample_bijection(names(a)[libs],md,acc)]
 idcol<-if(acc=="GSE274560")match("Geneid",names(a)) else 1L
 if(is.na(idcol))stop("Expected explicit Geneid column")
 x<-as.matrix(a[cols]);storage.mode(x)<-"double";rownames(x)<-clean_id(a[[idcol]]);colnames(x)<-gsm
 stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)),all(colSums(x)>0));unique_ids(rownames(x),"Gene IDs")
 put(data.frame(sample=gsm,condition=group,source_column=names(a)[cols],title=md$title,description=md$description),file.path(out,"sample_mapping.tsv"))
 gm<-parsed_ids(rownames(x));gm$mapped_symbol<-idsymbol(rownames(x));gm$symbol_conflict<-!is.na(gm$supplied_symbol)&!is.na(gm$mapped_symbol)&gm$supplied_symbol!=gm$mapped_symbol
 put(gm,file.path(out,"gene_mapping.tsv"));x
}
enrich_original<-enrich
enrich <- function(z,out,symbol,meanexp=NULL) {
 enrich_original(z,out,symbol,meanexp)
 missing<-setdiff(panel,symbol)
 a<-z[symbol%in%panel&!is.na(symbol),,drop=FALSE];a$symbol<-symbol[symbol%in%panel&!is.na(symbol)];a$status<-"tested"
 put(a,file.path(out,"target_genes.tsv"))
 gf<-file.path(dirname(out),"gene_filter.tsv");status<-rep("missing_gene_mapping",length(missing))
 if(file.exists(gf)){ff<-read.delim(gf);status[missing%in%ff$symbol]<-"filtered_low_expression"}
 put(data.frame(symbol=missing,status,reason=rep("Not a tested null effect; inspect gene_mapping and gene_filter",length(missing))),file.path(out,"targets_not_tested.tsv"))
}
fitcounts_original<-fitcounts
fitcounts <- function(x,group,ref,out,block=NULL,contrasts=NULL) {
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 group<-factor(group);d<-if(is.null(block))model.matrix(~0+group) else model.matrix(~0+group+factor(block));colnames(d)[seq_len(nlevels(group))]<-levels(group)
 colnames(d)<-make.names(colnames(d),unique=TRUE)
 if(qr(d)$rank!=ncol(d)||nrow(d)<=ncol(d))stop("Confounded/saturated design")
 put(data.frame(sample=colnames(x),d,check.names=FALSE),file.path(out,"design.tsv"))
 y<-edgeR::DGEList(x);k<-edgeR::filterByExpr(y,design=d)
 sy<-idsymbol(rownames(x));put(data.frame(gene_id=rownames(x),symbol=sy,retained=k),file.path(out,"gene_filter.tsv"))
 yy<-edgeR::calcNormFactors(y[k,,keep.lib.sizes=FALSE]);put(data.frame(sample=colnames(x),yy$samples),file.path(out,"normalization.tsv"))
 le<-edgeR::cpm(yy,log=TRUE,prior.count=2);put(data.frame(gene_id=rownames(le),le,check.names=FALSE),file.path(out,"normalized_logCPM.tsv"))
 fitcounts_original(x,group,ref,out,block,contrasts)
}
# Counts remain integers throughout mapping; many Ensembl IDs to a symbol are summed.
readsc <- function(path,cell_ids=NULL) {
 select<-NULL
 if(!is.null(cell_ids)) {
  h<-names(data.table::fread(path,nrows=0,check.names=FALSE,data.table=FALSE));j<-match(cell_ids,h)
  if(anyNA(j)||anyDuplicated(j)||any(j==1))stop("Missing/ambiguous requested count cell IDs")
  select<-c(1L,j)
 }
 a<-data.table::fread(path,select=select,check.names=FALSE,data.table=FALSE)
 ids<-clean_id(a[[1]]);unique_ids(ids,"Single-cell row identifiers")
 if(!all(vapply(a[-1],is.numeric,logical(1))))stop("Non-numeric single-cell schema")
 x<-as.matrix(a[-1]);rownames(x)<-ids;colnames(x)<-clean_id(colnames(x))
 if(sum(unlist(markers)%in%rownames(x))<10&&sum(unlist(markers)%in%colnames(x))>=10)x<-t(x)
 if(mean(grepl("^ENSG",rownames(x)))>.8) {
  sym<-idsymbol(rownames(x));mapping<-data.frame(source_gene_id=rownames(x),symbol=sym)
  k<-!is.na(sym)&nzchar(sym);x<-rowsum(x[k,,drop=FALSE],sym[k],reorder=FALSE)
 } else {
  mapping<-data.frame(source_gene_id=rownames(x),symbol=idsymbol(rownames(x)))
 }
 if(sum(unique(unlist(markers))%in%rownames(x))<10)stop("No verified gene-symbol axis after mapping")
 stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)));unique_ids(colnames(x),"Cell IDs");attr(x,"gene_mapping")<-mapping;x
}
aggregate_original<-aggregate_sc
aggregate_sc <- function(x,label,sample,out) {
 z<-aggregate_original(x,label,sample,out)
 # Only aggregate diagnostics, never use cells as inferential replicates.
 sy<-intersect(unique(unlist(markers)),rownames(x))
 profiles<-do.call(rbind,lapply(unique(label),function(st){k<-label==st;data.frame(state=st,gene=sy,mean_logCP10K=rowMeans(log1p(sweep(x[sy,k,drop=FALSE],2,pmax(colSums(x[,k,drop=FALSE]),1)/1e4,"/"))),fraction_detected=rowMeans(x[sy,k,drop=FALSE]>0))}))
 put(profiles,file.path(out,paste0(sample,"_marker_profiles.tsv")));z
}
paired_did <- function(y,m,st,out) {
 sel<-m$state%in%c("basal",st)&m$disease%in%c("PN","PP")
 donors<-names(which(table(m$donor[sel])==4));sel<-sel&m$donor%in%donors
 if(length(donors)<3)stop("Fewer than 3 complete independent donors for difference-in-differences")
 a<-m[sel,,drop=FALSE];g<-paste(a$disease,a$state,sep="_");d<-model.matrix(~0+factor(g));colnames(d)<-levels(factor(g))
 yy<-edgeR::DGEList(y[,sel,drop=FALSE]);k<-edgeR::filterByExpr(yy,design=d);yy<-edgeR::calcNormFactors(yy[k,,keep.lib.sizes=FALSE]);e<-edgeR::cpm(yy,log=TRUE,prior.count=2)
 dif<-sapply(donors,function(dn){ix<-which(a$donor==dn);gg<-g[ix];ee<-e[,ix,drop=FALSE];ee[,match(paste0("PP_",st),gg)]-ee[,match(paste0("PN_",st),gg)]-ee[,match("PP_basal",gg)]+ee[,match("PN_basal",gg)]})
 colnames(dif)<-donors;put(data.frame(gene_id=rownames(dif),dif,check.names=FALSE),file.path(out,"donor_DID_logCPM.tsv"))
 put(data.frame(id=rownames(a),a),file.path(out,"complete_donor_design.tsv"))
 f<-limma::eBayes(limma::lmFit(dif,matrix(1,ncol(dif),1,dimnames=list(donors,"DID"))))
 t<-limma::topTable(f,number=Inf,sort.by="none",confint=TRUE)
 z<-data.frame(gene_id=rownames(t),log2FC=t$logFC,CI_L=t$CI.L,CI_R=t$CI.R,stat=t$t,pvalue=t$P.Value,padj=t$adj.P.Val,mean_expression=t$AveExpr)
 put(z,file.path(out,"differential.tsv"));enrich(z,out,idsymbol(z$gene_id))
 writeLines("One difference-in-differences per donor on TMM logCPM: (PP_state-PN_state)-(PP_basal-PN_basal); one-sample moderated limma; independent units are donors. Prior count=2; exploratory marker labels and low-count sensitivity apply.",file.path(out,"method.txt"))
}
record_untested <- function(out,e) {
 reason<-conditionMessage(e);status<-if(grepl("^Fewer than 3",reason))"missing" else "failed"
 put(data.frame(status,reason),file.path(out,"not_tested.tsv"))
}
sc_fit <- function(parts,md,out) {
 parts<-Filter(Negate(is.null),parts);if(!length(parts))stop("All libraries failed parsing/QC")
 genes<-Reduce(intersect,lapply(parts,function(p)rownames(p$x)));stopifnot(length(genes)>100)
 x<-do.call(cbind,lapply(parts,function(p)p$x[genes,,drop=FALSE]));m<-do.call(rbind,lapply(parts,function(p)p$md))
 mi<-match(m$sample,md$sample);m$donor<-md$donor[mi];m$disease<-md$disease[mi];m$eligible<-md$eligible[mi]
 stopifnot(!anyNA(m$donor),!anyNA(m$disease),!anyNA(m$eligible),identical(colnames(x),rownames(m)))
 put(data.frame(id=rownames(m),m),file.path(out,"library_state_coverage.tsv"))
 m<-m[m$eligible,,drop=FALSE];x<-x[,rownames(m),drop=FALSE]
 keys<-paste(m$donor,m$disease,m$state,sep="__");ks<-unique(keys)
 y<-sapply(ks,function(k)rowSums(x[,keys==k,drop=FALSE]));rownames(y)<-genes;colnames(y)<-ks
 m2<-m[match(ks,keys),c("donor","disease","state")];m2$n_cells<-as.integer(tapply(m$n_cells,keys,sum)[ks]);rownames(m2)<-ks
 put(data.frame(id=ks,m2),file.path(out,"pseudobulk_metadata.tsv"));put(data.frame(gene_id=genes,y,check.names=FALSE),file.path(out,"pseudobulk_counts.tsv"))
 put(as.data.frame(table(disease=factor(m2$disease,levels=c("NS","PN","PP")),state=factor(m2$state,levels=c("basal","spinous","granular")))),file.path(out,"donor_state_coverage.tsv"))
 ex<-edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(y)),log=TRUE,prior.count=2)
 if("GSN"%in%rownames(y))put(data.frame(id=ks,m2,GSN_count=y["GSN",],GSN_logCPM=ex["GSN",]),file.path(out,"GSN_donor_state_expression.tsv"))
 for(st in c("basal","spinous","granular"))for(pair in list(c("NS","PP"),c("NS","PN"),c("PN","PP"))) {
  o<-file.path(out,paste(st,pair[2],pair[1],sep="_"));dir.create(o)
  tryCatch({sel<-m2$state==st&m2$disease%in%pair
   if(pair[1]=="PN"){dn<-names(which(table(m2$donor[sel])==2));sel<-sel&m2$donor%in%dn}
   if(any(table(factor(m2$disease[sel],levels=pair))<3))stop("Fewer than 3 biological donors per condition")
   fitcounts(y[,sel,drop=FALSE],m2$disease[sel],pair[1],o,if(pair[1]=="PN")m2$donor[sel] else NULL)
  },error=function(e)record_untested(o,e))
 }
 for(st in c("spinous","granular")){
  o<-file.path(out,paste0("interaction_",st,"_basal"));dir.create(o)
  tryCatch(paired_did(y,m2,st,o),error=function(e)record_untested(o,e))
 }
 writeLines("Exploratory marker-based states, not author clusters; >=20 cells/library/state; donor-level aggregate and coverage. Healthy/PN/PP never pooled with other datasets. Expression and cell composition are separate outputs; mixture changes within states remain a limitation.",file.path(out,"method.txt"))
}
run173 <- function(out) {
 acc<-"GSE173706";f<-getfile(acc,"GSE173706_RAW.tar");lst<-untar(f,list=TRUE);stopifnot(!any(grepl("(^/|\\.\\.)",lst)))
 td<-tempfile();dir.create(td);untar(f,exdir=td);md<-meta(acc);stopifnot(nrow(md)==33)
 label<-sub("^.*\\[([^]]+)\\].*$","\\1",md$title);donor<-sub("^donor +","",md[["subject id"]])
 disease<-sub("-.*$","",label);stopifnot(all(disease%in%c("NS","PN","PP")))
 # Exclude ambiguous IDs/repeat visit labels rather than assume independent donors.
 ambiguous<-donor%in%c("3696","30696","30696V3","6215A","6215B")|donor!=sub("^(NS|PN|PP)-","",label)
 mm<-data.frame(sample=rownames(md),donor,disease,eligible=!ambiguous,reason=ifelse(ambiguous,"ambiguous subject ID / possible repeat visit or biopsy: excluded pending author confirmation","explicit GEO subject id"))
 put(mm,file.path(out,"library_mapping.tsv"))
 parts<-lapply(mm$sample,function(gsm){
  p<-list.files(td,pattern=paste0("^",gsm,".*csv.gz$"),full.names=TRUE,recursive=TRUE)
  tryCatch({stopifnot(length(p)==1);x<-readsc(p)
   if(!file.exists(file.path(out,"gene_mapping.tsv")))put(attr(x,"gene_mapping"),file.path(out,"gene_mapping.tsv"))
   put(data.frame(library=gsm,genes=nrow(x),cells=ncol(x),mapped_marker_genes=sum(unique(unlist(markers))%in%rownames(x)),schema="raw integer Ensembl rows -> unambiguous symbol sums"),file.path(out,paste0(gsm,"_schema.tsv")))
   aggregate_sc(x,annotate(x),gsm,out)
  },error=function(e){writeLines(conditionMessage(e),file.path(out,paste0(gsm,"_error.txt")));NULL})
 })
 sc_fit(parts,mm,out)
}
run254 <- function(out) {
 acc<-"GSE254707";f<-getfile(acc,"GSE254707_geo_sub_scRNAseq_FACS_data.tsv.gz");g<-getfile(acc,"GSE254707_geo_sub_scRNAseq_HLA_counts_final.tsv.gz")
 a<-data.table::fread(f,data.table=FALSE,check.names=FALSE);stopifnot("cell.id"%in%names(a));unique_ids(a$cell.id,"FACS cell.id")
 md<-meta(acc);needed<-c("donor","diagnosis","region","class","ncount rna","nfeature rna","percent.ercc","supplementary_file_1")
 if(!all(needed%in%names(md)))stop("MISSING author metadata: ",paste(setdiff(needed,names(md)),collapse=","))
 cid<-sub("^GSM[0-9]+_(.*)\\.txt\\.gz$","\\1",basename(md$supplementary_file_1));unique_ids(cid,"Author cell IDs")
 if(!all(cid%in%a$cell.id))stop("Author cell metadata not completely covered by FACS cell.id")
 disease<-ifelse(md$diagnosis=="Healthy"&md$region=="H","NS",ifelse(md$diagnosis=="Psoriasis"&md$region%in%c("PN","PP"),md$region,NA_character_))
 stopifnot(!anyNA(disease),!anyNA(md$donor),all(nzchar(md$donor)),all(md$class%in%c("singlet","doublet")))
 # The matrix also contains cells absent from author analysis, including all-NA
 # columns. Select the exact author cell IDs; never replace missing counts by 0.
 x<-readsc(g,cell_ids=cid);if(!all(cid%in%colnames(x)))stop("Author metadata does not cover count cell IDs")
 put(attr(x,"gene_mapping"),file.path(out,"gene_mapping.tsv"))
 x<-x[,cid,drop=FALSE]
 keep<-md$class=="singlet"&as.numeric(md[["ncount rna"]])>50000&as.numeric(md[["nfeature rna"]])>1500&as.numeric(md$percent.ercc)<.15
 stopifnot(!anyNA(keep))
 put(as.data.frame(table(donor=md$donor,disease,class=md$class,pass_author_QC=keep)),file.path(out,"author_metadata_coverage.tsv"))
 writeLines(c(paste("FACS rows",nrow(a),"columns",paste(names(a),collapse="|")),paste("Author cells",nrow(md),"explicit singlets",sum(md$class=="singlet"),"QC singlets",sum(keep)),"Join: GEO supplementary filename -> cell.id -> count column; explicit donor, diagnosis, region and class; no barcode inference. FACS width is not substituted for author singlet labels."),file.path(out,"schema.txt"))
 x<-x[,keep,drop=FALSE];md<-md[keep,,drop=FALSE];disease<-disease[keep];lab<-annotate(x,50000,1500)
 sample<-paste(md$donor,disease,sep="__");mm<-unique(data.frame(sample,donor=md$donor,disease,eligible=TRUE))
 parts<-lapply(mm$sample,function(k){j<-sample==k;aggregate_sc(x[,j,drop=FALSE],lab[j],k,out)})
 sc_fit(parts,mm,out)
}
# Public mouse data provide normalized values, not raw integer libraries.
# Their source columns do not establish a bijection to the GSM/animal identities.
run_mouse <- function(out,acc) {
 md<-meta(acc);stopifnot(all(md$organism_ch1=="Mus musculus"))
 file<-if(acc=="GSE316224")"GSE316224_Partek_Uyanga-rosaRNAseq-day36_Normalization_Normalized_counts.txt.gz" else "GSE316225_Partek_uyanga-day50sorting_bulkRnaseq-6_samples_Normalization_Normalized_counts-2.txt.gz"
 a<-read.delim(getfile(acc,file),check.names=FALSE);stopifnot(all(c("gene_id","gene_name")%in%names(a)))
 cols<-grep("_(control|KO)_S[0-9]+$",names(a));expected<-if(acc=="GSE316224")7 else 6;stopifnot(length(cols)==expected)
 group<-ifelse(grepl("_KO_",names(a)[cols]),"KO","control");x<-as.matrix(a[cols]);rownames(x)<-a$gene_id
 stopifnot(all(is.finite(x)),all(x>=0),any(abs(x-round(x))>1e-6));unique_ids(rownames(x),"Mouse Ensembl gene IDs")
 e<-log2(x+1);matrix_qc(e,out,group)
 put(data.frame(source_column=colnames(x),condition=group,GSM=NA,animal_id=NA,status="missing individual sample/animal crosswalk",total_normalized=colSums(x)),file.path(out,"sample_mapping.tsv"))
 put(data.frame(GSM=rownames(md),title=md$title,genotype=md$genotype,source=md$source_name_ch1),file.path(out,"GEO_genotypes.tsv"))
 put(data.frame(gene_id=a$gene_id,native_mouse_symbol=a$gene_name),file.path(out,"gene_mapping.tsv"))
 # Native mouse expression only. Orthology is evidence-backed MSigDB mapping;
 # no uppercasing mouse symbols or assuming one-to-one orthologs.
 mm<-msigdbr::msigdbr(species="Mus musculus",collection="C2",subcollection="CP:REACTOME")
 ort<-unique(mm[,intersect(c("db_gene_symbol","gene_symbol","ortholog_sources","num_ortholog_sources","db_version"),names(mm)),drop=FALSE])
 put(ort,file.path(out,"MSigDB_ortholog_mapping.tsv"))
 om<-unique(ort[,c("db_gene_symbol","gene_symbol")]);om<-om[!duplicated(om$db_gene_symbol)&!duplicated(om$db_gene_symbol,fromLast=TRUE)&!duplicated(om$gene_symbol)&!duplicated(om$gene_symbol,fromLast=TRUE),]
 programs<-list(ISR_transcriptional_proxy=isr_signature,ER_stress_UPR=c("HSPA5","HSP90B1","DDIT3","ATF4","PPP1R15A","ERN1","XBP1","DNAJB9","EDEM1","ATF6"))
 scores<-do.call(rbind,lapply(names(programs),function(nm){
  sy<-unique(om$gene_symbol[om$db_gene_symbol%in%programs[[nm]]]);ix<-which(a$gene_name%in%sy)
  if(length(ix)<5)return(data.frame(program=nm,sample=colnames(x),group,n_genes=length(ix),score=NA_real_))
  z<-e[ix,,drop=FALSE];z<-z-rowMeans(z)
  data.frame(program=nm,sample=colnames(x),group,n_genes=length(ix),score=colMeans(z))
 }))
 put(scores,file.path(out,"signature_descriptive.tsv"))
 put(do.call(rbind,lapply(names(programs),function(nm)data.frame(program=nm,human_symbol=programs[[nm]]))),file.path(out,"signature_definitions.tsv"))
 rows<-do.call(rbind,lapply(panel,function(h){
  sy<-unique(ort$gene_symbol[ort$db_gene_symbol==h]);if(h=="ZNF750")sy<-unique(c(sy,"Zfp750")) # explicitly documented by source paper
  if(!length(sy))return(data.frame(human_symbol=h,mouse_symbol=NA,gene_id=NA,status="missing_ortholog_mapping",mean_log2_difference=NA))
  ix<-which(a$gene_name%in%sy)
  if(!length(ix))return(data.frame(human_symbol=h,mouse_symbol=paste(sy,collapse=";"),gene_id=NA,status="missing_expression_feature",mean_log2_difference=NA))
  data.frame(human_symbol=h,mouse_symbol=a$gene_name[ix],gene_id=a$gene_id[ix],status=if(length(sy)==1)"descriptive_only" else "ambiguous_orthology_descriptive_only",mean_log2_difference=rowMeans(e[ix,group=="KO",drop=FALSE])-rowMeans(e[ix,group=="control",drop=FALSE]))
 }))
 put(rows,file.path(out,"target_descriptive.tsv"));put(data.frame(gene_id=a$gene_id,symbol=a$gene_name,e,check.names=FALSE),file.path(out,"log2_author_normalized_plus1.tsv"))
 reason<-"Author-normalized noninteger counts; exact normalization units and GSM-to-source-column/animal crosswalk unresolved. Independent animal identities, sex/litter/batch and reporter-genotype discrepancies not resolved. No TMM/voom on normalized values, no rounding, no confirmatory p/FDR/CI or pathway NES. Separate day36/day50; genotype x time interaction is confounded with series/processing and not tested."
 put(data.frame(contrast="KO-control",status="missing",reason,log2FC=NA,FDR=NA,CI_L=NA,CI_R=NA),file.path(out,"not_tested.tsv"))
 put(data.frame(pathway=c("UPR","PERK_ISR","IRE1_XBP1","ATF6"),NES=NA,FDR=NA,status="missing_independent_animal_design"),file.path(out,"pathways_not_tested.tsv"))
 writeLines(c(reason,"Paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC13456081/ ; sorted tdTomato+ dorsal skin JZ/infundibular lineage. GSM genotypes retained verbatim; do not equate with interfollicular epidermis or whole skin. Descriptive mean differences are on log2(author normalized value + 1), not raw-count differential expression."),file.path(out,"method.txt"))
 "missing: animal/sample crosswalk and normalization provenance; descriptive outputs only"
}
