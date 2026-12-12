#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(GEOquery);library(limma);library(edgeR)})
options(timeout=180)
id<-commandArgs(TRUE)[1]
root<-file.path("results","actin_isr",id);dir.create(root,recursive=TRUE,showWarnings=FALSE)
writeout<-function(x,p)write.csv(x,p,row.names=FALSE,na="")
logf<-function(...)cat(...,"\n")
sets<-list(actin=c("GSN","ACTB","ACTG1","CFL1","CFL2","DSTN","PFN1","PFN2","CAPZA1","CAPZB","TMSB4X","LIMK1","LIMK2","SSH1","SSH2"),ISR_kinases=c("EIF2S1","EIF2AK1","EIF2AK2","EIF2AK3","EIF2AK4"),dephosphorylation=c("PPP1R15A","PPP1R15B","PPP1CA","PPP1CB","PPP1CC"),translation=c("EIF2B1","EIF2B2","EIF2B3","EIF2B4","EIF2B5","EIF2S2","EIF2S3","EIF4E","EIF4G1","EIF4EBP1"),ISR_ATF4=c("ATF4","DDIT3","ASNS","TRIB3","CHAC1","ATF3","SLC7A11","PSAT1","PHGDH","PPP1R15A"),mechanotransduction=c("YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4","MRTFA","MRTFB","SRF","CCN1","CCN2"),IRE1_XBP1=c("ERN1","XBP1","DNAJB9","EDEM1","EDEM2","SEC61A1","PDIA6"),ATF6_chaperones=c("ATF6","HSPA5","HSP90B1","CALR","CANX","PDIA4","HERPUD1"),inflammation=c("IL6","IL23A","IL12B","IFNB1","IL36G","CCL20","CXCL1","TNF","NFKBIA","IL1B"),IFN=c("IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","OAS1A","OAS2","RSAD2","STAT1"),differentiation=c("KRT1","KRT10","IVL","FLG","LOR","TGM1","ZNF750","KLF4","GRHL3"))
targets<-unique(unlist(sets));writeout(data.frame(panel=rep(names(sets),lengths(sets)),gene=unlist(sets,use.names=FALSE)),file.path(root,"panels.csv"))
dl<-function(url){p<-tempfile(fileext=".gz");download.file(url,p,mode="wb",quiet=TRUE);p}
symclean<-function(x){x<-toupper(trimws(as.character(x)));x[x=="CYR61"]<-"CCN1";x[x=="CTGF"]<-"CCN2";x[x=="MAL"]<- "MAL";x}
striprep<-function(t)trimws(gsub("[_ ,;-]*(rep(?:licate)?|biological[ _-]*rep)[_ -]*[0-9]+$","",t,ignore.case=TRUE,perl=TRUE))
symbolmap<-function(x,sym,counts,p){sym<-symclean(sym);ok<-!is.na(sym)&grepl("^[A-Z0-9][A-Z0-9.-]*$",sym)&!grepl("^[0-9]+$",sym);writeout(data.frame(feature=rownames(x),symbol=sym,retained=ok),file.path(p,"feature_mapping.csv"));if(counts)rowsum(x[ok,,drop=FALSE],sym[ok],reorder=FALSE)else avereps(x[ok,,drop=FALSE],ID=sym[ok])}
genemap<-function(species){tax<-switch(species,"Homo sapiens"="Homo_sapiens","Mus musculus"="Mus_musculus",stop("Unsupported organism"));read.delim(gzfile(dl(paste0("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/",tax,".gene_info.gz"))),check.names=FALSE)}
maparray<-function(e,p){x<-exprs(e);stopifnot(nrow(x)>100,all(is.finite(x)))
 g<-Table(getGEO(annotation(e)));names(g)<-tolower(names(g));names(g)<-gsub("[ _.-]+","_",names(g));j<-which(names(g)%in%c("gene_symbol","symbol","gene_assignment","gene_symbols"));if(!length(j))stop(paste("No unambiguous symbol annotation",paste(names(g),collapse=";")))
 sym<-g[[j[1]]][match(rownames(x),g$id)];if(names(g)[j[1]]=="gene_assignment"){sym<-sub("^.*? // ([^ ]+) //.*$","\\1",sym,perl=TRUE)}
 q<-quantile(x,c(.01,.5,.99));logf("Matrix quantiles",q);if(q[3]>100&&q[1]>=0){x<-log2(pmax(x,1));logf("Scale transformed log2(max(x,1))")}else logf("Retained submitter scale")
 symbolmap(x,sym,FALSE,p)}
countsgeo<-function(m,species,p){
 builds<-if(species=="Mus musculus")c("GRCm39","GRCm39.p6","GRCm38.p6","GRCm38")else c("GRCh38.p13","GRCh38")
 for(b in builds){u<-paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=",id,"&format=file&file=",id,"_raw_counts_",b,"_NCBI.tsv.gz");d<-tryCatch(read.delim(gzfile(dl(u)),check.names=FALSE),error=function(e)NULL)
 if(!is.null(d)&&nrow(d)>100&&all(m$gsm%in%names(d))){x<-as.matrix(d[,m$gsm,drop=FALSE]);if(is.numeric(x)&&all(is.finite(x))&&all(x>=0)&&all(abs(x-round(x))<1e-6)){rownames(x)<-as.character(d[[1]]);a<-genemap(species);sym<-a$Symbol[match(rownames(x),as.character(a$GeneID))];writeLines(u,file.path(p,"matrix_source.txt"));return(symbolmap(x,sym,TRUE,p))}}}
 stop("No verified NCBI raw count matrix; use author data adapter")}

# Author sample-level files: explicit raw-count columns only; no FPKM/TPM treated as counts.
# For Salmon quant.sf, aggregate TPM via versionless transcript IDs and analyze logTPM as exploratory.
author_matrix<-function(m,sp,p){
  ss<-m[,grepl("^supplementary_file",names(m)),drop=FALSE]
  if(!ncol(ss))stop("No sample supplementary URLs")
  url<-vapply(seq_len(nrow(m)),function(i){v<-as.character(unlist(ss[i,,drop=FALSE]));v<-v[grepl("^https?://|^ftp://",v)&grepl("(count|quant[.]sf|featurecounts).*([.]gz|[.]txt|[.]tsv|[.]csv|[.]sf)$",v,ignore.case=TRUE)];if(length(v)==1)sub("^ftp:","https:",v)else NA_character_},character(1))
  writeout(data.frame(gsm=m$gsm,url=url),file.path(p,"author_file_map.csv"))
  if(anyNA(url))stop("No unique explicit count/quant file for all samples; see metadata and supplementary directory")
  is_salmon<-grepl("quant[.]sf",url,ignore.case=TRUE);stopifnot(all(is_salmon)||!any(is_salmon))
  readone<-function(u){z<-dl(u);d<-if(grepl("[.]csv([.]gz)?$",u,ignore.case=TRUE))read.csv(gzfile(z),check.names=FALSE)else read.delim(gzfile(z),check.names=FALSE,comment.char="#");if(nrow(d)<100)stop("Invalid small expression table")
    if(all(is_salmon)){stopifnot(all(c("Name","TPM","NumReads")%in%names(d)));return(setNames(as.numeric(d$TPM),as.character(d$Name)))}
    nm<-tolower(names(d));cidx<-which(nm%in%c("count","counts","raw_count","raw_counts","read_count","read_counts","expected_count"));if(!length(cidx)&&ncol(d)==2&&grepl("count",u,ignore.case=TRUE))cidx<-2L
    if(length(cidx)!=1)stop("Author count columns ambiguous")
    z<-as.numeric(d[[cidx]]);if(any(!is.finite(z))||any(z<0)||any(abs(z-round(z))>1e-6))stop("Not verified integer counts")
    setNames(z,as.character(d[[1]]))}
  vs<-lapply(url,readone);if(any(vapply(vs,function(x)anyDuplicated(names(x))>0,logical(1))))stop("Duplicate feature IDs")
  ids<-Reduce(intersect,lapply(vs,names));if(length(ids)<100||length(ids)<.9*max(lengths(vs)))stop("Insufficient shared features")
  x<-sapply(vs,function(v)unname(v[ids]));rownames(x)<-ids;colnames(x)<-m$gsm
  a<-genemap(sp);ids2<-sub("[.][0-9]+$","",ids)
  if(mean(grepl("^ENS[A-Z]*[GT][0-9]+$",ids2))>.8){
    gtfurl<-if(sp=="Homo sapiens")"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" else "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M33/gencode.vM33.annotation.gtf.gz"
    z<-readLines(gzfile(dl(gtfurl)));typ<-if(all(is_salmon))"transcript" else "gene";z<-z[grepl(paste0("\t",typ,"\t"),z,fixed=TRUE)]
    field<-if(all(is_salmon))"transcript_id" else "gene_id"
    extract<-function(z,k)sub(paste0(".*",k,' "([^"]+)".*'),"\\1",z,perl=TRUE)
    idsmap<-sub("[.][0-9]+$","",extract(z,field));sy<-extract(z,"gene_name")
    sym<-sy[match(ids2,idsmap)]
    writeLines(gtfurl,file.path(p,"annotation_source.txt"))
    if(mean(!is.na(sym))<.8)stop("Ensembl mapping coverage <80%; correct annotation required")
  }else if(mean(grepl("^[0-9]+$",ids2))>.8){sym<-a$Symbol[match(ids2,as.character(a$GeneID))]}
  else if(mean(toupper(ids2)%in%toupper(a$Symbol))>.5){sym<-ids2}
  else stop("Unsupported author feature IDs")
  if(all(is_salmon)){x<-symbolmap(x,sym,TRUE,p);x<-log2(x+0.1);writeLines("Author Salmon TPM summed by gene, log2(TPM+0.1); exploratory limma, not count-based DE",file.path(p,"matrix_source.txt"));return(list(x=x,counts=FALSE))}
  writeLines("Author sample-level verified raw counts",file.path(p,"matrix_source.txt"));list(x=symbolmap(x,sym,TRUE,p),counts=TRUE)
}
loadrna<-function(m,sp,p){tryCatch(list(x=countsgeo(m,sp,p),counts=TRUE),error=function(e){message(conditionMessage(e));author_matrix(m,sp,p)})}

# Retain explicit metadata factors; never silently interpret dose/time as replicate.
infergroups<-function(m){
 t<-tolower(trimws(m$title));t<-gsub("[[:space:]]+"," ",t);g<-striprep(t)
 if(id=="GSE78028"){g<-ifelse(grepl("parental",t),"parental",ifelse(grepl("wt-actin",t),"WTactin",ifelse(grepl("nls-actin",t),"NLSactin",NA)));return(g)}
 if(id=="GSE36588"){
   # explicit control / GSN overexpression only, no inference from arbitrary clone numbers
   g<-ifelse(grepl("empty|vector|mock|control",t)&!grepl("gelsolin|gsn",t),"vector",ifelse(grepl("gelsolin|\\bgsn\\b|gsn[-_0-9]",t)&!grepl("control|empty|vector",t),"GSN_OE",NA))
   if(all(!is.na(g))&&sum(g=="vector")>=2&&sum(g=="GSN_OE")>=2)return(g)
 }
 # Construct group from curated characteristic fields, avoiding unique donor/replicate labels.
 cc<-m[,grepl("^characteristics",names(m)),drop=FALSE]
 if(ncol(cc)){keys<-lapply(cc,function(x){z<-sub(":.*$","",as.character(x));unique(tolower(trimws(z)))});keep<-vapply(keys,function(k)length(k)==1&&grepl("genotype|treatment|condition|time|dose|concentration|stimulus|drug|cell type|cell line|assay|fraction|library type|stress|perturbation|infection|rna type",k)&&!grepl("replicate|donor|batch|sample id|animal id",k),logical(1))
 if(any(keep)){a<-cc[,keep,drop=FALSE];cand<-apply(a,1,paste,collapse=" | ");nn<-table(cand);if(length(nn)>1&&all(nn>=2)&&!anyNA(cand))return(cand)}}
 # Explicit rep suffix is removed; bare numeric suffix only if ALL groups show a complete >=2 replicate set.
 if(all(table(g)>=2)&&length(unique(g))>1)return(g)
 g2<-trimws(sub("[_ ,;-]+[0-9]+$","",g));suf<-sub("^.*[_ ,;-]+([0-9]+)$","\\1",g)
 if(all(g2!=g)&&all(table(g2)>=2)&&length(unique(g2))>1&&all(vapply(split(suf,g2),function(z)length(unique(z))==length(z),logical(1))))return(g2)
 rep(NA_character_,nrow(m))}
plancontrasts<-function(groups){
 lev<-unique(groups);if(id=="GSE78028"&&all(c("parental","WTactin","NLSactin")%in%lev))return(data.frame(test=c("WTactin","NLSactin","NLSactin"),ref=c("parental","parental","WTactin"),scope="verified_title"))
 if(id=="GSE36588"&&all(c("vector","GSN_OE")%in%lev))return(data.frame(test="GSN_OE",ref="vector",scope="explicit_label"))
 if(id%in%c("GSE273599","GSE273600","GSE273601","GSE275775","GSE248013")){
  rows<-list();add<-function(a,b,scope){if(a%in%lev&&b%in%lev)rows[[length(rows)+1]]<<-data.frame(test=a,ref=b,scope=scope)}
  for(a in lev){
   if(id=="GSE273599"&&grepl("dim",a)){b<-sub("dim[^,]+,.*$","nt, 0h",a);add(a,b,"within_genotype_vs_0h")}
   if(id=="GSE273600"&&!grepl(", ut,",a)){b<-sub(", [^,]+, ([^,]+)$",", ut, \\1",a);add(a,b,"time_matched_within_cell_line")}
   if(id=="GSE273601"&&grepl("dim",a)){
    # UT and UT2 represent distinct baseline groups; do not assign high/low dose to a batch without explicit metadata.
    if(grepl("dim [.]01 |dim [.]195 ",a))add(a,"dmrperk, ut, 0h","low_dose_vs_UT_candidate")
    if(grepl("dim 3 nm",a))add(a,"dmrperk, ut 2, 0h","high_dose_vs_UT2_candidate")
   }
   if(id=="GSE275775"&&grepl("latb",a)){if(grepl("24hr",a))add(a,"d19 pps, control, 24hr","time_matched_24h")else add(a,"d19 pps, control, 0hr","vs_baseline_time_confounded")}
   if(id=="GSE248013"&&grepl("_bdnf_",a))add(a,sub("_bdnf_","_veh_",a),"within_genotype_assay")
   if(id=="GSE248013"&&grepl("^ko_",a))add(a,sub("^ko_","wt_",a),"within_treatment_assay")
  }
  if(length(rows))return(unique(do.call(rbind,rows)))
 }
 # Metadata-characteristic designs: compare only one changed field (treatment/genotype/time/dose).
 # Generic title groups: provide exploratory candidate pairs only; no causal contrast asserted.
 tok<-strsplit(lev," | ",fixed=TRUE)
 pairs<-list()
 for(i in seq_along(lev))for(j in seq_along(lev)){
 if(i==j)next
 a<-tok[[i]];b<-tok[[j]]
 if(length(a)>1&&length(a)==length(b)&&sum(a!=b)==1){
  ia<-which(a!=b);ka<-sub(":.*","",a[ia]);kb<-sub(":.*","",b[ia]);if(ka!=kb||!grepl("genotype|treatment|condition|time|dose|concentration|stimulus|drug|stress|perturbation",ka,ignore.case=TRUE))next
  av<-tolower(sub("^[^:]+:\\s*","",a[ia]));bv<-tolower(sub("^[^:]+:\\s*","",b[ia]));
  base<-grepl("^(wt|wild.?type|control|untreated|vehicle|dmso|mock|empty vector|0(\\s*(h|hr|hours|nm|um|min))?|none|no treatment)$",bv,perl=TRUE)
  if(base&&av!=bv)pairs[[length(pairs)+1]]<-data.frame(test=lev[i],ref=lev[j],scope="metadata_one_factor")
 }}
 if(length(pairs))return(unique(do.call(rbind,pairs)))
 # No automatic comparison for ambiguous condition names. Output candidate groups and require curation.
 data.frame(test=character(),ref=character(),scope=character())
}
score_expr<-function(x,m,p,design=NULL){
 ix<-lapply(sets,function(z)which(rownames(x)%in%setdiff(z,"GSN")))
 z<-t(scale(t(x)));z[!is.finite(z)]<-NA
 scores<-sapply(ix,function(i)if(length(i)>=3)colMeans(z[i,,drop=FALSE],na.rm=TRUE)else rep(NA,ncol(x)))
 target<-x[intersect(targets,rownames(x)),,drop=FALSE]
 writeout(data.frame(gsm=colnames(x),t(target),check.names=FALSE),file.path(p,"target_expression.csv"))
 writeout(data.frame(gsm=colnames(x),group=m$group,scores),file.path(p,"sample_signatures.csv"))
 writeout(data.frame(panel=names(ix),n=lengths(ix)),file.path(p,"panel_coverage.csv"))
 if(!"GSN"%in%rownames(x))return(invisible(NULL))
 correl<-function(a,b){k<-is.finite(a)&is.finite(b);if(sum(k)<4||sd(a[k])==0||sd(b[k])==0)return(c(n=sum(k),rho=NA,p=NA));t<-cor.test(a[k],b[k],method="spearman",exact=FALSE);c(n=sum(k),rho=unname(t$estimate),p=t$p.value)}
 covars<-cbind(scores,t(target[setdiff(rownames(target),"GSN"),,drop=FALSE]))
 corrs<-do.call(rbind,lapply(colnames(covars),function(k){a<-x["GSN",];b<-covars[,k];r<-correl(a,b);v<-c(n=NA,rho=NA,p=NA);ok<-is.finite(a)&is.finite(b);if(!is.null(design)&&sum(ok)>=ncol(design)+5&&qr(design[ok,,drop=FALSE])$rank==ncol(design)){v<-correl(lm.fit(design[ok,,drop=FALSE],a[ok])$residuals,lm.fit(design[ok,,drop=FALSE],b[ok])$residuals);v["p"]<-NA} # residual rho descriptive; no naive residual p
 data.frame(variable=k,n=r[1],rho=r[2],p=r[3],adjusted_n=v[1],adjusted_rho=v[2])}))
 corrs$FDR<-p.adjust(corrs$p,"BH");writeout(corrs,file.path(p,"GSN_correlations.csv"))
}
fit<-function(x,m,counts,p){
 stopifnot(identical(colnames(x),m$gsm));groups<-infergroups(m);m$group<-groups
 writeout(m,file.path(p,"metadata_with_candidate_groups.csv"));print(data.frame(gsm=m$gsm,title=m$title,group=groups))
 if(anyNA(groups)||length(unique(groups))<2||any(table(groups)<2)){if(counts){y<-calcNormFactors(DGEList(x));x<-cpm(y,log=TRUE,prior.count=2)};score_expr(x,m,p);writeLines("Metadata groups unresolved or unreplicated: target expression only; pooled correlations exploratory",file.path(p,"CURATION_REQUIRED.txt"));return(FALSE)}
 lev<-unique(groups);m$group<-groups;design<-model.matrix(~0+factor(groups,levels=lev));colnames(design)<-paste0("G",seq_along(lev))
 plan<-plancontrasts(groups);writeout(data.frame(group=lev,code=colnames(design),n=as.integer(table(factor(groups,levels=lev)))),file.path(p,"group_map.csv"));writeout(plan,file.path(p,"contrast_plan.csv"))
 if(counts){y<-DGEList(x);keep<-filterByExpr(y,design=design);y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);v<-voom(y,design,plot=FALSE);x<-v$E;f<-lmFit(v,design)}else f<-lmFit(x,design)
 score_expr(x,m,p,design)
 if(!nrow(plan)){writeLines("Groups detected, contrast requires manual curation. No inferential results generated.",file.path(p,"CURATION_REQUIRED.txt"));return(FALSE)}
 cm<-matrix(0,ncol(design),nrow(plan),dimnames=list(colnames(design),paste0("C",seq_len(nrow(plan)))))
 for(j in seq_len(nrow(plan))){cm[match(plan$test[j],lev),j]<-1;cm[match(plan$ref[j],lev),j]<- -1}
 f<-eBayes(contrasts.fit(f,cm),trend=!counts,robust=TRUE)
 de<-do.call(rbind,lapply(seq_len(ncol(cm)),function(j){d<-topTable(f,coef=j,number=Inf,sort.by="none");data.frame(contrast=colnames(cm)[j],test=plan$test[j],ref=plan$ref[j],gene=rownames(d),d,check.names=FALSE)}))
 writeout(de,file.path(p,"DE_all.csv"));writeout(de[de$gene%in%targets,],file.path(p,"DE_targets.csv"))
 # Within each contrast CAMERA FDR; overlapping targeted gene panels, not a direct assay of activity.
 ii<-lapply(sets,function(z)which(rownames(x)%in%setdiff(z,"GSN")));ii<-ii[lengths(ii)>=3]
 cam<-do.call(rbind,lapply(seq_len(ncol(cm)),function(j){d<-camera(x,ii,design,contrast=cm[,j]);data.frame(contrast=colnames(cm)[j],test=plan$test[j],ref=plan$ref[j],panel=rownames(d),d)}))
 writeout(cam,file.path(p,"signature_camera.csv"));print(de[de$gene%in%c("GSN","PPP1R15A","PPP1R15B","EIF2AK2","EIF2AK3","ATF4","DDIT3","CFL1"),c("contrast","gene","logFC","P.Value","adj.P.Val")]);print(cam);TRUE
}
tryCatch({
 url<-paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",sub("[0-9]{3}$","nnn",id),"/",id,"/suppl/filelist.txt")
 inventory<-tryCatch(readLines(url,warn=FALSE),error=function(e)conditionMessage(e));writeLines(inventory,file.path(root,"supplementary_inventory.txt"));print(head(inventory,50))
 es<-getGEO(id,GSEMatrix=TRUE,AnnotGPL=FALSE,getGPL=FALSE)
 statuses<-list()
 for(k in seq_along(es)){
 e<-es[[k]];m<-pData(e);m<-data.frame(gsm=rownames(m),m,check.names=FALSE);p<-file.path(root,paste0(annotation(e),"_",k));dir.create(p,recursive=TRUE,showWarnings=FALSE);writeout(m,file.path(p,"metadata.csv"));print(m[,c("gsm","title")]); print(head(m[,grepl("^characteristics|^supplementary_file|^data_processing",names(m)),drop=FALSE],3))
 statuses[[k]]<-tryCatch({
 sp<-unique(as.character(m$organism_ch1));stopifnot(length(sp)==1,sp%in%c("Homo sapiens","Mus musculus"))
 if(id=="GSE18115"){
  x<-maparray(e,p);stopifnot(ncol(x)==8)
  m$group<-as.character(m$title);score_expr(x,m,p)
  pairs<-list(c("4h_LPS_pIC_soluble","4h_LPS"),c("16h_LPS_pIC_soluble","16h_LPS"),c("16h_LPS_pIC_lipofected","16h_LPS_ctrl_lipofected"))
  des<-do.call(rbind,lapply(pairs,function(q){j<-match(q,m$title);stopifnot(!anyNA(j));data.frame(test=q[1],ref=q[2],gene=rownames(x),log2_difference=x[,j[1]]-x[,j[2]])}))
  writeout(des[des$gene%in%targets,],file.path(p,"descriptive_target_contrasts.csv"));print(des[des$gene%in%c("GSN","PPP1R15A","ATF4","DDIT3","EIF2AK2"),]);writeLines("One array per condition; descriptive differences only; no statistical DE",file.path(p,"LIMITATION.txt")); "DESCRIPTIVE_ONLY"
 }else if(id=="GSE36588"){
  x<-maparray(e,p);cl<-sub("_replica[tr]e [0-9]+$","",tolower(m$title));# clone IDs, not technical repeats
  stopifnot(length(unique(cl))==6,all(grepl("^clone [0-9]+$|^empty vector control[0-9]+$",cl)))
  # The submitter scale appears ratio-normalized around 1. Require positive values and document log transform.
  if(median(x)>0.5&&median(x)<2&&all(x>0)){x<-log2(x);writeLines("log2 submitter positive ratio-like expression; clone-averaged, verify original normalization",file.path(p,"matrix_source.txt"))}
  lev<-unique(cl);symnames<-rownames(x);x<-sapply(lev,function(k)rowMeans(x[,cl==k,drop=FALSE]));rownames(x)<-symnames
  # reconstruct symbol names from averaged matrix names returned by sapply; preserve original gene row names
  m2<-data.frame(gsm=lev,title=ifelse(grepl("^clone",lev),paste("GSN",lev),paste("empty vector",lev)))
  colnames(x)<-lev;ok<-fit(x,m2,FALSE,p);if(ok)"CLONE_LEVEL_DE_DONE"else"CURATION_REQUIRED"
 }else if(id=="GSE248013"){
  t<-tolower(m$title);stopifnot(all(grepl("^(wt|ko)_(bdnf|veh)_(totlys|trap)[1-3]$",t)))
  writeout(data.frame(gsm=m$gsm,title=m$title,assay=ifelse(grepl("totlys",t),"total_RNA","TRAP")),file.path(p,"assay_map.csv"))
  status<-c();for(assay in c("totlys","trap")){k<-grepl(assay,t);pp<-file.path(p,assay);dir.create(pp,recursive=TRUE);status<-c(status,tryCatch({a<-loadrna(m[k,,drop=FALSE],sp,pp);fit(a$x,m[k,,drop=FALSE],a$counts,pp);paste0(assay,"_screened")},error=function(e){writeLines(conditionMessage(e),file.path(pp,"BLOCKER.txt"));paste0(assay,"_blocked")}))}
  writeLines("TRAP enrichment interaction requires verified matched biological sample IDs and assay-specific counts; not inferred from separate significance tests.",file.path(p,"TE_PENDING.txt"));paste(status,collapse=";")
 }else if(id=="GSE69800"){
  # Mixed RNA/Ribo/TRAP assays: archive metadata and inventory. Analyze RNA only if explicit assay labels
  # identify it; author Ribo/TRAP counts and matched sample design required for TE. Never pool assays.
  fields<-m[,grepl("^title$|^source_name|^characteristics",names(m)),drop=FALSE];alltext<-tolower(apply(fields,1,paste,collapse=" | "))
  ribo<-grepl("ribosome profiling|ribosome footprint|ribo.?seq|\\brpf\\b|\\btrap\\b|polysom|ribosome.bound|ribosome-associated",alltext)
  rna<-grepl("rna.?seq|total rna|input rna|\\bmrna\\b",alltext)&!ribo
  writeout(data.frame(gsm=m$gsm,title=m$title,RNA_candidate=rna,RIBO_TRAP_candidate=ribo),file.path(p,"assay_candidates.csv"))
  if(sum(rna)<4||any(!rna&!ribo))stop("Mixed assay: explicit RNA/Ribo/TRAP sample map requires curation; TE blocked")
  m<-m[rna,,drop=FALSE];a<-loadrna(m,sp,p);ok<-fit(a$x,m,a$counts,p);writeLines("RNA abundance only. Ribo/TRAP author counts and matched sample map required for TE interaction.",file.path(p,"TE_PENDING.txt"));if(ok)"RNA_ANALYZED_TE_PENDING" else "RNA_SCREEN_TE_PENDING"
 }else{
  array<-id%in%c("GSE18115","GSE36588","GSE78028")
  a<-if(array)list(x=maparray(e,p),counts=FALSE)else loadrna(m,sp,p)
  x<-a$x[,m$gsm,drop=FALSE];if(fit(x,m,a$counts,p))"DE_DONE" else "CURATION_REQUIRED"
 }
 },error=function(e){message(conditionMessage(e));writeLines(conditionMessage(e),file.path(p,"BLOCKER.txt")); "BLOCKED"})
 }
 writeout(data.frame(platform=seq_along(es),status=unlist(statuses)),file.path(root,"status.csv"));print(statuses)
 capture.output(sessionInfo(),file=file.path(root,"sessionInfo.txt"))
},error=function(e){message(conditionMessage(e));writeLines(conditionMessage(e),file.path(root,"BLOCKER.txt"));quit(status=1)})
