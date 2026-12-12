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
 stop("No verified NCBI raw count matrix; review supplementary inventory, do not substitute normalized values")}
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
 e<-es[[k]];m<-pData(e);m<-data.frame(gsm=rownames(m),m,check.names=FALSE);p<-file.path(root,paste0(annotation(e),"_",k));dir.create(p,recursive=TRUE,showWarnings=FALSE);writeout(m,file.path(p,"metadata.csv"));print(m[,c("gsm","title")])
 statuses[[k]]<-tryCatch({
 sp<-unique(as.character(m$organism_ch1));stopifnot(length(sp)==1,sp%in%c("Homo sapiens","Mus musculus"))
 if(id%in%c("GSE69800","GSE248013")){
  # Mixed RNA/Ribo/TRAP assays: archive metadata and inventory. Analyze RNA only if explicit assay labels
  # identify it; author Ribo/TRAP counts and matched sample design required for TE. Never pool assays.
  fields<-m[,grepl("^title$|^source_name|^characteristics",names(m)),drop=FALSE];alltext<-tolower(apply(fields,1,paste,collapse=" | "))
  ribo<-grepl("ribosome profiling|ribosome footprint|ribo.?seq|\\brpf\\b|\\btrap\\b|polysom|ribosome.bound|ribosome-associated",alltext)
  rna<-grepl("rna.?seq|total rna|input rna|\\bmrna\\b",alltext)&!ribo
  writeout(data.frame(gsm=m$gsm,title=m$title,RNA_candidate=rna,RIBO_TRAP_candidate=ribo),file.path(p,"assay_candidates.csv"))
  if(sum(rna)<4||any(!rna&!ribo))stop("Mixed assay: explicit RNA/Ribo/TRAP sample map requires curation; TE blocked")
  m<-m[rna,,drop=FALSE];x<-countsgeo(m,sp,p);ok<-fit(x,m,TRUE,p);writeLines("RNA abundance only. Ribo/TRAP author counts and matched sample map required for TE interaction.",file.path(p,"TE_PENDING.txt"));if(ok)"RNA_ANALYZED_TE_PENDING" else "RNA_SCREEN_TE_PENDING"
 }else{
  array<-id%in%c("GSE18115","GSE36588","GSE78028")
  x<-if(array)maparray(e,p)else countsgeo(m,sp,p)
  x<-x[,m$gsm,drop=FALSE];if(fit(x,m,!array,p))"DE_DONE" else "CURATION_REQUIRED"
 }
 },error=function(e){message(conditionMessage(e));writeLines(conditionMessage(e),file.path(p,"BLOCKER.txt")); "BLOCKED"})
 }
 writeout(data.frame(platform=seq_along(es),status=unlist(statuses)),file.path(root,"status.csv"));print(statuses)
 capture.output(sessionInfo(),file=file.path(root,"sessionInfo.txt"))
},error=function(e){message(conditionMessage(e));writeLines(conditionMessage(e),file.path(root,"BLOCKER.txt"));quit(status=1)})
