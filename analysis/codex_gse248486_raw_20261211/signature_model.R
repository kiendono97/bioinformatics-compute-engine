suppressPackageStartupMessages({library(DESeq2);library(jsonlite)})
meta<-fromJSON('analysis/codex_gse248486_raw_20261211/samples.json');meta<-meta[order(meta$sample_alias),];rownames(meta)<-meta$sample_alias;meta$condition<-factor(meta$condition,levels=c('control','ZNF750_KD'))
x<-read.csv('signature_report/joint_signature_counts.csv',check.names=FALSE);x<-x[match(meta$sample_alias,x$sample),];stopifnot(identical(x$sample,meta$sample_alias))
js<-lapply(meta$sample_alias,function(s){z<-read.delim(file.path('samples',s,'genome_junction_counts.tsv.gz'))[,c('junction_id','unique_pair_names')];names(z)[2]<-s;z})
m<-Reduce(function(a,b)merge(a,b,by='junction_id',all=TRUE),js);rownames(m)<-m$junction_id;m<-as.matrix(m[,meta$sample_alias]);m[is.na(m)]<-0;storage.mode(m)<-'integer'
background<-m[rowSums(m>=5)>=3,,drop=FALSE];stopifnot(nrow(background)>1000)
sig<-t(as.matrix(x[,c('cGSN_P0','cGSN_P1','pGSN_P2')]));colnames(sig)<-meta$sample_alias;rownames(sig)<-paste0('SIGNATURE__',rownames(sig));storage.mode(sig)<-'integer'
all<-rbind(background,sig);keep<-rowSums(all>=5)>=3
d<-DESeqDataSetFromMatrix(all[keep,],colData=meta,design=~condition)
# Supplementary read-evidence normalization from background junctions only.
sizeFactors(d)<-estimateSizeFactorsForMatrix(background)
d<-DESeq(d,quiet=TRUE,minReplicatesForReplace=Inf)
r<-as.data.frame(results(d,contrast=c('condition','ZNF750_KD','control'),alpha=.05));r$feature<-rownames(r);r$CI95_low<-r$log2FoldChange-qnorm(.975)*r$lfcSE;r$CI95_high<-r$log2FoldChange+qnorm(.975)*r$lfcSE
z<-merge(data.frame(feature=rownames(sig)),r,by='feature',all.x=TRUE,sort=FALSE);z$passed_count_filter<-z$feature%in%rownames(d);z$FDR_three_signature_endpoints<-p.adjust(z$pvalue,method='BH',n=3);z$model_scope<-'Exploratory joint query-name signature count response; genome-wide junction background; not full-length transcript or absolute promoter activity.'
write.csv(z,'signature_report/joint_signature_effects.csv',row.names=FALSE)
write.csv(data.frame(sample=colnames(d),size_factor=sizeFactors(d)),'signature_report/junction_background_size_factors.csv',row.names=FALSE)
write.csv(sig,'signature_report/joint_signature_raw_matrix.csv')
capture.output(sessionInfo(),file='signature_report/R_sessionInfo.txt');print(z)
