suppressPackageStartupMessages({library(tximport);library(jsonlite)})
dir.create('allocation_report',showWarnings=FALSE)
meta<-fromJSON('analysis/codex_gse248486_raw_20261211/samples.json');meta<-meta[order(meta$sample_alias),]
files<-setNames(file.path('samples',meta$sample_alias,'quant','quant.sf'),meta$sample_alias);stopifnot(all(file.exists(files)))
tx<-tximport(files,type='salmon',txOut=TRUE,dropInfReps=FALSE)
sets<-list(cGSN_P0='ENST00000373823.7',cGSN_P1='ENST00000432226.7',pGSN_P2='ENST00000373818.8',cGSN_total=c('ENST00000373823.7','ENST00000432226.7'))
classification<-read.delim('analysis/codex_gse248486_raw_20261211/validated_classification.tsv',header=FALSE,col.names=c('transcript','class'))
sets$unclassified<-classification$transcript[classification$class=='unclassified']
rows<-list()
for(s in meta$sample_alias){
  bs<-tx$infReps[[s]];stopifnot(!is.null(bs),ncol(bs)==50,nrow(bs)==nrow(tx$counts))
  if(is.null(rownames(bs)))rownames(bs)<-rownames(tx$counts)
  stopifnot(identical(rownames(bs),rownames(tx$counts)))
  for(ep in names(sets)){
    ids<-sets[[ep]];stopifnot(all(ids%in%rownames(bs)))
    v<-colSums(bs[ids,,drop=FALSE]);q<-quantile(v,c(.025,.975));m<-mean(v)
    rows[[length(rows)+1]]<-data.frame(sample=s,condition=meta$condition[match(s,meta$sample_alias)],endpoint=ep,point_estimated_counts=sum(tx$counts[ids,s]),bootstrap_mean=m,allocation_CI95_low=q[1],allocation_CI95_high=q[2],allocation_CV=if(m>0)sd(v)/m else NA,bootstrap_replicates=50,scope='Inferential allocation uncertainty conditional on one observed library; not biological CI or a between-condition test')
  }
}
out<-do.call(rbind,rows);write.csv(out,'allocation_report/per_library_allocation_uncertainty.csv',row.names=FALSE)
write_json(list(sample_count=6,inferential_replicates_per_sample=50,no_between_condition_p_value=TRUE,does_not_replace_RNA_Wald_CI=TRUE),'allocation_report/scope.json',pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file='allocation_report/R_sessionInfo.txt');print(out)
