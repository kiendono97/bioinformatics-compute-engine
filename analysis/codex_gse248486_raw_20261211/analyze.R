suppressPackageStartupMessages({library(tximport);library(DESeq2);library(jsonlite)})
dir.create('report',showWarnings=FALSE)
meta <- fromJSON('analysis/codex_gse248486_raw_20261211/samples.json')
meta <- meta[order(meta$sample_alias),];rownames(meta)<-meta$sample_alias
meta$condition<-factor(meta$condition,levels=c('control','ZNF750_KD'))
stopifnot(nrow(meta)==6,length(unique(meta$sample_alias))==6,all(table(meta$condition)==3))
files<-setNames(file.path('samples',meta$sample_alias,'quant','quant.sf'),meta$sample_alias)
stopifnot(all(file.exists(files)))
map<-read.delim('reference/tx2gene.tsv',check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(map$transcript))
isgsn<-map$symbol=='GSN';stopifnot(sum(isgsn)==16)
txgene<-map[,c('transcript','gene')]
txclass<-txgene;txclass$gene[isgsn]<-paste0('GSN__',map$endpoint[isgsn])
txcombined<-txclass;txcombined$gene[txcombined$gene%in%c('GSN__cGSN_P0','GSN__cGSN_P1')]<-'GSN__cGSN_total'
fit<-function(tx2gene,label){
  ti<-tximport(files,type='salmon',tx2gene=tx2gene,countsFromAbundance='no',dropInfReps=TRUE)
  d<-DESeqDataSetFromTximport(ti,colData=meta,design=~condition)
  keep<-rowSums(counts(d))>=10;d<-d[keep,]
  d<-DESeq(d,quiet=TRUE,minReplicatesForReplace=Inf)
  rr<-as.data.frame(results(d,contrast=c('condition','ZNF750_KD','control'),alpha=.05))
  rr$feature<-rownames(rr);rr$CI95_low<-rr$log2FoldChange-qnorm(.975)*rr$lfcSE;rr$CI95_high<-rr$log2FoldChange+qnorm(.975)*rr$lfcSE
  rr$FDR_genomewide<-rr$padj;rr$model<-label
  rr$max_Cook<-apply(assays(d)[['cooks']],1,max,na.rm=TRUE)
  rr$p_filtered<-is.na(rr$pvalue)
  write.csv(rr,gzfile(paste0('report/',label,'_genomewide.csv.gz')),row.names=FALSE)
  write.csv(as.data.frame(counts(d,normalized=TRUE)),gzfile(paste0('report/',label,'_normalized_counts.csv.gz')))
  qc<-data.frame(sample=colnames(d),condition=meta$condition,library_count_sum=colSums(ti$counts))
  write.csv(qc,paste0('report/',label,'_library_counts.csv'),row.names=FALSE)
  list(txi=ti,dds=d,result=rr)
}
primary<-fit(txclass,'promoter_class_model')
combined<-fit(txcombined,'combined_cGSN_model')
gene<-fit(txgene,'gene_model')
endpoints<-c('GSN__cGSN_P0','GSN__cGSN_P1','GSN__pGSN_P2','GSN__unclassified','GSN__cGSN_total')
rows<-lapply(endpoints,function(k){
  z<-if(k=='GSN__cGSN_total')combined$result else primary$result
  if(k%in%z$feature){z[z$feature==k,]}else data.frame(baseMean=NA,log2FoldChange=NA,lfcSE=NA,stat=NA,pvalue=NA,padj=NA,feature=k,CI95_low=NA,CI95_high=NA,FDR_genomewide=NA,model=if(k=='GSN__cGSN_total')'combined_cGSN_model'else'promoter_class_model',max_Cook=NA,p_filtered=TRUE)
})
panel<-do.call(rbind,rows);panel$FDR_planned_five_endpoints<-p.adjust(panel$pvalue,method='BH',n=5)
panel$fold_change<-2^panel$log2FoldChange
panel$CI_note<-'Wald 95% CI conditional on Salmon estimated counts and tximport length offsets; bootstrap allocation uncertainty not propagated.'
write.csv(panel,'report/GSN_planned_endpoint_effects.csv',row.names=FALSE)
gsnid<-unique(map$gene[isgsn]);stopifnot(length(gsnid)==1)
write.csv(gene$result[gene$result$feature==gsnid,],'report/total_GSN_gene_effect.csv',row.names=FALSE)
markers<-c('ZNF750','KLF4','KRT14','KRT10','IVL','FLG','LOR','LORICRIN')
sel<-gene$result[gene$result$feature%in%map$gene[map$symbol%in%markers],]
sel$symbol<-map$symbol[match(sel$feature,map$gene)];write.csv(sel,'report/manipulation_and_differentiation_markers.csv',row.names=FALSE)
# Complete full-genome alignment counts, one count per junction per unique query name.
js<-lapply(meta$sample_alias,function(s){
  p<-file.path('samples',s,'genome_junction_counts.tsv.gz');stopifnot(file.exists(p))
  z<-read.delim(p,check.names=FALSE)[,c('junction_id','unique_pair_names')];stopifnot(!anyDuplicated(z$junction_id));names(z)[2]<-s;z
})
jm<-Reduce(function(a,b)merge(a,b,by='junction_id',all=TRUE),js)
target<-fromJSON('reference/junction_targets.json')
missing<-setdiff(target$junction_id,jm$junction_id)
if(length(missing)>0){extra<-data.frame(junction_id=missing);for(s in meta$sample_alias)extra[[s]]<-0;jm<-rbind(jm,extra)}
rownames(jm)<-jm$junction_id;jm<-as.matrix(jm[,meta$sample_alias]);jm[is.na(jm)]<-0;storage.mode(jm)<-'integer'
write.csv(jm,gzfile('report/genome_junction_count_matrix.csv.gz'))
keep<-rowSums(jm>=5)>=3
stopifnot(sum(keep)>1000)
jd<-DESeqDataSetFromMatrix(jm[keep,],colData=meta,design=~condition)
# Fixed junction lengths: sample factors from whole-transcriptome gene estimated counts;
# no transcript-length offsets are applied to a fixed junction count.
sf<-estimateSizeFactorsForMatrix(round(gene$txi$counts));stopifnot(all(is.finite(sf)),all(sf>0));sizeFactors(jd)<-sf
jd<-DESeq(jd,quiet=TRUE,minReplicatesForReplace=Inf)
jr<-as.data.frame(results(jd,contrast=c('condition','ZNF750_KD','control'),alpha=.05))
jr$junction_id<-rownames(jr);jr$CI95_low<-jr$log2FoldChange-qnorm(.975)*jr$lfcSE;jr$CI95_high<-jr$log2FoldChange+qnorm(.975)*jr$lfcSE
jr$FDR_genomewide_junctions<-jr$padj
write.csv(jr,gzfile('report/genome_junction_DE.csv.gz'),row.names=FALSE)
jt<-merge(data.frame(junction_id=target$junction_id),jr,by='junction_id',all.x=TRUE,sort=FALSE)
jt$passed_count_filter<-jt$junction_id%in%rownames(jm)[keep]
jt$FDR_GSN_junction_family<-p.adjust(jt$pvalue,method='BH',n=nrow(jt))
write.csv(jt,'report/GSN_junction_effects.csv',row.names=FALSE)
write.csv(data.frame(sample=meta$sample_alias,junction_size_factor=sf),'report/junction_normalization.csv',row.names=FALSE)
pdf('report/genomewide_QC.pdf',width=9,height=7)
vs<-varianceStabilizingTransformation(gene$dds,blind=TRUE)
print(plotPCA(vs,intgroup='condition')+ggplot2::ggtitle('Gene-level QC; n=3 libraries per group, donor identity unknown'))
plotDispEsts(primary$dds,main='Promoter-class model dispersion');plotMA(primary$dds,main='Primary class model')
plotDispEsts(jd,main='Genome-wide junction dispersion');dev.off()
capture.output(sessionInfo(),file='report/R_sessionInfo.txt')
status<-list(samples=6,design='~condition; KD minus control; donor pairing not assumed',RNA_FDR_family='five predeclared endpoints P0/P1/pP2/unclassified/cGSNtotal plus genome-wide adjusted p in each model',junction_filter='at least 5 unique query names in at least 3/6 libraries; group-blind',junction_total_features=nrow(jm),junction_tested_features=sum(keep),junction_annotated_GSN_features=nrow(target),junction_size_factors='median-ratio factors from whole-transcriptome gene estimated counts, fixed junction lengths',replicate_limit='3 libraries/group; independent named donors unverified',CI='approximate Wald 95%; no shrinkage; conditional on estimated counts; quantification uncertainty not propagated',Cook_filter_preserved=TRUE)
write_json(status,'report/statistical_status.json',pretty=TRUE,auto_unbox=TRUE)
print(panel);cat('STATISTICAL_ANALYSIS_COMPLETE\n')
