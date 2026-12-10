# Replicated-study follow-up using tximport length offsets and DESeq2 count models.
# Reads existing complete Salmon artifacts; never redownloads or reruns FASTQs.
suppressPackageStartupMessages({library(tximport);library(DESeq2);library(jsonlite)})
acc <- commandArgs(trailingOnly=TRUE)[1]
dir.create('count_report',showWarnings=FALSE)
metadata <- read.csv('report/expression_TPM_estimated_counts.csv',stringsAsFactors=FALSE,check.names=FALSE)
files <- list.files('samples',pattern='^quant.sf$',recursive=TRUE,full.names=TRUE)
names(files) <- basename(dirname(dirname(files)))
stopifnot(!anyDuplicated(names(files)),setequal(names(files),metadata$gsm))
files <- files[metadata$gsm];rownames(metadata) <- metadata$gsm
map <- unlist(fromJSON('reference/genes.json'),use.names=TRUE);cls <- read.delim('reference/classification.tsv',header=FALSE,stringsAsFactors=FALSE)
map[map=='LORICRIN'] <- 'LOR' # NCBI Gene 4014 alias; match requested marker output label.
map[cls$V1] <- cls$V2
tx2gene <- data.frame(TXNAME=names(map),GENEID=unname(map))
txi <- tximport(files,type='salmon',tx2gene=tx2gene,countsFromAbundance='no',dropInfReps=TRUE)
write.csv(txi$counts,'count_report/estimated_counts_all_features.csv')
write.csv(txi$length,'count_report/average_effective_lengths.csv')
features <- c('cGSN','pGSN','unclassified','ZNF750','KLF4','AHR','SRF','YBX1','YBX3','BACH1','NME2','EHF','ZNF302','KRT14','KRT10','IVL','FLG','LOR','FOXC1')
all_results <- list();models <- list()
fit <- function(label,meta,design,contrasts) {
 ii <- match(rownames(meta),colnames(txi$counts));stopifnot(!anyNA(ii))
 tt <- txi;for(n in c('counts','abundance','length'))tt[[n]] <- tt[[n]][,ii,drop=FALSE]
 meta$group <- factor(meta$group);meta$donor <- factor(meta$donor)
 if('donor'%in%all.vars(design))stopifnot(!anyNA(meta$donor),all(as.character(meta$donor)!=''))
 if('condition'%in%names(meta))meta$condition <- factor(meta$condition)
 mm <- model.matrix(design,meta);stopifnot(qr(mm)$rank==ncol(mm),nrow(mm)>ncol(mm))
 dds <- DESeqDataSetFromTximport(tt,colData=meta,design=design)
 dds <- dds[rowSums(counts(dds))>=10,]
 dds <- DESeq(dds,quiet=TRUE,parallel=FALSE)
 cooks_cutoff <- qf(.99,ncol(mm),nrow(mm)-ncol(mm))
 panel <- intersect(features,rownames(dds))
 diagnostics <- do.call(rbind,lapply(panel,function(feature)data.frame(model=label,feature=feature,gsm=colnames(dds),cooks_distance=as.numeric(assays(dds)[['cooks']][feature,]),normalized_count=as.numeric(counts(dds,normalized=TRUE)[feature,]),cooks_cutoff=cooks_cutoff)))
 write.csv(diagnostics,paste0('count_report/',label,'_panel_sample_diagnostics.csv'),row.names=FALSE)
 models[[label]] <<- list(formula=paste(deparse(design),collapse=''),n=nrow(meta),residual_df=nrow(mm)-qr(mm)$rank,samples=rownames(meta),coefficients=resultsNames(dds))
 for(n in names(contrasts)) {
  res <- as.data.frame(results(dds,contrast=contrasts[[n]],alpha=.05));res$feature <- rownames(res)
  res$maxCooks <- mcols(dds)$maxCooks[match(res$feature,rownames(dds))]
  res$cooks_cutoff <- cooks_cutoff
  res$inference_status <- ifelse(!is.na(res$pvalue),ifelse(is.na(res$padj),'p available; adjusted p unavailable after independent filtering','tested under default DESeq2 filters'),ifelse(is.finite(res$maxCooks)&res$maxCooks>cooks_cutoff,'p suppressed by default Cook distance filter','p unavailable; no inferential claim'))
  res$ci_low <- res$log2FoldChange-1.96*res$lfcSE;res$ci_high <- res$log2FoldChange+1.96*res$lfcSE
  res$model <- label;res$contrast <- n
  write.csv(res,paste0('count_report/',label,'_',n,'_all_features.csv'),row.names=FALSE)
  all_results[[paste(label,n)]] <<- res[res$feature%in%features,,drop=FALSE]
 }
}
if(acc=='GSE201094')fit('paired_differentiation',metadata,~donor+group,list(diff_vs_basal=c('group','diff','basal')))
if(acc=='GSE228631') {
 cs <- setNames(lapply(setdiff(unique(metadata$group),'Basal'),function(g)c('group',g,'Basal')),setdiff(unique(metadata$group),'Basal'))
 fit('pooled_culture_sample_level',metadata,~group,cs)
}
if(acc=='GSE76647') {
 metadata$condition <- paste(metadata$group,metadata$treatment,sep='_')
 cs <- list(basal_KD=c('condition','basal_FOXC1_KD','basal_control'),diff_KD=c('condition','diff_FOXC1_KD','diff_control'),control_diff=c('condition','diff_control','basal_control'),KD_diff=c('condition','diff_FOXC1_KD','basal_FOXC1_KD'))
 fit('factorial_cell_groups',metadata,~condition,cs)
}
if(acc=='GSE107871')for(tissue in unique(metadata$tissue)) {
 z <- metadata[metadata$tissue==tissue,,drop=FALSE]
 for(g in c('PP','PN'))fit(paste(tissue,g,'NN',sep='_'),z[z$group%in%c(g,'NN'),,drop=FALSE],~group,list(vs_NN=c('group',g,'NN')))
 fit(paste(tissue,'paired_PP_PN',sep='_'),z[z$group%in%c('PP','PN'),,drop=FALSE],~donor+group,list(PP_vs_PN=c('group','PP','PN')))
}
stopifnot(length(all_results)>0)
write.csv(do.call(rbind,all_results),'count_report/DESeq2_candidate_isoform_marker_results.csv',row.names=FALSE)
write_json(models,'count_report/models.json',pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file='count_report/sessionInfo.txt')
writeLines(c('Count-model validation from full Salmon estimates with tximport transcript-length offsets.','Wald unshrunken log2 fold changes and normal-approximation 95% CI; padj is DESeq2 BH across the full tested feature universe within each contrast, with independent filtering.','Isoform categories replace total GSN in this matrix. Strict classifier leaves alternate proteins as unclassified; no RNA inference establishes protein secretion.','Quantification uncertainty is not propagated; unknown culture donor/batch remains unresolved. These models assess class expression, not differential transcript usage or causality.'),'count_report/LIMITATIONS.txt')
