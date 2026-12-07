# Author-normalized GEO table parsing and genome-wide exploratory limma analysis.
# No candidate-specific selection, collapsing, or reporting.
parse_normalized_features <- function(a) {
  samples <- c(paste0("CTLi-",1:3),paste0("ZNF750i-",1:3))
  required <- c("Chromosome","Start","Stop","Strand","Gene Symbol","gene_name",samples)
  if (anyDuplicated(names(a)) || !all(required %in% names(a)))
    stop("Missing or duplicate named columns in normalized expression table")
  x <- as.matrix(a[,samples,drop=FALSE])
  if (!all(vapply(a[,samples,drop=FALSE],is.numeric,logical(1))) ||
      any(!is.finite(x)) || any(x<0)) stop("Invalid linear expression values")
  clean <- function(z) { z <- trimws(as.character(z)); z[is.na(z)|z %in% c("","NA","---")] <- NA_character_; z }
  s <- clean(a[["Gene Symbol"]]); n <- clean(a$gene_name)
  conflict <- !is.na(s)&!is.na(n)&s!=n
  symbol <- ifelse(!is.na(s),s,n); symbol[conflict] <- NA_character_
  multiple <- !is.na(symbol)&grepl("[;,|]|///",symbol)
  symbol[multiple] <- NA_character_
  duplicate <- !is.na(symbol)&(duplicated(symbol)|duplicated(symbol,fromLast=TRUE))
  status <- ifelse(conflict,"symbol_name_conflict",ifelse(multiple,"multiple_symbols",
            ifelse(is.na(symbol),"unmapped",ifelse(duplicate,"duplicate_symbol_retained","unique_symbol"))))
  # Source row disambiguates even identical annotations; coordinates have no assumed assembly.
  id <- paste0("row",sprintf("%06d",seq_len(nrow(a))),"|",a$Chromosome,":",a$Start,"-",a$Stop,":",a$Strand)
  annotation <- data.frame(feature_id=id,source_row=seq_len(nrow(a)),a[,setdiff(names(a),samples),drop=FALSE],
                           symbol=symbol,mapping_status=status,check.names=FALSE)
  rownames(x) <- id
  stopifnot(!anyDuplicated(id),nrow(x)==nrow(a))
  list(x=x,annotation=annotation)
}

normalized_feature_fit <- function(y,condition,annotation,out,robust=FALSE) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  condition <- factor(condition,levels=c("control","KD"))
  design <- model.matrix(~condition)
  stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design),all(table(condition)>=2))
  fit <- limma::eBayes(limma::lmFit(y,design),trend=TRUE,robust=robust)
  z <- limma::topTable(fit,coef=2,number=Inf,sort.by="none",confint=.95)
  i <- match(rownames(z),annotation$feature_id)
  se <- fit$stdev.unscaled[,2]*sqrt(fit$s2.post)
  result <- data.frame(annotation[i,,drop=FALSE],log2FC=z$logFC,CI_low=z$CI.L,CI_high=z$CI.R,
                      moderated_SE=unname(se[match(rownames(z),rownames(y))]),
                      df_total=rep_len(fit$df.total,nrow(y))[match(rownames(z),rownames(y))],
                      AveExpr=z$AveExpr,stat=z$t,pvalue=z$P.Value,padj=z$adj.P.Val,check.names=FALSE)
  put(result,file.path(out,"differential.tsv"))
  put(data.frame(feature_id=rownames(y),y,check.names=FALSE),file.path(out,"model_log2_expression.tsv"))
  put(data.frame(sample=colnames(y),condition,design,check.names=FALSE),file.path(out,"design.tsv"))
  pdf(file.path(out,"mean_variance.pdf"),width=7,height=5)
  limma::plotSA(fit,main="Genome-wide mean-variance trend")
  dev.off()
  result
}

run_normalized_geo <- function(out,fetch,base) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  input <- file.path(out,"inputs");dir.create(input,showWarnings=FALSE)
  for (acc in c("GSE248486",paste0("GSM",7915839:7915844))) {
    fetch(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",acc,
                 "&targ=self&form=text&view=full"),file.path(input,paste0(acc,".txt")))
  }
  f <- fetch(paste0(base,"/series/GSE248nnn/GSE248486/suppl/GSE248486_Ye-ZNF750i-Normalized_counts.txt.gz"),
             file.path(input,"author_normalized_counts.txt.gz"))
  a <- read.delim(gzfile(f),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
  parsed <- parse_normalized_features(a); x <- parsed$x; ann <- parsed$annotation
  stopifnot(nrow(x)>100,max(x)>50) # Not consistent with already log2-transformed expression.
  put(ann,file.path(out,"feature_annotation.tsv"))
  put(ann[ann$mapping_status!="unique_symbol",,drop=FALSE],file.path(out,"ambiguous_features.tsv"))
  put(data.frame(metric=c("source_features","unique_feature_ids","symbol_name_conflicts","duplicate_symbol_rows",
                         "unmapped_rows","noninteger_fraction","minimum","maximum"),
                 value=c(nrow(x),length(unique(ann$feature_id)),sum(ann$mapping_status=="symbol_name_conflict"),
                         sum(ann$mapping_status=="duplicate_symbol_retained"),sum(is.na(ann$symbol)),
                         mean(abs(x-round(x))>1e-6),min(x),max(x))),file.path(out,"parsing_audit.tsv"))
  condition <- factor(rep(c("control","KD"),each=3),levels=c("control","KD"))
  put(data.frame(sample=colnames(x),GSM=paste0("GSM",7915839:7915844),condition,
                 treatment="poly(I:C) 4h",pairing="not established; sample suffix is not donor evidence"),file.path(out,"metadata.tsv"))
  keep <- rowSums(x>=1)>=3
  put(data.frame(feature_id=ann$feature_id,retained=keep,reason=ifelse(keep,"tested","expression below 1 in at least 4 samples")),
      file.path(out,"filter.tsv"))
  put(data.frame(feature_id=ann$feature_id,x,check.names=FALSE),file.path(out,"author_expression.tsv"))
  put(data.frame(sample=colnames(x),expression_sum=colSums(x),detected_gt0=colSums(x>0),
                 median=apply(x,2,median),median_log2_plus1=apply(log2(x+1),2,median),
                 q99=apply(x,2,quantile,.99)),file.path(out,"sample_qc.tsv"))
  writeLines(c(
    "EXPLORATORY: normalization algorithm/units cannot be fully verified from submitted metadata.",
    "Filename: normalized counts. GSM processing: RPKM, log2(RPKM+1e-6), RefSeq93, hg19; content text also says raw counts.",
    "Observed noninteger nonnegative values reaching >1e6 are inconsistent with an already log2 table.",
    "Primary assumption: submitted linear author-normalized expression; log2(x+1), limma-trend; no further primary normalization.",
    "No DESeq2/edgeR count likelihood, no count rounding, no voom on library-normalized values.",
    "Design ~condition, contrast KD-control; 3 vs 3, both poly(I:C) 4h. No documented donor blocks; unpaired model.",
    "Pre-DE filter: expression >=1 in >=3 of 6 samples, independent of condition labels. Preserve all annotation/filtered rows.",
    "FDR: BH across every retained feature for each model. CI: unadjusted 95% moderated-t, not simultaneous intervals.",
    "Pseudocount sensitivities: 0.5 and 1e-6. Robust EB, median centering and quantile normalization are sensitivity analyses.",
    "Centering/quantile assume global expression comparability; they can remove real global changes and do not validate normalization.",
    "Six leave-one-out refits use the fixed primary feature universe; no sample exclusion from primary analysis.",
    "Unique row+coordinate identifiers retain ambiguous duplicate symbols; conflicting symbols remain unresolved, never silently merged.",
    "Coordinates retained verbatim; assembly consistency not established; expression coordinates not used for ChIP peak overlaps.",
    "GSEA uses only unique unambiguous symbols; no max-statistic duplicate selection."
  ),file.path(out,"method.txt"))
  x <- x[keep,,drop=FALSE]; ann <- ann[keep,,drop=FALSE]; y <- log2(x+1)
  qc(y,condition,out)
  pdf(file.path(out,"qc.pdf"),width=8,height=6)
  p <- prcomp(t(y),center=TRUE,scale.=FALSE);v <- 100*p$sdev^2/sum(p$sdev^2)
  plot(p$x[,1:2],col=as.integer(condition),pch=19,xlab=sprintf("PC1 %.2f%%",v[1]),ylab=sprintf("PC2 %.2f%%",v[2]))
  text(p$x[,1:2],labels=colnames(x),pos=3,cex=.7)
  boxplot(y,las=2,main="Submitted values: log2(x+1)",ylab="log2 expression")
  heatmap(cor(y),symm=TRUE,main="Sample correlation")
  plot(rowMeans(y),apply(y,1,sd),pch=16,cex=.2,xlab="Mean log2 expression",ylab="Across-sample SD")
  dev.off()
  summaries <- list()
  record <- function(name,z) {
    summaries[[name]] <<- data.frame(model=name,features=nrow(z),BH_lt_005=sum(z$padj<.05,na.rm=TRUE),
                  up_BH_lt_005=sum(z$padj<.05&z$log2FC>0,na.rm=TRUE),down_BH_lt_005=sum(z$padj<.05&z$log2FC<0,na.rm=TRUE))
  }
  primary <- normalized_feature_fit(y,condition,ann,out);record("primary_plus1",primary)
  for (pc in c(.5,1e-6)) {
    name <- if(pc==.5) "pseudocount05" else "pseudocount1e-6"
    record(name,normalized_feature_fit(log2(x+pc),condition,ann,file.path(out,name)))
  }
  if (!requireNamespace("statmod",quietly=TRUE)) stop("statmod required for robust EB sensitivity")
  record("robust_EB",normalized_feature_fit(y,condition,ann,file.path(out,"robust_EB"),robust=TRUE))
  med <- apply(y,2,median)
  yc <- sweep(y,2,med-median(med),"-")
  record("median_centered",normalized_feature_fit(yc,condition,ann,file.path(out,"median_centered")))
  yq <- limma::normalizeBetweenArrays(y,method="quantile")
  record("quantile",normalized_feature_fit(yq,condition,ann,file.path(out,"quantile")))
  for (i in seq_len(ncol(y))) {
    name <- paste0("leave_out_",colnames(y)[i])
    record(name,normalized_feature_fit(y[,-i,drop=FALSE],condition[-i],ann,file.path(out,name)))
  }
  put(do.call(rbind,summaries),file.path(out,"model_summary.tsv"))
  files <- list.files(input,full.names=TRUE)
  put(data.frame(file=basename(files),md5=unname(tools::md5sum(files))),file.path(out,"input_md5.tsv"))
  eligible <- primary$mapping_status=="unique_symbol"
  put(primary[eligible,c("feature_id","symbol","stat")],file.path(out,"gsea_rank_input.tsv"))
  safe_enrich(primary[eligible,,drop=FALSE],out,symbol=primary$symbol[eligible])
  writeLines("All genome-wide expression models and sensitivity analyses completed.",file.path(out,"COMPLETE.txt"))
}
