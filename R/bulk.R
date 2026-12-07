run_bulk <- function(matrix,metadata,reference,treatment,method,out) {
  if (!method %in% c("deseq2","edger","voom")) stop("Unknown bulk method")
  x <- read_matrix(matrix,counts=TRUE); d <- read_design(metadata,x,reference,treatment)
  y <- edgeR::DGEList(counts=x)
  keep <- edgeR::filterByExpr(y,design=d$matrix)
  if (sum(keep)<20L) stop("Fewer than 20 features survive expression filtering")
  y <- edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_tsv(data.frame(gene_id=rownames(x),retained=keep),file.path(out,"filter.tsv"))
  write_tsv(data.frame(sample=colnames(x),raw_library_size=colSums(x),
                       detected_features=colSums(x>0)),file.path(out,"library_qc.tsv"))
  if(method=="deseq2") {
    ds <- DESeq2::DESeqDataSetFromMatrix(round(x[keep,,drop=FALSE]),d$metadata,d$formula)
    ds <- DESeq2::DESeq(ds,quiet=TRUE,parallel=FALSE)
    r <- as.data.frame(DESeq2::results(ds,contrast=c("condition",treatment,reference),alpha=.05))
    result <- data.frame(gene_id=rownames(r),log2FC=r$log2FoldChange,stat=r$stat,
                         pvalue=r$pvalue,padj=r$padj)
    normalized <- log2(DESeq2::counts(ds,normalized=TRUE)+1)
  } else if(method=="edger") {
    y <- edgeR::estimateDisp(y,d$matrix)
    fit <- edgeR::glmQLFit(y,d$matrix)
    r <- edgeR::topTags(edgeR::glmQLFTest(fit,coef=ncol(d$matrix)),n=Inf,sort.by="none")$table
    result <- data.frame(gene_id=rownames(r),log2FC=r$logFC,
                         stat=sign(r$logFC)*sqrt(r$F),pvalue=r$PValue,padj=r$FDR)
    normalized <- edgeR::cpm(y,log=TRUE,prior.count=2)
  } else {
    v <- limma::voom(y,d$matrix,plot=FALSE)
    fit <- limma::eBayes(limma::lmFit(v,d$matrix))
    r <- limma::topTable(fit,coef=ncol(d$matrix),number=Inf,sort.by="none")
    result <- data.frame(gene_id=rownames(r),log2FC=r$logFC,stat=r$t,pvalue=r$P.Value,padj=r$adj.P.Val)
    normalized <- v$E
  }
  result <- result[order(result$pvalue,na.last=TRUE),]
  write_tsv(result,file.path(out,"differential.tsv"))
  ranks <- result[is.finite(result$stat),c("gene_id","stat")]
  write_tsv(ranks,file.path(out,"ranks.tsv"))
  write_tsv(data.frame(gene_id=rownames(normalized),normalized,check.names=FALSE),file.path(out,"normalized_log_expression.tsv"))
  matrix_qc(normalized,out,d$metadata$condition)
  provenance(out,c(matrix,metadata),c(paste("Method:",method),paste("Contrast:",treatment,"vs",reference),
                                    paste("Design:",deparse(d$formula)),"padj: BH; DESeq2 also uses independent filtering and Cook's outlier handling"))
  invisible(result)
}
