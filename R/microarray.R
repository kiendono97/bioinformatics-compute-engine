run_microarray <- function(matrix,metadata,reference,treatment,out) {
  x <- read_matrix(matrix); d <- read_design(metadata,x,reference,treatment)
  # Input is already normalized, log2 expression. No silent log or quantile transformation.
  fit <- limma::eBayes(limma::lmFit(x,d$matrix))
  r <- limma::topTable(fit,coef=ncol(d$matrix),number=Inf,sort.by="none")
  result <- data.frame(feature_id=rownames(r),log2FC=r$logFC,stat=r$t,pvalue=r$P.Value,padj=r$adj.P.Val)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_tsv(result,file.path(out,"differential.tsv")); matrix_qc(x,out,d$metadata$condition)
  provenance(out,c(matrix,metadata),c("Method: limma; input: normalized log2 expression",
                                    paste("Contrast:",treatment,"vs",reference),paste("Design:",deparse(d$formula))))
  invisible(result)
}
