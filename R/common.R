# Original glue code; upstream packages are installed, not vendored.
read_table <- function(path) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size > 100 * 1024^2)
    stop("Input must exist and be <=100 MiB")
  utils::read.table(path, header=TRUE, sep=if (grepl("\\.csv$", path)) "," else "\t",
                    check.names=FALSE, stringsAsFactors=FALSE, comment.char="", quote="\"")
}
unique_ids <- function(x, what) {
  if (anyNA(x) || any(!nzchar(trimws(as.character(x)))) || anyDuplicated(x))
    stop(what, " must be nonempty, unique and nonmissing")
}
read_matrix <- function(path, counts=FALSE) {
  d <- read_table(path)
  if (ncol(d)<5L || ncol(d)>101L || nrow(d)<2L || nrow(d)>60000L ||
      nrow(d)*(ncol(d)-1)>5e6) stop("Expected 2..60000 features, 4..100 samples, <=5M cells")
  unique_ids(d[[1]], "Feature IDs"); unique_ids(names(d)[-1], "Sample IDs")
  if (!all(vapply(d[-1], is.numeric, logical(1)))) stop("Matrix must be numeric")
  x <- as.matrix(d[-1]); rownames(x) <- as.character(d[[1]])
  if (any(!is.finite(x))) stop("Matrix contains NA/Inf")
  if (counts && (any(x<0) || any(x!=round(x)) || any(x>.Machine$integer.max) || any(colSums(x)==0)))
    stop("Counts must be raw nonnegative integers with nonempty libraries; no TPM/FPKM/log values")
  x
}
read_design <- function(path, x, reference, treatment) {
  m <- read_table(path)
  if (!all(c("sample","condition") %in% names(m))) stop("Metadata requires sample, condition")
  unique_ids(m$sample,"Metadata samples")
  if (!setequal(m$sample, colnames(x))) stop("Matrix/metadata sample IDs differ")
  m <- m[match(colnames(x),m$sample),,drop=FALSE]; rownames(m) <- m$sample
  if (reference==treatment || anyNA(m$condition) ||
      !setequal(unique(m$condition),c(reference,treatment))) stop("Specify exactly two distinct conditions")
  m$condition <- factor(m$condition,levels=c(reference,treatment))
  if (any(table(m$condition)<2)) stop("At least two biological replicates per condition required")
  formula <- ~condition
  if ("batch" %in% names(m)) {
    if (anyNA(m$batch) || any(!nzchar(as.character(m$batch)))) stop("Invalid batch")
    m$batch <- factor(m$batch)
    if (nlevels(m$batch)>1L) formula <- ~batch+condition
  }
  design <- model.matrix(formula,m)
  if (qr(design)$rank<ncol(design) || nrow(design)<=ncol(design))
    stop("Confounded or saturated design")
  list(metadata=m,formula=formula,matrix=design)
}
write_tsv <- function(d,path) write.table(d,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
provenance <- function(out, inputs, details) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_tsv(data.frame(file=basename(inputs),md5=unname(tools::md5sum(inputs))),file.path(out,"inputs.tsv"))
  writeLines(c(details,paste("UTC:",format(Sys.time(),tz="UTC",usetz=TRUE))),file.path(out,"analysis.txt"))
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  pk <- installed.packages()
  write_tsv(as.data.frame(pk[,c("Package","Version","License")]),file.path(out,"packages.tsv"))
}
matrix_qc <- function(x,out,groups) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  variable <- apply(x,1,var)>0
  if (sum(variable)<2L || any(apply(x[variable,,drop=FALSE],2,sd)==0)) stop("QC requires variable expression")
  p <- prcomp(t(x[variable,,drop=FALSE]),center=TRUE,scale.=FALSE)
  write_tsv(data.frame(sample=colnames(x),condition=groups,p$x[,1:2,drop=FALSE]),file.path(out,"pca.tsv"))
  write_tsv(data.frame(sample=colnames(x),cor(x[variable,,drop=FALSE]),check.names=FALSE),file.path(out,"correlation.tsv"))
  pdf(file.path(out,"qc.pdf"),width=7,height=5)
  on.exit(dev.off())
  ve <- 100*p$sdev^2/sum(p$sdev^2)
  plot(p$x[,1:2],col=as.integer(factor(groups)),pch=19,
       xlab=sprintf("PC1 (%.1f%%)",ve[1]),ylab=sprintf("PC2 (%.1f%%)",ve[2]))
  text(p$x[,1:2],labels=colnames(x),pos=3,cex=.6)
  heatmap(cor(x[variable,,drop=FALSE]),symm=TRUE,main="Sample Pearson correlation")
}
cli_args <- function(required,optional=character()) {
  a <- commandArgs(trailingOnly=TRUE)
  if (!length(a) || length(a)%%2 || any(!grepl("^--",a[seq(1,length(a),2)])))
    stop("Use --name value pairs. Required: ",paste(required,collapse=", "))
  keys <- sub("^--","",a[seq(1,length(a),2)])
  if(anyDuplicated(keys)||any(!keys %in% c(required,optional))) stop("Duplicate/unknown option")
  d <- setNames(as.list(a[seq(2,length(a),2)]),keys)
  if (!all(required %in% names(d))) stop("Missing required options: ",paste(setdiff(required,names(d)),collapse=", "))
  d
}
