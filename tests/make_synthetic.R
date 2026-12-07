source("R/common.R")
make_synthetic <- function(out="test-output/input") {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  set.seed(20261207)
  genes <- sprintf("gene_%04d",1:1200); samples <- paste0("sample_",1:10)
  meta <- data.frame(sample=samples,condition=rep(c("control","treated"),each=5))
  base <- runif(1200,100,500)
  mu <- matrix(rep(base,10),ncol=10)
  mu[1:40,6:10] <- mu[1:40,6:10]*8
  mu[41:80,6:10] <- mu[41:80,6:10]/8
  x <- matrix(rnbinom(length(mu),mu=as.vector(mu),size=30),ncol=10,dimnames=list(genes,samples))
  expr <- matrix(rnorm(12000,8,.25),ncol=10,dimnames=list(genes,samples))
  expr[1:40,6:10] <- expr[1:40,6:10]+2
  expr[41:80,6:10] <- expr[41:80,6:10]-2
  write_tsv(data.frame(gene_id=genes,x,check.names=FALSE),file.path(out,"counts.tsv"))
  write_tsv(data.frame(feature_id=genes,expr,check.names=FALSE),file.path(out,"microarray.tsv"))
  write_tsv(meta,file.path(out,"samples.tsv"))
  writeLines(c(paste(c("SYNTHETIC_UP","synthetic",genes[1:40]),collapse="\t"),
               paste(c("SYNTHETIC_DOWN","synthetic",genes[41:80]),collapse="\t"),
               paste(c("SYNTHETIC_NULL","synthetic",genes[301:400]),collapse="\t")),file.path(out,"sets.gmt"))
  writeLines(c("chr1\t99\t102","chr1\t449\t452","chr1\t199\t202","chr2\t10\t20"),file.path(out,"peaks.bed"))
  write_tsv(data.frame(gene_id=c("gene_A","gene_B"),chrom="chr1",tss=c(101,301),
                        strand=c("+","-"),genome="synthetic_v1"),file.path(out,"tss.tsv"))
  invisible(list(counts=x,metadata=meta,genes=genes))
}
if (sys.nframe()==0L) make_synthetic()
