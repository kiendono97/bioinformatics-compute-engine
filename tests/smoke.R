# All data are generated here; no public dataset or research file is downloaded.
source("R/common.R"); source("R/bulk.R"); source("R/microarray.R")
source("R/gsea.R"); source("R/peaks.R"); source("tests/make_synthetic.R")
scope <- Sys.getenv("SMOKE_SCOPE","full")
if (!scope %in% c("full","core")) stop("Invalid SMOKE_SCOPE")
unlink(c("test-output/R_SUCCESS.txt","test-output/r-smoke.tsv"))
packages <- c("limma","edgeR","GenomicRanges",if(scope=="full") c("DESeq2","fgsea"))
stopifnot(all(vapply(packages,requireNamespace,logical(1),quietly=TRUE)))
s <- make_synthetic(); inp <- "test-output/input"
f <- function(x) file.path(inp,x)
summary <- data.frame(module=character(),status=character(),detail=character())
record <- function(module,detail) {
  summary <<- rbind(summary,data.frame(module=module,status="PASS",detail=detail))
  cat("PASS",module,detail,"\n")
  write_tsv(summary,"test-output/r-smoke.tsv")
}
expect_error <- function(expr) {
  ok <- inherits(tryCatch(force(expr),error=function(e)e),"error")
  if(!ok) stop("Expected rejection did not occur")
}
for(method in c(if(scope=="full") "deseq2","edger","voom")) {
  out <- file.path("test-output",method)
  r <- run_bulk(f("counts.tsv"),f("samples.tsv"),"control","treated",method,out)
  up <- r[r$gene_id %in% s$genes[1:40],]; down <- r[r$gene_id %in% s$genes[41:80],]
  stopifnot(sum(up$log2FC>0 & up$padj<.05,na.rm=TRUE)>=30,
            sum(down$log2FC<0 & down$padj<.05,na.rm=TRUE)>=30,
            all(r$padj[!is.na(r$padj)]>=0 & r$padj[!is.na(r$padj)]<=1))
  pc <- read_table(file.path(out,"pca.tsv"))
  co <- read_table(file.path(out,"correlation.tsv"))
  stopifnot(nrow(pc)==10,nrow(co)==10,file.info(file.path(out,"qc.pdf"))$size>1000)
  record(method,"known up/down signal and adjusted p-values; PCA/correlation/PDF")
}
r <- run_microarray(f("microarray.tsv"),f("samples.tsv"),"control","treated","test-output/microarray")
stopifnot(sum(r$log2FC[r$feature_id %in% s$genes[1:40]]>0)==40,
          sum(r$padj[r$feature_id %in% s$genes[1:80]]<.05)>=70)
record("microarray","normalized log2 matrix; limma recovers planted signals")
if(scope=="full") {
  r <- run_gsea("test-output/deseq2/ranks.tsv",f("sets.gmt"),"test-output/gsea")
  stopifnot(all(c("SYNTHETIC_UP","SYNTHETIC_DOWN") %in% r$pathway),
            r$NES[r$pathway=="SYNTHETIC_UP"]>0,r$NES[r$pathway=="SYNTHETIC_DOWN"]<0,
            all(r$padj[r$pathway %in% c("SYNTHETIC_UP","SYNTHETIC_DOWN")]<.05))
  record("gsea","fgseaMultilevel recovers positive and negative gene sets")
}
r <- annotate_peaks(f("peaks.bed"),f("tss.tsv"),"synthetic_v1","test-output/peaks")
stopifnot(r$midpoint1[1]==101,r$signed_distance_to_tss[1]==0,
          r$gene_id[2]=="gene_B",r$signed_distance_to_tss[2]== -150,
          r$gene_id[3]=="gene_A",is.na(r$gene_id[4]))
expect_error(annotate_peaks(f("peaks.bed"),f("tss.tsv"),"wrong_build","test-output/invalid"))
record("peaks","BED conversion; minus strand distance; equidistant tie; missing chromosome; build mismatch")
bad <- data.frame(gene_id=s$genes,s$counts,check.names=FALSE); bad[1,2] <- -1
write_tsv(bad,f("invalid.tsv")); expect_error(read_matrix(f("invalid.tsv"),TRUE))
bad[1,2] <- .5; write_tsv(bad,f("invalid.tsv")); expect_error(read_matrix(f("invalid.tsv"),TRUE))
bad[1,2] <- NA; write_tsv(bad,f("invalid.tsv")); expect_error(read_matrix(f("invalid.tsv"),TRUE))
bad <- data.frame(gene_id=s$genes,s$counts,check.names=FALSE); bad$gene_id[2] <- bad$gene_id[1]
write_tsv(bad,f("invalid.tsv")); expect_error(read_matrix(f("invalid.tsv"),TRUE))
m <- s$metadata; m$sample[1] <- "missing"; write_tsv(m,f("badmeta.tsv"))
expect_error(read_design(f("badmeta.tsv"),s$counts,"control","treated"))
m <- s$metadata; m$batch <- m$condition; write_tsv(m,f("badmeta.tsv"))
expect_error(read_design(f("badmeta.tsv"),s$counts,"control","treated"))
# Reversing metadata rows must align by ID, rather than silently changing labels.
write_tsv(s$metadata[10:1,],f("reordered.tsv"))
d <- read_design(f("reordered.tsv"),s$counts,"control","treated")
stopifnot(identical(d$metadata$sample,s$metadata$sample))
record("validation","negative/fractional/missing counts; duplicate genes; sample mismatch; confounded batch; ID alignment")
writeLines(paste("R_SMOKE_PASS",scope),"test-output/R_SUCCESS.txt")
