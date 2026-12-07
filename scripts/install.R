#!/usr/bin/env Rscript
# Install into a project-local library. Explicitly retain the tested historical release.
dir.create(".Rlib",showWarnings=FALSE)
.libPaths(c(normalizePath(".Rlib"),.libPaths()))
options(repos=c(CRAN="https://cloud.r-project.org"),timeout=600,Ncpus=2)
if (getRversion()<"4.5" || getRversion()>="4.6") stop("Use R 4.5.x for Bioconductor 3.21")
if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",lib=".Rlib")
BiocManager::install(version="3.21",ask=FALSE,update=FALSE,lib=".Rlib")
pk <- c("DESeq2","edgeR","limma","fgsea","GenomicRanges","IRanges","S4Vectors","BiocParallel","GEOquery","Biobase")
BiocManager::install(pk,ask=FALSE,update=FALSE,lib=".Rlib",Ncpus=2)
stopifnot(all(vapply(pk,requireNamespace,logical(1),quietly=TRUE)))
capture.output(sessionInfo(),file=".Rlib/install-sessionInfo.txt")
