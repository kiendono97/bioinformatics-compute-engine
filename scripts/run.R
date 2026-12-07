#!/usr/bin/env Rscript
# Run from the repository root.
source("R/common.R")
a <- cli_args(c("module","out"),c("matrix","metadata","reference","treatment","method","ranks","gmt","bed","tss","genome"))
need <- function(keys) { if (!all(keys %in% names(a))) stop("Module requires: ",paste(keys,collapse=", ")) }
switch(a$module,
  bulk={ need(c("matrix","metadata","reference","treatment","method")); source("R/bulk.R")
    run_bulk(a$matrix,a$metadata,a$reference,a$treatment,a$method,a$out) },
  microarray={ need(c("matrix","metadata","reference","treatment")); source("R/microarray.R")
    run_microarray(a$matrix,a$metadata,a$reference,a$treatment,a$out) },
  gsea={ need(c("ranks","gmt")); source("R/gsea.R"); run_gsea(a$ranks,a$gmt,a$out) },
  peaks={ need(c("bed","tss","genome")); source("R/peaks.R"); annotate_peaks(a$bed,a$tss,a$genome,a$out) },
  stop("Unknown module"))
