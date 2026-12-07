#!/usr/bin/env Rscript
# Network retrieval is opt-in; GEO public metadata may still include sensitive attributes.
source("R/common.R")
a <- cli_args(c("accession","platform-index","out","public-data-confirmed"))
if(a[["public-data-confirmed"]]!="yes" || !grepl("^GSE[0-9]+$",a$accession)) stop("Confirm public data and use a GSE accession")
i <- as.integer(a[["platform-index"]]); if(is.na(i)||i<1L) stop("Invalid platform index")
dir.create(a$out,recursive=TRUE,showWarnings=FALSE)
es <- GEOquery::getGEO(a$accession,GSEMatrix=TRUE,getGPL=FALSE,destdir=a$out)
if(i>length(es)) stop("platform-index exceeds available ExpressionSets")
x <- Biobase::exprs(es[[i]])
if (nrow(x)*ncol(x)>5e6 || ncol(x)>100) stop("Series matrix exceeds engine limits")
write_tsv(data.frame(feature_id=rownames(x),x,check.names=FALSE),file.path(a$out,"expression.tsv"))
write_tsv(Biobase::pData(es[[i]]),file.path(a$out,"geo_metadata.tsv"))
capture.output(Biobase::experimentData(es[[i]]),file=file.path(a$out,"geo_provenance.txt"))
provenance(a$out,character(),c(paste("GEO:",a$accession),paste("Platform index:",i),
                            "Inspect GEO processing and curate sample/condition metadata before analysis; matrix may not be log2"))
