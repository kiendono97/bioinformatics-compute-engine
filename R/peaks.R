annotate_peaks <- function(bed,tss,genome,out) {
  # Nearest TSS to the peak midpoint. BED 0-based half-open -> R 1-based closed.
  if (!nzchar(genome) || file.info(bed)$size>100*1024^2) stop("Specify genome build and <=100 MiB BED")
  p <- read.table(bed,sep="\t",header=FALSE,comment.char="#",stringsAsFactors=FALSE)
  if(ncol(p)<3L || nrow(p)>1e5 || nrow(p)<1L || !is.numeric(p[[2]]) || !is.numeric(p[[3]]) ||
     anyNA(p[,1:3]) || any(p[[2]]<0) || any(p[[3]]<=p[[2]]) ||
     any(p[[2]]!=floor(p[[2]])) || any(p[[3]]!=floor(p[[3]]))) stop("Invalid BED intervals")
  g <- read_table(tss)
  if (!all(c("gene_id","chrom","tss","strand","genome") %in% names(g)) || nrow(g)<1L || nrow(g)>1e5 ||
      anyNA(g) || any(g$genome!=genome) || !is.numeric(g$tss) || any(g$tss<1) ||
      any(g$tss!=floor(g$tss)) || any(!g$strand %in% c("+","-"))) stop("Invalid TSS table or mismatched genome")
  unique_ids(g$gene_id,"TSS gene IDs (one representative TSS per gene)")
  if(!any(p[[1]] %in% g$chrom)) stop("BED and TSS chromosome names do not overlap")
  mid <- floor(((p[[2]]+1)+p[[3]])/2)
  query <- GenomicRanges::GRanges(p[[1]],IRanges::IRanges(mid,width=1))
  subject <- GenomicRanges::GRanges(g$chrom,IRanges::IRanges(g$tss,width=1))
  # Inspect both directions: nearest(select="all") can still omit an equidistant
  # hit on the other side in some GenomicRanges versions.
  hits <- list(GenomicRanges::precede(query,subject,ignore.strand=TRUE,select="all"),
               GenomicRanges::follow(query,subject,ignore.strand=TRUE,select="all"),
               GenomicRanges::findOverlaps(query,subject,ignore.strand=TRUE))
  a <- do.call(rbind,lapply(hits,function(h) data.frame(q=S4Vectors::queryHits(h),s=S4Vectors::subjectHits(h))))
  a <- a[order(a$q,abs(mid[a$q]-g$tss[a$s]),g$gene_id[a$s]),]; a <- a[!duplicated(a$q),]
  idx <- rep(NA_integer_,nrow(p)); idx[a$q] <- a$s
  signed <- (mid-g$tss[idx])*ifelse(g$strand[idx]=="-",-1,1)
  r <- data.frame(peak_id=paste0("peak_",seq_len(nrow(p))),chrom=p[[1]],start0=p[[2]],end0=p[[3]],
                  midpoint1=mid,gene_id=g$gene_id[idx],signed_distance_to_tss=signed,
                  within_3kb_tss=abs(signed)<=3000,genome=genome)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_tsv(r,file.path(out,"peak_annotation.tsv"))
  provenance(out,c(bed,tss),c("Method: GenomicRanges nearest TSS to midpoint; +/-3000bp proximity flag",
                           "Signed distance: negative upstream, positive downstream by gene strand",
                           "Equidistant tie: lexicographically first gene_id; unmatched chromosome: NA",
                           paste("Genome:",genome),"No exon/intron classification or peak-to-gene causal inference"))
  invisible(r)
}
