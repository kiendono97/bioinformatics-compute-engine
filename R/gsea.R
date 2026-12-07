run_gsea <- function(ranks,gmt,out,seed=42L) {
  d <- read_table(ranks)
  if (!all(c("gene_id","stat") %in% names(d)) || !is.numeric(d$stat) || any(!is.finite(d$stat)))
    stop("Ranks require gene_id and finite numeric stat")
  unique_ids(d$gene_id,"Rank gene IDs")
  if (file.info(gmt)$size>10*1024^2) stop("GMT too large")
  lines <- strsplit(readLines(gmt,warn=FALSE),"\t",fixed=TRUE)
  if (!length(lines) || any(lengths(lines)<3L)) stop("Invalid GMT")
  unique_ids(vapply(lines,`[`,character(1),1L),"Pathway names")
  pathways <- setNames(lapply(lines,function(x) unique(x[-c(1,2)])),vapply(lines,`[`,character(1),1L))
  stats <- sort(setNames(d$stat,d$gene_id),decreasing=TRUE)
  sizes <- vapply(pathways,function(x) sum(x %in% names(stats)),integer(1))
  if (!any(sizes>=10L & sizes<=500L)) stop("No pathways with 10..500 overlapping genes")
  if(anyDuplicated(unname(stats))) warning("Tied ranks: fgsea ordering may affect enrichment")
  set.seed(seed)
  r <- as.data.frame(fgsea::fgseaMultilevel(pathways,stats,minSize=10,maxSize=500,eps=1e-8,
                                          BPPARAM=BiocParallel::SerialParam()))
  r$leadingEdge <- vapply(r$leadingEdge,paste,character(1),collapse=";")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_tsv(r,file.path(out,"gsea.tsv"))
  provenance(out,c(ranks,gmt),c("Method: fgseaMultilevel; minSize=10 maxSize=500 eps=1e-8 SerialParam",paste("Seed:",seed),
                             "Gene IDs must share a namespace; no automatic ID mapping or gene set downloads"))
  invisible(r)
}
