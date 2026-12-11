# Supplemental GRCh38 / GENCODE v47 RNA DE + 50-bootstrap allocation uncertainty
# Consumes ONLY already-completed Codex run 48628926285 quant artifacts + reference 48612358493.
# Explicitly labeled SUPPLEMENTAL GRCh38/GENCODE v47; never relabeled as RefSeq hg19.
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(jsonlite)
})

dir.create("supp_gencode47_report", showWarnings = FALSE)
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))
stopifnot(nrow(meta) == 6, all(table(meta$condition) == 3))

files <- setNames(file.path("supp_samples", meta$sample_alias, "quant", "quant.sf"), meta$sample_alias)
stopifnot(all(file.exists(files)))

map <- read.delim("supp_reference/tx2gene.tsv", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(map$transcript))
isgsn <- map$symbol == "GSN"
stopifnot(sum(isgsn) == 16)

txgene <- map[, c("transcript", "gene")]
txclass <- txgene
txclass$gene[isgsn] <- paste0("GSN__", map$endpoint[isgsn])
txcombined <- txclass
txcombined$gene[txcombined$gene %in% c("GSN__cGSN_P0", "GSN__cGSN_P1")] <- "GSN__cGSN_total"

fit_model <- function(tx2gene, label) {
  ti <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "no", dropInfReps = TRUE)
  d <- DESeqDataSetFromTximport(ti, colData = meta, design = ~condition)
  keep <- rowSums(counts(d)) >= 10
  d <- d[keep, ]
  d <- DESeq(d, quiet = TRUE, minReplicatesForReplace = Inf)
  rr <- as.data.frame(results(d, contrast = c("condition", "ZNF750_KD", "control"), alpha = 0.05))
  rr$feature <- rownames(rr)
  rr$fold_change <- 2^rr$log2FoldChange
  rr$CI95_low <- rr$log2FoldChange - qnorm(0.975) * rr$lfcSE
  rr$CI95_high <- rr$log2FoldChange + qnorm(0.975) * rr$lfcSE
  rr$FC_CI95_low <- 2^rr$CI95_low
  rr$FC_CI95_high <- 2^rr$CI95_high
  rr$FDR_genomewide <- rr$padj
  rr$model <- label
  rr$max_Cook <- apply(assays(d)[["cooks"]], 1, max, na.rm = TRUE)
  rr$p_filtered <- is.na(rr$pvalue)
  list(txi = ti, dds = d, result = rr)
}

primary <- fit_model(txclass, "gencode47_promoter_class_model")
combined <- fit_model(txcombined, "gencode47_combined_cGSN_model")
gene <- fit_model(txgene, "gencode47_gene_model")

endpoints <- c("GSN__cGSN_P0", "GSN__cGSN_P1", "GSN__pGSN_P2", "GSN__unclassified", "GSN__cGSN_total")
rows <- lapply(endpoints, function(k) {
  z <- if (k == "GSN__cGSN_total") combined$result else primary$result
  if (k %in% z$feature) {
    out_row <- z[z$feature == k, ]
    out_row$passed_count_filter <- TRUE
    out_row
  } else {
    data.frame(
      baseMean = NA, log2FoldChange = NA, lfcSE = NA, stat = NA, pvalue = NA, padj = NA,
      feature = k, fold_change = NA, CI95_low = NA, CI95_high = NA, FC_CI95_low = NA, FC_CI95_high = NA,
      FDR_genomewide = NA, model = if (k == "GSN__cGSN_total") "gencode47_combined_cGSN_model" else "gencode47_promoter_class_model",
      max_Cook = NA, p_filtered = TRUE, passed_count_filter = FALSE
    )
  }
})
panel <- do.call(rbind, rows)
panel$FDR_planned_five_endpoints <- p.adjust(panel$pvalue, method = "BH", n = 5)
panel$reference_scope <- "SUPPLEMENTAL_GRCh38_GENCODEv47_Codex_run_48628926285"
write.csv(panel, "supp_gencode47_report/GENCODE47_planned_endpoint_effects.csv", row.names = FALSE)

gsnid <- unique(map$gene[isgsn])
stopifnot(length(gsnid) == 1)
write.csv(gene$result[gene$result$feature == gsnid, ], "supp_gencode47_report/GENCODE47_total_GSN_gene_effect.csv", row.names = FALSE)

markers <- c("ZNF750", "KLF4", "KRT14", "KRT10", "IVL", "FLG", "LOR", "LORICRIN", "GSN", "GSN-AS1")
sel <- gene$result[gene$result$feature %in% map$gene[map$symbol %in% markers], ]
sel$symbol <- map$symbol[match(sel$feature, map$gene)]
write.csv(sel, "supp_gencode47_report/GENCODE47_markers.csv", row.names = FALSE)

# Per-sample TPM, estimated counts, and 50-bootstrap within-library allocation uncertainty
tx <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = FALSE)
gsn_txs <- sort(map$transcript[isgsn])
sets <- list(
  cGSN_P0 = "ENST00000373823.7",
  cGSN_P1 = "ENST00000432226.7",
  pGSN_P2 = "ENST00000373818.8",
  cGSN_total = c("ENST00000373823.7", "ENST00000432226.7"),
  unclassified = map$transcript[isgsn & map$endpoint == "unclassified"],
  total_GSN = gsn_txs
)

alloc_rows <- list()
tx_rows <- list()
for (s in meta$sample_alias) {
  bs <- tx$infReps[[s]]
  stopifnot(!is.null(bs), ncol(bs) == 50, nrow(bs) == nrow(tx$counts))
  if (is.null(rownames(bs))) rownames(bs) <- rownames(tx$counts)
  cond <- as.character(meta$condition[match(s, meta$sample_alias)])
  for (ep in names(sets)) {
    ids <- sets[[ep]]
    v <- colSums(bs[ids, , drop = FALSE])
    q <- quantile(v, c(0.025, 0.975))
    m <- mean(v)
    alloc_rows[[length(alloc_rows) + 1]] <- data.frame(
      sample = s, condition = cond, endpoint = ep,
      point_TPM = sum(tx$abundance[ids, s]),
      point_estimated_counts = sum(tx$counts[ids, s]),
      bootstrap_mean_counts = m,
      allocation_CI95_low = q[[1]],
      allocation_CI95_high = q[[2]],
      allocation_CV = if (m > 0) sd(v) / m else NA,
      bootstrap_replicates = 50,
      scope = "Within-library inferential allocation uncertainty (GRCh38/GENCODEv47); not biological CI or between-condition test"
    )
  }
  for (tid in gsn_txs) {
    v <- bs[tid, ]
    q <- quantile(v, c(0.025, 0.975))
    m <- mean(v)
    tx_rows[[length(tx_rows) + 1]] <- data.frame(
      sample = s, condition = cond, transcript = tid,
      endpoint = map$endpoint[match(tid, map$transcript)],
      TPM = tx$abundance[tid, s],
      estimated_counts = tx$counts[tid, s],
      effective_length = tx$length[tid, s],
      bootstrap_mean_counts = m,
      allocation_CI95_low = q[[1]],
      allocation_CI95_high = q[[2]],
      allocation_CV = if (m > 0) sd(v) / m else NA
    )
  }
}

write.csv(do.call(rbind, alloc_rows), "supp_gencode47_report/GENCODE47_allocation_uncertainty.csv", row.names = FALSE)
write.csv(do.call(rbind, tx_rows), "supp_gencode47_report/GENCODE47_all16_GSN_transcripts.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "supp_gencode47_report/R_sessionInfo.txt")
print(panel[, c("feature", "baseMean", "log2FoldChange", "fold_change", "CI95_low", "CI95_high", "pvalue", "FDR_planned_five_endpoints", "FDR_genomewide")])
cat("SUPPLEMENTAL_GENCODE47_COMPLETE\n")
