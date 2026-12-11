# 50 Salmon inferential bootstraps per library on native RefSeq GRCh37.p13 (hg19)
# Strictly within-library allocation uncertainty; NEVER used as biological replicates or to replace biological CI/FDR.
suppressPackageStartupMessages({
  library(tximport)
  library(jsonlite)
})

dir.create("report", showWarnings = FALSE)
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
files <- setNames(file.path("samples", meta$sample_alias, "quant", "quant.sf"), meta$sample_alias)
stopifnot(all(file.exists(files)))

map <- read.delim("reference/tx2gene_refseq_hg19.tsv", check.names = FALSE, stringsAsFactors = FALSE)
gsn_map <- map[map$gene == "GSN", ]
stopifnot(nrow(gsn_map) == 36)

tx <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = FALSE)

sets <- list(
  GSN__cGSN_731aa_TSS123963760 = gsn_map$transcript[gsn_map$endpoint == "GSN__cGSN_731aa_TSS123963760"],
  GSN__cGSN_731aa_TSS124030439_NM198252 = gsn_map$transcript[gsn_map$endpoint == "GSN__cGSN_731aa_TSS124030439_NM198252"],
  GSN__cGSN_731aa_TSS124030439_otherUTR = gsn_map$transcript[gsn_map$endpoint == "GSN__cGSN_731aa_TSS124030439_otherUTR"],
  GSN__cGSN_731aa_TSS124032202 = gsn_map$transcript[gsn_map$endpoint == "GSN__cGSN_731aa_TSS124032202"],
  GSN__pGSN_782aa_TSS124062108_NM000177 = gsn_map$transcript[gsn_map$endpoint == "GSN__pGSN_782aa_TSS124062108_NM000177"],
  GSN__alt_742aa_TSS124030439 = gsn_map$transcript[gsn_map$endpoint == "GSN__alt_742aa_TSS124030439"],
  GSN__alt_other_proteins_origins = gsn_map$transcript[gsn_map$endpoint == "GSN__alt_other_proteins_origins"],
  GSN__cGSN_731aa_TSS124030439_all11 = gsn_map$transcript[gsn_map$endpoint %in% c("GSN__cGSN_731aa_TSS124030439_NM198252", "GSN__cGSN_731aa_TSS124030439_otherUTR")],
  GSN__cGSN_731aa_total = gsn_map$transcript[gsn_map$protein_class == "canonical_cGSN_731aa"],
  GSN__total_all36 = gsn_map$transcript
)

ep_rows <- list()
tx_rows <- list()

for (s in meta$sample_alias) {
  bs <- tx$infReps[[s]]
  stopifnot(!is.null(bs), ncol(bs) == 50, nrow(bs) == nrow(tx$counts))
  if (is.null(rownames(bs))) rownames(bs) <- rownames(tx$counts)
  stopifnot(identical(rownames(bs), rownames(tx$counts)))
  cond <- meta$condition[match(s, meta$sample_alias)]

  for (ep in names(sets)) {
    ids <- sets[[ep]]
    stopifnot(all(ids %in% rownames(bs)))
    v <- colSums(bs[ids, , drop = FALSE])
    q <- quantile(v, c(0.025, 0.975))
    m <- mean(v)
    ep_rows[[length(ep_rows) + 1]] <- data.frame(
      sample = s, condition = cond, endpoint = ep, n_transcripts = length(ids),
      point_TPM = sum(tx$abundance[ids, s]),
      point_estimated_counts = sum(tx$counts[ids, s]),
      bootstrap_mean_counts = m,
      allocation_CI95_low = q[[1]],
      allocation_CI95_high = q[[2]],
      allocation_CV = if (m > 0) sd(v) / m else NA,
      bootstrap_replicates = 50,
      scope = "Within-library Salmon inferential allocation uncertainty; not biological CI or between-condition p-value"
    )
  }

  for (tid in sort(gsn_map$transcript)) {
    v <- bs[tid, ]
    q <- quantile(v, c(0.025, 0.975))
    m <- mean(v)
    tx_rows[[length(tx_rows) + 1]] <- data.frame(
      sample = s, condition = cond, transcript = tid,
      endpoint = gsn_map$endpoint[match(tid, gsn_map$transcript)],
      protein_class = gsn_map$protein_class[match(tid, gsn_map$transcript)],
      tss0_hg19 = gsn_map$tss0_hg19[match(tid, gsn_map$transcript)],
      point_TPM = tx$abundance[tid, s],
      point_estimated_counts = tx$counts[tid, s],
      effective_length = tx$length[tid, s],
      bootstrap_mean_counts = m,
      allocation_CI95_low = q[[1]],
      allocation_CI95_high = q[[2]],
      allocation_CV = if (m > 0) sd(v) / m else NA
    )
  }
}

write.csv(do.call(rbind, ep_rows), "report/refseq_per_library_allocation_uncertainty.csv", row.names = FALSE)
write.csv(do.call(rbind, tx_rows), "report/refseq_all36_transcript_allocation_uncertainty.csv", row.names = FALSE)
write_json(
  list(
    reference = "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19)",
    sample_count = 6,
    inferential_replicates_per_sample = 50,
    no_between_condition_p_value = TRUE,
    does_not_replace_RNA_Wald_CI = TRUE
  ),
  "report/allocation_scope.json",
  pretty = TRUE,
  auto_unbox = TRUE
)
cat("BOOTSTRAP_ALLOCATION_REFSEQ_HG19_COMPLETE\n")
