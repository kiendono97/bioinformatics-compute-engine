# Separate statistical model for predeclared RefSeq hg19 joint paired-query signatures
# Background: genome-wide hg19 junctions passing group-blind >=5 in >=3/6 samples;
# Normalization: median-ratio size factors from background junctions only;
# BH-FDR computed on the 6 predeclared signature endpoints (separate from RNA FDR and junction FDR).
suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))

sig_names <- c(
  "SIG_NM198252_exact",
  "SIG_cGSN_731aa_TSS123963760",
  "SIG_cGSN_731aa_TSS124030439_strict",
  "SIG_cGSN_731aa_strict_class",
  "SIG_pGSN_782aa_NM000177_exact",
  "SIG_alt_742aa_strict_class"
)

js <- lapply(meta$sample_alias, function(s) {
  z <- read.delim(file.path("samples", s, "genome_junction_counts.tsv.gz"), stringsAsFactors = FALSE)[, c("junction_id", "unique_pair_names")]
  names(z)[2] <- s
  z
})
m <- Reduce(function(a, b) merge(a, b, by = "junction_id", all = TRUE), js)
rownames(m) <- m$junction_id
m_mat <- as.matrix(m[, meta$sample_alias])
m_mat[is.na(m_mat)] <- 0L
storage.mode(m_mat) <- "integer"
background <- m_mat[rowSums(m_mat >= 5) >= 3, , drop = FALSE]
stopifnot(nrow(background) > 10000)
bg_sf <- estimateSizeFactorsForMatrix(background)

run_sig_model <- function(csv_path, out_prefix) {
  x <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[match(meta$sample_alias, x$sample), ]
  stopifnot(identical(x$sample, meta$sample_alias))
  sig <- t(as.matrix(x[, sig_names, drop = FALSE]))
  colnames(sig) <- meta$sample_alias
  rownames(sig) <- sig_names
  storage.mode(sig) <- "integer"

  all_mat <- rbind(background, sig)
  keep <- rowSums(all_mat >= 5) >= 3
  d <- DESeqDataSetFromMatrix(all_mat[keep, , drop = FALSE], colData = meta, design = ~condition)
  sizeFactors(d) <- bg_sf
  d <- DESeq(d, quiet = TRUE, minReplicatesForReplace = Inf)
  r <- as.data.frame(results(d, contrast = c("condition", "ZNF750_KD", "control"), alpha = 0.05))
  r$feature <- rownames(r)
  r$fold_change <- 2^r$log2FoldChange
  r$CI95_low <- r$log2FoldChange - qnorm(0.975) * r$lfcSE
  r$CI95_high <- r$log2FoldChange + qnorm(0.975) * r$lfcSE
  r$max_Cook <- apply(assays(d)[["cooks"]], 1, max, na.rm = TRUE)
  r$p_filtered <- is.na(r$pvalue)

  raw_df <- as.data.frame(sig)
  raw_df$feature <- rownames(sig)
  z <- merge(raw_df, r, by = "feature", all.x = TRUE, sort = FALSE)
  z$passed_count_filter <- z$feature %in% rownames(d)
  z$FDR_6_signature_family <- p.adjust(z$pvalue, method = "BH", n = length(sig_names))
  z$background_junctions_n <- nrow(background)
  z$model_scope <- "RefSeq hg19 joint paired-query signature DESeq2 on genome-wide junction background; separate from RNA FDR and junction FDR; not full-length protein or UMI-deduplicated molecules."
  write.csv(z, paste0("report/", out_prefix, "_effects.csv"), row.names = FALSE)
  z
}

z_all <- run_sig_model("report/refseq_joint_signature_counts.csv", "refseq_joint_signature")
z_pp <- run_sig_model("report/refseq_joint_signature_counts_proper_pair.csv", "refseq_joint_signature_proper_pair")
write.csv(
  data.frame(sample = meta$sample_alias, condition = meta$condition, background_junction_size_factor = bg_sf),
  "report/signature_background_size_factors.csv",
  row.names = FALSE
)
print(z_all[, c("feature", meta$sample_alias, "log2FoldChange", "fold_change", "CI95_low", "CI95_high", "pvalue", "FDR_6_signature_family")])
cat("SIGNATURE_MODEL_REFSEQ_HG19_COMPLETE\n")
