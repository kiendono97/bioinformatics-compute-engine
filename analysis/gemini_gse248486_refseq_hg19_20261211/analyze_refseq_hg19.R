# Primary native RefSeq GRCh37.p13 (hg19) RNA & genome-wide splice-junction statistical models
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(jsonlite)
  library(ggplot2)
})

dir.create("report", showWarnings = FALSE)
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))
stopifnot(nrow(meta) == 6, length(unique(meta$sample_alias)) == 6, all(table(meta$condition) == 3))

files <- setNames(file.path("samples", meta$sample_alias, "quant", "quant.sf"), meta$sample_alias)
stopifnot(all(file.exists(files)))

map <- read.delim("reference/tx2gene_refseq_hg19.tsv", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(map$transcript))
isgsn <- map$gene == "GSN"
stopifnot(sum(isgsn) == 36)

# Construct disjoint and aggregate RefSeq tx2gene tables conserving 100% of all 36 GSN transcripts
tx_gene <- map[, c("transcript", "gene")]

tx_disjoint <- tx_gene
tx_disjoint$gene[isgsn] <- map$endpoint[isgsn]
stopifnot(length(unique(tx_disjoint$gene[isgsn])) == 7)

tx_tss124030439_pooled <- tx_disjoint
tx_tss124030439_pooled$gene[tx_tss124030439_pooled$gene %in% c(
  "GSN__cGSN_731aa_TSS124030439_NM198252",
  "GSN__cGSN_731aa_TSS124030439_otherUTR"
)] <- "GSN__cGSN_731aa_TSS124030439_all11"

tx_cgsn_total <- tx_disjoint
tx_cgsn_total$gene[tx_cgsn_total$gene %in% c(
  "GSN__cGSN_731aa_TSS123963760",
  "GSN__cGSN_731aa_TSS124030439_NM198252",
  "GSN__cGSN_731aa_TSS124030439_otherUTR",
  "GSN__cGSN_731aa_TSS124032202"
)] <- "GSN__cGSN_731aa_total"

fit_txi_deseq <- function(tx2gene, label, txOut = FALSE) {
  if (txOut) {
    ti <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", dropInfReps = TRUE)
  } else {
    ti <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "no", dropInfReps = TRUE)
  }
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
  rr$tested_universe_n <- nrow(d)
  rr$max_Cook <- apply(assays(d)[["cooks"]], 1, max, na.rm = TRUE)
  rr$p_filtered <- is.na(rr$pvalue)
  write.csv(rr, gzfile(paste0("report/", label, "_genomewide.csv.gz")), row.names = FALSE)
  write.csv(as.data.frame(counts(d, normalized = TRUE)), gzfile(paste0("report/", label, "_normalized_counts.csv.gz")))
  list(txi = ti, dds = d, result = rr, kept_n = nrow(d), total_n = nrow(ti$counts))
}

m_disjoint <- fit_txi_deseq(tx_disjoint, "refseq_origin_protein_model")
m_p1pool <- fit_txi_deseq(tx_tss124030439_pooled, "refseq_cGSN_TSS124030439_pooled_model")
m_cgsntot <- fit_txi_deseq(tx_cgsn_total, "refseq_cGSN_total_model")
m_gene <- fit_txi_deseq(tx_gene, "refseq_gene_model")
m_tx <- fit_txi_deseq(NULL, "refseq_transcript_level_model", txOut = TRUE)

# Assemble the 9 predeclared RefSeq GSN RNA endpoints cleanly (preserving untested / Cook-filtered NA!)
predeclared <- list(
  list(id = "GSN__cGSN_731aa_TSS123963760", src = m_disjoint),
  list(id = "GSN__cGSN_731aa_TSS124030439_NM198252", src = m_disjoint),
  list(id = "GSN__cGSN_731aa_TSS124030439_otherUTR", src = m_disjoint),
  list(id = "GSN__cGSN_731aa_TSS124032202", src = m_disjoint),
  list(id = "GSN__pGSN_782aa_TSS124062108_NM000177", src = m_disjoint),
  list(id = "GSN__alt_742aa_TSS124030439", src = m_disjoint),
  list(id = "GSN__alt_other_proteins_origins", src = m_disjoint),
  list(id = "GSN__cGSN_731aa_TSS124030439_all11", src = m_p1pool),
  list(id = "GSN__cGSN_731aa_total", src = m_cgsntot)
)

panel_rows <- lapply(predeclared, function(item) {
  k <- item$id
  z <- item$src$result
  raw_counts <- if (k %in% rownames(item$src$txi$counts)) item$src$txi$counts[k, ] else rep(0, 6)
  raw_tpm <- if (k %in% rownames(item$src$txi$abundance)) item$src$txi$abundance[k, ] else rep(0, 6)
  ctrl_idx <- meta$condition == "control"
  kd_idx <- meta$condition == "ZNF750_KD"
  if (k %in% z$feature) {
    row <- z[z$feature == k, ]
    row$passed_count_filter <- TRUE
  } else {
    row <- data.frame(
      baseMean = NA, log2FoldChange = NA, lfcSE = NA, stat = NA, pvalue = NA, padj = NA,
      feature = k, fold_change = NA, CI95_low = NA, CI95_high = NA, FC_CI95_low = NA, FC_CI95_high = NA,
      FDR_genomewide = NA, model = item$src$result$model[1], tested_universe_n = item$src$kept_n,
      max_Cook = NA, p_filtered = TRUE, passed_count_filter = FALSE
    )
  }
  row$ctrl_mean_est_counts <- mean(raw_counts[ctrl_idx])
  row$kd_mean_est_counts <- mean(raw_counts[kd_idx])
  row$ctrl_mean_TPM <- mean(raw_tpm[ctrl_idx])
  row$kd_mean_TPM <- mean(raw_tpm[kd_idx])
  row
})
panel <- do.call(rbind, panel_rows)
panel$FDR_predeclared_9_RNA_endpoints <- p.adjust(panel$pvalue, method = "BH", n = nrow(panel))
panel$CI_note <- "Unshrunk Wald 95% CI conditional on Salmon estimated counts and tximport length offsets; within-library bootstrap allocation uncertainty reported separately."
write.csv(panel, "report/GSN_predeclared_RNA_endpoints.csv", row.names = FALSE)

# Transcript-level GSN table (all 36 RefSeq models)
gsn_txs <- sort(map$transcript[isgsn])
tx_gsn_rows <- lapply(gsn_txs, function(tid) {
  z <- m_tx$result
  rc <- m_tx$txi$counts[tid, ]
  rt <- m_tx$txi$abundance[tid, ]
  ctrl_idx <- meta$condition == "control"
  kd_idx <- meta$condition == "ZNF750_KD"
  if (tid %in% z$feature) {
    row <- z[z$feature == tid, ]
    row$passed_count_filter <- TRUE
  } else {
    row <- data.frame(
      baseMean = NA, log2FoldChange = NA, lfcSE = NA, stat = NA, pvalue = NA, padj = NA,
      feature = tid, fold_change = NA, CI95_low = NA, CI95_high = NA, FC_CI95_low = NA, FC_CI95_high = NA,
      FDR_genomewide = NA, model = "refseq_transcript_level_model", tested_universe_n = m_tx$kept_n,
      max_Cook = NA, p_filtered = TRUE, passed_count_filter = FALSE
    )
  }
  row$endpoint <- map$endpoint[match(tid, map$transcript)]
  row$protein_class <- map$protein_class[match(tid, map$transcript)]
  row$tss0_hg19 <- map$tss0_hg19[match(tid, map$transcript)]
  row$ctrl_mean_est_counts <- mean(rc[ctrl_idx])
  row$kd_mean_est_counts <- mean(rc[kd_idx])
  row$ctrl_mean_TPM <- mean(rt[ctrl_idx])
  row$kd_mean_TPM <- mean(rt[kd_idx])
  row
})
tx_gsn_df <- do.call(rbind, tx_gsn_rows)
tx_gsn_df$FDR_36_GSN_transcripts <- p.adjust(tx_gsn_df$pvalue, method = "BH", n = nrow(tx_gsn_df))
write.csv(tx_gsn_df, "report/GSN_all36_RefSeq_transcript_DE.csv", row.names = FALSE)

# Gene-level GSN + manipulation & differentiation markers
markers <- c("GSN", "GSN-AS1", "ZNF750", "KLF4", "KRT14", "KRT10", "IVL", "FLG", "LORICRIN", "LOR", "RAB14", "STOM")
sel <- m_gene$result[m_gene$result$feature %in% markers, ]
sel$ctrl_mean_est_counts <- rowMeans(m_gene$txi$counts[sel$feature, meta$condition == "control", drop = FALSE])
sel$kd_mean_est_counts <- rowMeans(m_gene$txi$counts[sel$feature, meta$condition == "ZNF750_KD", drop = FALSE])
sel$ctrl_mean_TPM <- rowMeans(m_gene$txi$abundance[sel$feature, meta$condition == "control", drop = FALSE])
sel$kd_mean_TPM <- rowMeans(m_gene$txi$abundance[sel$feature, meta$condition == "ZNF750_KD", drop = FALSE])
write.csv(sel, "report/manipulation_and_differentiation_markers.csv", row.names = FALSE)
write.csv(sel[sel$feature == "GSN", ], "report/total_GSN_gene_effect.csv", row.names = FALSE)

# Genome-wide hg19 splice-junction DESeq2 model (fixed junction length, gene median-ratio size factors)
js <- lapply(meta$sample_alias, function(s) {
  p <- file.path("samples", s, "genome_junction_counts.tsv.gz")
  stopifnot(file.exists(p))
  z <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)[, c("junction_id", "unique_pair_names")]
  stopifnot(!anyDuplicated(z$junction_id))
  names(z)[2] <- s
  z
})
jm <- Reduce(function(a, b) merge(a, b, by = "junction_id", all = TRUE), js)
target <- fromJSON("reference/refseq_gsn_junction_targets.json")
missing <- setdiff(target$junction_id, jm$junction_id)
if (length(missing) > 0) {
  extra <- data.frame(junction_id = missing, stringsAsFactors = FALSE)
  for (s in meta$sample_alias) extra[[s]] <- 0L
  jm <- rbind(jm, extra)
}
rownames(jm) <- jm$junction_id
jm_mat <- as.matrix(jm[, meta$sample_alias])
jm_mat[is.na(jm_mat)] <- 0L
storage.mode(jm_mat) <- "integer"
write.csv(jm_mat, gzfile("report/genome_junction_count_matrix.csv.gz"))

keep_j <- rowSums(jm_mat >= 5) >= 3
stopifnot(sum(keep_j) > 10000)
jd <- DESeqDataSetFromMatrix(jm_mat[keep_j, ], colData = meta, design = ~condition)
sf <- estimateSizeFactorsForMatrix(round(m_gene$txi$counts))
stopifnot(all(is.finite(sf)), all(sf > 0))
sizeFactors(jd) <- sf
jd <- DESeq(jd, quiet = TRUE, minReplicatesForReplace = Inf)
jr <- as.data.frame(results(jd, contrast = c("condition", "ZNF750_KD", "control"), alpha = 0.05))
jr$junction_id <- rownames(jr)
jr$fold_change <- 2^jr$log2FoldChange
jr$CI95_low <- jr$log2FoldChange - qnorm(0.975) * jr$lfcSE
jr$CI95_high <- jr$log2FoldChange + qnorm(0.975) * jr$lfcSE
jr$FDR_genomewide_junctions <- jr$padj
jr$max_Cook <- apply(assays(jd)[["cooks"]], 1, max, na.rm = TRUE)
jr$p_filtered <- is.na(jr$pvalue)
write.csv(jr, gzfile("report/genome_junction_DE.csv.gz"), row.names = FALSE)

# Merge all 66 annotated RefSeq hg19 GSN junctions with raw per-sample counts + genome-wide & 66-GSN-family FDR
gsn_j_raw <- as.data.frame(jm_mat[target$junction_id, , drop = FALSE])
gsn_j_raw$junction_id <- rownames(gsn_j_raw)
jt <- merge(
  data.frame(
    junction_id = target$junction_id,
    feature_id = target$feature_id,
    n_transcripts = target$n_transcripts,
    specificity_class = target$specificity_class,
    transcripts = vapply(target$transcripts, function(v) paste(v, collapse = ";"), character(1)),
    stringsAsFactors = FALSE
  ),
  gsn_j_raw,
  by = "junction_id",
  all.x = TRUE,
  sort = FALSE
)
jt <- merge(jt, jr, by = "junction_id", all.x = TRUE, sort = FALSE)
jt$passed_count_filter <- jt$junction_id %in% rownames(jm_mat)[keep_j]
jt$FDR_GSN_67_junction_family <- p.adjust(jt$pvalue, method = "BH", n = nrow(jt))
jt$junction_tested_universe_n <- sum(keep_j)
write.csv(jt, "report/GSN_junction_effects.csv", row.names = FALSE)
write.csv(data.frame(sample = meta$sample_alias, condition = meta$condition, gene_median_ratio_size_factor = sf), "report/junction_normalization.csv", row.names = FALSE)

# PCA coordinates & QC plots
vs <- varianceStabilizingTransformation(m_gene$dds, blind = TRUE)
pca_df <- plotPCA(vs, intgroup = "condition", returnData = TRUE)
pctVar <- round(100 * attr(pca_df, "percentVar"), 2)
pca_df$PC1_pctVar <- pctVar[1]
pca_df$PC2_pctVar <- pctVar[2]
write.csv(pca_df, "report/gene_PCA_coordinates.csv", row.names = FALSE)

pdf("report/genomewide_QC.pdf", width = 9, height = 7)
print(
  ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, label = name)) +
    geom_point(size = 4) +
    geom_text(vjust = -0.8, size = 3.5) +
    xlab(paste0("PC1: ", pctVar[1], "% variance")) +
    ylab(paste0("PC2: ", pctVar[2], "% variance")) +
    ggtitle("GSE248486 RefSeq GRCh37.p13 (hg19) Gene PCA (n=3/group, donor unknown)") +
    theme_bw()
)
plotDispEsts(m_disjoint$dds, main = "RefSeq hg19 Disjoint Origin-Protein Model Dispersion")
plotMA(m_disjoint$dds, main = "RefSeq hg19 Disjoint Origin-Protein Model MA")
plotDispEsts(jd, main = "hg19 Genome-Wide Splice Junction Dispersion")
dev.off()

capture.output(sessionInfo(), file = "report/R_sessionInfo.txt")

status <- list(
  samples = 6,
  reference = "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19) + hg19 full-genome HISAT2",
  design = "~condition; ZNF750_KD minus control; donor pairing not assumed",
  RNA_predeclared_family_n = nrow(panel),
  RNA_disjoint_model_tested_n = m_disjoint$kept_n,
  RNA_gene_model_tested_n = m_gene$kept_n,
  RNA_tx_model_tested_n = m_tx$kept_n,
  junction_filter = "at least 5 unique paired query names in at least 3/6 libraries; group-blind",
  junction_total_features = nrow(jm_mat),
  junction_tested_features = sum(keep_j),
  junction_annotated_GSN_features = nrow(target),
  junction_size_factors = "median-ratio factors from whole-transcriptome RefSeq gene estimated counts; fixed junction lengths",
  Cook_filter_preserved = TRUE,
  CI_method = "Unshrunk Wald 95% CI conditional on estimated counts; bootstrap allocation uncertainty separate"
)
write_json(status, "report/statistical_status.json", pretty = TRUE, auto_unbox = TRUE)
print(panel[, c("feature", "log2FoldChange", "fold_change", "CI95_low", "CI95_high", "pvalue", "FDR_predeclared_9_RNA_endpoints", "FDR_genomewide")])
cat("STATISTICAL_ANALYSIS_REFSEQ_HG19_COMPLETE\n")
