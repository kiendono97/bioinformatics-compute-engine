# Primary Genome-Wide Differential Transcript Usage (DTU) on Native NCBI RefSeq hg19
# Consumes ONLY verified Run 48714545243 Salmon quantifications (50 bootstraps) + Reference Run 48713478577.
# Methods:
#   1) satuRn (Quasi-Binomial Empirical Bayes DTU, regular + empirical-null FDR, Simes gene FDR)
#   2) DEXSeq (Negative Binomial GLM ~ sample + exon + condition:exon, perGeneQValue + two-stage OFDR)
#   3) edgeR::diffSpliceDGE (Quasi-Likelihood F-test: exon BH-FDR, Simes gene BH-FDR, F-test gene BH-FDR)
#   4) Parallel genome-wide functional-class DTU (GSN grouped into 3 audited protein classes:
#      cGSN_731aa_total [14 tx] vs pGSN_782aa_NM000177 [1 tx] vs alt_proteins_total [21 tx])
#   5) Exact paired 50-bootstrap within-library propagation for GSN isoform balance ratios & shares
# Design: ~ condition (ZNF750_KD vs control), n=3 libraries/group, donor pairing NOT assumed.

suppressPackageStartupMessages({
  library(tximport)
  library(DRIMSeq)
  library(satuRn)
  library(DEXSeq)
  library(edgeR)
  library(SummarizedExperiment)
  library(BiocParallel)
  library(jsonlite)
})

dir.create("dtu_report", showWarnings = FALSE, recursive = TRUE)

cat("=== [1/6] Loading sample metadata & RefSeq hg19 tx2gene ===\n")
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))
stopifnot(nrow(meta) == 6, all(table(meta$condition) == 3))

files <- setNames(file.path("samples", meta$sample_alias, "quant", "quant.sf"), meta$sample_alias)
stopifnot(all(file.exists(files)))

txmap <- read.delim("reference/tx2gene_refseq_hg19.tsv", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(txmap$transcript))
gsn_inv <- read.delim("reference/refseq_gsn_inventory.tsv", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(gsn_inv) == 36, all(gsn_inv$RefSeq_accession_version %in% txmap$transcript))

tx2gene_std <- txmap[, c("transcript", "gene")]
colnames(tx2gene_std) <- c("TXNAME", "GENEID")

# Helper: Simes p-value per gene
calc_simes_by_gene <- function(pvals, genes) {
  sp <- split(pvals, genes)
  out <- vapply(sp, function(pv) {
    pv <- pv[!is.na(pv)]
    k <- length(pv)
    if (k == 0) return(NA_real_)
    pv <- sort(pv)
    min(1, min(pv * k / seq_len(k)))
  }, numeric(1))
  out
}

# Helper: Two-stage OFDR (Van den Berge et al. 2017 stageR algorithm)
calc_two_stage_ofdr <- function(gene_pvals, tx_pvals, tx_genes, alpha = 0.05) {
  gene_q <- p.adjust(gene_pvals, method = "BH")
  valid_g <- sum(!is.na(gene_q))
  R <- sum(!is.na(gene_q) & gene_q <= alpha)
  res_holm <- rep(NA_real_, length(tx_pvals))
  res_shaffer <- rep(NA_real_, length(tx_pvals))
  if (R == 0 || valid_g == 0) {
    return(list(gene_q = gene_q, R = R, G = valid_g, padj_holm = res_holm, padj_shaffer = res_shaffer))
  }
  scale_fac <- valid_g / R
  idx_by_g <- split(seq_along(tx_pvals), tx_genes)
  for (g in names(idx_by_g)) {
    gq <- gene_q[[g]]
    if (is.na(gq) || gq > alpha) next
    idx <- idx_by_g[[g]]
    pv <- tx_pvals[idx]
    ok <- !is.na(pv)
    k <- sum(ok)
    if (k == 0) next
    # Standard Holm within gene
    ph <- rep(NA_real_, length(pv))
    ph[ok] <- p.adjust(pv[ok], method = "holm")
    res_holm[idx] <- pmin(1, ph * scale_fac)
    # Shaffer modification for DTU (knowing at least 1 isoform differs implies at least 2 differ -> k-1 for largest)
    ps <- rep(NA_real_, length(pv))
    if (k == 2) {
      ps[ok] <- pv[ok]
    } else if (k > 2) {
      o <- order(pv[ok])
      mult <- c(k - 1, seq(k - 1, 1))
      adj_ord <- cummax(pmin(1, pv[ok][o] * mult))
      tmp <- numeric(k)
      tmp[o] <- adj_ord
      ps[ok] <- tmp
    }
    res_shaffer[idx] <- pmin(1, ps * scale_fac)
  }
  list(gene_q = gene_q, R = R, G = valid_g, padj_holm = res_holm, padj_shaffer = res_shaffer)
}

# Helper: Compute per-transcript usage proportions & delta_prop (KD - Ctrl)
compute_usage_summary <- function(cts_mat, gene_ids, feature_ids, meta_df) {
  gene_sums <- rowsum(cts_mat, group = gene_ids, reorder = FALSE)
  denom <- gene_sums[gene_ids, , drop = FALSE]
  props <- cts_mat / pmax(denom, 1e-12)
  ctrl_idx <- meta_df$condition == "control"
  kd_idx <- meta_df$condition == "ZNF750_KD"
  data.frame(
    gene_id = gene_ids,
    feature_id = feature_ids,
    ctrl_mean_counts = rowMeans(cts_mat[, ctrl_idx, drop = FALSE]),
    kd_mean_counts = rowMeans(cts_mat[, kd_idx, drop = FALSE]),
    ctrl_mean_prop = rowMeans(props[, ctrl_idx, drop = FALSE]),
    kd_mean_prop = rowMeans(props[, kd_idx, drop = FALSE]),
    delta_prop_KD_minus_Ctrl = rowMeans(props[, kd_idx, drop = FALSE]) - rowMeans(props[, ctrl_idx, drop = FALSE]),
    GSM7915839_prop = props[, "GSM7915839"],
    GSM7915840_prop = props[, "GSM7915840"],
    GSM7915841_prop = props[, "GSM7915841"],
    GSM7915842_prop = props[, "GSM7915842"],
    GSM7915843_prop = props[, "GSM7915843"],
    GSM7915844_prop = props[, "GSM7915844"],
    stringsAsFactors = FALSE
  )
}

# Core runner for all 3 genome-wide DTU engines (satuRn + DEXSeq + edgeR::diffSpliceDGE)
run_dtu_suite <- function(cts_mat, gene_ids, feature_ids, meta_df, label, run_dexseq = TRUE) {
  cat(sprintf("\n=== Running DTU suite [%s]: %d features across %d genes ===\n",
              label, nrow(cts_mat), length(unique(gene_ids))))
  rownames(cts_mat) <- feature_ids
  usage_df <- compute_usage_summary(cts_mat, gene_ids, feature_ids, meta_df)

  # --- Engine 1: satuRn (Quasi-Binomial Empirical Bayes DTU) ---
  cat(sprintf("  [%s] Engine 1: satuRn fitDTU + testDTU...\n", label))
  t0 <- proc.time()[[3]]
  txInfo <- DataFrame(isoform_id = feature_ids, gene_id = gene_ids)
  rownames(txInfo) <- feature_ids
  col_df <- DataFrame(condition = meta_df$condition, row.names = rownames(meta_df))
  se <- SummarizedExperiment(assays = list(counts = cts_mat), colData = col_df, rowData = txInfo)
  se <- fitDTU(object = se, formula = ~ 0 + condition, parallel = FALSE, verbose = FALSE)
  design_s <- model.matrix(~ 0 + condition, data = as.data.frame(colData(se)))
  L <- matrix(0, nrow = ncol(design_s), ncol = 1)
  rownames(L) <- colnames(design_s)
  colnames(L) <- "ZNF750_KD_vs_control"
  L["conditionZNF750_KD", 1] <- 1
  L["conditioncontrol", 1] <- -1
  se <- testDTU(object = se, contrasts = L, diagplot1 = FALSE, diagplot2 = FALSE)
  sat_key <- grep("^fitDTUResult_", colnames(rowData(se)), value = TRUE)[1]
  stopifnot(!is.na(sat_key))
  sat_res <- as.data.frame(rowData(se)[[sat_key]])
  sat_res$feature_id <- rownames(sat_res)
  sat_res$gene_id <- gene_ids[match(sat_res$feature_id, feature_ids)]
  # Ensure regular_FDR exists cleanly
  if (!"regular_FDR" %in% colnames(sat_res)) {
    sat_res$regular_FDR <- p.adjust(sat_res$pval, method = "BH")
  }
  sat_simes_p <- calc_simes_by_gene(sat_res$pval, sat_res$gene_id)
  sat_stage <- calc_two_stage_ofdr(sat_simes_p, sat_res$pval, sat_res$gene_id, alpha = 0.05)
  sat_res$gene_Simes_pval <- sat_simes_p[sat_res$gene_id]
  sat_res$gene_Simes_FDR <- sat_stage$gene_q[sat_res$gene_id]
  sat_res$stageR_OFDR_holm <- sat_stage$padj_holm
  sat_res$stageR_OFDR_shaffer <- sat_stage$padj_shaffer
  sat_res$odds_ratio <- exp(sat_res$estimates)
  sat_res <- merge(usage_df, sat_res, by = c("gene_id", "feature_id"), sort = FALSE)
  cat(sprintf("  [%s] satuRn done in %.1fs | sig regular_FDR<0.05: %d tx (%d genes Simes FDR<0.05)\n",
              label, proc.time()[[3]] - t0,
              sum(!is.na(sat_res$regular_FDR) & sat_res$regular_FDR < 0.05),
              sum(!is.na(sat_stage$gene_q) & sat_stage$gene_q < 0.05)))

  # --- Engine 2: edgeR::diffSpliceDGE (QL F-test) ---
  cat(sprintf("  [%s] Engine 2: edgeR::diffSpliceDGE...\n", label))
  t0 <- proc.time()[[3]]
  y <- DGEList(counts = cts_mat, genes = data.frame(gene_id = gene_ids, feature_id = feature_ids, stringsAsFactors = FALSE))
  y <- calcNormFactors(y)
  design_e <- model.matrix(~ condition, data = meta_df)
  y <- estimateDisp(y, design_e, robust = TRUE)
  fit_e <- glmQLFit(y, design_e, robust = TRUE)
  sp <- diffSpliceDGE(fit_e, coef = 2, geneid = "gene_id", exonid = "feature_id", verbose = FALSE)
  ed_exon <- topSpliceDGE(sp, test = "exon", n = Inf)
  ed_simes <- topSpliceDGE(sp, test = "Simes", n = Inf)
  ed_gene <- topSpliceDGE(sp, test = "gene", n = Inf)
  # Standardize column names and merge gene-level Simes & F-test FDR onto exon table
  ed_exon <- merge(usage_df, ed_exon, by = c("gene_id", "feature_id"), sort = FALSE)
  ed_exon$gene_Simes_pval <- ed_simes$P.Value[match(ed_exon$gene_id, ed_simes$gene_id)]
  ed_exon$gene_Simes_FDR <- ed_simes$FDR[match(ed_exon$gene_id, ed_simes$gene_id)]
  ed_exon$gene_F_pval <- ed_gene$P.Value[match(ed_exon$gene_id, ed_gene$gene_id)]
  ed_exon$gene_F_FDR <- ed_gene$FDR[match(ed_exon$gene_id, ed_gene$gene_id)]
  cat(sprintf("  [%s] edgeR::diffSpliceDGE done in %.1fs | sig exon FDR<0.05: %d tx | Simes gene FDR<0.05: %d | F gene FDR<0.05: %d\n",
              label, proc.time()[[3]] - t0,
              sum(!is.na(ed_exon$FDR) & ed_exon$FDR < 0.05),
              sum(!is.na(ed_simes$FDR) & ed_simes$FDR < 0.05),
              sum(!is.na(ed_gene$FDR) & ed_gene$FDR < 0.05)))

  # --- Engine 3: DEXSeq (Negative Binomial GLM interaction + perGeneQValue + two-stage OFDR) ---
  dex_res <- NULL
  dex_gene_q <- NULL
  if (run_dexseq) {
    cat(sprintf("  [%s] Engine 3: DEXSeq (~ sample + exon + condition:exon) on 4 workers...\n", label))
    t0 <- proc.time()[[3]]
    bp <- MulticoreParam(workers = 4)
    samp_dex <- data.frame(condition = meta_df$condition, row.names = rownames(meta_df))
    cts_int <- matrix(as.integer(round(cts_mat)), nrow = nrow(cts_mat), ncol = ncol(cts_mat),
                      dimnames = dimnames(cts_mat))
    dxd <- DEXSeqDataSet(
      countData = cts_int,
      sampleData = samp_dex,
      design = ~ sample + exon + condition:exon,
      featureID = as.character(feature_ids),
      groupID = as.character(gene_ids)
    )
    dxd <- estimateSizeFactors(dxd)
    dxd <- estimateDispersions(dxd, BPPARAM = bp, quiet = TRUE)
    dxd <- testForDEU(dxd, reducedModel = ~ sample + exon, BPPARAM = bp)
    dxd <- estimateExonFoldChanges(dxd, fitExpToVar = "condition", BPPARAM = bp)
    dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)
    dex_gene_q <- perGeneQValue(dxr)
    lfc_col <- grep("^log2fold_", colnames(dxr), value = TRUE)[1]
    keep_cols <- intersect(c("groupID", "featureID", "exonBaseMean", "dispersion", "stat", "pvalue", "padj", "control", "ZNF750_KD", lfc_col), colnames(dxr))
    dex_df <- as.data.frame(dxr[, keep_cols, drop = FALSE])
    colnames(dex_df)[1:2] <- c("gene_id", "feature_id")
    if (!is.na(lfc_col) && lfc_col %in% colnames(dex_df)) {
      colnames(dex_df)[colnames(dex_df) == lfc_col] <- "dexseq_log2fold_KD_vs_Ctrl"
    }
    dex_df$perGeneQValue <- dex_gene_q[dex_df$gene_id]
    # Also compute exact Simes + two-stage OFDR for DEXSeq
    dex_simes_p <- calc_simes_by_gene(dex_df$pvalue, dex_df$gene_id)
    dex_stage <- calc_two_stage_ofdr(dex_simes_p, dex_df$pvalue, dex_df$gene_id, alpha = 0.05)
    dex_df$gene_Simes_pval <- dex_simes_p[dex_df$gene_id]
    dex_df$gene_Simes_FDR <- dex_stage$gene_q[dex_df$gene_id]
    dex_df$stageR_OFDR_holm <- dex_stage$padj_holm
    dex_df$stageR_OFDR_shaffer <- dex_stage$padj_shaffer
    dex_res <- merge(usage_df, dex_df, by = c("gene_id", "feature_id"), sort = FALSE)
    cat(sprintf("  [%s] DEXSeq done in %.1fs | sig exon padj<0.05: %d tx | perGeneQValue<0.05: %d genes\n",
                label, proc.time()[[3]] - t0,
                sum(!is.na(dex_res$padj) & dex_res$padj < 0.05),
                sum(!is.na(dex_gene_q) & dex_gene_q < 0.05)))
  }

  list(
    satuRn = sat_res,
    satuRn_gene_q = sat_stage$gene_q,
    edgeR_exon = ed_exon,
    edgeR_simes = ed_simes,
    edgeR_gene = ed_gene,
    DEXSeq = dex_res,
    DEXSeq_gene_q = dex_gene_q,
    n_features = nrow(cts_mat),
    n_genes = length(unique(gene_ids))
  )
}

cat("=== [2/6] Importing Salmon RefSeq hg19 with countsFromAbundance = 'dtuScaledTPM' ===\n")
txi_dtu <- tximport(files, type = "salmon", txOut = TRUE, tx2gene = tx2gene_std,
                    countsFromAbundance = "dtuScaledTPM", dropInfReps = TRUE)
cts_all <- txi_dtu$counts
stopifnot(all(rownames(cts_all) %in% txmap$transcript))
gene_all <- txmap$gene[match(rownames(cts_all), txmap$transcript)]

# Pillar 1A: Standard Transcript-Level Genome-Wide DTU (Love et al. 2018 group-blind DRIMSeq::dmFilter)
cat("=== [3/6] Group-blind DRIMSeq::dmFilter (min_expr=10 in >=3, min_prop=0.05 in >=3, gene>=10 in 6/6) ===\n")
counts_df <- data.frame(gene_id = gene_all, feature_id = rownames(cts_all), cts_all, check.names = FALSE, stringsAsFactors = FALSE)
samples_df <- data.frame(sample_id = meta$sample_alias, condition = meta$condition, stringsAsFactors = FALSE)
d_dm <- dmDSdata(counts = counts_df, samples = samples_df)
d_filt <- dmFilter(
  d_dm,
  min_samps_feature_expr = 3, min_feature_expr = 10,
  min_samps_feature_prop = 3, min_feature_prop = 0.05,
  min_samps_gene_expr = 6, min_gene_expr = 10
)
filt_tab <- DRIMSeq::counts(d_filt)
# Strictly retain multi-isoform genes with >= 2 surviving transcripts
tx_per_gene <- table(filt_tab$gene_id)
multi_genes <- names(tx_per_gene[tx_per_gene >= 2])
filt_tab <- filt_tab[filt_tab$gene_id %in% multi_genes, ]
cts_p1 <- as.matrix(filt_tab[, meta$sample_alias, drop = FALSE])
rownames(cts_p1) <- filt_tab$feature_id
cat(sprintf("Filtered transcript-level DTU universe: %d transcripts across %d multi-isoform genes.\n",
            nrow(cts_p1), length(unique(filt_tab$gene_id))))
cat("GSN transcripts passing group-blind filter:\n")
print(filt_tab[filt_tab$gene_id == "GSN", c("gene_id", "feature_id")])

p1 <- run_dtu_suite(cts_p1, filt_tab$gene_id, filt_tab$feature_id, meta, "RefSeq_hg19_transcript_level", run_dexseq = TRUE)

# Write full genome-wide tables (gzipped) and GSN-focused slices
write.csv(p1$satuRn, gzfile("dtu_report/refseq_hg19_DTU_satuRn_genomewide.csv.gz"), row.names = FALSE)
write.csv(p1$edgeR_exon, gzfile("dtu_report/refseq_hg19_DTU_edgeR_exon_genomewide.csv.gz"), row.names = FALSE)
write.csv(p1$edgeR_simes, gzfile("dtu_report/refseq_hg19_DTU_edgeR_simes_genomewide.csv.gz"), row.names = FALSE)
write.csv(p1$edgeR_gene, gzfile("dtu_report/refseq_hg19_DTU_edgeR_geneF_genomewide.csv.gz"), row.names = FALSE)
write.csv(p1$DEXSeq, gzfile("dtu_report/refseq_hg19_DTU_DEXSeq_genomewide.csv.gz"), row.names = FALSE)

write.csv(p1$satuRn[p1$satuRn$gene_id == "GSN", ], "dtu_report/GSN_refseq_tx_DTU_satuRn.csv", row.names = FALSE)
write.csv(p1$edgeR_exon[p1$edgeR_exon$gene_id == "GSN", ], "dtu_report/GSN_refseq_tx_DTU_edgeR.csv", row.names = FALSE)
write.csv(p1$DEXSeq[p1$DEXSeq$gene_id == "GSN", ], "dtu_report/GSN_refseq_tx_DTU_DEXSeq.csv", row.names = FALSE)

# Pillar 1B: Functional Protein-Class DTU for GSN inside the EXACT SAME RefSeq hg19 genome-wide universe
# Collapse GSN's 36 transcripts into 3 audited full-protein classes (cGSN_731aa_total [14 tx],
# pGSN_782aa_NM000177 [1 tx], alt_proteins_total [21 tx]); all other genes retain exact transcripts.
cat("\n=== [4/6] Functional Protein-Class GSN DTU inside Genome-Wide RefSeq Universe ===\n")
gsn_non_gsn <- cts_all[gene_all != "GSN", , drop = FALSE]
gene_non_gsn <- gene_all[gene_all != "GSN"]
gsn_c_ids <- gsn_inv$RefSeq_accession_version[gsn_inv$protein_class == "canonical_cGSN_731aa"]
gsn_p_ids <- gsn_inv$RefSeq_accession_version[gsn_inv$protein_class == "canonical_pGSN_782aa"]
gsn_a_ids <- gsn_inv$RefSeq_accession_version[!gsn_inv$protein_class %in% c("canonical_cGSN_731aa", "canonical_pGSN_782aa")]
stopifnot(length(gsn_c_ids) == 14, length(gsn_p_ids) == 1, length(gsn_a_ids) == 21)

# Use raw TPM-scaled counts aggregated by protein class for GSN so effective lengths of the 14 cGSN models
# are properly represented (same gene-level dtuScaledTPM total conservation!).
gsn_class_mat <- rbind(
  GSN__cGSN_731aa_total = colSums(cts_all[gsn_c_ids, , drop = FALSE]),
  GSN__pGSN_782aa_NM000177 = colSums(cts_all[gsn_p_ids, , drop = FALSE]),
  GSN__alt_proteins_total = colSums(cts_all[gsn_a_ids, , drop = FALSE])
)
cts_class_all <- rbind(gsn_non_gsn, gsn_class_mat)
gene_class_all <- c(gene_non_gsn, rep("GSN", 3))
feat_class_all <- rownames(cts_class_all)

counts_df_c <- data.frame(gene_id = gene_class_all, feature_id = feat_class_all, cts_class_all, check.names = FALSE, stringsAsFactors = FALSE)
d_dm_c <- dmDSdata(counts = counts_df_c, samples = samples_df)
# Same group-blind filter (min_feature_prop = 0.01 here only affects ultra-rare isoforms; we keep exact 0.05 standard
# so alt_proteins (~0.8%) is transparently filtered if <5% and cGSN_731aa_total + pGSN_782aa_NM000177 remain,
# matching the exact same predeclared genome-wide threshold!)
d_filt_c <- dmFilter(
  d_dm_c,
  min_samps_feature_expr = 3, min_feature_expr = 10,
  min_samps_feature_prop = 3, min_feature_prop = 0.05,
  min_samps_gene_expr = 6, min_gene_expr = 10
)
filt_tab_c <- DRIMSeq::counts(d_filt_c)
tx_per_gene_c <- table(filt_tab_c$gene_id)
multi_genes_c <- names(tx_per_gene_c[tx_per_gene_c >= 2])
filt_tab_c <- filt_tab_c[filt_tab_c$gene_id %in% multi_genes_c, ]
cts_p1b <- as.matrix(filt_tab_c[, meta$sample_alias, drop = FALSE])
rownames(cts_p1b) <- filt_tab_c$feature_id
cat("GSN functional classes passing identical group-blind filter (min_prop=0.05):\n")
print(filt_tab_c[filt_tab_c$gene_id == "GSN", c("gene_id", "feature_id")])

p1b <- run_dtu_suite(cts_p1b, filt_tab_c$gene_id, filt_tab_c$feature_id, meta, "RefSeq_hg19_GSN_protein_class", run_dexseq = TRUE)
write.csv(p1b$satuRn[p1b$satuRn$gene_id == "GSN", ], "dtu_report/GSN_refseq_proteinClass_DTU_satuRn.csv", row.names = FALSE)
write.csv(p1b$edgeR_exon[p1b$edgeR_exon$gene_id == "GSN", ], "dtu_report/GSN_refseq_proteinClass_DTU_edgeR.csv", row.names = FALSE)
write.csv(p1b$DEXSeq[p1b$DEXSeq$gene_id == "GSN", ], "dtu_report/GSN_refseq_proteinClass_DTU_DEXSeq.csv", row.names = FALSE)

# Pillar 1C: Exact Paired 50-Bootstrap Within-Library Allocation Propagation for GSN Isoform Balance
cat("\n=== [5/6] Exact Paired 50-Bootstrap Allocation Propagation for GSN Isoform Balance ===\n")
tx_boot <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = FALSE)
# Read effective lengths from tx_boot$length to compute exact bootstrap TPM per replicate b=1..50
boot_ratio_rows <- list()
boot_mat_c_over_p_tpm <- matrix(NA_real_, nrow = 6, ncol = 50, dimnames = list(meta$sample_alias, paste0("b", 1:50)))
boot_mat_c_share_tpm <- matrix(NA_real_, nrow = 6, ncol = 50, dimnames = list(meta$sample_alias, paste0("b", 1:50)))
boot_mat_nm_over_p_tpm <- matrix(NA_real_, nrow = 6, ncol = 50, dimnames = list(meta$sample_alias, paste0("b", 1:50)))
boot_mat_c_over_p_cnt <- matrix(NA_real_, nrow = 6, ncol = 50, dimnames = list(meta$sample_alias, paste0("b", 1:50)))
boot_mat_c_share_cnt <- matrix(NA_real_, nrow = 6, ncol = 50, dimnames = list(meta$sample_alias, paste0("b", 1:50)))

all_gsn_ids <- gsn_inv$RefSeq_accession_version
nm198252_id <- "NM_198252.3"
nm000177_id <- "NM_000177.5"

for (s in meta$sample_alias) {
  bs <- tx_boot$infReps[[s]]
  stopifnot(!is.null(bs), ncol(bs) == 50)
  if (is.null(rownames(bs))) rownames(bs) <- rownames(tx_boot$counts)
  eff_len <- tx_boot$length[rownames(bs), s]
  # Convert each bootstrap replicate counts -> exact TPM (rpk / sum(rpk) * 1e6)
  rpk_bs <- bs / pmax(eff_len, 1e-6)
  tpm_bs <- sweep(rpk_bs, 2, colSums(rpk_bs), "/") * 1e6

  c_cnt_b <- colSums(bs[gsn_c_ids, , drop = FALSE])
  p_cnt_b <- bs[nm000177_id, ]
  nm_cnt_b <- bs[nm198252_id, ]
  tot_cnt_b <- colSums(bs[all_gsn_ids, , drop = FALSE])

  c_tpm_b <- colSums(tpm_bs[gsn_c_ids, , drop = FALSE])
  p_tpm_b <- tpm_bs[nm000177_id, ]
  nm_tpm_b <- tpm_bs[nm198252_id, ]
  tot_tpm_b <- colSums(tpm_bs[all_gsn_ids, , drop = FALSE])

  # Point estimates
  c_cnt_pt <- sum(tx_boot$counts[gsn_c_ids, s])
  p_cnt_pt <- tx_boot$counts[nm000177_id, s]
  nm_cnt_pt <- tx_boot$counts[nm198252_id, s]
  tot_cnt_pt <- sum(tx_boot$counts[all_gsn_ids, s])

  c_tpm_pt <- sum(tx_boot$abundance[gsn_c_ids, s])
  p_tpm_pt <- tx_boot$abundance[nm000177_id, s]
  nm_tpm_pt <- tx_boot$abundance[nm198252_id, s]
  tot_tpm_pt <- sum(tx_boot$abundance[all_gsn_ids, s])

  boot_mat_c_over_p_tpm[s, ] <- c_tpm_b / p_tpm_b
  boot_mat_c_share_tpm[s, ] <- c_tpm_b / (c_tpm_b + p_tpm_b)
  boot_mat_nm_over_p_tpm[s, ] <- nm_tpm_b / p_tpm_b
  boot_mat_c_over_p_cnt[s, ] <- c_cnt_b / p_cnt_b
  boot_mat_c_share_cnt[s, ] <- c_cnt_b / (c_cnt_b + p_cnt_b)

  cond <- as.character(meta$condition[match(s, meta$sample_alias)])
  metrics <- list(
    cGSN_over_pGSN_TPM = list(pt = c_tpm_pt / p_tpm_pt, vec = c_tpm_b / p_tpm_b),
    cGSN_share_of_cp_TPM = list(pt = c_tpm_pt / (c_tpm_pt + p_tpm_pt), vec = c_tpm_b / (c_tpm_b + p_tpm_b)),
    NM198252_over_NM000177_TPM = list(pt = nm_tpm_pt / p_tpm_pt, vec = nm_tpm_b / p_tpm_b),
    cGSN_over_total36_TPM = list(pt = c_tpm_pt / tot_tpm_pt, vec = c_tpm_b / tot_tpm_b),
    pGSN_over_total36_TPM = list(pt = p_tpm_pt / tot_tpm_pt, vec = p_tpm_b / tot_tpm_b),
    cGSN_over_pGSN_estCounts = list(pt = c_cnt_pt / p_cnt_pt, vec = c_cnt_b / p_cnt_b),
    cGSN_share_of_cp_estCounts = list(pt = c_cnt_pt / (c_cnt_pt + p_cnt_pt), vec = c_cnt_b / (c_cnt_b + p_cnt_b)),
    NM198252_over_NM000177_estCounts = list(pt = nm_cnt_pt / p_cnt_pt, vec = nm_cnt_b / p_cnt_b)
  )
  for (mname in names(metrics)) {
    v <- metrics[[mname]]$vec
    q <- quantile(v, c(0.025, 0.975))
    boot_ratio_rows[[length(boot_ratio_rows) + 1]] <- data.frame(
      sample = s, condition = cond, metric = mname,
      point_estimate = metrics[[mname]]$pt,
      boot_mean = mean(v), boot_sd = sd(v), boot_cv = sd(v) / mean(v),
      paired_alloc_CI95_low = q[[1]], paired_alloc_CI95_high = q[[2]],
      paired_alloc_min = min(v), paired_alloc_max = max(v),
      bootstrap_replicates = 50,
      scope = "Exact paired within-library 50-bootstrap allocation propagation (captures negative EM covariance between cGSN and pGSN; not biological CI)",
      stringsAsFactors = FALSE
    )
  }
}
boot_ratio_df <- do.call(rbind, boot_ratio_rows)
write.csv(boot_ratio_df, "dtu_report/GSN_paired_50bootstrap_isoform_balance.csv", row.names = FALSE)

# Propagate within-library bootstrap draws across 1000 independent replicate draws (1 bootstrap index per library)
# to quantify sensitivity of the between-group delta_log2(cGSN/pGSN) and delta_share to EM allocation noise.
set.seed(20261211)
n_draws <- 1000
ctrl_s <- meta$sample_alias[meta$condition == "control"]
kd_s <- meta$sample_alias[meta$condition == "ZNF750_KD"]

prop_stats <- function(mat_r, mat_s, label_name) {
  d_log2 <- numeric(n_draws)
  d_share <- numeric(n_draws)
  p_t <- numeric(n_draws)
  sep_ok <- logical(n_draws)
  for (i in seq_len(n_draws)) {
    idx <- sample.int(50, 6, replace = TRUE)
    rv <- vapply(1:6, function(k) mat_r[k, idx[k]], numeric(1))
    sv <- vapply(1:6, function(k) mat_s[k, idx[k]], numeric(1))
    names(rv) <- rownames(mat_r)
    names(sv) <- rownames(mat_s)
    c_r <- log2(rv[ctrl_s]); k_r <- log2(rv[kd_s])
    d_log2[i] <- mean(k_r) - mean(c_r)
    d_share[i] <- mean(sv[kd_s]) - mean(sv[ctrl_s])
    p_t[i] <- t.test(k_r, c_r, var.equal = TRUE)$p.value
    sep_ok[i] <- min(rv[kd_s]) > max(rv[ctrl_s])
  }
  data.frame(
    metric = label_name,
    n_bootstrap_propagation_draws = n_draws,
    delta_log2_ratio_median = median(d_log2),
    delta_log2_ratio_q025 = quantile(d_log2, 0.025),
    delta_log2_ratio_q975 = quantile(d_log2, 0.975),
    FC_ratio_median = 2^median(d_log2),
    FC_ratio_q025 = 2^quantile(d_log2, 0.025),
    FC_ratio_q975 = 2^quantile(d_log2, 0.975),
    delta_share_median = median(d_share),
    delta_share_q025 = quantile(d_share, 0.025),
    delta_share_q975 = quantile(d_share, 0.975),
    frac_draws_non_overlapping_3v3 = mean(sep_ok),
    t_test_p_median = median(p_t),
    t_test_p_q95 = quantile(p_t, 0.95),
    t_test_p_max = max(p_t),
    scope = "Within-library EM allocation sensitivity across 1,000 paired bootstrap draws (does NOT increase biological n=3/group)",
    stringsAsFactors = FALSE
  )
}
prop_summary <- rbind(
  prop_stats(boot_mat_c_over_p_tpm, boot_mat_c_share_tpm, "cGSN_731aa_total_vs_pGSN_NM000177_TPM"),
  prop_stats(boot_mat_c_over_p_cnt, boot_mat_c_share_cnt, "cGSN_731aa_total_vs_pGSN_NM000177_estCounts"),
  prop_stats(boot_mat_nm_over_p_tpm, boot_mat_nm_over_p_tpm / (1 + boot_mat_nm_over_p_tpm), "NM198252_vs_NM000177_TPM")
)
write.csv(prop_summary, "dtu_report/GSN_bootstrap_allocation_sensitivity_summary.csv", row.names = FALSE)

cat("=== [6/6] Writing RefSeq DTU run status & R sessionInfo ===\n")
status <- list(
  reference = "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19)",
  source_quant_run_id = 48714545243,
  source_ref_run_id = 48713478577,
  design = "~ condition (ZNF750_KD minus control); n=3/group; donor pairing not assumed",
  count_representation = "tximport(..., txOut=TRUE, countsFromAbundance='dtuScaledTPM')",
  group_blind_filter = "DRIMSeq::dmFilter(min_samps_feature_expr=3, min_feature_expr=10, min_samps_feature_prop=3, min_feature_prop=0.05, min_samps_gene_expr=6, min_gene_expr=10) + multi-isoform genes >=2 surviving features",
  transcript_level_universe = list(
    n_transcripts_tested = p1$n_features,
    n_genes_tested = p1$n_genes,
    satuRn_sig_tx_regular_FDR05 = sum(!is.na(p1$satuRn$regular_FDR) & p1$satuRn$regular_FDR < 0.05),
    satuRn_sig_genes_Simes_FDR05 = sum(!is.na(p1$satuRn_gene_q) & p1$satuRn_gene_q < 0.05),
    DEXSeq_sig_tx_padj05 = sum(!is.na(p1$DEXSeq$padj) & p1$DEXSeq$padj < 0.05),
    DEXSeq_sig_genes_perGeneQ05 = sum(!is.na(p1$DEXSeq_gene_q) & p1$DEXSeq_gene_q < 0.05),
    edgeR_sig_tx_FDR05 = sum(!is.na(p1$edgeR_exon$FDR) & p1$edgeR_exon$FDR < 0.05),
    edgeR_sig_genes_Simes_FDR05 = sum(!is.na(p1$edgeR_simes$FDR) & p1$edgeR_simes$FDR < 0.05),
    edgeR_sig_genes_F_FDR05 = sum(!is.na(p1$edgeR_gene$FDR) & p1$edgeR_gene$FDR < 0.05)
  ),
  protein_class_universe = list(
    n_features_tested = p1b$n_features,
    n_genes_tested = p1b$n_genes,
    satuRn_sig_genes_Simes_FDR05 = sum(!is.na(p1b$satuRn_gene_q) & p1b$satuRn_gene_q < 0.05),
    DEXSeq_sig_genes_perGeneQ05 = sum(!is.na(p1b$DEXSeq_gene_q) & p1b$DEXSeq_gene_q < 0.05),
    edgeR_sig_genes_Simes_FDR05 = sum(!is.na(p1b$edgeR_simes$FDR) & p1b$edgeR_simes$FDR < 0.05)
  )
)
write_json(status, "dtu_report/refseq_dtu_status.json", auto_unbox = TRUE, pretty = TRUE)
writeLines(capture.output(sessionInfo()), "dtu_report/R_sessionInfo.txt")
cat("PRIMARY REFSEQ HG19 GENOME-WIDE DTU COMPLETE.\n")
