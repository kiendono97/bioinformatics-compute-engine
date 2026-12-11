# Supplemental Genome-Wide DTU Cross-Check on Codex GRCh38 / GENCODE v47 (Run 48628926285)
# Explicitly labeled SUPPLEMENTAL_GRCh38_GENCODEv47; never relabeled as RefSeq hg19.
# Engines: satuRn + edgeR::diffSpliceDGE + paired 50-bootstrap GSN cGSN/pGSN propagation.

suppressPackageStartupMessages({
  library(tximport)
  library(DRIMSeq)
  library(satuRn)
  library(edgeR)
  library(SummarizedExperiment)
  library(jsonlite)
})

dir.create("dtu_report", showWarnings = FALSE, recursive = TRUE)

cat("=== [Supplemental GENCODE v47] Loading metadata & Codex 48628926285 quantifications ===\n")
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))

files <- setNames(file.path("supp_samples", meta$sample_alias, "quant", "quant.sf"), meta$sample_alias)
stopifnot(all(file.exists(files)))

gmap <- read.delim("supp_reference/tx2gene.tsv", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(gmap$transcript))
gsn_id <- unique(gmap$gene[gmap$symbol == "GSN"])
stopifnot(length(gsn_id) == 1)

tx2g <- gmap[, c("transcript", "gene")]
colnames(tx2g) <- c("TXNAME", "GENEID")

txi <- tximport(files, type = "salmon", txOut = TRUE, tx2gene = tx2g,
                countsFromAbundance = "dtuScaledTPM", dropInfReps = TRUE)
cts <- txi$counts
gene_vec <- gmap$gene[match(rownames(cts), gmap$transcript)]
keep_mapped <- !is.na(gene_vec)
cts <- cts[keep_mapped, , drop = FALSE]
gene_vec <- gene_vec[keep_mapped]

# Identical group-blind DRIMSeq::dmFilter as RefSeq hg19
counts_df <- data.frame(gene_id = gene_vec, feature_id = rownames(cts), cts, check.names = FALSE, stringsAsFactors = FALSE)
samples_df <- data.frame(sample_id = meta$sample_alias, condition = meta$condition, stringsAsFactors = FALSE)
d <- dmDSdata(counts = counts_df, samples = samples_df)
d <- dmFilter(
  d,
  min_samps_feature_expr = 3, min_feature_expr = 10,
  min_samps_feature_prop = 3, min_feature_prop = 0.05,
  min_samps_gene_expr = 6, min_gene_expr = 10
)
ft <- DRIMSeq::counts(d)
tpg <- table(ft$gene_id)
ft <- ft[ft$gene_id %in% names(tpg[tpg >= 2]), ]
mat <- as.matrix(ft[, meta$sample_alias, drop = FALSE])
rownames(mat) <- ft$feature_id
cat(sprintf("Supplemental GENCODE v47 DTU universe: %d transcripts across %d multi-isoform genes.\n",
            nrow(mat), length(unique(ft$gene_id))))

# Usage proportions
gsums <- rowsum(mat, group = ft$gene_id, reorder = FALSE)
props <- mat / pmax(gsums[ft$gene_id, , drop = FALSE], 1e-12)
ctrl_idx <- meta$condition == "control"
kd_idx <- meta$condition == "ZNF750_KD"
usage <- data.frame(
  gene_id = ft$gene_id,
  feature_id = ft$feature_id,
  symbol = gmap$symbol[match(ft$gene_id, gmap$gene)],
  ctrl_mean_prop = rowMeans(props[, ctrl_idx, drop = FALSE]),
  kd_mean_prop = rowMeans(props[, kd_idx, drop = FALSE]),
  delta_prop_KD_minus_Ctrl = rowMeans(props[, kd_idx, drop = FALSE]) - rowMeans(props[, ctrl_idx, drop = FALSE]),
  stringsAsFactors = FALSE
)

calc_simes_by_gene <- function(pvals, genes) {
  sp <- split(pvals, genes)
  vapply(sp, function(pv) {
    pv <- pv[!is.na(pv)]
    k <- length(pv)
    if (k == 0) return(NA_real_)
    pv <- sort(pv)
    min(1, min(pv * k / seq_len(k)))
  }, numeric(1))
}

# Engine 1: satuRn
txInfo <- DataFrame(isoform_id = ft$feature_id, gene_id = ft$gene_id)
rownames(txInfo) <- ft$feature_id
se <- SummarizedExperiment(assays = list(counts = mat),
                           colData = DataFrame(condition = meta$condition, row.names = meta$sample_alias),
                           rowData = txInfo)
se <- fitDTU(object = se, formula = ~ 0 + condition, parallel = FALSE, verbose = FALSE)
des_s <- model.matrix(~ 0 + condition, data = as.data.frame(colData(se)))
L <- matrix(0, nrow = ncol(des_s), ncol = 1, dimnames = list(colnames(des_s), "ZNF750_KD_vs_control"))
L["conditionZNF750_KD", 1] <- 1
L["conditioncontrol", 1] <- -1
se <- testDTU(object = se, contrasts = L, diagplot1 = FALSE, diagplot2 = FALSE)
sat_key <- grep("^fitDTUResult_", colnames(rowData(se)), value = TRUE)[1]
sat <- as.data.frame(rowData(se)[[sat_key]])
sat$feature_id <- rownames(sat)
sat$gene_id <- ft$gene_id[match(sat$feature_id, ft$feature_id)]
if (!"regular_FDR" %in% colnames(sat)) sat$regular_FDR <- p.adjust(sat$pval, method = "BH")
simes_p <- calc_simes_by_gene(sat$pval, sat$gene_id)
simes_q <- p.adjust(simes_p, method = "BH")
sat$gene_Simes_pval <- simes_p[sat$gene_id]
sat$gene_Simes_FDR <- simes_q[sat$gene_id]
sat$odds_ratio <- exp(sat$estimates)
sat <- merge(usage, sat, by = c("gene_id", "feature_id"), sort = FALSE)
sat$reference_scope <- "SUPPLEMENTAL_GRCh38_GENCODEv47_Codex_run_48628926285"

# Engine 2: edgeR::diffSpliceDGE
y <- DGEList(counts = mat, genes = data.frame(gene_id = ft$gene_id, feature_id = ft$feature_id, stringsAsFactors = FALSE))
y <- calcNormFactors(y)
des_e <- model.matrix(~ condition, data = meta)
y <- estimateDisp(y, des_e, robust = TRUE)
fit_e <- glmQLFit(y, des_e, robust = TRUE)
sp <- diffSpliceDGE(fit_e, coef = 2, geneid = "gene_id", exonid = "feature_id", verbose = FALSE)
ed_ex <- topSpliceDGE(sp, test = "exon", n = Inf)
ed_si <- topSpliceDGE(sp, test = "Simes", n = Inf)
ed_gn <- topSpliceDGE(sp, test = "gene", n = Inf)
ed_ex <- merge(usage, ed_ex, by = c("gene_id", "feature_id"), sort = FALSE)
ed_ex$gene_Simes_pval <- ed_si$P.Value[match(ed_ex$gene_id, ed_si$gene_id)]
ed_ex$gene_Simes_FDR <- ed_si$FDR[match(ed_ex$gene_id, ed_si$gene_id)]
ed_ex$gene_F_pval <- ed_gn$P.Value[match(ed_ex$gene_id, ed_gn$gene_id)]
ed_ex$gene_F_FDR <- ed_gn$FDR[match(ed_ex$gene_id, ed_gn$gene_id)]
ed_ex$reference_scope <- "SUPPLEMENTAL_GRCh38_GENCODEv47_Codex_run_48628926285"

write.csv(sat[sat$gene_id == gsn_id, ], "dtu_report/SUPP_GENCODE47_GSN_DTU_satuRn.csv", row.names = FALSE)
write.csv(ed_ex[ed_ex$gene_id == gsn_id, ], "dtu_report/SUPP_GENCODE47_GSN_DTU_edgeR.csv", row.names = FALSE)

# Exact paired 50-bootstrap cGSN/pGSN propagation on GENCODE v47
txb <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = FALSE)
c_ids <- c("ENST00000373823.7", "ENST00000432226.7")
p_id <- "ENST00000373818.8"
b_rows <- list()
for (s in meta$sample_alias) {
  bs <- txb$infReps[[s]]
  if (is.null(rownames(bs))) rownames(bs) <- rownames(txb$counts)
  rpk <- bs / pmax(txb$length[rownames(bs), s], 1e-6)
  tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
  cb <- colSums(tpm[c_ids, , drop = FALSE]); pb <- tpm[p_id, ]
  rb <- cb / pb; sb <- cb / (cb + pb)
  c_pt <- sum(txb$abundance[c_ids, s]); p_pt <- txb$abundance[p_id, s]
  q_r <- quantile(rb, c(0.025, 0.975)); q_s <- quantile(sb, c(0.025, 0.975))
  b_rows[[length(b_rows) + 1]] <- data.frame(
    sample = s, condition = as.character(meta$condition[match(s, meta$sample_alias)]),
    cGSN_over_pGSN_TPM_pt = c_pt / p_pt,
    cGSN_over_pGSN_boot_CI95_lo = q_r[[1]], cGSN_over_pGSN_boot_CI95_hi = q_r[[2]],
    cGSN_share_cp_pt = c_pt / (c_pt + p_pt),
    cGSN_share_cp_boot_CI95_lo = q_s[[1]], cGSN_share_cp_boot_CI95_hi = q_s[[2]],
    reference_scope = "SUPPLEMENTAL_GRCh38_GENCODEv47_Codex_run_48628926285",
    stringsAsFactors = FALSE
  )
}
write.csv(do.call(rbind, b_rows), "dtu_report/SUPP_GENCODE47_GSN_paired_50bootstrap.csv", row.names = FALSE)

supp_status <- list(
  reference_scope = "SUPPLEMENTAL_GRCh38_GENCODEv47_Codex_run_48628926285",
  n_transcripts_tested = nrow(mat),
  n_genes_tested = length(unique(ft$gene_id)),
  satuRn_sig_tx_regular_FDR05 = sum(!is.na(sat$regular_FDR) & sat$regular_FDR < 0.05),
  satuRn_sig_genes_Simes_FDR05 = sum(!is.na(simes_q) & simes_q < 0.05),
  edgeR_sig_tx_FDR05 = sum(!is.na(ed_ex$FDR) & ed_ex$FDR < 0.05),
  edgeR_sig_genes_Simes_FDR05 = sum(!is.na(ed_si$FDR) & ed_si$FDR < 0.05),
  edgeR_sig_genes_F_FDR05 = sum(!is.na(ed_gn$FDR) & ed_gn$FDR < 0.05)
)
write_json(supp_status, "dtu_report/supp_gencode47_dtu_status.json", auto_unbox = TRUE, pretty = TRUE)
cat("SUPPLEMENTAL GENCODE47 GENOME-WIDE DTU COMPLETE.\n")
