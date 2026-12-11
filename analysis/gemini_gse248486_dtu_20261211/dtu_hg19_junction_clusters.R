# Genome-Wide Native hg19 Splice-Junction Intron-Cluster DTU (ZERO Salmon EM Allocation Uncertainty!)
# Consumes verified report/genome_junction_count_matrix.csv.gz (618,529 HISAT2 hg19 RF splice junctions)
# from Run 48714545243.
# Builds two biologically exact mutually exclusive junction-cluster families across the entire hg19 genome:
#   1) 3'-splice-acceptor clusters (shared acceptor: end0 on '+' strand, start0 on '-' strand)
#      -> Directly tests chr9:124064240:+ where cGSN 731aa (124043840-124064240:+) competes with
#         pGSN 782aa (124062283-124064240:+) and alt_742aa (124062404-124064240:+)!
#   2) 5'-splice-donor clusters (shared donor: start0 on '+' strand, end0 on '-' strand)
#      -> Directly tests chr9:124030497:+ (NM_198252.3 exon 1 donor) and chr9:124062283:+ (pGSN exon 1 donor,
#         including annotated 124062283-124064240:+ vs unannotated 124062283-124064201:+!)
# Engines: satuRn (Quasi-Binomial EB DTU) + edgeR::diffSpliceDGE (QL F-test + Simes cluster BH-FDR).

suppressPackageStartupMessages({
  library(DRIMSeq)
  library(satuRn)
  library(edgeR)
  library(SummarizedExperiment)
  library(jsonlite)
})

dir.create("dtu_report", showWarnings = FALSE, recursive = TRUE)

cat("=== [1/4] Loading verified hg19 genome-wide splice-junction count matrix ===\n")
meta <- fromJSON("analysis/gemini_gse248486_refseq_hg19_20261211/samples.json")
meta <- meta[order(meta$sample_alias), ]
rownames(meta) <- meta$sample_alias
meta$condition <- factor(meta$condition, levels = c("control", "ZNF750_KD"))
stopifnot(nrow(meta) == 6, all(table(meta$condition) == 3))

jmat_df <- read.csv(gzfile("prior_final/report/genome_junction_count_matrix.csv.gz"),
                    row.names = 1, check.names = FALSE)
jmat <- as.matrix(jmat_df[, meta$sample_alias, drop = FALSE])
storage.mode(jmat) <- "numeric"
jids <- rownames(jmat)
cat(sprintf("Loaded %d native hg19 splice junctions across 6 libraries.\n", nrow(jmat)))

# Parse chrom:start0-end0:strand
m <- regexec("^([^:]+):([0-9]+)-([0-9]+):([+-])$", jids)
parts <- regmatches(jids, m)
valid <- lengths(parts) == 5
stopifnot(all(valid))
chrom <- vapply(parts, `[`, character(1), 2)
start0 <- as.integer(vapply(parts, `[`, character(1), 3))
end0 <- as.integer(vapply(parts, `[`, character(1), 4))
strand <- vapply(parts, `[`, character(1), 5)

# Biologically exact 3'-acceptor & 5'-donor coordinates
acceptor_pos <- ifelse(strand == "+", end0, start0)
donor_pos <- ifelse(strand == "+", start0, end0)
acceptor_cluster <- paste0(chrom, ":", acceptor_pos, ":", strand)
donor_cluster <- paste0(chrom, ":", donor_pos, ":", strand)

# Load RefSeq GSN 67-junction annotation for flagging GSN locus clusters
gsn_junc_anno <- read.csv("prior_final/report/GSN_junction_effects.csv", stringsAsFactors = FALSE)
gsn_jids <- gsn_junc_anno$junction_id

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
    ph <- rep(NA_real_, length(pv))
    ph[ok] <- p.adjust(pv[ok], method = "holm")
    res_holm[idx] <- pmin(1, ph * scale_fac)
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

run_cluster_dtu <- function(cluster_vec, family_name) {
  cat(sprintf("\n=== Running Genome-Wide Junction-Cluster DTU [%s] ===\n", family_name))
  # Fast pre-prune: keep only clusters with >= 2 raw junctions and total reads >= 20 in all 6 samples
  cl_tab <- table(cluster_vec)
  multi_raw <- names(cl_tab[cl_tab >= 2])
  keep_raw <- cluster_vec %in% multi_raw
  sub_mat <- jmat[keep_raw, , drop = FALSE]
  sub_cl <- cluster_vec[keep_raw]
  sub_id <- jids[keep_raw]

  # Group-blind filter: feature >= 5 in >= 3/6 samples, prop >= 0.02 in >= 3/6 samples, cluster >= 20 in all 6/6 samples
  cl_sums <- rowsum(sub_mat, group = sub_cl, reorder = FALSE)
  cl_ok <- rownames(cl_sums)[rowSums(cl_sums >= 20) == 6]
  keep1 <- sub_cl %in% cl_ok
  sub_mat <- sub_mat[keep1, , drop = FALSE]
  sub_cl <- sub_cl[keep1]
  sub_id <- sub_id[keep1]

  denom <- cl_sums[sub_cl, , drop = FALSE]
  props <- sub_mat / pmax(denom, 1e-12)
  keep2 <- (rowSums(sub_mat >= 5) >= 3) & (rowSums(props >= 0.02) >= 3)
  sub_mat <- sub_mat[keep2, , drop = FALSE]
  sub_cl <- sub_cl[keep2]
  sub_id <- sub_id[keep2]

  # Retain only clusters with >= 2 surviving junctions
  cl_tab2 <- table(sub_cl)
  multi_ok <- names(cl_tab2[cl_tab2 >= 2])
  keep3 <- sub_cl %in% multi_ok
  sub_mat <- sub_mat[keep3, , drop = FALSE]
  sub_cl <- sub_cl[keep3]
  sub_id <- sub_id[keep3]
  rownames(sub_mat) <- sub_id

  cat(sprintf("  [%s] Filtered genome-wide universe: %d junctions across %d multi-junction clusters.\n",
              family_name, nrow(sub_mat), length(unique(sub_cl))))

  # Recompute exact within-cluster proportions on surviving junctions
  cl_sums_f <- rowsum(sub_mat, group = sub_cl, reorder = FALSE)
  props_f <- sub_mat / pmax(cl_sums_f[sub_cl, , drop = FALSE], 1e-12)
  ctrl_idx <- meta$condition == "control"
  kd_idx <- meta$condition == "ZNF750_KD"
  usage_df <- data.frame(
    cluster_id = sub_cl,
    junction_id = sub_id,
    GSM7915839 = sub_mat[, "GSM7915839"],
    GSM7915840 = sub_mat[, "GSM7915840"],
    GSM7915841 = sub_mat[, "GSM7915841"],
    GSM7915842 = sub_mat[, "GSM7915842"],
    GSM7915843 = sub_mat[, "GSM7915843"],
    GSM7915844 = sub_mat[, "GSM7915844"],
    ctrl_mean_prop = rowMeans(props_f[, ctrl_idx, drop = FALSE]),
    kd_mean_prop = rowMeans(props_f[, kd_idx, drop = FALSE]),
    delta_prop_KD_minus_Ctrl = rowMeans(props_f[, kd_idx, drop = FALSE]) - rowMeans(props_f[, ctrl_idx, drop = FALSE]),
    stringsAsFactors = FALSE
  )

  # --- Engine 1: satuRn ---
  t0 <- proc.time()[[3]]
  txInfo <- DataFrame(isoform_id = sub_id, gene_id = sub_cl)
  rownames(txInfo) <- sub_id
  col_df <- DataFrame(condition = meta$condition, row.names = rownames(meta))
  se <- SummarizedExperiment(assays = list(counts = sub_mat), colData = col_df, rowData = txInfo)
  se <- fitDTU(object = se, formula = ~ 0 + condition, parallel = FALSE, verbose = FALSE)
  design_s <- model.matrix(~ 0 + condition, data = as.data.frame(colData(se)))
  L <- matrix(0, nrow = ncol(design_s), ncol = 1, dimnames = list(colnames(design_s), "ZNF750_KD_vs_control"))
  L["conditionZNF750_KD", 1] <- 1
  L["conditioncontrol", 1] <- -1
  se <- testDTU(object = se, contrasts = L, diagplot1 = FALSE, diagplot2 = FALSE)
  sat_key <- grep("^fitDTUResult_", colnames(rowData(se)), value = TRUE)[1]
  stopifnot(!is.na(sat_key))
  sat <- as.data.frame(rowData(se)[[sat_key]])
  sat$junction_id <- rownames(sat)
  sat$cluster_id <- sub_cl[match(sat$junction_id, sub_id)]
  if (!"regular_FDR" %in% colnames(sat)) sat$regular_FDR <- p.adjust(sat$pval, method = "BH")
  sat_simes <- calc_simes_by_gene(sat$pval, sat$cluster_id)
  sat_stage <- calc_two_stage_ofdr(sat_simes, sat$pval, sat$cluster_id, alpha = 0.05)
  sat$cluster_Simes_pval <- sat_simes[sat$cluster_id]
  sat$cluster_Simes_FDR <- sat_stage$gene_q[sat$cluster_id]
  sat$stageR_OFDR_holm <- sat_stage$padj_holm
  sat$stageR_OFDR_shaffer <- sat_stage$padj_shaffer
  sat$odds_ratio <- exp(sat$estimates)
  sat <- merge(usage_df, sat, by = c("cluster_id", "junction_id"), sort = FALSE)
  cat(sprintf("  [%s] satuRn done in %.1fs | sig junction regular_FDR<0.05: %d | cluster Simes FDR<0.05: %d\n",
              family_name, proc.time()[[3]] - t0,
              sum(!is.na(sat$regular_FDR) & sat$regular_FDR < 0.05),
              sum(!is.na(sat_stage$gene_q) & sat_stage$gene_q < 0.05)))

  # --- Engine 2: edgeR::diffSpliceDGE ---
  t0 <- proc.time()[[3]]
  y <- DGEList(counts = sub_mat, genes = data.frame(cluster_id = sub_cl, junction_id = sub_id, stringsAsFactors = FALSE))
  y <- calcNormFactors(y)
  design_e <- model.matrix(~ condition, data = meta)
  y <- estimateDisp(y, design_e, robust = TRUE)
  fit_e <- glmQLFit(y, design_e, robust = TRUE)
  sp <- diffSpliceDGE(fit_e, coef = 2, geneid = "cluster_id", exonid = "junction_id", verbose = FALSE)
  ed_ex <- topSpliceDGE(sp, test = "exon", n = Inf)
  ed_si <- topSpliceDGE(sp, test = "Simes", n = Inf)
  ed_gn <- topSpliceDGE(sp, test = "gene", n = Inf)
  ed_ex <- merge(usage_df, ed_ex, by = c("cluster_id", "junction_id"), sort = FALSE)
  ed_ex$cluster_Simes_pval <- ed_si$P.Value[match(ed_ex$cluster_id, ed_si$cluster_id)]
  ed_ex$cluster_Simes_FDR <- ed_si$FDR[match(ed_ex$cluster_id, ed_si$cluster_id)]
  ed_ex$cluster_F_pval <- ed_gn$P.Value[match(ed_ex$cluster_id, ed_gn$cluster_id)]
  ed_ex$cluster_F_FDR <- ed_gn$FDR[match(ed_ex$cluster_id, ed_gn$cluster_id)]
  cat(sprintf("  [%s] edgeR::diffSpliceDGE done in %.1fs | sig junction FDR<0.05: %d | Simes cluster FDR<0.05: %d | F cluster FDR<0.05: %d\n",
              family_name, proc.time()[[3]] - t0,
              sum(!is.na(ed_ex$FDR) & ed_ex$FDR < 0.05),
              sum(!is.na(ed_si$FDR) & ed_si$FDR < 0.05),
              sum(!is.na(ed_gn$FDR) & ed_gn$FDR < 0.05)))

  # Extract GSN locus region (chr9:123960000-124100000:+)
  m2 <- regexec("^([^:]+):([0-9]+)-([0-9]+):([+-])$", sat$junction_id)
  p2 <- regmatches(sat$junction_id, m2)
  c2 <- vapply(p2, `[`, character(1), 2)
  s2 <- as.integer(vapply(p2, `[`, character(1), 3))
  e2 <- as.integer(vapply(p2, `[`, character(1), 4))
  st2 <- vapply(p2, `[`, character(1), 5)
  is_gsn_loc <- (c2 == "chr9") & (st2 == "+") & (s2 >= 123960000) & (e2 <= 124100000)
  sat$in_RefSeq_67_GSN <- sat$junction_id %in% gsn_jids
  sat_gsn <- sat[is_gsn_loc, ]

  m3 <- regexec("^([^:]+):([0-9]+)-([0-9]+):([+-])$", ed_ex$junction_id)
  p3 <- regmatches(ed_ex$junction_id, m3)
  c3 <- vapply(p3, `[`, character(1), 2)
  s3 <- as.integer(vapply(p3, `[`, character(1), 3))
  e3 <- as.integer(vapply(p3, `[`, character(1), 4))
  st3 <- vapply(p3, `[`, character(1), 5)
  is_gsn_loc3 <- (c3 == "chr9") & (st3 == "+") & (s3 >= 123960000) & (e3 <= 124100000)
  ed_ex$in_RefSeq_67_GSN <- ed_ex$junction_id %in% gsn_jids
  ed_gsn <- ed_ex[is_gsn_loc3, ]

  write.csv(sat, gzfile(sprintf("dtu_report/hg19_%s_DTU_satuRn_genomewide.csv.gz", family_name)), row.names = FALSE)
  write.csv(ed_ex, gzfile(sprintf("dtu_report/hg19_%s_DTU_edgeR_genomewide.csv.gz", family_name)), row.names = FALSE)
  write.csv(sat_gsn, sprintf("dtu_report/GSN_hg19_%s_DTU_satuRn.csv", family_name), row.names = FALSE)
  write.csv(ed_gsn, sprintf("dtu_report/GSN_hg19_%s_DTU_edgeR.csv", family_name), row.names = FALSE)

  list(
    n_junctions_tested = nrow(sub_mat),
    n_clusters_tested = length(unique(sub_cl)),
    satuRn_sig_junctions_FDR05 = sum(!is.na(sat$regular_FDR) & sat$regular_FDR < 0.05),
    satuRn_sig_clusters_Simes_FDR05 = sum(!is.na(sat_stage$gene_q) & sat_stage$gene_q < 0.05),
    edgeR_sig_junctions_FDR05 = sum(!is.na(ed_ex$FDR) & ed_ex$FDR < 0.05),
    edgeR_sig_clusters_Simes_FDR05 = sum(!is.na(ed_si$FDR) & ed_si$FDR < 0.05),
    edgeR_sig_clusters_F_FDR05 = sum(!is.na(ed_gn$FDR) & ed_gn$FDR < 0.05),
    gsn_clusters_found = unique(sat_gsn$cluster_id)
  )
}

acc_summary <- run_cluster_dtu(acceptor_cluster, "acceptor_clusters")
don_summary <- run_cluster_dtu(donor_cluster, "donor_clusters")

junc_dtu_status <- list(
  source_matrix = "Run 48714545243 report/genome_junction_count_matrix.csv.gz (618,529 native hg19 HISAT2 RF junctions)",
  group_blind_filter = "cluster >= 20 reads in 6/6 libraries; junction >= 5 reads and within-cluster proportion >= 0.02 in >= 3/6 libraries; >= 2 surviving junctions per cluster",
  zero_salmon_em_uncertainty = TRUE,
  acceptor_clusters = acc_summary,
  donor_clusters = don_summary
)
write_json(junc_dtu_status, "dtu_report/hg19_junction_cluster_dtu_status.json", auto_unbox = TRUE, pretty = TRUE)
cat("HG19 GENOME-WIDE SPLICE-JUNCTION CLUSTER DTU COMPLETE.\n")
