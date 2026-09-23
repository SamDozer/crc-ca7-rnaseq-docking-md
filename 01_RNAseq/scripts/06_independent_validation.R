# =============================================================================
# 06_independent_validation.R
#
# FIGURE 18 - Independent validation of the GSE50760 discovery findings in an
# unrelated colorectal cancer cohort.
#
# VALIDATION COHORT: GSE292858
#   Institution : National University of Singapore / National University Hospital
#   Platform    : Illumina HiSeq 4000 (GPL20301)
#   Samples     : 73 (39 tumour, 34 normal) from 34 patients, ALL matched pairs
#   Publication : Manoharan et al., Sci Rep 2026, doi:10.1038/s41598-026-43687-2
#   Data        : batch-corrected TPM matrix, 26,426 HGNC symbols
#
# INDEPENDENCE FROM DISCOVERY: different country (Singapore vs Korea), institution,
# submission year (2025 vs 2013), sequencing platform, patient identifiers and
# scientific question. No sample overlap is possible.
#
# DESIGN DIFFERENCE AND HOW IT IS HANDLED
#   The discovery cohort supplied RAW COUNTS, so DESeq2's negative-binomial model
#   was appropriate there. This cohort supplies only batch-corrected TPM, which is
#   continuous and already normalised, so DESeq2 must NOT be used. We instead use
#   the paired structure directly: for each patient we compute
#       delta = log2(TPM_tumour + 1) - log2(TPM_normal + 1)
#   and summarise those per-patient deltas. This is the same quantity the discovery
#   contrast estimates, obtained without assuming a count distribution.
#
# PRE-SPECIFICATION: the validation gene set is the EXISTING final 10 candidates,
# fixed before any validation data were examined. No gene was added or removed on
# the basis of how well it reproduced.
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

# project folder = the parent of this scripts/ folder (Rscript), or the
# working directory when the file is sourced interactively from 01_RNAseq/
PROJ <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
FIG  <- file.path(PROJ, "figures")
DEG  <- file.path(PROJ, "results/DEG")
VAL  <- file.path(PROJ, "results/validation")
RAWV <- file.path(PROJ, "data_raw/validation")
dir.create(VAL, recursive = TRUE, showWarnings = FALSE)

TPM_FILE <- file.path(RAWV, "GSE292858_CRC_batch1and2_bcorrected_TPM_count.txt.gz")
stopifnot(file.exists(TPM_FILE))

# -----------------------------------------------------------------------------
# 1. Load validation matrix and derive sample metadata from the column names
# -----------------------------------------------------------------------------
tpm <- read.delim(TPM_FILE, header = TRUE, row.names = 1, check.names = FALSE)
tpm <- as.matrix(tpm)
cat("Validation matrix:", nrow(tpm), "genes x", ncol(tpm), "samples\n")
cat("Column sums (TPM, first 3):", round(colSums(tpm)[1:3], 0), "\n")

# Sample naming is inconsistent across the two batches:
#   batch 1 (CV*)  : CV020_N / CV020_T, CV034N / CV034T, CV40_N / CV40_T
#   batch 2 (CRC*) : CRC2783_N, CRC2821_N_2 (normal); CRC2787_core_1,
#                    CRC2783_Inv_2 (tumour core / invasive front)
classify <- function(x) {
  batch <- ifelse(grepl("^CV", x), "batch1_CV", "batch2_CRC")
  tissue <- rep(NA_character_, length(x)); patient <- rep(NA_character_, length(x))
  is_tum_region <- grepl("(core|Inv)", x, ignore.case = TRUE)
  tissue[is_tum_region]  <- "tumour"
  patient[is_tum_region] <- sub("_(core|Inv).*$", "", x[is_tum_region], ignore.case = TRUE)
  is_norm <- is.na(tissue) & grepl("_?N(_[0-9]+)?$", x)
  tissue[is_norm]  <- "normal"
  patient[is_norm] <- sub("_?N(_[0-9]+)?$", "", x[is_norm])
  is_tum <- is.na(tissue) & grepl("_?T$", x)
  tissue[is_tum]  <- "tumour"
  patient[is_tum] <- sub("_?T$", "", x[is_tum])
  data.frame(sample = x, patient = patient, tissue = tissue, batch = batch,
             stringsAsFactors = FALSE)
}

meta <- classify(colnames(tpm))
stopifnot(!any(is.na(meta$tissue)))          # every column must be classifiable
write.csv(meta, file.path(VAL, "GSE292858_sample_metadata.csv"), row.names = FALSE)

cat("\n--- validation cohort design ---\n")
print(table(meta$batch, meta$tissue))
cat("Unique patients:", length(unique(meta$patient)), "\n")
tab <- table(meta$patient, meta$tissue)
paired_patients <- rownames(tab)[tab[, "tumour"] > 0 & tab[, "normal"] > 0]
cat("Patients with BOTH tumour and normal:", length(paired_patients), "\n")
cat("Patients with >1 tumour region (averaged):",
    sum(tab[paired_patients, "tumour"] > 1), "\n")

# -----------------------------------------------------------------------------
# 2. Collapse to one tumour and one normal value per patient, then compute
#    per-patient log2 fold changes.
#
#    Three patients contributed several tumour regions (core / invasive front).
#    Averaging them on the log scale keeps every patient contributing exactly one
#    paired observation, so no patient is over-weighted.
# -----------------------------------------------------------------------------
log_tpm <- log2(tpm + 1)

collapse <- function(tissue) {
  m <- sapply(paired_patients, function(p) {
    cols <- meta$sample[meta$patient == p & meta$tissue == tissue]
    rowMeans(log_tpm[, cols, drop = FALSE])
  })
  colnames(m) <- paired_patients
  m
}

tum_mat  <- collapse("tumour")
norm_mat <- collapse("normal")
delta    <- tum_mat - norm_mat                       # genes x patients

cat("\nPaired delta matrix:", nrow(delta), "genes x", ncol(delta), "patients\n")

# -----------------------------------------------------------------------------
# 3. Per-gene validation summary across all 26,426 genes
# -----------------------------------------------------------------------------
val_all <- data.frame(
  symbol            = rownames(delta),
  val_log2FC        = rowMeans(delta),
  val_median_log2FC = apply(delta, 1, median),
  val_n_consistent  = apply(delta, 1, function(d) max(sum(d > 0), sum(d < 0))),
  val_n_patients    = ncol(delta),
  val_mean_TPM_norm = rowMeans(2^norm_mat - 1),
  val_mean_TPM_tum  = rowMeans(2^tum_mat - 1),
  stringsAsFactors  = FALSE
)
write.csv(val_all, file.path(VAL, "GSE292858_validation_all_genes.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Discovery results, and the PRE-SPECIFIED 10-gene candidate set
# -----------------------------------------------------------------------------
disc_all <- read.csv(file.path(DEG, "DESeq2_all_results.csv"), stringsAsFactors = FALSE)
top10    <- read.csv(file.path(DEG, "top10_DEGs.csv"), stringsAsFactors = FALSE)
CANDIDATES <- top10$symbol
cat("\nPre-specified validation gene set (locked before validation):\n")
cat(" ", paste(CANDIDATES, collapse = ", "), "\n")

cand <- merge(
  top10[, c("symbol", "entrez", "baseMean", "log2FoldChange", "padj", "direction")],
  val_all, by = "symbol", all.x = TRUE)
names(cand)[names(cand) == "log2FoldChange"] <- "disc_log2FC"
names(cand)[names(cand) == "padj"]           <- "disc_padj"

# Paired Wilcoxon signed-rank test on the per-patient deltas, for the 10
# pre-specified genes only. One small, pre-planned test family; BH-corrected
# across the 10 genes. Effect-size concordance remains the primary evidence.
cand$val_wilcox_p <- sapply(cand$symbol, function(g) {
  if (!g %in% rownames(delta)) return(NA_real_)
  suppressWarnings(wilcox.test(delta[g, ], mu = 0, alternative = "two.sided")$p.value)
})
cand$val_wilcox_padj <- p.adjust(cand$val_wilcox_p, method = "BH")
cand$direction_agrees <- sign(cand$disc_log2FC) == sign(cand$val_log2FC)

cand <- cand[order(-cand$disc_log2FC), ]
write.csv(cand, file.path(VAL, "candidate_validation_table.csv"), row.names = FALSE)

cat("\n================ CANDIDATE VALIDATION ================\n")
print(cand[, c("symbol", "direction", "disc_log2FC", "val_log2FC",
               "val_n_consistent", "val_wilcox_padj", "direction_agrees")],
      row.names = FALSE, digits = 3)
cat("\nDirection reproduced:", sum(cand$direction_agrees), "of", nrow(cand), "genes\n")
cat("Significant in validation (BH < 0.05):",
    sum(cand$val_wilcox_padj < 0.05, na.rm = TRUE), "of", nrow(cand), "\n")

# -----------------------------------------------------------------------------
# 5. Broader signature concordance - does the whole DEG programme reproduce?
# -----------------------------------------------------------------------------
sig <- read.csv(file.path(DEG, "DESeq2_significant_DEGs.csv"), stringsAsFactors = FALSE)
sig <- sig[!is.na(sig$symbol), ]
sig_val <- merge(sig[, c("symbol", "log2FoldChange", "padj")], val_all, by = "symbol")
sig_val$agree <- sign(sig_val$log2FoldChange) == sign(sig_val$val_log2FC)

n_shared <- nrow(sig_val)
n_agree  <- sum(sig_val$agree)
up_agree <- sum(sig_val$agree[sig_val$log2FoldChange > 0])
n_up     <- sum(sig_val$log2FoldChange > 0)
dn_agree <- sum(sig_val$agree[sig_val$log2FoldChange < 0])
n_dn     <- sum(sig_val$log2FoldChange < 0)

# Binomial test against the 50% expected if the two cohorts were unrelated
bt <- binom.test(n_agree, n_shared, p = 0.5, alternative = "greater")
# p underflows to exactly 0 in double precision; report it as a bound, not as "0"
bt_p_str <- if (bt$p.value < .Machine$double.xmin) "< 2.2e-308 (underflow)" else
  format(bt$p.value, digits = 3)

cat("\n================ SIGNATURE CONCORDANCE ================\n")
cat("Discovery DEGs matched by symbol in validation:", n_shared, "of", nrow(sig), "\n")
cat(sprintf("Same direction overall : %d / %d (%.1f%%)\n", n_agree, n_shared, 100*n_agree/n_shared))
cat(sprintf("  up-regulated genes   : %d / %d (%.1f%%)\n", up_agree, n_up, 100*up_agree/n_up))
cat(sprintf("  down-regulated genes : %d / %d (%.1f%%)\n", dn_agree, n_dn, 100*dn_agree/n_dn))
cat("Binomial test vs 50% expectation: p =", bt_p_str, "\n")
sp <- cor(sig_val$log2FoldChange, sig_val$val_log2FC, method = "spearman")
cat(sprintf("Spearman rho across the %d shared DEGs: %.3f\n", n_shared, sp))

write.csv(sig_val, file.path(VAL, "discovery_DEG_validation_concordance.csv"), row.names = FALSE)

writeLines(c(
  "GSE292858 independent validation summary",
  paste("validation_cohort: GSE292858 (NUS/NUH Singapore, HiSeq 4000)"),
  paste("validation_patients_paired:", ncol(delta)),
  paste("validation_data_type: batch-corrected TPM (DESeq2 not applicable)"),
  paste("validation_statistic: per-patient log2(TPM+1) tumour - normal"),
  paste("candidates_direction_reproduced:", sum(cand$direction_agrees), "of", nrow(cand)),
  paste("candidates_significant_BH0.05:", sum(cand$val_wilcox_padj < 0.05, na.rm = TRUE)),
  paste("discovery_DEGs_matched:", n_shared),
  paste("signature_direction_agreement:", sprintf("%.1f%%", 100*n_agree/n_shared)),
  paste("signature_up_agreement:", sprintf("%.1f%%", 100*up_agree/n_up)),
  paste("signature_down_agreement:", sprintf("%.1f%%", 100*dn_agree/n_dn)),
  paste("signature_binomial_p:", bt_p_str),
  paste("signature_spearman_rho:", round(sp, 3))
), file.path(VAL, "06_validation_summary.txt"))

# -----------------------------------------------------------------------------
# 6. FIGURE 18
# -----------------------------------------------------------------------------
cand$symbol <- factor(cand$symbol, levels = rev(cand$symbol))
pal <- c("Up in tumour" = "#D7301F", "Down in tumour" = "#2C7FB8")

# Panels A and B share one symmetric x-range so bar lengths are directly comparable
bar_lim <- max(abs(c(cand$disc_log2FC, cand$val_log2FC))) * 1.08

pA <- ggplot(cand, aes(x = disc_log2FC, y = symbol, fill = direction)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = "grey30") +
  scale_fill_manual(values = pal) +
  coord_cartesian(xlim = c(-bar_lim, bar_lim)) +
  labs(title = "A. Discovery cohort (GSE50760)",
       subtitle = "6 matched patients | DESeq2, ~ patient + condition",
       x = expression(log[2]~"fold change (tumour / normal)"), y = NULL, fill = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

pB <- ggplot(cand, aes(x = val_log2FC, y = symbol, fill = direction)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = "grey30") +
  scale_fill_manual(values = pal) +
  coord_cartesian(xlim = c(-bar_lim, bar_lim)) +
  labs(title = "B. Independent validation (GSE292858)",
       subtitle = "34 matched patients | paired log2(TPM+1) difference",
       x = expression(log[2]~"fold change (tumour / normal)"), y = NULL, fill = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

# Panel C: candidates on top of the full shared DEG signature
cand_pts <- data.frame(symbol = as.character(cand$symbol),
                       disc = cand$disc_log2FC, val = cand$val_log2FC,
                       direction = cand$direction)
lim <- max(abs(c(sig_val$log2FoldChange, sig_val$val_log2FC)), na.rm = TRUE) * 1.02

pC <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(data = sig_val, aes(log2FoldChange, val_log2FC),
             colour = "grey72", size = 0.7, alpha = 0.45) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey25") +
  geom_point(data = cand_pts, aes(disc, val, fill = direction),
             shape = 21, size = 4, stroke = 0.8, colour = "black") +
  geom_text_repel(data = cand_pts, aes(disc, val, label = symbol),
                  size = 3.3, box.padding = 0.5, min.segment.length = 0,
                  segment.colour = "grey40", max.overlaps = 30) +
  scale_fill_manual(values = pal) +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(title = "C. Effect-size concordance, discovery vs validation",
       subtitle = sprintf(paste("Grey = all %s discovery DEGs matched in validation (%.1f%% same direction);",
                                "\ncoloured = the 10 pre-specified candidates. Dashed line is y = x."),
                          format(n_shared, big.mark = ","), 100*n_agree/n_shared),
       x = expression("Discovery "*log[2]*"FC (GSE50760)"),
       y = expression("Validation "*log[2]*"FC (GSE292858)"), fill = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

# Panel D: per-patient validation expression of the two lead candidates
lead <- c("CA7", "CDH3")
lead_df <- do.call(rbind, lapply(lead, function(g) {
  rbind(
    data.frame(gene = g, patient = colnames(norm_mat), tissue = "normal",
               logtpm = as.numeric(norm_mat[g, ])),
    data.frame(gene = g, patient = colnames(tum_mat),  tissue = "tumour",
               logtpm = as.numeric(tum_mat[g, ])))
}))
lead_df$tissue <- factor(lead_df$tissue, levels = c("normal", "tumour"))

pD <- ggplot(lead_df, aes(tissue, logtpm)) +
  geom_line(aes(group = patient), colour = "grey65", linewidth = 0.4, alpha = 0.8) +
  geom_point(aes(colour = tissue), size = 1.7, alpha = 0.9) +
  geom_boxplot(aes(fill = tissue), width = 0.42, alpha = 0.35,
               outlier.shape = NA, colour = "grey20") +
  facet_wrap(~ gene, scales = "free_y") +
  scale_colour_manual(values = c(normal = "#2C7FB8", tumour = "#D7301F")) +
  scale_fill_manual(values = c(normal = "#2C7FB8", tumour = "#D7301F")) +
  labs(title = "D. Lead candidates in the validation cohort",
       subtitle = "Each grey line is one of the 34 patients (tumour vs their own normal)",
       x = NULL, y = expression(log[2]*"(TPM + 1)")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        strip.text = element_text(face = "bold"))

fig18 <- (pA | pB) / (pC | pD) +
  plot_annotation(
    title = "Figure 18. Independent validation of the discovery findings in an unrelated colorectal cancer cohort",
    subtitle = "Discovery: GSE50760 (Korea, n = 6 pairs, raw counts, DESeq2)   |   Validation: GSE292858 (Singapore, n = 34 pairs, batch-corrected TPM)",
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.subtitle = element_text(size = 10.5, colour = "grey25")))

ggsave(file.path(FIG, "Figure_18_independent_validation.png"), fig18,
       width = 15, height = 12, dpi = 300)

cat("\nFigure 18 written.\nScript 06 complete.\n")
