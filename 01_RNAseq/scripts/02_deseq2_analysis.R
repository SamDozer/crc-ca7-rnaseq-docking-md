# =============================================================================
# 02_deseq2_analysis.R
#
# Phase 3: differential expression between primary colorectal tumour and matched
# normal colon, using a paired design.
#
# Design:   ~ patient + condition
#           `patient` absorbs each donor's baseline expression; `condition` is
#           the effect we are testing.
# Contrast: cancer vs normal  (normal is the reference level)
#           positive log2FoldChange = higher in tumour
#           negative log2FoldChange = higher in normal colon
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# project folder = the parent of this scripts/ folder (Rscript), or the
# working directory when the file is sourced interactively from 01_RNAseq/
PROJ <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
PROC <- file.path(PROJ, "data_processed")
DEG  <- file.path(PROJ, "results/DEG")

dds <- readRDS(file.path(PROC, "dds_filtered.rds"))

# -----------------------------------------------------------------------------
# 1. Fit the model
# DESeq() performs three steps: median-of-ratios size-factor estimation
# (sequencing depth), per-gene dispersion estimation with shrinkage across
# genes, and a negative-binomial GLM fit with a Wald test per gene.
# -----------------------------------------------------------------------------
dds <- DESeq(dds)

cat("Design formula: "); print(design(dds))
cat("Size factors:\n"); print(round(sizeFactors(dds), 3))
cat("\nresultsNames:\n"); print(resultsNames(dds))

# -----------------------------------------------------------------------------
# 2. Extract the contrast, with Benjamini-Hochberg FDR control
# -----------------------------------------------------------------------------
res <- results(dds,
               contrast = c("condition", "cancer", "normal"),
               alpha    = 0.05,
               pAdjustMethod = "BH")

cat("\n--- results() metadata ---\n")
print(mcols(res)$description)
summary(res)

# Shrunken effect sizes. Genes with low counts or high dispersion get noisy
# log2FC estimates; apeglm pulls those toward zero without touching well-measured
# genes. Used for the MA plot and as a stability check when ranking by effect size.
coef_name <- grep("condition_cancer_vs_normal", resultsNames(dds), value = TRUE)
res_shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm")

# -----------------------------------------------------------------------------
# 3. Annotate Entrez IDs with gene symbols and names
# -----------------------------------------------------------------------------
res_df <- as.data.frame(res)
res_df$entrez <- rownames(res_df)
res_df$log2FC_shrunk <- res_shrunk[rownames(res_df), "log2FoldChange"]

res_df$symbol <- mapIds(org.Hs.eg.db, keys = res_df$entrez,
                        column = "SYMBOL", keytype = "ENTREZID",
                        multiVals = "first")
res_df$genename <- mapIds(org.Hs.eg.db, keys = res_df$entrez,
                          column = "GENENAME", keytype = "ENTREZID",
                          multiVals = "first")

n_mapped <- sum(!is.na(res_df$symbol))
cat("\n--- Entrez -> SYMBOL mapping ---\n")
cat("Tested genes:      ", nrow(res_df), "\n")
cat("Mapped to symbol:  ", n_mapped, sprintf("(%.1f%%)\n", 100 * n_mapped / nrow(res_df)))
cat("Unmapped:          ", nrow(res_df) - n_mapped, "\n")

res_df <- res_df[, c("entrez", "symbol", "genename", "baseMean",
                     "log2FoldChange", "log2FC_shrunk", "lfcSE",
                     "stat", "pvalue", "padj")]

# -----------------------------------------------------------------------------
# 4. Significance thresholds and DEG counts
#
# padj < 0.05 controls the false discovery rate at 5%.
# |log2FC| >= 1 (a two-fold change) additionally requires the difference to be
# large enough to be biologically meaningful, not merely statistically detectable.
# Tumour-vs-normal comparisons typically yield very many significant genes, so
# the fold-change filter is doing real work here rather than being decorative.
# -----------------------------------------------------------------------------
PADJ_CUT <- 0.05
LFC_CUT  <- 1

n_tested  <- nrow(res_df)
n_na_padj <- sum(is.na(res_df$padj))

res_ok <- res_df[!is.na(res_df$padj), ]
sig_padj_only <- res_ok[res_ok$padj < PADJ_CUT, ]
sig <- res_ok[res_ok$padj < PADJ_CUT & abs(res_ok$log2FoldChange) >= LFC_CUT, ]
up   <- sig[sig$log2FoldChange >=  LFC_CUT, ]
down <- sig[sig$log2FoldChange <= -LFC_CUT, ]

sig  <- sig[order(sig$padj, -abs(sig$log2FoldChange)), ]
up   <- up[order(up$padj, -abs(up$log2FoldChange)), ]
down <- down[order(down$padj, -abs(down$log2FoldChange)), ]

cat("\n===== DIFFERENTIAL EXPRESSION SUMMARY =====\n")
cat("Genes tested (after filtering):     ", n_tested, "\n")
cat("Genes with NA padj (indep. filter): ", n_na_padj, "\n")
cat("Significant at padj < 0.05 alone:   ", nrow(sig_padj_only), "\n")
cat("Significant at padj<0.05 & |LFC|>=1:", nrow(sig), "\n")
cat("  upregulated in tumour:            ", nrow(up), "\n")
cat("  downregulated in tumour:          ", nrow(down), "\n")

# -----------------------------------------------------------------------------
# 5. Save results
# -----------------------------------------------------------------------------
res_out <- res_df[order(res_df$padj), ]
write.csv(res_out, file.path(DEG, "DESeq2_all_results.csv"), row.names = FALSE)
write.csv(sig,     file.path(DEG, "DESeq2_significant_DEGs.csv"), row.names = FALSE)
write.csv(up,      file.path(DEG, "DESeq2_upregulated_DEGs.csv"), row.names = FALSE)
write.csv(down,    file.path(DEG, "DESeq2_downregulated_DEGs.csv"), row.names = FALSE)

saveRDS(dds,        file.path(PROC, "dds_fitted.rds"))
saveRDS(res,        file.path(PROC, "res_raw.rds"))
saveRDS(res_shrunk, file.path(PROC, "res_shrunk.rds"))
saveRDS(res_df,     file.path(PROC, "res_annotated.rds"))

writeLines(c(
  paste("design: ~ patient + condition"),
  paste("contrast: condition cancer vs normal (reference = normal)"),
  paste("padj_cutoff:", PADJ_CUT),
  paste("lfc_cutoff:", LFC_CUT),
  paste("genes_tested:", n_tested),
  paste("na_padj:", n_na_padj),
  paste("sig_padj_only:", nrow(sig_padj_only)),
  paste("sig_padj_and_lfc:", nrow(sig)),
  paste("upregulated:", nrow(up)),
  paste("downregulated:", nrow(down)),
  paste("entrez_mapped_to_symbol:", n_mapped, "of", n_tested)
), file.path(DEG, "02_deseq2_summary.txt"))

cat("\n--- top 15 by adjusted p-value ---\n")
print(head(res_out[, c("entrez","symbol","baseMean","log2FoldChange","padj")], 15))

cat("\nScript 02 complete.\n")
