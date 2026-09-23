# =============================================================================
# 03_deg_visualization.R
#
# Phase 4-5: volcano plot, MA plot, DEG heatmap, and the top-10 DEG figure.
# Direction convention throughout: positive log2FC = higher in tumour.
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

# project folder = the parent of this scripts/ folder (Rscript), or the
# working directory when the file is sourced interactively from 01_RNAseq/
PROJ <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
FIG  <- file.path(PROJ, "figures")
PROC <- file.path(PROJ, "data_processed")
DEG  <- file.path(PROJ, "results/DEG")

dds        <- readRDS(file.path(PROC, "dds_fitted.rds"))
vsd        <- readRDS(file.path(PROC, "vsd.rds"))
res_df     <- readRDS(file.path(PROC, "res_annotated.rds"))
res_shrunk <- readRDS(file.path(PROC, "res_shrunk.rds"))

PADJ_CUT <- 0.05
LFC_CUT  <- 1

# Fall back to the Entrez ID when a gene has no symbol, so labels are never blank
res_df$label <- ifelse(is.na(res_df$symbol), res_df$entrez, res_df$symbol)

# -----------------------------------------------------------------------------
# Figure 4 - Volcano plot
# x = effect size (log2 fold change), y = statistical evidence (-log10 padj).
# Genes far right/left AND high up are both large and reliable.
# -----------------------------------------------------------------------------
v <- res_df[!is.na(res_df$padj), ]
v$direction <- "Not significant"
v$direction[v$padj < PADJ_CUT & v$log2FoldChange >=  LFC_CUT] <- "Up in tumour"
v$direction[v$padj < PADJ_CUT & v$log2FoldChange <= -LFC_CUT] <- "Down in tumour"
v$direction <- factor(v$direction,
                      levels = c("Down in tumour", "Not significant", "Up in tumour"))

# The smallest non-zero padj sets the top of the axis; genes at padj == 0 are
# capped there so they remain visible rather than being dropped by log10(0) = Inf
min_nonzero <- min(v$padj[v$padj > 0], na.rm = TRUE)
v$negLog10 <- -log10(pmax(v$padj, min_nonzero))
n_capped <- sum(v$padj == 0, na.rm = TRUE)
cat("Genes with padj rounded to 0, capped at y =", round(-log10(min_nonzero), 1),
    ":", n_capped, "\n")

# Label the strongest genes in EACH direction. Ranking the two arms separately
# matters here: the down-regulated arm is both larger and more significant, so a
# single combined ranking would fill the plot with down-regulated labels only.
label_top <- function(d, n = 9) {
  d <- d[order(-d$negLog10 * abs(d$log2FoldChange)), ]
  head(d, n)
}
lab_set <- rbind(label_top(v[v$direction == "Up in tumour", ]),
                 label_top(v[v$direction == "Down in tumour", ]))

p4 <- ggplot(v, aes(log2FoldChange, negLog10, colour = direction)) +
  geom_point(alpha = 0.55, size = 1.3) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  geom_hline(yintercept = -log10(PADJ_CUT), linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  geom_label_repel(data = lab_set, aes(label = label), size = 3.1,
                   box.padding = 0.4, max.overlaps = 30,
                   show.legend = FALSE, label.size = 0.15,
                   segment.colour = "grey40", min.segment.length = 0) +
  scale_colour_manual(values = c("Down in tumour"  = "#2C7FB8",
                                 "Not significant" = "grey75",
                                 "Up in tumour"    = "#D7301F")) +
  labs(title = "Figure 4. Volcano plot: colorectal tumour vs matched normal colon",
       subtitle = bquote("Dashed lines: FDR = 0.05 and |log"[2]*"FC| = 1  |  paired design ~ patient + condition"),
       x = expression(log[2]~"fold change (tumour / normal)"),
       y = expression(-log[10]~"(adjusted "*italic(p)*"-value)"),
       colour = NULL) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "top")

ggsave(file.path(FIG, "Figure_04_volcano.png"), p4, width = 9.5, height = 7.5, dpi = 300)

# -----------------------------------------------------------------------------
# Figure 5 - MA plot
# x = mean normalised expression, y = log2 fold change. Shows whether the
# detected changes depend on how highly expressed a gene is. Uses apeglm-shrunken
# fold changes, so low-count genes no longer produce a spray of extreme values.
# -----------------------------------------------------------------------------
png(file.path(FIG, "Figure_05_MA_plot.png"), width = 9, height = 6, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 4, 1.5))
plotMA(readRDS(file.path(PROC, "res_raw.rds")), ylim = c(-11, 11), alpha = PADJ_CUT,
       main = "A. Unshrunken log2 fold change",
       xlab = "Mean of normalised counts")
abline(h = c(-LFC_CUT, LFC_CUT), col = "grey40", lty = 2)
plotMA(res_shrunk, ylim = c(-11, 11), alpha = PADJ_CUT,
       main = "B. apeglm-shrunken log2 fold change",
       xlab = "Mean of normalised counts")
abline(h = c(-LFC_CUT, LFC_CUT), col = "grey40", lty = 2)
mtext("Figure 5. MA plots (blue = significant at FDR < 0.05)", outer = TRUE,
      line = -1.5, font = 2, cex = 1.1)
dev.off()

# -----------------------------------------------------------------------------
# Figure 6 - Heatmap of the top significant DEGs
# Uses VST values, row-scaled to z-scores so each gene's PATTERN across samples
# is visible rather than its absolute expression level.
# -----------------------------------------------------------------------------
sig <- res_df[!is.na(res_df$padj) &
              res_df$padj < PADJ_CUT &
              abs(res_df$log2FoldChange) >= LFC_CUT, ]
sig <- sig[order(sig$padj, -abs(sig$log2FoldChange)), ]

top_up   <- head(sig[sig$log2FoldChange > 0, ], 15)
top_down <- head(sig[sig$log2FoldChange < 0, ], 15)
hm_genes <- rbind(top_up, top_down)

mat <- assay(vsd)[hm_genes$entrez, ]
rownames(mat) <- hm_genes$label

ann_col <- data.frame(Condition = colData(vsd)$condition,
                      Patient   = colData(vsd)$patient,
                      row.names = colnames(vsd))
ann_row <- data.frame(Direction = ifelse(hm_genes$log2FoldChange > 0,
                                         "Up in tumour", "Down in tumour"),
                      row.names = rownames(mat))
ann_colours <- list(
  Condition = c(normal = "#2C7FB8", cancer = "#D7301F"),
  Direction = c("Up in tumour" = "#D7301F", "Down in tumour" = "#2C7FB8")
)

png(file.path(FIG, "Figure_06_DEG_heatmap.png"),
    width = 9, height = 9.5, units = "in", res = 300)
pheatmap(mat,
         scale = "row",
         annotation_col = ann_col,
         annotation_row = ann_row,
         annotation_colors = ann_colours,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(255),
         cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, fontsize_row = 9, fontsize_col = 9,
         border_color = NA,
         main = "Figure 6. Top 15 up- and top 15 down-regulated DEGs (VST, row z-score)")
dev.off()

# -----------------------------------------------------------------------------
# Figure 7 - Top 10 DEGs
#
# Ranking rule: among genes passing padj < 0.05 AND |log2FC| >= 1, take the 5
# most significant UP-regulated and the 5 most significant DOWN-regulated genes.
# Adjusted p-value is the primary criterion because it accounts for within-group
# variability; fold change alone would favour noisy low-count genes. Ranking the
# two directions separately keeps the list biologically informative: a single
# combined ranking returns 9 down-regulated genes and 1 up-regulated gene, which
# tells us little about what the tumour switches ON.
#
# Two gene classes are excluded BEFORE ranking, on gene-class grounds only:
#
#  (a) Immunoglobulin and T-cell receptor V/D/J segments. These are somatically
#      rearranged and hypermutated in lymphocytes, so their counts track the size
#      and clonal makeup of the immune infiltrate rather than regulated
#      expression in epithelial cells. The segments are also highly similar to
#      each other, making read assignment between them unreliable.
#  (b) Genes unlikely to yield a protein product, SCREENED by absence of a
#      UniProt cross-reference in org.Hs.eg.db.
#
#      IMPORTANT CAVEAT: a missing UniProt cross-reference is NOT evidence that
#      a gene is non-coding. It only means org.Hs.eg.db holds no UniProt mapping
#      for that Entrez ID, which can equally reflect an annotation-coverage gap.
#      This step is therefore a SCREEN, not a biotype call. The authoritative
#      gene biotype for every gene reaching the final top 10 was confirmed
#      separately against NCBI Gene and Ensembl (see 05_verify_top10_biotype.R).
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(AnnotationDbi); library(org.Hs.eg.db)
})

# Screen (not a biotype call - see caveat above): does org.Hs.eg.db hold a
# UniProt cross-reference for this Entrez ID?
uni <- suppressMessages(
  AnnotationDbi::mapIds(org.Hs.eg.db, keys = sig$entrez, column = "UNIPROT",
                        keytype = "ENTREZID", multiVals = "first"))
sig$has_uniprot_xref <- !is.na(uni)

# Immunoglobulin / TCR variable, diversity, joining and constant segments
IG_TCR <- "^(IG[HKL][VDJ]|IGH[GAMDE]|IGKC|IGLC|TR[ABGD][VDJC])"
sig$is_ig_tcr <- grepl(IG_TCR, sig$label)

cat("\n--- top-10 eligibility filter ---\n")
cat("Significant DEGs:                     ", nrow(sig), "\n")
cat("  excluded, Ig/TCR segment:           ", sum(sig$is_ig_tcr), "\n")
cat("  excluded, no UniProt cross-ref:     ", sum(!sig$has_uniprot_xref & !sig$is_ig_tcr), "\n")
eligible <- sig[sig$has_uniprot_xref & !sig$is_ig_tcr, ]
cat("  eligible for the top-10 list:       ", nrow(eligible), "\n")

top10 <- rbind(head(eligible[eligible$log2FoldChange > 0, ], 5),
               head(eligible[eligible$log2FoldChange < 0, ], 5))
top10$direction <- ifelse(top10$log2FoldChange > 0, "Up in tumour", "Down in tumour")
top10 <- top10[order(top10$log2FoldChange, decreasing = TRUE), ]

write.csv(top10, file.path(DEG, "top10_DEGs.csv"), row.names = FALSE)

# Also save the literal padj-ranked top 10 for transparency in the report
write.csv(head(sig, 10), file.path(DEG, "top10_DEGs_unfiltered_padj_rank.csv"),
          row.names = FALSE)

top10$label <- factor(top10$label, levels = rev(top10$label))

p7 <- ggplot(top10, aes(x = log2FoldChange, y = label, colour = direction)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, yend = label), linewidth = 1) +
  geom_point(size = 5) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_text(aes(label = sprintf("%.2f", log2FoldChange)),
            hjust = ifelse(top10$log2FoldChange > 0, -0.45, 1.45),
            size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = c("Up in tumour" = "#D7301F",
                                 "Down in tumour" = "#2C7FB8")) +
  expand_limits(x = c(min(top10$log2FoldChange) * 1.35,
                      max(top10$log2FoldChange) * 1.35)) +
  labs(title = "Figure 7. Top 10 differentially expressed genes",
       subtitle = paste("Top 5 up and top 5 down by adjusted p-value (FDR < 0.05, |log2FC| >= 1);",
                        "\nimmunoglobulin/TCR segments and genes without a protein product excluded"),
       x = expression(log[2]~"fold change (tumour / normal)"),
       y = NULL, colour = NULL) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

ggsave(file.path(FIG, "Figure_07_top10_DEGs.png"), p7, width = 9, height = 6, dpi = 300)

cat("\n--- TOP 10 DEGs ---\n")
print(top10[, c("entrez", "symbol", "baseMean", "log2FoldChange",
                "log2FC_shrunk", "padj", "direction")])

cat("\nScript 03 complete.\n")
