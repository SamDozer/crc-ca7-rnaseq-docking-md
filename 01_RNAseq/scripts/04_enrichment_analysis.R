# =============================================================================
# 04_enrichment_analysis.R
#
# Phase 6: functional interpretation of the DEG list.
#   A. GO Biological Process over-representation, up and down separately
#   B. KEGG pathway over-representation, up and down separately
#   C. GSEA on the full ranked gene list (GO BP)
#
# Up and down are analysed separately because pooling opposite directions
# averages away the signal: a pathway that is switched on and a pathway that is
# switched off would land in the same list with no indication of which is which.
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(DOSE)
})

# project folder = the parent of this scripts/ folder (Rscript), or the
# working directory when the file is sourced interactively from 01_RNAseq/
PROJ <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
FIG  <- file.path(PROJ, "figures")
PROC <- file.path(PROJ, "data_processed")
ENR  <- file.path(PROJ, "results/enrichment")

res_df <- readRDS(file.path(PROC, "res_annotated.rds"))

PADJ_CUT <- 0.05
LFC_CUT  <- 1

# -----------------------------------------------------------------------------
# 1. Gene identifier handling
#
# The count matrix is already keyed by NCBI Entrez Gene ID, which is exactly the
# identifier clusterProfiler's GO and KEGG functions expect. No cross-database
# conversion is required, so no genes are lost to ID translation. What we do
# check is how many of our Entrez IDs are actually present in the annotation
# databases, since a gene with no GO or KEGG annotation cannot be enriched.
#
# The UNIVERSE is all 19,089 genes that survived filtering and were tested -
# not all genes in the genome. Using the tested set as the background is what
# makes an over-representation p-value meaningful: it asks whether a term is
# commoner among our DEGs than among the genes we could have detected at all.
# -----------------------------------------------------------------------------
universe_ids <- res_df$entrez

sig <- res_df[!is.na(res_df$padj) &
              res_df$padj < PADJ_CUT &
              abs(res_df$log2FoldChange) >= LFC_CUT, ]
up_ids   <- sig$entrez[sig$log2FoldChange > 0]
down_ids <- sig$entrez[sig$log2FoldChange < 0]

go_annotated <- keys(org.Hs.eg.db, keytype = "ENTREZID")
cat("===== IDENTIFIER MAPPING =====\n")
cat("Universe (tested genes):        ", length(universe_ids), "\n")
cat("  present in org.Hs.eg.db:      ", sum(universe_ids %in% go_annotated), "\n")
cat("Up-regulated DEGs:              ", length(up_ids), "\n")
cat("  present in org.Hs.eg.db:      ", sum(up_ids %in% go_annotated), "\n")
cat("Down-regulated DEGs:            ", length(down_ids), "\n")
cat("  present in org.Hs.eg.db:      ", sum(down_ids %in% go_annotated), "\n")
cat("Unmapped up:                    ", sum(!up_ids %in% go_annotated), "\n")
cat("Unmapped down:                  ", sum(!down_ids %in% go_annotated), "\n")

# -----------------------------------------------------------------------------
# 2A. GO Biological Process over-representation
# -----------------------------------------------------------------------------
run_go <- function(ids, label) {
  ego <- enrichGO(gene          = ids,
                  universe      = universe_ids,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = "ENTREZID",
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.05,
                  readable      = TRUE)
  n_raw <- if (is.null(ego)) 0 else nrow(as.data.frame(ego))
  cat("\nGO BP,", label, "- significant terms before simplify():", n_raw, "\n")
  if (n_raw > 0) {
    # GO is a hierarchy, so parent and child terms are reported together and
    # look like separate findings. simplify() collapses terms that are >70%
    # semantically similar, keeping the most significant representative.
    ego <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
    cat("GO BP,", label, "- after simplify():", nrow(as.data.frame(ego)), "\n")
  }
  ego
}

ego_up   <- run_go(up_ids,   "UP in tumour")
ego_down <- run_go(down_ids, "DOWN in tumour")

write.csv(as.data.frame(ego_up),   file.path(ENR, "GO_BP_upregulated.csv"),   row.names = FALSE)
write.csv(as.data.frame(ego_down), file.path(ENR, "GO_BP_downregulated.csv"), row.names = FALSE)

save_dot <- function(obj, file, title, n = 15) {
  df <- as.data.frame(obj)
  if (nrow(df) == 0) { cat("no terms to plot for", title, "\n"); return(invisible(NULL)) }
  p <- dotplot(obj, showCategory = min(n, nrow(df)), label_format = 45) +
    ggtitle(title) +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.text.y = element_text(size = 9, lineheight = 0.95))
  ggsave(file, p, width = 10, height = 8, dpi = 300)
}

save_dot(ego_up,   file.path(FIG, "Figure_08_GO_BP_upregulated.png"),
         "Figure 8. GO Biological Process - genes UP in tumour")
save_dot(ego_down, file.path(FIG, "Figure_09_GO_BP_downregulated.png"),
         "Figure 9. GO Biological Process - genes DOWN in tumour")

cat("\n--- GO BP top terms, UP ---\n")
print(head(as.data.frame(ego_up)[, c("Description", "GeneRatio", "p.adjust", "Count")], 12))
cat("\n--- GO BP top terms, DOWN ---\n")
print(head(as.data.frame(ego_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 12))

# -----------------------------------------------------------------------------
# 2B. KEGG pathway over-representation
# -----------------------------------------------------------------------------
# enrichKEGG downloads current pathway annotation from the KEGG REST API at run
# time, so it depends on a live connection. Transient SSL/network failures are
# common; retry a few times rather than silently reporting "no pathways".
run_kegg <- function(ids, label, tries = 4) {
  kk <- NULL
  for (i in seq_len(tries)) {
    kk <- tryCatch(
      enrichKEGG(gene = ids, universe = universe_ids, organism = "hsa",
                 keyType = "kegg", pAdjustMethod = "BH",
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05),
      error = function(e) {
        cat("KEGG attempt", i, "failed for", label, ":", conditionMessage(e), "\n")
        NULL
      })
    if (!is.null(kk)) break
    Sys.sleep(5)
  }
  if (is.null(kk)) cat("KEGG UNAVAILABLE for", label, "after", tries, "attempts\n")
  n <- if (is.null(kk)) 0 else nrow(as.data.frame(kk))
  cat("KEGG,", label, "- significant pathways:", n, "\n")
  if (!is.null(kk) && n > 0) kk <- setReadable(kk, org.Hs.eg.db, keyType = "ENTREZID")
  kk
}

cat("\n===== KEGG =====\n")
kk_up   <- run_kegg(up_ids,   "UP in tumour")
kk_down <- run_kegg(down_ids, "DOWN in tumour")

if (!is.null(kk_up))   write.csv(as.data.frame(kk_up),   file.path(ENR, "KEGG_upregulated.csv"),   row.names = FALSE)
if (!is.null(kk_down)) write.csv(as.data.frame(kk_down), file.path(ENR, "KEGG_downregulated.csv"), row.names = FALSE)

save_dot(kk_up,   file.path(FIG, "Figure_10_KEGG_upregulated.png"),
         "Figure 10. KEGG pathways - genes UP in tumour")
save_dot(kk_down, file.path(FIG, "Figure_11_KEGG_downregulated.png"),
         "Figure 11. KEGG pathways - genes DOWN in tumour")

if (!is.null(kk_up) && nrow(as.data.frame(kk_up)) > 0) {
  cat("\n--- KEGG, UP ---\n")
  print(head(as.data.frame(kk_up)[, c("Description", "GeneRatio", "p.adjust", "Count")], 12))
}
if (!is.null(kk_down) && nrow(as.data.frame(kk_down)) > 0) {
  cat("\n--- KEGG, DOWN ---\n")
  print(head(as.data.frame(kk_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 12))
}

# -----------------------------------------------------------------------------
# 2C. GSEA on the full ranked list
#
# ORA throws away everything below the significance cutoff. GSEA uses all 19,089
# genes ranked continuously, so it can detect a pathway whose members all shift
# modestly in the same direction without any single member being a top DEG.
#
# Ranking statistic: the DESeq2 Wald statistic (log2FC / its standard error).
# It is preferred over raw log2FC here because it already accounts for how
# precisely each gene was measured - a 5-fold change seen in a noisy low-count
# gene is ranked below a 2-fold change measured tightly. Ranking on log2FC alone
# would push poorly estimated genes to the extremes of the list.
# -----------------------------------------------------------------------------
rank_df <- res_df[!is.na(res_df$stat), ]
rank_df <- rank_df[!duplicated(rank_df$entrez), ]
gene_list <- rank_df$stat
names(gene_list) <- rank_df$entrez
gene_list <- sort(gene_list, decreasing = TRUE)

cat("\n===== GSEA =====\n")
cat("Genes in ranked list:", length(gene_list), "\n")
cat("Statistic range:", round(range(gene_list), 2), "\n")

set.seed(42)  # GSEA p-values come from a permutation test, so the seed is needed
gse <- gseGO(geneList     = gene_list,
             OrgDb        = org.Hs.eg.db,
             keyType      = "ENTREZID",
             ont          = "BP",
             minGSSize    = 15,
             maxGSSize    = 500,
             pvalueCutoff = 0.05,
             pAdjustMethod = "BH",
             eps          = 0,
             verbose      = FALSE)
gse <- setReadable(gse, org.Hs.eg.db, keyType = "ENTREZID")

gse_df <- as.data.frame(gse)
cat("Significant GO BP gene sets (padj < 0.05):", nrow(gse_df), "\n")
cat("  activated in tumour (NES > 0):", sum(gse_df$NES > 0), "\n")
cat("  suppressed in tumour (NES < 0):", sum(gse_df$NES < 0), "\n")

write.csv(gse_df, file.path(ENR, "GSEA_GO_BP.csv"), row.names = FALSE)

if (nrow(gse_df) > 0) {
  # Plot NES rather than adjusted p-value. The strongest sets all sit at the
  # permutation-test resolution floor (identical p.adjust), so a p-value colour
  # scale would be a single flat colour and convey nothing. NES also carries the
  # direction, which is the point of the figure.
  top_n <- 10
  gsea_plot_df <- rbind(head(gse_df[order(-gse_df$NES), ], top_n),
                        head(gse_df[order(gse_df$NES), ], top_n))
  gsea_plot_df$Direction <- ifelse(gsea_plot_df$NES > 0,
                                   "Activated in tumour", "Suppressed in tumour")
  gsea_plot_df$Description <- factor(gsea_plot_df$Description,
                                     levels = gsea_plot_df$Description[order(gsea_plot_df$NES)])

  p_gsea <- ggplot(gsea_plot_df, aes(x = NES, y = Description, fill = Direction)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, colour = "grey30") +
    scale_fill_manual(values = c("Activated in tumour"  = "#D7301F",
                                 "Suppressed in tumour" = "#2C7FB8")) +
    # wrap each label individually; strwrap() on a whole vector would flatten it
    scale_y_discrete(labels = function(x)
      vapply(x, function(s) paste(strwrap(s, width = 55), collapse = "\n"),
             character(1), USE.NAMES = FALSE)) +
    labs(title = "Figure 12. GSEA of GO Biological Process",
         subtitle = paste0("Top ", top_n, " activated and top ", top_n,
                           " suppressed sets by NES\nAll sets shown have FDR < 0.05"),
         x = "Normalised enrichment score (NES)", y = NULL, fill = NULL) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.y = element_text(size = 9, lineheight = 0.95),
          legend.position = "top")

  ggsave(file.path(FIG, "Figure_12_GSEA_NES.png"), p_gsea,
         width = 11, height = 8.5, dpi = 300)

  # Enrichment curves for the single most activated and most suppressed set
  ord_up   <- which.max(gse_df$NES)
  ord_down <- which.min(gse_df$NES)
  png(file.path(FIG, "Figure_13_GSEA_curves.png"),
      width = 11, height = 5.5, units = "in", res = 300)
  print(gseaplot2(gse, geneSetID = c(ord_up, ord_down),
                  title = "Figure 13. GSEA enrichment curves: most activated and most suppressed set",
                  pvalue_table = FALSE))
  dev.off()

  cat("\n--- GSEA: top 10 ACTIVATED in tumour (highest NES) ---\n")
  print(head(gse_df[order(-gse_df$NES), c("Description", "NES", "p.adjust", "setSize")], 10))
  cat("\n--- GSEA: top 10 SUPPRESSED in tumour (lowest NES) ---\n")
  print(head(gse_df[order(gse_df$NES), c("Description", "NES", "p.adjust", "setSize")], 10))
}

writeLines(c(
  paste("universe_size:", length(universe_ids)),
  paste("up_genes:", length(up_ids)),
  paste("down_genes:", length(down_ids)),
  paste("GO_BP_up_terms:", nrow(as.data.frame(ego_up))),
  paste("GO_BP_down_terms:", nrow(as.data.frame(ego_down))),
  paste("KEGG_up_pathways:", if (is.null(kk_up)) 0 else nrow(as.data.frame(kk_up))),
  paste("KEGG_down_pathways:", if (is.null(kk_down)) 0 else nrow(as.data.frame(kk_down))),
  paste("GSEA_significant_sets:", nrow(gse_df)),
  paste("GSEA_ranking_statistic: DESeq2 Wald stat"),
  paste("GSEA_seed: 42")
), file.path(ENR, "04_enrichment_summary.txt"))

saveRDS(list(ego_up = ego_up, ego_down = ego_down,
             kk_up = kk_up, kk_down = kk_down, gse = gse),
        file.path(PROC, "enrichment_objects.rds"))

cat("\nScript 04 complete.\n")
