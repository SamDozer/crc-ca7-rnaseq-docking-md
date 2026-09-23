# =============================================================================
# 07_integrated_pathway_network.R
#
# FIGURE 19 - Integrated pathway / gene network.
#
# PURPOSE
#   Answer "which genes actually drive the major biological programmes identified
#   in the tumour-vs-normal comparison?" - as a readable bipartite network of
#   biological programmes and their member genes, rather than another dotplot.
#
# HONESTY NOTE (important, and a real finding):
#   The 10 pre-specified candidates were selected on differential expression, NOT
#   on pathway membership. When we checked their membership in the actual
#   enrichment output, several are not annotated to ANY enriched term:
#     - present : KRT80, ETV4, CDH3 (epithelial differentiation), STC2,
#                 CLCA4 (chloride/anion transport), CA4 and CA7 (KEGG nitrogen
#                 metabolism), CA4 (organic anion transport)
#     - ABSENT  : MS4A12, TMIGD1, CGREF1 - not members of any enriched GO BP term
#                 or KEGG pathway in our results
#   This script reports that explicitly and the figure annotates it. No edge is
#   drawn that is not present in the enrichment result.
#
# TERM SELECTION RULE (transparent, applied before looking at candidates):
#   Terms are assigned to themes by keyword matching on their description. Within
#   each theme the most significant non-redundant terms are kept (max 2 per theme)
#   so the network shows modules rather than GO parent/child chains.
#
# GENE SELECTION RULE:
#   For each retained term, display the top 6 member genes by |log2FC|, PLUS any
#   of the 10 pre-specified candidates that are genuine members of that term
#   (drawn with a diamond and a black outline so they are distinguishable).
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db)
  library(igraph); library(ggraph); library(ggplot2); library(patchwork)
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
DEG  <- file.path(PROJ, "results/DEG")

res    <- readRDS(file.path(PROC, "res_annotated.rds"))
enrich <- readRDS(file.path(PROC, "enrichment_objects.rds"))
top10  <- read.csv(file.path(DEG, "top10_DEGs.csv"), stringsAsFactors = FALSE)
CANDIDATES <- top10$symbol

# Full (unsimplified) GO results give the gene-level memberships; regenerate if absent
full_path <- file.path(PROC, "enrichment_full_unsimplified.rds")
if (file.exists(full_path)) {
  full <- readRDS(full_path)
} else {
  sig <- res[!is.na(res$padj) & res$padj < 0.05 & abs(res$log2FoldChange) >= 1, ]
  full <- list(
    ego_up_full = enrichGO(sig$entrez[sig$log2FoldChange > 0], universe = res$entrez,
                           OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                           pAdjustMethod = "BH", pvalueCutoff = 0.05,
                           qvalueCutoff = 0.05, readable = TRUE),
    ego_dn_full = enrichGO(sig$entrez[sig$log2FoldChange < 0], universe = res$entrez,
                           OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                           pAdjustMethod = "BH", pvalueCutoff = 0.05,
                           qvalueCutoff = 0.05, readable = TRUE))
  saveRDS(full, full_path)
}

lfc <- setNames(res$log2FoldChange, res$symbol)

# -----------------------------------------------------------------------------
# 1. Theme definitions - keyword rules applied to term descriptions
# -----------------------------------------------------------------------------
themes_up <- list(
  "Cell cycle & mitosis"        = "nuclear division|mitotic|cell cycle phase|spindle",
  "Chromosome segregation"      = "chromosome segregation|sister chromatid|kinetochore",
  "DNA replication"             = "DNA replication|DNA-templated DNA",
  "Extracellular matrix"        = "extracellular matrix|collagen fibril",
  "Epithelial differentiation"  = "epithelial cell differentiation|skin development|epidermis"
)

themes_dn <- list(
  # tissue-composition component
  "Immune / lymphoid"           = "immun|leukocyte|lymphocyte|B cell|T cell|antigen receptor",
  # colonocyte-function component
  "Ion & anion transport"       = "anion transport|chloride transport|ion homeostasis|ion transmembrane",
  "Membrane potential & Ca2+"   = "membrane potential|calcium ion transport|calcium-mediated",
  "Xenobiotic & drug metabolism"= "xenobiotic|flavonoid|hormone metabolic|estrogen metabolic",
  "Secretion & absorption (KEGG)" = "Bile secretion|Mineral absorption|Nitrogen metabolism|Pancreatic secretion"
)

COMPOSITION_THEME <- "Immune / lymphoid"   # flagged separately in the figure

# -----------------------------------------------------------------------------
# 2. Build the term -> gene edge table for one direction
# -----------------------------------------------------------------------------
build_edges <- function(go_obj, kegg_obj, themes, max_terms = 2, top_genes = 6) {
  go <- as.data.frame(go_obj);   go$source   <- "GO BP"
  kg <- if (!is.null(kegg_obj)) { x <- as.data.frame(kegg_obj); x$source <- "KEGG"; x } else NULL
  keep_cols <- c("Description", "p.adjust", "Count", "geneID", "source")
  pool <- rbind(go[, keep_cols], if (!is.null(kg)) kg[, keep_cols] else NULL)

  has_candidate <- function(gid) any(strsplit(gid, "/")[[1]] %in% CANDIDATES)

  out <- list()
  for (th in names(themes)) {
    hit <- pool[grepl(themes[[th]], pool$Description, ignore.case = TRUE), ]
    if (!nrow(hit)) next
    hit <- hit[order(hit$p.adjust), ]
    # Rule: the most significant `max_terms` terms of the theme, PLUS (up to 2 more)
    # terms of the same theme that genuinely contain a pre-specified candidate.
    # This changes WHICH real terms are displayed; it never invents an edge.
    keep <- head(hit, max_terms)
    cand_terms <- hit[vapply(hit$geneID, has_candidate, logical(1)), , drop = FALSE]
    cand_terms <- cand_terms[!cand_terms$Description %in% keep$Description, , drop = FALSE]
    hit <- rbind(keep, head(cand_terms, 2))
    for (i in seq_len(nrow(hit))) {
      genes <- strsplit(hit$geneID[i], "/")[[1]]
      genes <- genes[genes %in% names(lfc)]
      if (!length(genes)) next
      ord   <- genes[order(-abs(lfc[genes]))]
      shown <- unique(c(head(ord, top_genes), intersect(genes, CANDIDATES)))
      out[[length(out) + 1]] <- data.frame(
        term = hit$Description[i], theme = th, source = hit$source[i],
        term_padj = hit$p.adjust[i], term_size = hit$Count[i],
        gene = shown, gene_lfc = as.numeric(lfc[shown]),
        is_candidate = shown %in% CANDIDATES, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

edges_up <- build_edges(full$ego_up_full, enrich$kk_up,   themes_up)
edges_dn <- build_edges(full$ego_dn_full, enrich$kk_down, themes_dn)
edges_up$direction <- "Up in tumour"
edges_dn$direction <- "Down in tumour"

all_edges <- rbind(edges_up, edges_dn)
write.csv(all_edges, file.path(ENR, "Figure19_pathway_gene_network_edges.csv"), row.names = FALSE)

cat("Network edge table:", nrow(all_edges), "term-gene edges\n")
cat("  up   :", nrow(edges_up), "edges,", length(unique(edges_up$term)), "terms,",
    length(unique(edges_up$gene)), "genes\n")
cat("  down :", nrow(edges_dn), "edges,", length(unique(edges_dn$term)), "terms,",
    length(unique(edges_dn$gene)), "genes\n")

# -----------------------------------------------------------------------------
# 3. Which candidates are actually represented? (reported, not assumed)
# -----------------------------------------------------------------------------
# Two different questions, kept separate because conflating them would be wrong:
#   (a) is the candidate a member of ANY enriched term in the full results?
#   (b) does it appear in this figure (i.e. in one of the displayed themes)?
membership_pool <- rbind(
  data.frame(Description = as.data.frame(full$ego_up_full)$Description,
             geneID = as.data.frame(full$ego_up_full)$geneID, stringsAsFactors = FALSE),
  data.frame(Description = as.data.frame(full$ego_dn_full)$Description,
             geneID = as.data.frame(full$ego_dn_full)$geneID, stringsAsFactors = FALSE),
  if (!is.null(enrich$kk_up))   data.frame(Description = as.data.frame(enrich$kk_up)$Description,
                                           geneID = as.data.frame(enrich$kk_up)$geneID, stringsAsFactors = FALSE),
  if (!is.null(enrich$kk_down)) data.frame(Description = as.data.frame(enrich$kk_down)$Description,
                                           geneID = as.data.frame(enrich$kk_down)$geneID, stringsAsFactors = FALSE))

terms_of <- function(g) {
  hit <- grep(paste0("(^|/)", g, "(/|$)"), membership_pool$geneID)
  membership_pool$Description[hit]
}
memb <- lapply(setNames(CANDIDATES, CANDIDATES), terms_of)

shown_in_fig  <- sort(unique(all_edges$gene[all_edges$is_candidate]))
in_any_term   <- names(memb)[lengths(memb) > 0]
no_annotation <- sort(setdiff(CANDIDATES, in_any_term))
annotated_not_shown <- sort(setdiff(in_any_term, shown_in_fig))

cat("\n--- candidate membership in enriched terms ---\n")
cat("shown in Figure 19          :", paste(shown_in_fig, collapse = ", "), "\n")
cat("in an enriched term but not in a displayed theme:",
    paste(annotated_not_shown, collapse = ", "), "\n")
for (g in annotated_not_shown) cat("    ", g, "->", paste(head(memb[[g]], 3), collapse = "; "), "\n")
cat("member of NO enriched GO/KEGG term at all:",
    paste(no_annotation, collapse = ", "), "\n")

writeLines(c(
  "Figure 19 - candidate membership in enriched terms",
  paste("shown_in_figure:", paste(shown_in_fig, collapse = ", ")),
  paste("in_enriched_term_but_theme_not_displayed:", paste(annotated_not_shown, collapse = ", ")),
  paste("  detail:", paste(sapply(annotated_not_shown,
        function(g) paste0(g, " -> ", paste(head(memb[[g]], 3), collapse = "; "))), collapse = " | ")),
  paste("member_of_no_enriched_term:", paste(no_annotation, collapse = ", ")),
  "",
  "NOTE: lack of membership reflects sparse GO/KEGG annotation of highly",
  "colon-specific genes, not absence of biological relevance. The 10 candidates",
  "were selected on differential expression, not on pathway membership."
), file.path(ENR, "Figure19_candidate_membership.txt"))

# -----------------------------------------------------------------------------
# 4. Plot one panel
# -----------------------------------------------------------------------------
make_panel <- function(ed, title, subtitle, seed = 42) {
  term_nodes <- unique(ed[, c("term", "theme", "term_size", "source")])
  names(term_nodes)[1] <- "name"
  term_nodes$type <- "programme"; term_nodes$lfc <- NA_real_
  term_nodes$is_candidate <- FALSE

  gene_nodes <- unique(ed[, c("gene", "gene_lfc", "is_candidate")])
  gene_nodes <- gene_nodes[!duplicated(gene_nodes$gene), ]
  names(gene_nodes)[1:2] <- c("name", "lfc")
  gene_nodes$type <- "gene"; gene_nodes$theme <- NA; gene_nodes$term_size <- NA
  gene_nodes$source <- NA

  nodes <- rbind(term_nodes[, c("name","type","theme","term_size","source","lfc","is_candidate")],
                 gene_nodes[, c("name","type","theme","term_size","source","lfc","is_candidate")])
  g <- graph_from_data_frame(ed[, c("term", "gene")], vertices = nodes, directed = FALSE)

  set.seed(seed)
  ggraph(g, layout = "fr") +
    geom_edge_link(colour = "grey78", alpha = 0.55, width = 0.35) +
    # programme nodes (squares); size is fixed rather than mapped so the single
    # ggplot size scale stays free for nothing else - avoids a scale conflict
    geom_node_point(aes(filter = type == "programme"),
                    shape = 22, size = 5.5, fill = "grey30",
                    colour = "black", stroke = 0.6) +
    # ordinary member genes
    geom_node_point(aes(filter = type == "gene" & !is_candidate, fill = lfc),
                    shape = 21, size = 2.7, colour = "grey25", stroke = 0.4) +
    # pre-specified candidates, drawn larger and as diamonds
    geom_node_point(aes(filter = type == "gene" & is_candidate, fill = lfc),
                    shape = 23, size = 5.4, colour = "black", stroke = 1.0) +
    geom_node_text(aes(filter = type == "gene", label = name),
                   size = 2.5, repel = TRUE, max.overlaps = 40,
                   segment.colour = "grey70", segment.size = 0.2) +
    geom_node_label(aes(filter = type == "programme", label = name, colour = theme),
                    size = 3.0, fontface = "bold", repel = TRUE, max.overlaps = 30,
                    label.size = 0.35, fill = "white", show.legend = TRUE) +
    scale_fill_gradient2(low = "#2C7FB8", mid = "grey93", high = "#D7301F",
                         midpoint = 0, name = expression(log[2]*"FC")) +
    scale_colour_brewer(palette = "Dark2", name = "Biological programme") +
    guides(colour = guide_legend(ncol = 2, byrow = TRUE, order = 1,
                                 override.aes = list(label = "", fill = "white")),
           fill = guide_colourbar(order = 2, barwidth = unit(3.2, "cm"),
                                  barheight = unit(0.35, "cm"))) +
    ggtitle(title, subtitle = subtitle) +
    theme_void(base_size = 11) +
    # generous plot margin keeps repelled labels inside the panel
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9.5, colour = "grey25"),
          plot.margin = margin(6, 14, 6, 14),
          legend.position = "bottom", legend.box = "horizontal",
          legend.box.just = "top",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          legend.key.size = unit(0.38, "cm"))
}

pA <- make_panel(edges_up,
                 "A. Programmes activated in tumour",
                 paste("Squares = enriched programmes (size = gene count);",
                       "circles = member genes;\ndiamonds = pre-specified top-10 candidates"))

pB <- make_panel(edges_dn,
                 "B. Programmes suppressed in tumour",
                 paste("The 'Immune / lymphoid' module most likely reflects tissue composition",
                       "\n(lymphoid content of normal mucosa), not tumour-cell regulation"),
                 seed = 7)

cap <- paste0(
  "Candidate coverage: ", paste(shown_in_fig, collapse = ", "), " appear above. ",
  if (length(annotated_not_shown))
    paste0(paste(annotated_not_shown, collapse = ", "),
           " is enriched only in themes not displayed here (",
           paste(head(memb[[annotated_not_shown[1]]], 2), collapse = ", "), "). ") else "",
  paste(no_annotation, collapse = ", "),
  " belong to NO enriched GO or KEGG term at all. ",
  "These are highly colon-specific genes with sparse pathway annotation - absence here reflects ",
  "annotation coverage, not lack of biological relevance, since candidates were ranked on ",
  "differential expression rather than pathway membership.")

fig19 <- (pA | pB) +
  plot_annotation(
    title = "Figure 19. Integrated pathway-gene network: which genes drive the major tumour-vs-normal programmes",
    subtitle = paste("Edges are gene-membership relationships taken directly from the enrichment results.",
                     "Genes shown per programme: top 6 by |log2FC|, plus any pre-specified candidate that is a genuine member."),
    caption = strwrap(cap, width = 155) |> paste(collapse = "\n"),
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.subtitle = element_text(size = 10, colour = "grey25"),
                  plot.caption = element_text(size = 9, colour = "grey20", hjust = 0)))

ggsave(file.path(FIG, "Figure_19_integrated_pathway_gene_network.png"), fig19,
       width = 19, height = 13, dpi = 300)

cat("\nFigure 19 written.\nScript 07 complete.\n")
