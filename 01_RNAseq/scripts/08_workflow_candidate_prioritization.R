# =============================================================================
# 08_workflow_candidate_prioritization.R
#
# FIGURE 20 - Study workflow with the project's actual numbers, plus a
#             transparent categorical evidence matrix for the 10 candidates.
#
# DESIGN PRINCIPLE
#   No numerical "druggability score" is invented. Composite scores imply a
#   precision that this evidence does not support, and they hide the trade-offs
#   that matter. Every cell of the matrix is a CATEGORICAL evidence call
#   (Strong / Moderate / Weak / None) produced by an explicit, printed rule from
#   a value that exists in a project result file or a live database query.
#
#   Panel B therefore supports CANDIDATE PRIORITISATION - which gene is best
#   supported by the evidence we have - and NOT therapeutic target validation,
#   which would require functional and pharmacological work this project has not
#   done. The two are labelled separately in the figure.
#
# DATA SOURCES
#   discovery DE + consistency : results/DEG/, data_processed/
#   independent validation     : results/validation/candidate_validation_table.csv
#   pathway membership         : results/enrichment/Figure19_*
#   biotype                    : results/DEG/top10_biotype_verification.csv
#   structures / ligands       : UniProtKB + RCSB PDB Data API   (queried live)
#   literature                 : NCBI PubMed E-utilities          (queried live)
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(jsonlite); library(DESeq2)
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
VAL  <- file.path(PROJ, "results/validation")
ENR  <- file.path(PROJ, "results/enrichment")
TGT  <- file.path(PROJ, "results/target")
dir.create(TGT, recursive = TRUE, showWarnings = FALSE)

top10 <- read.csv(file.path(DEG, "top10_DEGs.csv"), stringsAsFactors = FALSE)
CAND  <- top10$symbol

options(timeout = 180)   # public APIs here are slow; the default 60 s times out

fetch_json <- function(url, tries = 6, pause = 5) {
  for (i in seq_len(tries)) {
    out <- tryCatch(suppressWarnings(fromJSON(url)), error = function(e) NULL)
    if (!is.null(out)) return(out)
    Sys.sleep(pause * i)
  }
  NULL
}

# -----------------------------------------------------------------------------
# 1. STRUCTURAL EVIDENCE - UniProt accession + PDB entries + bound ligands
# -----------------------------------------------------------------------------
# Ligands that are crystallisation additives, buffer components, ions or sugars
# rather than genuine drug-like binders. Counting these as "ligand-bound" would
# badly overstate the structural evidence, so they are excluded.
NON_DRUGLIKE <- c("GOL","EDO","SO4","PO4","CL","NA","CA","ZN","MG","K","MN","NI","CD",
                  "ACT","DMS","PEG","PG4","1PE","2PE","P6G","TRS","EPE","MES","IOD",
                  "NAG","BMA","MAN","GLC","FUC","BGC","NO3","AZI","FMT","CIT","TLA",
                  "IMD","BME","DTT","SCN","BR","F","CU","FE","HOH","UNX","ACY","MPD")

get_struct <- function(sym) {
  q <- URLencode(sprintf("gene_exact:%s AND organism_id:9606 AND reviewed:true", sym),
                 reserved = TRUE)
  u <- paste0("https://rest.uniprot.org/uniprotkb/search?query=", q,
              "&fields=accession,length,protein_name,xref_pdb&format=json&size=1")
  d <- fetch_json(u)
  if (is.null(d) || length(d$results) == 0)
    return(list(acc = NA, len = NA, pdb = character(0)))
  r <- d$results
  xr <- r$uniProtKBCrossReferences[[1]]
  pdb <- if (!is.null(xr)) unique(xr$id[xr$database == "PDB"]) else character(0)
  list(acc = r$primaryAccession[1], len = r$sequence$length[1], pdb = pdb)
}

# Query RCSB one entry at a time. Slower than a batched GraphQL call, but the
# per-entry JSON shape is stable, whereas the batched response silently changes
# structure when only one entry is returned.
get_ligands <- function(pdb_ids) {
  if (!length(pdb_ids))
    return(list(n_entry = 0, n_lig = 0, best_res = NA_real_, ligs = character(0)))
  ligs <- character(0); n_lig <- 0; resos <- numeric(0)
  for (id in pdb_ids) {
    d <- fetch_json(paste0("https://data.rcsb.org/rest/v1/core/entry/", id), tries = 4, pause = 3)
    if (is.null(d)) next
    r <- tryCatch(as.numeric(d$rcsb_entry_info$resolution_combined)[1],
                  error = function(e) NA_real_)
    if (!is.na(r)) resos <- c(resos, r)
    comp_ids <- tryCatch(unlist(d$rcsb_entry_container_identifiers$non_polymer_entity_ids),
                         error = function(e) NULL)
    if (is.null(comp_ids) || !length(comp_ids)) next
    hit <- FALSE
    for (ne in comp_ids) {
      nd <- fetch_json(sprintf("https://data.rcsb.org/rest/v1/core/nonpolymer_entity/%s/%s", id, ne),
                       tries = 3, pause = 2)
      if (is.null(nd)) next
      cid <- tryCatch(nd$pdbx_entity_nonpoly$comp_id[1], error = function(e) NA)
      mw  <- tryCatch(as.numeric(nd$rcsb_nonpolymer_entity$formula_weight)[1],
                      error = function(e) NA_real_)
      # formula_weight is reported in kDa for nonpolymer entities
      mw_da <- if (!is.na(mw)) mw * 1000 else NA_real_
      if (!is.na(cid) && !cid %in% NON_DRUGLIKE && !is.na(mw_da) && mw_da > 150) {
        hit <- TRUE; ligs <- c(ligs, cid)
      }
    }
    if (hit) n_lig <- n_lig + 1
    Sys.sleep(0.15)
  }
  list(n_entry = length(pdb_ids), n_lig = n_lig,
       best_res = if (length(resos)) min(resos, na.rm = TRUE) else NA_real_,
       ligs = unique(ligs))
}

STRUCT_FILE <- file.path(TGT, "structural_evidence.csv")
if (file.exists(STRUCT_FILE)) {
  struct <- read.csv(STRUCT_FILE, stringsAsFactors = FALSE)
  cat("Using cached structural evidence from", basename(STRUCT_FILE),
      "(delete it to re-query the databases)\n")
} else {
  cat("Querying UniProt and RCSB for the 10 candidates...\n")
  struct <- do.call(rbind, lapply(CAND, function(g) {
    s <- get_struct(g); Sys.sleep(0.4)
    l <- get_ligands(s$pdb)
    cat(sprintf("  %-8s %-8s PDB=%-3d ligand-bound=%-3d best=%s\n",
                g, ifelse(is.na(s$acc), "?", s$acc), length(s$pdb), l$n_lig,
                ifelse(is.na(l$best_res), "-", format(l$best_res))))
    data.frame(symbol = g, uniprot = s$acc, length_aa = s$len,
               n_pdb = length(s$pdb), n_pdb_ligand_bound = l$n_lig,
               best_resolution_A = l$best_res,
               example_ligands = paste(head(l$ligs, 6), collapse = ";"),
               stringsAsFactors = FALSE)
  }))
  struct$retrieved <- as.character(Sys.Date())
  # Fail loudly rather than silently scoring a gene as structure-free because a
  # network call timed out.
  if (any(is.na(struct$uniprot)))
    stop("UniProt lookup failed for: ",
         paste(struct$symbol[is.na(struct$uniprot)], collapse = ", "),
         " - re-run; do not proceed with missing structural evidence.")
  write.csv(struct, STRUCT_FILE, row.names = FALSE)
}

# -----------------------------------------------------------------------------
# 2. LITERATURE EVIDENCE - PubMed co-citation with colorectal cancer
#    A reproducible count, not a subjective judgement. Reported as what it is.
# -----------------------------------------------------------------------------
pubmed_n <- function(sym) {
  term <- URLencode(sprintf('("%s"[Title/Abstract]) AND (colorectal cancer[Title/Abstract])', sym),
                    reserved = TRUE)
  d <- fetch_json(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                         "?db=pubmed&retmode=json&retmax=0&term=", term))
  if (is.null(d)) return(NA_integer_)
  as.integer(d$esearchresult$count)
}
cat("\nQuerying PubMed co-citation counts...\n")
lit <- data.frame(symbol = CAND,
                  pubmed_crc_papers = vapply(CAND, function(g) { Sys.sleep(0.35); pubmed_n(g) }, integer(1)),
                  stringsAsFactors = FALSE)
print(lit, row.names = FALSE)
write.csv(lit, file.path(TGT, "literature_evidence.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. DISCOVERY CONSISTENCY (recomputed from the fitted object, not typed in)
# -----------------------------------------------------------------------------
dds     <- readRDS(file.path(PROC, "dds_fitted.rds"))
coldata <- as.data.frame(colData(dds))
nc      <- counts(dds, normalized = TRUE)
consist <- vapply(seq_len(nrow(top10)), function(i) {
  g <- as.character(top10$entrez[i]); expect_up <- top10$log2FoldChange[i] > 0
  d <- vapply(levels(coldata$patient), function(p) {
    tc <- nc[g, rownames(coldata)[coldata$patient == p & coldata$condition == "cancer"]]
    nn <- nc[g, rownames(coldata)[coldata$patient == p & coldata$condition == "normal"]]
    as.numeric(tc - nn)
  }, numeric(1))
  sum(if (expect_up) d > 0 else d < 0)
}, integer(1))
top10$patients_consistent <- consist

# -----------------------------------------------------------------------------
# 4. ASSEMBLE THE EVIDENCE MATRIX
# -----------------------------------------------------------------------------
valtab <- read.csv(file.path(VAL, "candidate_validation_table.csv"), stringsAsFactors = FALSE)
bio    <- read.csv(file.path(DEG, "top10_biotype_verification.csv"), stringsAsFactors = FALSE)
netedges <- read.csv(file.path(ENR, "Figure19_pathway_gene_network_edges.csv"), stringsAsFactors = FALSE)

m <- merge(top10[, c("symbol","log2FoldChange","padj","direction","patients_consistent")],
           valtab[, c("symbol","val_log2FC","val_wilcox_padj","val_n_consistent","direction_agrees")],
           by = "symbol")
m <- merge(m, struct, by = "symbol")
m <- merge(m, lit, by = "symbol")
m <- merge(m, bio[, c("symbol","protein_coding_confirmed")], by = "symbol")
m$in_network <- m$symbol %in% netedges$gene[netedges$is_candidate]

lev <- c("Strong", "Moderate", "Weak", "None")
band <- function(x, s, mo, w) factor(ifelse(x >= s, "Strong", ifelse(x >= mo, "Moderate",
                                     ifelse(x >= w, "Weak", "None"))), levels = lev)

ev <- data.frame(
  symbol = m$symbol,
  `DE significance`        = band(-log10(m$padj), 9, 7, 0),
  `DE effect size`         = band(abs(m$log2FoldChange), 4.5, 3, 0),
  `Patient consistency`    = band(m$patients_consistent, 6, 5, 4),
  `Independent validation` = factor(ifelse(m$direction_agrees & m$val_wilcox_padj < 0.05, "Strong",
                                    ifelse(m$direction_agrees, "Moderate", "None")), levels = lev),
  `Pathway programme link` = factor(ifelse(m$in_network, "Strong", "None"), levels = lev),
  `Protein-coding`         = factor(ifelse(m$protein_coding_confirmed, "Strong", "None"), levels = lev),
  `Experimental structure` = band(m$n_pdb, 8, 3, 1),
  `Ligand-bound structure` = band(m$n_pdb_ligand_bound, 5, 2, 1),
  `CRC literature`         = band(m$pubmed_crc_papers, 60, 20, 1),
  check.names = FALSE, stringsAsFactors = FALSE)

ord <- m$symbol[order(-m$log2FoldChange)]
ev  <- ev[match(ord, ev$symbol), ]
write.csv(cbind(ev, m[match(ord, m$symbol), setdiff(names(m), "symbol")]),
          file.path(TGT, "candidate_evidence_matrix.csv"), row.names = FALSE)

cat("\n================ EVIDENCE MATRIX ================\n")
print(ev, row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. FIGURE 20
# -----------------------------------------------------------------------------
# ---- Panel A: workflow, numbers pulled from the project's own result files ----
qc  <- readLines(file.path(PROC, "01_qc_summary.txt"))
ds  <- readLines(file.path(DEG, "02_deseq2_summary.txt"))
vs  <- readLines(file.path(VAL, "06_validation_summary.txt"))
gv  <- function(v, k) sub(paste0("^", k, ":?\\s*"), "", grep(paste0("^", k), v, value = TRUE)[1])

steps <- data.frame(
  y = 11:1,
  lab = c(
    "GSE50760 - colorectal cancer RNA-seq",
    sprintf("6 patients, matched tumour + normal (%s samples)", 12),
    sprintf("Raw counts: %s features", format(39376, big.mark = ",")),
    sprintf("QC + normalisation: RLE, PCA, dispersion\nFilter -> %s genes tested",
            format(as.numeric(gv(qc, "genes_retained")), big.mark = ",")),
    "Paired DESeq2   ~ patient + condition",
    sprintf("%s DEGs   (FDR < 0.05, |log2FC| >= 1)",
            format(as.numeric(gv(ds, "sig_padj_and_lfc")), big.mark = ",")),
    sprintf("%s up in tumour        %s down in tumour",
            format(as.numeric(gv(ds, "upregulated")), big.mark = ","),
            format(as.numeric(gv(ds, "downregulated")), big.mark = ",")),
    "Functional enrichment: GO, KEGG, GSEA",
    "Top 10 candidates (5 up + 5 down)\nIg/TCR and non-coding excluded",
    sprintf("Independent validation: GSE292858\n34 patients | %s of candidates reproduce | signature %s concordant",
            gv(vs, "candidates_direction_reproduced"), gv(vs, "signature_direction_agreement")),
    "Prioritised: CA7 (lead) | CDH3 (backup)"),
  fill = c("#E8EEF4","#E8EEF4","#E8EEF4","#DCE7F0","#CBDCEA","#F3DED9","#F3DED9",
           "#EFE4F0","#E4EFE6","#D8ECDC","#F6E7C6"),
  stringsAsFactors = FALSE)

pA <- ggplot(steps, aes(x = 1, y = y)) +
  geom_tile(aes(fill = I(fill)), width = 0.95, height = 0.74, colour = "grey35", linewidth = 0.4) +
  geom_text(aes(label = lab), size = 3.05, lineheight = 0.95) +
  geom_segment(data = steps[-nrow(steps), ],
               aes(x = 1, xend = 1, y = y - 0.38, yend = y - 0.62),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               colour = "grey35", linewidth = 0.45) +
  scale_y_continuous(expand = expansion(add = 0.5)) +
  scale_x_continuous(expand = expansion(add = 0.05)) +
  labs(title = "A. Study workflow with the project's actual numbers") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0),
        plot.margin = margin(6, 10, 6, 10))

# ---- Panel B: evidence matrix ----
long <- reshape(ev, direction = "long", varying = list(names(ev)[-1]),
                v.names = "level", timevar = "criterion", idvar = "symbol",
                times = names(ev)[-1])
long$symbol    <- factor(long$symbol, levels = rev(ord))
long$criterion <- factor(long$criterion, levels = names(ev)[-1])
long$level     <- factor(long$level, levels = lev)

evidence_cols <- c(Strong = "#1B7837", Moderate = "#A6D96A",
                   Weak = "#FDD9A0", None = "#E8E8E8")

pB <- ggplot(long, aes(criterion, symbol, fill = level)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = substr(as.character(level), 1, 1),
                colour = level == "Strong"), size = 3.1, fontface = "bold",
            show.legend = FALSE) +
  scale_fill_manual(values = evidence_cols, name = "Evidence", drop = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey25")) +
  annotate("segment", x = 0.5, xend = ncol(ev) - 0.5, y = 5.5, yend = 5.5,
           colour = "grey20", linewidth = 0.9, linetype = "dashed") +
  labs(title = "B. Candidate evidence matrix  (prioritisation, NOT therapeutic validation)",
       subtitle = paste("Each cell is a categorical call from an explicit rule applied to a value in a project result file",
                        "or a live UniProt / RCSB / PubMed query.\nNo composite numerical score is computed:",
                        "the evidence types are not commensurable and averaging them would hide the trade-offs."),
       x = NULL, y = NULL,
       caption = "Gene labels: red = up-regulated in tumour, blue = down-regulated. Dashed line separates the two directions.") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8.6, colour = "grey25"),
        plot.caption = element_text(size = 8.4, colour = "grey30", hjust = 0),
        axis.text.x = element_text(angle = 38, hjust = 1, size = 9),
        # y labels coloured by direction, in the same order as the factor levels
        # (rev(ord) = the 5 down-regulated genes first, then the 5 up-regulated)
        axis.text.y = element_text(face = "bold", size = 10,
                                   colour = c(rep("#1B4F72", 5), rep("#8B1A0E", 5))),
        panel.grid = element_blank(), legend.position = "right")

cap <- paste(
  "CA7 leads on transcriptional and structural evidence: strongest FDR in the top 10, 6/6 patient consistency,",
  "reproduced in an independent 34-patient cohort, and 11 experimental structures of which 10 carry drug-like inhibitors.",
  "\nHOWEVER CA7 is DOWN-regulated in tumour and is reported as tumour-suppressive in colorectal tissue, so it must NOT be framed as a",
  "conventional 'inhibit the overexpressed target' candidate; appropriate framings are structural characterisation of a validated",
  "\nbiomarker, or a CA isoform-selectivity study. CDH3 is UP-regulated and carries the conventional therapeutic framing, with real but",
  "shallower protein-protein-interface structural support. Docking evidence is a structural hypothesis, never evidence of drug efficacy.")

fig20 <- (pA | pB) + plot_layout(widths = c(1, 1.55)) +
  plot_annotation(
    title = "Figure 20. From dataset to prioritised candidate: study workflow and transparent evidence matrix",
    caption = cap,
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.caption = element_text(size = 8.8, colour = "grey15", hjust = 0)))

ggsave(file.path(FIG, "Figure_20_workflow_candidate_prioritization.png"), fig20,
       width = 17.5, height = 10.5, dpi = 300)

cat("\nFigure 20 written.\nScript 08 complete.\n")
