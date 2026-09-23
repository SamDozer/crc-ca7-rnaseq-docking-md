# =============================================================================
# 05_verify_top10_biotype.R
#
# Independent verification that every gene in the locked top-10 list really is
# protein-coding, using authoritative gene-annotation sources.
#
# WHY THIS SCRIPT EXISTS
# ----------------------
# Script 03 screened candidate genes by asking whether org.Hs.eg.db holds a
# UniProt cross-reference for their Entrez ID. That is a convenient screen, but
# it is NOT a biotype call: a missing cross-reference can equally mean the
# annotation package simply lacks a mapping. Gene biotype must come from a
# source that actually curates it. This script queries NCBI Gene (via the NCBI
# Datasets API) and Ensembl (via the Ensembl REST API) and records both answers.
#
# This script is READ-ONLY with respect to the analysis: it does not modify the
# DEG results and does not change the locked top-10 list.
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(jsonlite))

# project folder = the parent of this scripts/ folder (Rscript), or the
# working directory when the file is sourced interactively from 01_RNAseq/
PROJ <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
DEG  <- file.path(PROJ, "results/DEG")

top10 <- read.csv(file.path(DEG, "top10_DEGs.csv"), stringsAsFactors = FALSE)

# Retry wrapper - both public APIs intermittently return 503 / time out
fetch_json <- function(url, tries = 5, pause = 5) {
  for (i in seq_len(tries)) {
    out <- tryCatch(fromJSON(url), error = function(e) NULL)
    if (!is.null(out)) return(out)
    Sys.sleep(pause)
  }
  NULL
}

ncbi_type <- function(entrez) {
  d <- fetch_json(paste0("https://api.ncbi.nlm.nih.gov/datasets/v2alpha/gene/id/", entrez))
  if (is.null(d) || is.null(d$reports)) return(NA_character_)
  d$reports$gene$type[1]
}

ensembl_biotype <- function(symbol) {
  d <- fetch_json(paste0("https://rest.ensembl.org/lookup/symbol/homo_sapiens/",
                         symbol, "?content-type=application/json"))
  if (is.null(d) || is.null(d$biotype)) return(NA_character_)
  d$biotype
}

res <- data.frame(symbol = top10$symbol, entrez = top10$entrez,
                  log2FoldChange = top10$log2FoldChange, padj = top10$padj,
                  ncbi_gene_type = NA_character_, ensembl_biotype = NA_character_,
                  stringsAsFactors = FALSE)

for (i in seq_len(nrow(res))) {
  res$ncbi_gene_type[i]  <- ncbi_type(res$entrez[i]);      Sys.sleep(0.5)
  res$ensembl_biotype[i] <- ensembl_biotype(res$symbol[i]); Sys.sleep(0.5)
  cat(sprintf("%-9s NCBI=%-16s Ensembl=%s\n", res$symbol[i],
              res$ncbi_gene_type[i], res$ensembl_biotype[i]))
}

res$protein_coding_confirmed <-
  res$ncbi_gene_type %in% "PROTEIN_CODING" | res$ensembl_biotype %in% "protein_coding"

cat("\n=== VERIFICATION SUMMARY ===\n")
cat("Genes checked:                    ", nrow(res), "\n")
cat("Confirmed protein-coding:         ", sum(res$protein_coding_confirmed), "\n")
cat("Unconfirmed (lookup failed/other):", sum(!res$protein_coding_confirmed), "\n")

write.csv(res, file.path(DEG, "top10_biotype_verification.csv"), row.names = FALSE)
print(res[, c("symbol", "ncbi_gene_type", "ensembl_biotype", "protein_coding_confirmed")])

# Boundary case: the single gene the UniProt screen excluded that would otherwise
# have entered the top 10. Recorded so the screen's one consequential decision is
# auditable rather than taken on trust.
cat("\n--- boundary case excluded by the screen ---\n")
cat("CLCA4-AS1 (Entrez 105378828): NCBI gene type =",
    ncbi_type(105378828), "\n")

cat("\nScript 05 complete.\n")
