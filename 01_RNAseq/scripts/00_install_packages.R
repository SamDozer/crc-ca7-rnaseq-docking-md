# =============================================================================
# 00_install_packages.R
# One-time environment setup for the GSE50760 colorectal cancer RNA-seq project.
# Run this once; every later script assumes these packages are available.
# =============================================================================

# Use a writable per-user library so installation does not need administrator rights
user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))

options(repos = c(CRAN = "https://cloud.r-project.org"),
        install.packages.compile.from.source = "never",
        Ncpus = max(1, parallel::detectCores() - 1))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", lib = user_lib)
}

cran_pkgs <- c(
  "ggplot2",       # all plotting
  "ggrepel",       # non-overlapping gene labels on the volcano plot
  "pheatmap",      # DEG and sample-distance heatmaps
  "RColorBrewer",  # colour palettes
  "dplyr",         # results table wrangling
  "tibble",
  "IRkernel"       # R kernel so the analysis can run inside a Jupyter notebook
)

bioc_pkgs <- c(
  "DESeq2",           # negative-binomial differential expression on raw counts
  "apeglm",           # log2FC shrinkage for ranking / MA plot
  "org.Hs.eg.db",     # human Entrez -> symbol / GO annotation database
  "AnnotationDbi",    # interface to the annotation database
  "clusterProfiler",  # GO / KEGG over-representation and GSEA
  "enrichplot",       # dotplots and GSEA curves
  "DOSE"
)

for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("installing CRAN:", p, "\n")
    install.packages(p, lib = user_lib)
  }
}

for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("installing Bioconductor:", p, "\n")
    BiocManager::install(p, lib = user_lib, ask = FALSE, update = FALSE)
  }
}

# Report what actually installed, so failures are visible rather than silent
cat("\n===== INSTALL REPORT =====\n")
for (p in c(cran_pkgs, bioc_pkgs)) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-18s %s %s\n", p,
              if (ok) "OK  " else "FAIL",
              if (ok) as.character(utils::packageVersion(p)) else ""))
}
cat("R:", R.version.string, "\n")
cat("Bioconductor:", as.character(BiocManager::version()), "\n")
