# =============================================================================
# 01_data_prep_and_qc.R
#
# Phase 1-2: load the GSE50760 subset, attach the patient pairing recovered from
# GEO, pre-filter low-count genes, and run exploratory quality control.
#
# Biological question: which genes differ between primary colorectal tumour
# tissue and matched normal colon tissue from the same six patients?
# =============================================================================

user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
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

# -----------------------------------------------------------------------------
# 1. Load raw counts and metadata
# -----------------------------------------------------------------------------
counts <- read.delim(file.path(PROJ, "data_raw/GSE50760_raw_counts.tsv"),
                     header = TRUE, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)

coldata <- read.delim(file.path(PROJ, "data_raw/coldata.tsv"),
                      header = TRUE, row.names = 1)

cat("Count matrix:", nrow(counts), "features x", ncol(counts), "samples\n")
cat("Sample names match metadata, same order:",
    identical(colnames(counts), rownames(coldata)), "\n")
cat("All counts are non-negative integers:",
    all(counts >= 0) && all(counts == floor(counts)), "\n")
cat("Missing values:", sum(is.na(counts)), "\n")

# -----------------------------------------------------------------------------
# 2. Attach the patient pairing
#
# coldata.tsv supplies only `condition`. The GEO sample titles for GSE50760
# ("primary colorectal cancer AMC_2-1", "normal colon AMC_2-2", ...) show that
# these 12 samples are 6 patients each contributing one tumour and one matched
# normal biopsy. Modelling that pairing removes between-patient baseline
# variation, which is large in human tissue.
# Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760
# -----------------------------------------------------------------------------
patient_map <- c(
  GSM1228184 = "AMC_2", GSM1228202 = "AMC_2",
  GSM1228185 = "AMC_3", GSM1228203 = "AMC_3",
  GSM1228186 = "AMC_5", GSM1228204 = "AMC_5",
  GSM1228187 = "AMC_6", GSM1228205 = "AMC_6",
  GSM1228188 = "AMC_7", GSM1228206 = "AMC_7",
  GSM1228189 = "AMC_8", GSM1228207 = "AMC_8"
)
coldata$patient <- factor(patient_map[rownames(coldata)])

# `normal` is the reference level, so positive log2FoldChange = higher in tumour
coldata$condition <- factor(coldata$condition, levels = c("normal", "cancer"))

print(table(coldata$condition, coldata$patient))
write.csv(coldata, file.path(PROC, "coldata_with_patient.csv"))

# -----------------------------------------------------------------------------
# 3. Build the DESeq2 dataset and pre-filter
#
# Filtering rule: keep genes with at least 10 counts in at least 6 samples.
# Six is the size of the smallest experimental group, so this keeps any gene
# that could plausibly be expressed in one entire condition while removing
# genes carried only by sporadic noise. This is applied once, before modelling.
# -----------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData   = coldata,
                              design    = ~ patient + condition)

n_before <- nrow(dds)
smallest_group <- min(table(coldata$condition))
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds  <- dds[keep, ]
n_after <- nrow(dds)

cat("\n--- Pre-filtering ---\n")
cat("Genes before filtering:", n_before, "\n")
cat("Genes removed:         ", n_before - n_after, "\n")
cat("Genes retained:        ", n_after, "\n")

# -----------------------------------------------------------------------------
# 4. Figure 1 - library sizes
# Checks sequencing depth per sample. DESeq2 corrects for depth internally, but
# a grossly shallow sample is worth knowing about before interpreting anything.
# -----------------------------------------------------------------------------
lib <- data.frame(sample    = colnames(counts),
                  millions  = colSums(counts) / 1e6,
                  condition = coldata$condition,
                  patient   = coldata$patient)

p1 <- ggplot(lib, aes(x = reorder(sample, millions), y = millions, fill = condition)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", millions)), hjust = -0.15, size = 3.4) +
  coord_flip() +
  scale_fill_manual(values = c(normal = "#2C7FB8", cancer = "#D7301F")) +
  expand_limits(y = max(lib$millions) * 1.12) +
  labs(title = "Figure 1. Library size per sample",
       subtitle = "Total assigned reads before filtering (GSE50760 subset, n = 12)",
       x = NULL, y = "Total counts (millions)", fill = "Condition") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(FIG, "Figure_01_library_size.png"), p1,
       width = 8, height = 5.5, dpi = 300)

# -----------------------------------------------------------------------------
# 5. Variance-stabilising transform - FOR VISUALISATION ONLY
# Raw counts are heteroscedastic: high-count genes have far larger variance, so
# distance-based methods (PCA, clustering) would otherwise be driven entirely by
# a handful of very highly expressed genes. VST puts genes on a comparable scale.
# DESeq2 modelling below still uses the RAW counts.
# -----------------------------------------------------------------------------
vsd <- vst(dds, blind = TRUE)   # blind = TRUE: transform ignores the design, so
                                # QC is not biased toward the comparison we test
saveRDS(vsd, file.path(PROC, "vsd.rds"))

# -----------------------------------------------------------------------------
# 6. Figure 2 - PCA
# -----------------------------------------------------------------------------
# plotPCA uses the 500 most variable genes by default, which is the DESeq2
# convention: it focuses the plot on genes that actually distinguish samples
# instead of letting thousands of flat genes dilute the signal.
NTOP <- 500
pcaData <- plotPCA(vsd, intgroup = c("condition", "patient"),
                   ntop = NTOP, returnData = TRUE)
pctVar  <- round(100 * attr(pcaData, "percentVar"))

p2 <- ggplot(pcaData, aes(PC1, PC2, colour = condition, shape = patient)) +
  geom_point(size = 4.5, stroke = 1.2) +
  scale_shape_manual(values = c(15, 16, 17, 18, 3, 8)) +
  scale_colour_manual(values = c(normal = "#2C7FB8", cancer = "#D7301F")) +
  labs(title = "Figure 2. PCA of variance-stabilised expression",
       subtitle = paste0("Top ", NTOP, " most variable genes; shape identifies the patient of origin"),
       x = paste0("PC1: ", pctVar[1], "% variance"),
       y = paste0("PC2: ", pctVar[2], "% variance")) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(FIG, "Figure_02_PCA.png"), p2, width = 8, height = 6, dpi = 300)

cat("\n--- PCA coordinates ---\n")
print(round(pcaData[, c("PC1", "PC2")], 1))

# -----------------------------------------------------------------------------
# 7. Figure 3 - sample-to-sample distance heatmap
# Independent check on the PCA: do samples group by tissue type?
# -----------------------------------------------------------------------------
sampleDists <- dist(t(assay(vsd)))
distMat <- as.matrix(sampleDists)
lab <- paste0(colData(vsd)$patient, " | ", colData(vsd)$condition)
rownames(distMat) <- lab
colnames(distMat) <- colnames(vsd)

ann <- data.frame(Condition = colData(vsd)$condition,
                  Patient   = colData(vsd)$patient,
                  row.names = colnames(vsd))

png(file.path(FIG, "Figure_03_sample_distance_heatmap.png"),
    width = 8, height = 6.5, units = "in", res = 300)
pheatmap(distMat,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         annotation_col = ann,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         main = "Figure 3. Euclidean distance between samples (VST)")
dev.off()

# -----------------------------------------------------------------------------
# 8. Save objects for the differential expression step
# -----------------------------------------------------------------------------
saveRDS(dds, file.path(PROC, "dds_filtered.rds"))

writeLines(c(
  paste("genes_before_filter:", n_before),
  paste("genes_removed:",       n_before - n_after),
  paste("genes_retained:",      n_after),
  paste("filter_rule: counts >= 10 in at least", smallest_group, "samples"),
  paste("design: ~ patient + condition"),
  paste("PC1_pct_var:", pctVar[1]),
  paste("PC2_pct_var:", pctVar[2])
), file.path(PROC, "01_qc_summary.txt"))

cat("\nScript 01 complete.\n")
