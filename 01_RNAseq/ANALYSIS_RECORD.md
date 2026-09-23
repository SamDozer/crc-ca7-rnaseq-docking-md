# Analysis Record — GSE50760 colorectal cancer RNA-seq

Running factual log of the project. Only records things actually observed or produced.

Last updated: **2026-08-19**, after the structure-based follow-on stages (§9). Covers Phases 1–8,
the notebook, the peer-repository review (6B), independent validation (7B), candidate
prioritisation (7C), and — added in §9 — the docking and molecular-dynamics stages.

> **Scope note.** Sections 1–7C are the RNA-seq analysis and are unchanged by anything
> downstream. The notebook `CRC_RNAseq_GSE50760_analysis.ipynb`, the R scripts and Figures 1–20
> were **not modified** by the docking or MD work. §9 summarises those stages and points to
> their own records; the limitations log in §8 now carries their limitations as L26–L33.

---

## 1. Dataset

| Item | Value |
|---|---|
| Count file | `data_raw/GSE50760_raw_counts.tsv` (copy of TA-supplied file) |
| Metadata file | `data_raw/coldata.tsv` (copy of TA-supplied file) |
| GEO series | GSE50760 |
| Organism | *Homo sapiens* (confirmed from GEO record; platform GPL11154, Illumina HiSeq 2000) |
| Original study | Prognostic-signature study in colorectal cancer; full series has 54 samples (normal colon / primary CRC / liver metastasis). Our file is a 12-sample subset. |
| Count matrix dimensions | 39,376 features × 12 samples |
| Feature identifier type | NCBI **Entrez Gene IDs** (bare integers, e.g. 100287102, 4519). All 39,376 unique. No gene symbols in the file. |
| Value type | Non-negative **integers**; all columns `int64`; no negatives, no NA/missing values. Confirmed raw counts, not FPKM/TPM. |
| Samples | GSM1228184–GSM1228189 (cancer), GSM1228202–GSM1228207 (normal) |
| Groups | `cancer` n = 6, `normal` n = 6 |
| Sample-name match | Count-matrix column names match `coldata.tsv` row names exactly, **in the same order** |

### Patient pairing (derived from GEO, NOT present in `coldata.tsv`)

GEO sample titles show the 12 samples come from **6 patients**, each contributing one tumour
and one matched normal colon sample. Suffix `-1` = primary tumour, `-2` = normal colon.

| Patient | Tumour (cancer) | Normal |
|---|---|---|
| AMC_2 | GSM1228184 | GSM1228202 |
| AMC_3 | GSM1228185 | GSM1228203 |
| AMC_5 | GSM1228186 | GSM1228204 |
| AMC_6 | GSM1228187 | GSM1228205 |
| AMC_7 | GSM1228188 | GSM1228206 |
| AMC_8 | GSM1228189 | GSM1228207 |

Source: NCBI GEO series record, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760
(titles: "primary colorectal cancer AMC_2-1", "normal colon AMC_2-2", etc.)

### Biological question

Which genes are differentially expressed in **primary colorectal tumour tissue relative to
matched histologically normal colon tissue** from the same patients?

**Contrast:** `condition: cancer vs normal`, with `normal` as the reference level.
- positive log2FoldChange = higher in tumour (up-regulated in cancer)
- negative log2FoldChange = higher in normal colon (down-regulated in cancer)

### Design formula — DECIDED

`~ patient + condition` (paired / blocked design). Chosen by the project team after the
pairing was recovered from GEO. `patient` absorbs each donor's baseline expression so the
`condition` term tests the tumour effect within patients.

---

## 2. Preprocessing

**Filtering rule:** keep genes with **≥ 10 counts in at least 6 samples**. Six is the size of
the smallest experimental group, so a gene expressed throughout one entire condition is always
retained, while genes carried by sporadic noise are dropped. Applied once, before modelling.

| | Features |
|---|---|
| Before filtering | 39,376 |
| Removed | 20,287 |
| **Retained** | **19,089** |

**Transformation for visualisation:** `vst(dds, blind = TRUE)` — variance-stabilising transform.
Used only for PCA, sample-distance heatmap and the DEG heatmap. `blind = TRUE` so QC is not
biased toward the comparison being tested. **DESeq2 modelling used the raw counts throughout.**

Size factors (median-of-ratios) ranged 0.468 (GSM1228203) to 1.443 (GSM1228184), tracking the
library sizes in L5.

---

## 3. Software

| Tool | Version |
|---|---|
| R | 4.6.1 (2026-06-24 ucrt) |
| Bioconductor | 3.23 |
| DESeq2 | 1.52.0 |
| apeglm | 1.34.0 |
| org.Hs.eg.db | 3.23.1 |
| AnnotationDbi | 1.74.0 |
| clusterProfiler | 4.20.0 |
| enrichplot | 1.32.0 |
| DOSE | 4.6.0 |
| GO.db | 3.23.1 |
| ggplot2 / ggrepel / pheatmap | 4.0.3 / 0.9.8 / 1.0.13 |
| EDASeq (RLE plots) | 2.46.0 |
| patchwork / igraph / ggraph / tidygraph | multi-panel figures and networks |
| jsonlite / curl | live UniProt, RCSB PDB and PubMed queries |
| Python (Phase 1 cross-check only) | 3.11.9 (pandas 3.0.3, numpy 2.4.6, scikit-learn 1.9.0) |

---

## 4. Differential expression

| Item | Value |
|---|---|
| Design formula | `~ patient + condition` |
| Contrast | `condition`, cancer vs normal (reference = normal) |
| Test | Wald test, negative-binomial GLM |
| Multiple testing | Benjamini–Hochberg FDR |
| Thresholds | padj < 0.05 **and** \|log2FC\| ≥ 1 |
| Genes tested | 19,089 |
| Genes with NA padj | **0** (no Cook's-distance outliers, no independent-filtering removals) |
| Significant at padj < 0.05 alone | 5,038 |
| **Significant at padj < 0.05 and \|log2FC\| ≥ 1** | **2,854** |
| Up in tumour | 894 |
| Down in tumour | 1,960 |
| Entrez → SYMBOL mapping | 18,764 / 19,089 (98.3%); 325 unmapped |

`resultsNames(dds)` confirmed the model estimated 5 patient coefficients plus
`condition_cancer_vs_normal`, i.e. the pairing was fitted as intended.

Effect sizes were additionally shrunk with `lfcShrink(type = "apeglm")` and stored as
`log2FC_shrunk`. Shrinkage was mild for the top genes (e.g. CA7 −5.06 → −4.85), indicating
these are well-measured rather than low-count artefacts.

### Top 10 DEGs — FINAL ranking rule (adopted)

**Rule:** among genes passing padj < 0.05 and |log2FC| ≥ 1, take the **5 most significant
up-regulated and the 5 most significant down-regulated** genes, after excluding two gene
classes on gene-class grounds (decided before any druggability assessment):

- **Immunoglobulin / TCR V, D, J and C segments** — somatically rearranged and hypermutated,
  so counts track immune-infiltrate composition rather than epithelial gene regulation; the
  segments are also mutually similar enough to make read assignment unreliable.
  Identified by symbol regex `^(IG[HKL][VDJ]|IGH[GAMDE]|IGKC|IGLC|TR[ABGD][VDJC])`.
- **Genes screened as unlikely to encode a protein** — screened by absence of a UniProt
  cross-reference in `org.Hs.eg.db`.
  **Correction / caveat (added after Phase 7 verification):** a missing UniProt cross-reference
  is **not** evidence that a gene is non-coding. It only means `org.Hs.eg.db` holds no UniProt
  mapping for that Entrez ID, which can equally reflect an annotation-coverage gap. This step
  is a **screen, not a biotype call**, and the earlier wording that treated it as proof of
  non-coding status was wrong. Authoritative biotypes were obtained separately (see §5A).

Filter accounting: 2,854 significant DEGs → 196 excluded as Ig/TCR → 441 excluded as
non-coding → **2,217 eligible**.

| # | Symbol | Entrez | baseMean | log2FC | log2FC (shrunk) | padj | Direction |
|---|---|---|---|---|---|---|---|
| 1 | KRT80 | 144501 | 240 | +5.49 | +5.15 | 2.5e−09 | Up |
| 2 | ETV4 | 2118 | 1,052 | +4.41 | +4.15 | 2.8e−09 | Up |
| 3 | CDH3 | 1001 | 558 | +4.24 | +3.95 | 2.4e−08 | Up |
| 4 | STC2 | 8614 | 257 | +3.87 | +3.51 | 8.2e−07 | Up |
| 5 | CGREF1 | 10669 | 244 | +2.83 | +2.68 | 6.7e−08 | Up |
| 6 | CA4 | 762 | 4,864 | −3.76 | −3.57 | 9.5e−10 | Down |
| 7 | MS4A12 | 54860 | 8,147 | −4.08 | −3.84 | 2.8e−09 | Down |
| 8 | CLCA4 | 22802 | 16,811 | −4.73 | −4.48 | 3.3e−10 | Down |
| 9 | TMIGD1 | 388364 | 2,832 | −5.05 | −4.81 | 1.3e−11 | Down |
| 10 | CA7 | 766 | 1,793 | −5.06 | −4.85 | 1.4e−12 | Down |

Saved to `results/DEG/top10_DEGs.csv`. The literal padj-ranked list below is retained for
transparency in `results/DEG/top10_DEGs_unfiltered_padj_rank.csv`.

### Top 10 DEGs — original ranking rule, retained for comparison

Ranked by adjusted p-value among genes passing both thresholds, ties broken on \|log2FC\|:

| # | Symbol | Entrez | baseMean | log2FC | padj | Direction |
|---|---|---|---|---|---|---|
| 1 | IGHV3-16 | 28447 | 518 | −4.38 | 2.0e−15 | Down |
| 2 | IGHV3-13 | 28449 | 656 | −3.35 | 1.0e−12 | Down |
| 3 | CA7 | 766 | 1,793 | −5.06 | 1.4e−12 | Down |
| 4 | TMIGD1 | 388364 | 2,832 | −5.05 | 1.3e−11 | Down |
| 5 | IGHV3-6 | 28453 | 152 | −5.88 | 3.0e−11 | Down |
| 6 | IGHV1-3 | 28473 | 1,578 | −2.39 | 1.5e−10 | Down |
| 7 | CLCA4 | 22802 | 16,811 | −4.73 | 3.3e−10 | Down |
| 8 | CLCA4-AS1 | 105378828 | 1,360 | −4.37 | 4.1e−10 | Down |
| 9 | CA4 | 762 | 4,864 | −3.76 | 9.5e−10 | Down |
| 10 | KRT80 | 144501 | 240 | +5.49 | 2.5e−09 | Up |

See limitation **L9** — this list is 9/10 down-regulated and contains 4 immunoglobulin
variable segments plus 1 antisense lncRNA.

### Top 12 up-regulated in tumour (by padj), for reference

KRT80 (+5.49), ETV4 (+4.41), CDH3 (+4.24), CGREF1 (+2.83), STC2 (+3.87), MMP7 (+4.09),
CYP2W1 (+1.98), COL11A1 (+3.47), CADPS (+2.08), REG1A (+5.68), REG1B (+7.16), FOXQ1 (+3.68)

### Top 12 down-regulated in tumour (by padj), for reference

IGHV3-16, IGHV3-13, CA7, TMIGD1, IGHV3-6, IGHV1-3, CLCA4, CLCA4-AS1, CA4, MS4A12 (−4.08),
OTOP2 (−6.50), IGHV3-35 (−5.20)

---

## 5. Enrichment

### Identifier handling

The count matrix is already keyed by **Entrez Gene ID**, which is exactly what clusterProfiler's
GO and KEGG functions expect, so **no cross-database ID conversion was needed** and no genes
were lost to translation. What was checked instead is annotation-database coverage:

| Set | Genes | Present in org.Hs.eg.db | Unmapped |
|---|---|---|---|
| Universe (tested) | 19,089 | 18,764 | 325 |
| Up in tumour | 894 | 879 | 15 |
| Down in tumour | 1,960 | 1,941 | 19 |

**Universe** = all 19,089 tested genes, not the whole genome. Using the tested set as background
is what makes an over-representation p-value meaningful.

### A. GO Biological Process ORA (BH-adjusted, p and q < 0.05)

Run separately on up and down lists. Redundant terms collapsed with `simplify(cutoff = 0.7)`.

| Direction | Terms before simplify | After simplify |
|---|---|---|
| Up in tumour | 222 | **78** |
| Down in tumour | 404 | **132** |

**Up in tumour — leading themes:** cell division and cell-cycle control.
nuclear division (padj 2.6e−10, 54 genes), mitotic nuclear division (1.7e−09, 44),
nuclear chromosome segregation (1.7e−09, 45), chromosome segregation (4.1e−08, 51),
positive regulation of cell cycle process (1.6e−07, 35), mitotic cell cycle phase transition
(4.7e−07, 49), DNA replication (1.1e−05, 38). One clearly distinct theme also appears:
**extracellular matrix organization** (5.3e−07, 36 genes).

**Down in tumour — two separable themes.** Of the 132 simplified terms, 37 are immune-related
and 95 are not.

*Theme 1, immune/lymphoid (see L11):* leukocyte mediated immunity (6.1e−31, 125 genes),
B cell mediated immunity (5.3e−26, 70), antigen receptor-mediated signalling (7.5e−17, 67),
T cell activation (2.2e−16, 113), humoral immune response (8.7e−10, 53).

*Theme 2, loss of differentiated colonocyte function:* flavonoid metabolic process (2.6e−08,
12 genes), regulation of cell-cell adhesion (1.8e−07, 85), calcium ion transport (9.0e−07, 68),
inorganic ion homeostasis (1.4e−06, 68), regulation of membrane potential (1.3e−05, 63),
cellular response to zinc ion (1.9e−05, 11), estrogen metabolic process (2.1e−05, 14),
cellular response to xenobiotic stimulus (7.1e−05, 34), hormone metabolic process (7.2e−05, 39).

### B. KEGG pathway ORA (BH-adjusted, p and q < 0.05)

| Direction | Significant pathways |
|---|---|
| Up in tumour | **6** |
| Down in tumour | **50** (32 non-immune) |

**Up:** Cell cycle (4.4e−10, 33 genes), Protein digestion and absorption (1.1e−03, 15),
IL-17 signalling (4.1e−03, 14), Integrated stress response (2.2e−02, 10), DNA replication
(2.2e−02, 8), MicroRNAs in cancer (4.8e−02, 19).

**Down, non-immune highlights:** Neuroactive ligand-receptor interaction (1.5e−11, 60 genes —
but see L12), Cell adhesion molecule interaction (2.4e−10, 45), Bile secretion (6.2e−06, 23),
Chemical carcinogenesis – DNA adducts (1.6e−05, 19), Pentose and glucuronate interconversions
(1.6e−05, 14), Drug metabolism – cytochrome P450 (2.9e−05, 19), Ascorbate and aldarate
metabolism (1.4e−04, 11), Mineral absorption (2.0e−04, 16), Steroid hormone biosynthesis
(2.3e−04, 15), Retinol metabolism (2.4e−04, 16), Metabolism of xenobiotics by cytochrome P450
(8.3e−04, 17).

**Down, immune highlights:** Hematopoietic cell lineage (2.4e−10, 33),
**Intestinal immune network for IgA production** (6.8e−07, 19), Cytokine-cytokine receptor
interaction (2.6e−05, 46).

Note: KEGG annotation is fetched live from the KEGG REST API. The first run failed with a
transient SSL error and returned zero pathways; a retry loop was added and the analysis rerun.
Anyone reproducing this must confirm KEGG actually returned data rather than silently failing.

### C. GSEA (gseGO, GO BP)

- **Ranking statistic:** DESeq2 **Wald statistic** (log2FC ÷ its standard error). Chosen over
  raw log2FC because it already accounts for measurement precision — a large fold change in a
  noisy low-count gene is ranked below a smaller, tightly measured one. Ranking on log2FC alone
  would push poorly estimated genes to the extremes of the list.
- Ranked list: all **19,089** genes; statistic range −9.08 to +7.09.
- `minGSSize = 15`, `maxGSSize = 500`, BH adjustment, `eps = 0`, **seed = 42** (the p-values
  come from a permutation test, so the seed is required for reproducibility).

| | Count |
|---|---|
| Significant gene sets (padj < 0.05) | **1,661** |
| Activated in tumour (NES > 0) | 673 |
| Suppressed in tumour (NES < 0) | 988 |

**Most activated (highest NES):** ribonucleoprotein complex biogenesis (NES +3.63),
ribosome biogenesis (+3.62), rRNA metabolic process (+3.44), ribosomal small subunit biogenesis
(+3.37), rRNA processing (+3.35), maturation of SSU-rRNA (+3.27), DNA-templated DNA replication
(+3.18), protein-RNA complex assembly (+3.11), ribosomal large subunit biogenesis (+3.09),
positive regulation of chromosome separation (+3.05).

**Most suppressed (lowest NES):** B cell mediated immunity (NES −2.99), immunoglobulin mediated
immune response (−2.96), lymphocyte mediated immunity (−2.91), B cell receptor signalling
(−2.84), leukocyte mediated immunity (−2.84), antigen receptor-mediated signalling (−2.78).

**ORA vs GSEA agreement.** The two methods agree on direction and on the broad themes.
GSEA additionally surfaces **ribosome biogenesis / rRNA processing** as the single strongest
activated theme — this did not appear in the ORA up list because ribosome-biogenesis genes shift
coherently but mostly by less than 2-fold, so few of them individually cleared the |log2FC| ≥ 1
cutoff. That is precisely the case GSEA exists to detect, and it is the clearest example in this
project of why both analyses were run.

**Caveat on GSEA p-values:** the strongest sets share an identical adjusted p-value
(2.83e−09), i.e. they sit at the permutation-test resolution floor. Gene sets should therefore
be compared by **NES**, not by adjusted p-value, which is why Figure 12 plots NES.

---

## 6. Figure log

> **Renumbered after the peer-repository review** (see §6B). Four figures were added and the
> sequence renumbered to 1–17. Any earlier draft referring to "Figure 4 = volcano" is superseded.

**Figure 1 — `figures/Figure_01_library_size.png`**
Total counts per sample before filtering, coloured by condition. Range 12.6 M (GSM1228203) to
35.2 M (GSM1228204), a 2.8× spread with no systematic difference between tumour and normal.
Depth is adequate everywhere and is handled by DESeq2's size factors.

**Figure 2 — `figures/Figure_02_normalisation_check.png`** *(added after repo review)*
Four panels: per-sample log2 count distributions before (A) and after (B) size-factor
normalisation, and Relative Log Expression (RLE) plots of the same, raw (C) and normalised (D).
Panel A shows boxes at visibly different heights, matching the 2.8× library-size spread; panel B
shows them aligned. In panel D every sample's RLE box is centred on zero with comparable spread
and the printed per-sample median RLE values are all ≈ 0, confirming median-of-ratios
normalisation removed the depth differences and left no residual technical bias. RLE tests for
*technical* bias only — GSM1228186 looks normal here because its anomaly is biological.

**Figure 3 — `figures/Figure_03_PCA.png`**
PCA of VST values, top 500 most variable genes; colour = condition, shape = patient.
PC1 = 59% of variance and separates tumour from normal for 4 of the 6 patients (AMC_2, 3, 6, 7
at PC1 ≈ −41 to −48; all normals at PC1 ≈ +21 to +28). AMC_5's tumour sits at PC1 = +22,
directly on top of its own normal (+22.2). AMC_8's tumour is intermediate at PC1 = +2.8.

**Figure 4 — `figures/Figure_04_sample_distance_heatmap.png`**
Euclidean distance between samples on VST values with hierarchical clustering. Independently
reproduces Figure 3: one clean clade of 4 tumours, and a second clade containing all 6 normals
plus the AMC_5 and AMC_8 tumours. AMC_5 tumour's nearest neighbour is its own matched normal.

**Figure 5 — `figures/Figure_05_dispersion_estimates.png`** *(added after repo review)*
DESeq2 dispersion estimates: gene-wise (black), fitted trend (red), final shrunken values used
for testing (blue), dispersion outliers left unshrunk (circled). The trend falls steeply at low
expression and flattens above a few thousand counts, as expected. Gene-wise estimates scatter
widely below the trend — the exact problem shrinkage solves at n = 6 per group — and the final
values form a tight band along the trend. **Median final dispersion 0.098**; **77 genes** flagged
as dispersion outliers and left unshrunk. Confirms the negative-binomial model assumptions hold.

**Figure 6 — `figures/Figure_06_pvalue_histogram.png`** *(added after repo review)*
Histograms of raw (A) and BH-adjusted (B) p-values. Panel A shows the healthy shape: a large
spike in the leftmost bins on a flat background. **4,644 genes have raw p < 0.01 against ~191
expected by chance — a ~24-fold excess.** Critically there is **no hill in the middle or right**
of panel A, which would indicate a mis-specified model; its absence is direct evidence that
`~ patient + condition` captures the structure of the experiment correctly.

**Figure 7 — `figures/Figure_07_volcano.png`**
−log10(padj) vs log2FC for all 19,089 tested genes; dashed lines at FDR 0.05 and |log2FC| = 1.
The 9 strongest genes in each direction are labelled (ranked separately per direction, because
the down arm is both larger and more significant). Visibly asymmetric: the down-regulated arm
is denser and reaches larger effect sizes. No gene had padj rounded to zero, so no points were
capped.

**Figure 8 — `figures/Figure_08_MA_plot.png`**
Log2FC vs mean normalised counts, unshrunken (A) and apeglm-shrunken (B); blue = FDR < 0.05.
Significant genes occur across the whole expression range rather than only at low counts.
Panel A shows the usual funnel of extreme fold changes among low-count genes; panel B shows
shrinkage collapsing that funnel while leaving high-count genes essentially unchanged.

**Figure 9 — `figures/Figure_09_DEG_heatmap.png`**
VST values, row z-scored, for the top 15 up- and top 15 down-regulated DEGs; annotated by
condition and patient. Columns split into a normal-like block and a tumour block. GSM1228186
(AMC_5 tumour) falls in the normal-like block on the DEG signature itself, reinforcing L2.
The IGHV rows are visibly patchy and inconsistent across the normal samples.

**Figure 10 — `figures/Figure_10_top10_DEGs.png`**
Lollipop plot of log2FC for the final top 10 DEGs (5 up, 5 down; Ig/TCR and non-coding genes
excluded). Effect sizes are comparable in both directions, ranging from +5.49 (KRT80) to
−5.06 (CA7).

**Figure 11 — `figures/Figure_11_top10_paired_expression.png`** *(added after repo review;
our own addition, not taken from any peer repository)*
Faceted per-patient plot of normalised counts for all ten top DEGs, with each patient's tumour
joined by a line to their own matched normal (log10 y-axis). Exploits the paired design, which
none of the three reviewed repositories had. Accompanied by a consistency table counting how
many of the six patients move in the expected direction per gene:

| Gene | Direction | log2FC | Patients consistent |
|---|---|---|---|
| KRT80 | Up | +5.49 | **6 / 6** |
| ETV4 | Up | +4.41 | 5 / 6 |
| CDH3 | Up | +4.24 | **6 / 6** |
| STC2 | Up | +3.87 | **6 / 6** |
| CGREF1 | Up | +2.83 | **6 / 6** |
| CA4 | Down | −3.76 | **6 / 6** |
| MS4A12 | Down | −4.08 | **6 / 6** |
| CLCA4 | Down | −4.73 | 5 / 6 |
| TMIGD1 | Down | −5.05 | 5 / 6 |
| **CA7** | Down | −5.06 | **6 / 6** |

**Seven of ten genes are 6/6; the remaining three are 5/6.** No gene in the top 10 depends on
one or two individuals. **CA7, the proposed primary target, is 6/6** — every patient's tumour
has less CA7 than their own normal. This is assumption-free evidence that complements the
adjusted p-value. The figure also shows AMC_5 as a near-flat line in every panel: it usually
still moves in the correct direction (hence most genes scoring 6/6) but by a fraction of the
amount, confirming that retaining it biases fold changes **toward zero**, i.e. conservatively.

**Figure 12 — `figures/Figure_12_GO_BP_upregulated.png`**
Dotplot of the 15 most significant simplified GO BP terms among the 894 up-regulated DEGs.
Almost every term is a cell-division process — nuclear division, chromosome segregation,
mitotic cell cycle, DNA replication — with extracellular matrix organization as the one
clearly distinct theme.

**Figure 13 — `figures/Figure_13_GO_BP_downregulated.png`**
Same for the 1,960 down-regulated DEGs. Dominated by immune terms with very small adjusted
p-values (leukocyte and B-cell mediated immunity at 1e−31 to 1e−26); see L11 for why these
are best read as a tissue-composition difference.

**Figure 14 — `figures/Figure_14_KEGG_upregulated.png`**
Six significant KEGG pathways for up-regulated genes, led by Cell cycle (33 genes,
padj 4.4e−10) and DNA replication.

**Figure 15 — `figures/Figure_15_KEGG_downregulated.png`**
Top 15 of 50 significant KEGG pathways for down-regulated genes. Mixes the immune component
(Hematopoietic cell lineage, Intestinal immune network for IgA production) with loss of
differentiated colonocyte metabolism (Bile secretion, Drug metabolism – cytochrome P450,
Pentose and glucuronate interconversions, Mineral absorption).

**Figure 16 — `figures/Figure_16_GSEA_NES.png`**
Bar plot of normalised enrichment score for the 10 most activated and 10 most suppressed GO BP
gene sets. Plotted on NES rather than adjusted p-value because the strongest sets are all at
the permutation-test p-value floor. Shows ribosome/rRNA biogenesis as the strongest activated
theme and adaptive-immune signalling as the strongest suppressed theme.

**Figure 17 — `figures/Figure_17_GSEA_curves.png`**
Classic GSEA running-enrichment curves for the single most activated and single most suppressed
gene set, showing where their member genes fall in the ranked list.

**Figure 18 — `figures/Figure_18_independent_validation.png`** *(manuscript extension)*
Four panels. **A** discovery log2FC of the 10 pre-specified candidates (GSE50760, DESeq2);
**B** the same 10 genes in the independent cohort (GSE292858, paired log2(TPM+1) difference),
plotted on a shared x-range so bar lengths are directly comparable; **C** effect-size
concordance — grey = all 2,256 discovery DEGs matched in validation, coloured = the 10
candidates, dashed y = x; **D** per-patient expression of CA7 and CDH3 across the 34
validation patients. **All 10 candidates reproduced in direction with BH < 0.05.**
CA7 −5.06 → −5.04; CDH3 +4.24 → +4.15. Script: `06_independent_validation.R`.

**Figure 19 — `figures/Figure_19_integrated_pathway_gene_network.png`** *(manuscript extension)*
Two-panel bipartite network of enriched programmes (squares, GO BP + KEGG) and their member
genes (circles; diamonds = pre-specified candidates, fill = log2FC). **A** activated
programmes: cell division, DNA replication, extracellular matrix, and an epithelial/epidermal
differentiation module containing KRT80, CDH3 and ETV4. **B** suppressed programmes, visually
separating the **immune/lymphoid (tissue-composition)** module from the **colonocyte-function**
modules (ion/anion transport, membrane potential, bile and mineral secretion, xenobiotic
metabolism) that contain CA7, CA4 and CLCA4. Every edge is a gene-membership relationship taken
directly from the enrichment output. Script: `07_integrated_pathway_network.R`;
edge table `results/enrichment/Figure19_pathway_gene_network_edges.csv` (156 edges).

**Figure 20 — `figures/Figure_20_workflow_candidate_prioritization.png`** *(manuscript extension)*
**A** study workflow with the project's actual numbers, read at render time from
`01_qc_summary.txt`, `02_deseq2_summary.txt` and `06_validation_summary.txt` rather than typed
in. **B** categorical evidence matrix for the 10 candidates across nine criteria
(Strong/Moderate/Weak/None), gene labels coloured by direction and the two directions separated
by a dashed line. **No composite numerical score is computed** — the evidence types are not
commensurable and averaging them would hide the central trade-off. Script:
`08_workflow_candidate_prioritization.R`.


---

## 6A. Biotype verification of the locked top 10

Script: `scripts/05_verify_top10_biotype.R` → `results/DEG/top10_biotype_verification.csv`
Sources: **NCBI Gene** (NCBI Datasets API v2) and **Ensembl** (Ensembl REST API).
This verification is read-only; it did not modify the DEG results or the locked top 10.

| Gene | Entrez | NCBI gene type | Ensembl biotype |
|---|---|---|---|
| KRT80 | 144501 | PROTEIN_CODING | protein_coding |
| ETV4 | 2118 | PROTEIN_CODING | protein_coding |
| CDH3 | 1001 | PROTEIN_CODING | protein_coding |
| STC2 | 8614 | PROTEIN_CODING | protein_coding |
| CGREF1 | 10669 | PROTEIN_CODING | protein_coding |
| CA4 | 762 | PROTEIN_CODING | protein_coding |
| MS4A12 | 54860 | PROTEIN_CODING | protein_coding |
| CLCA4 | 22802 | PROTEIN_CODING | protein_coding |
| TMIGD1 | 388364 | PROTEIN_CODING | protein_coding (ENSG00000182271) |
| CA7 | 766 | PROTEIN_CODING | protein_coding |

**All 10 confirmed protein-coding by NCBI Gene; 10/10 also confirmed by Ensembl** (TMIGD1's
Ensembl call failed transiently inside the script run but succeeded on direct query).

**Audit of the UniProt screen.** The screen excluded 441 significant DEGs. Only **one** of
those ranked highly enough to have entered the top 10: **CLCA4-AS1** (Entrez 105378828,
log2FC −4.37, padj 4.1e−10). NCBI Gene classifies it as **ncRNA** ("CLCA4 antisense RNA 1"),
so the screen's single consequential exclusion was correct. No protein-coding gene was
wrongly removed from the top-10 candidate pool.

---

## 6B. Peer-repository review (2026-08-15)

Three student repositories running comparable bulk RNA-seq workflows were reviewed in full at
the project team's request, to identify additional figures worth adopting. **Only figure and
QC methodology was considered; their datasets, biology and conclusions are unrelated to ours
and nothing was copied from them.**

| Repository | Dataset | Method | Files reviewed |
|---|---|---|---|
| `Vilen5/Final_Bioinf_Project` | Cultured T cells / iMK, human | DESeq2, multi-contrast loops, ReactomePA | `Bulk RNA Seq.r` (42 KB) |
| `shahdmourad123-beep/bioinformatics-rnaseq-docking` | *Arabidopsis*, genes + transposable elements | DESeq2, 4 contrasts | `DESeq2_Analysis.ipynb`, `Enrichment.ipynb` |
| `Ahmed-Hussein-ElAttar/RNAseq-QC-DEG-Enrichment` | Human decidual cells | DESeq2 **and** limma | `01_QC_DESeq2.ipynb`, `02_Limma_DEG.ipynb`, `03_Enrichment_ClusterProfiler.ipynb` |

None of the three has a paired experimental design, and none analyses colorectal data.

### Adopted

| Added | Source | Why it was worth adding |
|---|---|---|
| **Figure 2** — normalisation check (boxplots + RLE, raw vs normalised) | Repos 1 and 3 (`EDASeq::plotRLE`) | Our notebook *asserted* that size factors handle the 2.8× depth spread but never demonstrated it. RLE provides the evidence. |
| **Figure 5** — dispersion estimates (`plotDispEsts`) | Repo 1 | The standard DESeq2 model diagnostic and the most valuable single item in the three repositories. At n = 6 per group, dispersion shrinkage is what makes the analysis viable; this verifies the assumption instead of assuming it. |
| **Figure 6** — p-value histogram | **Not in any repo** — added on our own initiative | Cheap, standard diagnostic that catches a mis-specified model, which nothing else in our notebook would detect. |
| **Figure 11** — per-patient paired expression of the top 10 | **Not in any repo** — our own addition | Only possible because our design is paired. Directly supports target selection by showing per-patient consistency. |

### Considered and rejected, with reasons

| Rejected | Present in | Reason |
|---|---|---|
| PCA computed on DE genes only | Repo 2 | **Circular.** Genes are selected *because* they separate the groups, then shown separating the groups. Always looks impressive, demonstrates nothing. |
| `EnhancedVolcano` | All three | Repos 1 and 2 plot `y = pvalue`, not adjusted p-value, so their significance axis ignores multiple-testing correction. Our existing volcano uses padj and balances labels across both directions. |
| ReactomePA (`enrichPathway`, `gsePathway`) | Repo 1 | A third pathway database on top of GO and KEGG. The project brief explicitly warns against stacking databases; it would add figures without adding understanding. |
| GO `barplot()` alongside `dotplot()` | Repo 3 | Same data, one fewer dimension encoded. Redundant. |
| `rlog` instead of `vst` | Repo 2 | Equivalent for our purposes; `vst` is faster and recommended for n > 6. No reason to switch. |
| Jittering ranks to break GSEA ties | Repo 2 | An undocumented hack that perturbs the input data. Our tie rate is 0.02% and is simply reported. |
| Rounding a normalised matrix to integers and forcing `sizeFactors <- 1` | Repo 3 | A workaround for not having raw counts. We have genuine raw counts, so it does not apply — noted only to explain why our pipeline legitimately differs from theirs. |

### Consequence

Figure count increased from 13 to **17**, renumbered throughout the notebook, the figure log
above, and the scripts. No analytical result changed: the DEG counts, top-10 list and target
selection are unaffected. The four additions are diagnostics and interpretation aids.

---

## 7. Target-selection record

### Candidate assessment (all 10, no substitutions)

Sources: UniProt (accession, length, evidence level, PDB cross-references), RCSB PDB Data API
(resolution, method, bound ligands), AlphaFold DB (model availability), ChEMBL, PubMed.
All 10 have a reviewed Swiss-Prot entry at evidence level 1 ("evidence at protein level") and
an AlphaFold v6 model.

| Gene | Dir | log2FC | padj | UniProt | aa | PDB | Best res. | Drug-like ligand bound? | Docking verdict |
|---|---|---|---|---|---|---|---|---|---|
| **CA7** | Down | −5.06 | 1.4e−12 | P43166 | 264 | **11** | **1.10 Å** (8Q3U) | **Yes — 10/11** | **Excellent** |
| **CDH3** | Up | +4.24 | 2.4e−08 | P22223 | 829 | **19** | 1.40 Å (6ZTB) | **Yes — 2** (7CME, 8HYI) | **Good** |
| **CA4** | Down | −3.76 | 9.5e−10 | P22748 | 312 | **10** | 1.72 Å (3FW3) | **Yes — 8/10** | **Excellent** |
| ETV4 | Up | +4.41 | 2.8e−09 | P43268 | 484 | 3 | 1.05 Å (4CO8) | No (cryoprotectant/DNA only) | Poor |
| STC2 | Up | +3.87 | 8.2e−07 | O76061 | 302 | 4 | 3.06 Å (cryo-EM) | No (PAPP-A complexes) | Poor |
| TMIGD1 | Down | −5.05 | 1.3e−11 | Q6UXZ0 | 262 | 1 | 1.90 Å (8CD3) | No — and 8CD3 is Scribble PDZ1 bound to a TMIGD1 *peptide*, not TMIGD1 itself | Poor |
| CLCA4 | Down | −4.73 | 3.3e−10 | Q14CN2 | 919 | 0 | — | — | Poor (AlphaFold only) |
| MS4A12 | Down | −4.08 | 2.8e−09 | Q9NXJ0 | 267 | 0 | — | — | Poor (4-TM membrane protein) |
| KRT80 | Up | +5.49 | 2.5e−09 | Q6KB66 | 452 | 0 | — | — | Poor (coiled-coil, no pocket) |
| CGREF1 | Up | +2.83 | 6.7e−08 | Q99674 | 318 | 0 | — | — | Poor (poorly characterised) |

**CA7 co-crystallised inhibitors** (all with catalytic Zn²⁺): AZM acetazolamide (3ML5),
EZL ethoxzolamide (3MDZ), FKE/FKQ/FKK benzenesulfonamides (6H36/6H37/6H38), L8N (6SDT),
QOZ (6ZR9), U7Z (7NC4), 4IQ sultam (7P1A), J8I fentanyl derivative (8Q3U, 1.10 Å).
Ligand MW range ≈ 222–465 Da — genuinely drug-like. 6G4T is the apo form.
ChEMBL target: **CHEMBL2326** (Carbonic anhydrase 7, SINGLE PROTEIN, *Homo sapiens*).

**CA4 co-crystallised inhibitors** include four **approved drugs**: acetazolamide (5JN8),
dorzolamide (3FW3), ethoxzolamide (5JN9), methazolamide (5KU6), topiramate (5JNA).

**CDH3 small-molecule structures:** 7CME (G60, 2-(5-chloro-2-methyl-1H-indol-3-yl)ethanamine,
MW 209) and 8HYI (22R, MW 250), both bound at the X-dimer interface of the MEC12 construct.
Remaining 17 entries carry only Ca²⁺/ions or an scFv.

### Biological evidence (PubMed)

*CA7 — down-regulated, consistent with literature.* According to PubMed:
CA VII is reported as frequently down-regulated in colorectal carcinoma and associated with
larger tumour size, nodal metastasis and adverse outcome
([DOI](https://doi.org/10.55730/1300-0152.2753)); CA7 down-regulation in adenoma and carcinoma
was confirmed by in situ hybridisation as part of an 11-gene CRC discriminatory set
([DOI](https://doi.org/10.1186/s13000-015-0363-4)); CA7 appears among early "metabolic and
transporter" driver genes in CRC initiation ([DOI](https://doi.org/10.1016/j.canlet.2018.06.005));
CA7 was identified as a diagnostic marker in an integrated expression/methylation CRC study
([DOI](https://doi.org/10.1186/s12885-022-09185-0)); and CA7 overexpression was reported to
enhance the anti-tumour effect of propofol via JAK2/STAT3 in CRC
([DOI](https://doi.org/10.1007/s10616-026-01003-w)) — i.e. the literature treats CA7 as
tumour-suppressive in this tissue.

**Circularity warning:** a machine-learning study proposing CA2/CA7/ITM2C as an early-detection
CRC signature ([DOI](https://doi.org/10.3390/genes14101836)) **used GSE50760 itself** as one of
its input datasets. It therefore is *not* independent confirmation of our result and must not
be cited as such.

*CDH3 — up-regulated, consistent with literature.* According to PubMed, P-cadherin (CDH3) is
highly expressed in CRC tissue and associated with poor prognosis, recurrence and metastasis,
acting through ECM and focal-adhesion pathways, and is proposed as a therapeutic target
([DOI](https://doi.org/10.1186/s12885-025-13845-2)). CDH3 is under active therapeutic
development: a TRAILR2/CDH3 bispecific antibody produced tumour regression in CDH3-positive
models including colorectal lines ([DOI](https://doi.org/10.1080/19420862.2024.2438173)).

### Connection to our own enrichment results

- **CA7, CA4, CLCA4, MS4A12, TMIGD1** (all down) sit inside the *loss of differentiated
  colonocyte function* theme in §5: GO "inorganic ion homeostasis" (padj 1.4e−06),
  "calcium ion transport" (9.0e−07), "regulation of membrane potential" (1.3e−05); KEGG
  "Mineral absorption" (2.0e−04), "Bile secretion" (6.2e−06). CA7 and CA4 catalyse
  CO₂ + H₂O ⇌ HCO₃⁻ + H⁺, which is the biochemical basis of colonic bicarbonate/pH handling —
  a direct mechanistic link between our top DEGs and our enriched terms.
- **CDH3** connects to the up-regulated *extracellular matrix organization* term (padj 5.3e−07,
  36 genes) and to the cell-adhesion signal. Note the direction subtlety: our "regulation of
  cell-cell adhesion" enrichment is on the **down** side, while CDH3 itself is **up** —
  consistent with the known cadherin-switching pattern in dedifferentiating epithelium rather
  than contradicting it, but it should be stated carefully rather than glossed over.
- **ETV4** is an ETS-family transcription factor downstream of Wnt/MAPK and fits the
  proliferation theme, but is not itself an enriched-term driver in our data.

### RECOMMENDATION

**Primary target: CA7 — carbonic anhydrase 7 (UniProt P43166, Entrez 766)**
**Backup target: CDH3 — P-cadherin (UniProt P22223, Entrez 1001)**

*Why CA7 is primary*
1. **Strongest differential-expression evidence in the entire top 10** — padj 1.4e−12,
   log2FC −5.06, baseMean 1,793, and shrinkage barely moved it (−5.06 → −4.85), so it is
   well measured, not a low-count artefact.
2. **Directly mechanistically tied to our own enrichment result**, not just to CRC generally:
   it is a carbonic anhydrase and our down-regulated enrichment is dominated by ion/pH
   homeostasis and mineral-absorption terms.
3. **Best structural resources available anywhere in the list:** 11 experimental X-ray
   structures, 10 of them with drug-like inhibitors bound, best at 1.10 Å. Receptor
   preparation is straightforward and the binding site needs no guesswork — it is a deep,
   well-defined, Zn²⁺-containing catalytic cleft.
4. **Built-in validation control.** Because 8Q3U, 3ML5 and others contain co-crystallised
   ligands, the group can redock a known inhibitor and check RMSD against the crystal pose
   before docking any ZINC compound. This is the single most valuable methodological
   safeguard available and very few targets hand it to you for free.
5. Recognised small-molecule target in ChEMBL (CHEMBL2326).

*Principal drawback of CA7 — must be stated in the report.* CA7 is **down-regulated** in
tumour, and the literature indicates it behaves as tumour-suppressive in colorectal tissue.
Docking inhibitors to it therefore cannot be framed as "inhibit this to treat the cancer" —
that would be pharmacologically backwards. Defensible framings are: (a) structural
characterisation of a CRC biomarker's active site; (b) an **isoform-selectivity** study, since
the tumour-associated carbonic anhydrases CA9 and CA12 are validated cancer targets while
CA7/CA4/CA2 are off-targets whose inhibition drives side effects — asking which ZINC compounds
avoid CA7 is a real and answerable question.

*Why CDH3 is the backup.* It is **up-regulated** (+4.24), so it supports the conventional
"inhibit an over-expressed tumour protein" narrative directly, it is an actively pursued CRC
target in the literature, and experimental small-molecule-bound structures exist (7CME, 8HYI).
Its drawback is structural: the ligands bind at a **protein–protein X-dimer interface**, which
is shallower and less enclosed than an enzyme active site, so binding-site definition and
docking-score interpretation are appreciably harder, and the 829-residue full-length protein
must be trimmed to the EC1–EC2 construct.

**If the course requires the target to be up-regulated,** CDH3 should become primary and CA7
the backup. That is a framing decision for the instructor, not a data question — the ranking
of the two on structural tractability is unchanged either way.

### Sources consulted
NCBI Gene (Datasets API v2), Ensembl REST API, UniProtKB, RCSB PDB Data API, AlphaFold DB,
ChEMBL, PubMed. Retrieved 2026-08-14.

---

## 7A. Final deliverable — Jupyter notebook

`CRC_RNAseq_GSE50760_analysis.ipynb` — R kernel (IRkernel 1.3.2), 97 cells
(**55 markdown, 42 code**), executed end to end.

**Verification performed on the executed notebook:**
- 0 execution errors
- all 42 code cells executed, `execution_count` sequential from 1 (no hidden state)
- 17 figures embedded inline; 17 matching 300 dpi PNGs written to `figures/`
- key results confirmed present in real output, not typed into markdown: 19,089 tested,
  5,038 at FDR < 0.05, 2,854 DEGs (894 up / 1,960 down), 1,661 GSEA sets, all top-10 genes
  PROTEIN_CODING
- `sessionInfo()` captured in the notebook and written to `sessionInfo.txt`

**Environment issues encountered and fixed** (recorded because they will recur for anyone
reproducing this):

1. **Jupyter R kernel died on first launch.** The kernel spec did not expose the personal R
   library, so `IRkernel` could not load. Fixed by adding `R_LIBS_USER` to
   `kernel.json`; a defensive `.libPaths()` line was also added to the notebook's setup cell
   so it does not silently depend on that (no-op on Colab).
2. **`pheatmap` wrapped in `png()`/`dev.off()` silently produced a blank file.** `pheatmap`
   draws through **grid**, not base graphics. Figure 6 was written as a 7 KB blank PNG with no
   error raised, while Figure 3 using the same pattern happened to survive — an inconsistency
   that makes the bug easy to miss. Both now use `pheatmap`'s own `filename` argument.
3. **`pheatmap`'s file device resets IRkernel's display device.** Saving before drawing
   suppressed the inline figure. Both heatmap cells now draw inline first, then write the file.

**Style note.** The example notebook supplied as a formatting reference built its volcano plot
and heatmap from only 5 genes, producing a "volcano plot" of five points. Its *presentation*
conventions were followed (numbered `## **N. Title**` headings, a "What this step does and why"
paragraph before each code cell, interpretation immediately beneath each figure); its *analysis*
was not, because plotting only the top genes defeats the purpose of both figure types. Our
volcano plots all 19,089 tested genes with threshold lines and labelled extremes.

---

## 7B. Independent validation cohort (Figure 18)

### Dataset identification and GO/NO-GO

Candidate datasets were found by an NCBI GEO DataSets query for human colorectal
tumour-vs-normal RNA-seq (388 hits). **GSE292858** was selected as the only hit combining a
large matched-pair design with a directly downloadable gene-level expression matrix.

| Item | Value |
|---|---|
| Accession | **GSE292858** |
| Title | RNA-Seq analysis of tumor and matched normal samples from colorectal cancer patients |
| Institution | National University of Singapore / National University Hospital / GIS, **Singapore** |
| Platform | **GPL20301**, Illumina HiSeq 4000 |
| Submitted | 25 March 2025 |
| Samples | **73** — 39 tumour, 34 normal |
| Patients | **34, every one with a matched tumour and normal** (batch 1: 20 patients, 20 T / 20 N; batch 2: 14 patients, 19 T / 14 N) |
| Tissue definitions | `*_N` = normal colon; `*_T`, `*_core_*`, `*_Inv_*` = primary tumour (core / invasive front) |
| Supplementary data | `GSE292858_CRC_batch1and2_bcorrected_TPM_count.txt.gz` — batch-corrected **TPM**, 26,426 HGNC symbols, columns sum to 10⁶ |
| Publication | Manoharan *et al.*, *Sci Rep* 2026, [doi:10.1038/s41598-026-43687-2](https://doi.org/10.1038/s41598-026-43687-2) (PMID 41803264) |

**Independence from GSE50760 — verified on five axes:** different country (Singapore vs Korea),
institution (NUS/NUH vs Asan Medical Center), submission year (2025 vs 2013), sequencing
platform (HiSeq 4000 vs HiSeq 2000) and scientific purpose (intron-retention neoantigens vs
prognostic signature). Patient identifiers use unrelated schemes (`CV0xx` / `CRC2xxx` vs
`AMC_x`) and the GSM accession ranges cannot overlap. **Decision: GO.**

### Method, and how the design difference was handled

The validation cohort supplies **TPM, not raw counts**, so DESeq2's negative-binomial model does
not apply and was not used. The paired structure was used directly:
`delta = log2(TPM_tumour + 1) − log2(TPM_normal + 1)` per patient per gene. The three patients
with multiple tumour regions were averaged on the log scale so each patient contributes exactly
one paired observation. Statistical support for the 10 pre-specified genes: one-sample Wilcoxon
signed-rank on the 34 per-patient deltas, BH-corrected across the 10 genes only.

**Pre-specification:** the validation set is the existing locked top 10, fixed before any
validation data were examined. No gene was added or removed on the basis of its result.

### Results

| | Value |
|---|---|
| Candidates reproducing in **direction** | **10 / 10** |
| Candidates significant at BH < 0.05 | **10 / 10** |
| Discovery DEGs matched by symbol in validation | 2,256 of 2,820 |
| Whole-signature direction agreement | **97.8%** (2,207 / 2,256) |
| — up-regulated genes | 96.0% (729 / 759) |
| — down-regulated genes | 98.7% (1,478 / 1,497) |
| Binomial test vs 50% | p < 2.2e−308 (underflow) |
| Spearman rho across the 2,256 shared DEGs | 0.768 |

| Gene | Discovery log2FC | Validation log2FC | Patients consistent (of 34) |
|---|---|---|---|
| KRT80 | +5.49 | +3.54 | 33 |
| ETV4 | +4.41 | +3.86 | 32 |
| **CDH3** | **+4.24** | **+4.15** | 33 |
| STC2 | +3.87 | +2.05 | 31 |
| CGREF1 | +2.83 | +2.33 | 33 |
| CA4 | −3.76 | −4.95 | 32 |
| MS4A12 | −4.08 | −5.76 | 31 |
| CLCA4 | −4.73 | −6.16 | 31 |
| TMIGD1 | −5.05 | −5.55 | 32 |
| **CA7** | **−5.06** | **−5.04** | 32 |

**Both lead candidates reproduce almost exactly.** Effect-size concordance, not a correlation
coefficient, is reported as the primary evidence; the Spearman rho is quoted only across the
2,256 shared DEGs, where it is a fair summary, and never across the 10 pre-selected extremes.

Files: `results/validation/` — `GSE292858_sample_metadata.csv`,
`GSE292858_validation_all_genes.csv`, `candidate_validation_table.csv`,
`discovery_DEG_validation_concordance.csv`, `06_validation_summary.txt`.

---

## 7C. Candidate evidence matrix (Figure 20)

Nine criteria, each a **categorical** call (Strong / Moderate / Weak / None) from an explicit
rule printed in `08_workflow_candidate_prioritization.R`. **No composite numerical score is
computed**: the evidence types are not commensurable, and averaging them would conceal the
central trade-off (the best-supported structural candidate moves in the pharmacologically
inconvenient direction).

Structural evidence was retrieved live from **UniProtKB** and the **RCSB PDB Data API**, and
literature support from **NCBI PubMed E-utilities**, then cached to `results/target/` so the
figure is reproducible without re-querying. Ligand counting excludes crystallisation additives,
buffers, ions and sugars (48-entry blocklist) and requires MW > 150 Da, so "ligand-bound" means
a genuinely drug-like molecule.

| Gene | PDB entries | with drug-like ligand | Best resolution | PubMed CRC papers |
|---|---|---|---|---|
| **CA7** | 11 | **10** | **1.10 Å** | 10 |
| CA4 | 10 | 9 | 1.72 Å | 17 |
| **CDH3** | 19 | 3 | 1.40 Å | 22 |
| STC2 | 4 | 0 | 3.06 Å | 27 |
| ETV4 | 3 | 0 | 1.05 Å | 35 |
| TMIGD1 | 1 | 0 | 1.90 Å | 4 |
| KRT80 / CGREF1 / MS4A12 / CLCA4 | 0 | 0 | — | 9 / 2 / 9 / 23 |

Files: `results/target/structural_evidence.csv`, `literature_evidence.csv`,
`candidate_evidence_matrix.csv`.

---

## 8. Limitations / observations log

**L1 — Patient pairing is absent from the supplied metadata.**
`coldata.tsv` contains only a `condition` column. The paired structure had to be recovered
from the GEO sample titles. Whether to model it (`~ patient + condition`) is a design decision
that must be made deliberately, not silently.

**L2 — GSM1228186 (patient AMC_5, labelled "cancer") does not behave like a tumour sample.**
Observed in Phase 1 exploratory analysis on log2-CPM of 19,089 expressed genes:
- Pearson r with its own matched normal GSM1228204 = **0.997**. For comparison, the highest
  normal-vs-normal correlation between different patients is 0.985 and the highest
  tumour-vs-tumour correlation is 0.944.
- On PCA, PC1 (50.7% of variance) separates tumour from normal. All normals sit at PC1 ≈ −40
  to −51. The other tumours sit at PC1 ≈ +65 to +90. GSM1228186 sits at PC1 = **−40.6**,
  i.e. inside the normal cluster, next to its own matched normal (PC1 = −40.7).
- The raw count vectors are NOT identical (11,994 / 39,376 genes share an identical value,
  and library sizes differ: 22.9 M vs 35.2 M), so this is not a simple file-duplication error.
Possible explanations include very low tumour cellularity in that biopsy, or a sample handling
error in the original study. Not resolvable from the data alone. **No sample has been removed.**

**L3 — GSM1228189 (patient AMC_8, "cancer") is intermediate.**
PC1 = −12.3, between the tumour and normal clusters. Less extreme than L2 but noted.

**L4 — Analysis environment.** RESOLVED. R 4.6.1 + Bioconductor 3.23 installed locally
(see Software table). Two dependencies (`KEGGREST`, `GO.db`) failed on the first pass and had
to be installed explicitly before `clusterProfiler`, `DOSE` and `enrichplot` would build; noted
here because anyone reproducing the environment may hit the same order-of-installation issue.

**L5 — Library-size range.** Total counts per sample range from 12.6 M (GSM1228203) to
35.2 M (GSM1228204), a 2.8× spread. Within normal range for RNA-seq and handled by DESeq2's
median-of-ratios size factors, but noted because GSM1228203 is noticeably the shallowest.

**L6 — Mitochondrial content.** The most highly expressed features are a small block of
low-numbered Entrez IDs (4508–4550 range) consistent with mitochondrially encoded genes,
together accounting for a large share of reads. To be confirmed against `org.Hs.eg.db` during
annotation; relevant because high mitochondrial fraction can differ between tissue types.

**L7 — Sample size.** Six biological replicates per group. Adequate for DESeq2 but modest;
limits power for genes with low counts and high dispersion.

**L8 — Subset, not the full series.** The liver-metastasis arm of GSE50760 and 12 of the 18
patients are not in our file, so no conclusions about metastasis can be drawn.

**L9 — The padj-ranked top 10 is dominated by immunoglobulin segments and is 9/10
down-regulated.** Four of the ten (IGHV3-16, IGHV3-13, IGHV3-6, IGHV1-3) are immunoglobulin
heavy-chain **variable segments**. These are somatically rearranged and hypermutated in B/plasma
cells, so their read counts reflect the size and clonal composition of the plasma-cell
infiltrate in each biopsy rather than regulated gene expression in epithelial cells; the V
segments are also highly similar to one another, which makes read assignment between them
unreliable. Normal colonic mucosa is rich in plasma cells and tumour tissue is not, which is
the most likely explanation for the signal. A fifth entry, CLCA4-AS1, is an antisense lncRNA
with no protein product. Only 5 of the 10 (CA7, TMIGD1, CLCA4, CA4, KRT80) are conventional
protein-coding genes. This directly affects Phase 8 and is why the ranking rule was revisited.

**L11 — The strongest down-regulated enrichment signal is a tissue-composition effect, not
tumour-cell biology.** The most significant down-regulated GO terms and many KEGG pathways are
adaptive-immune processes (B-cell mediated immunity padj 6e−31 in ORA, NES −2.99 in GSEA;
"Intestinal immune network for IgA production" padj 7e−07). Normal colonic mucosa contains
gut-associated lymphoid tissue and a dense plasma-cell population that produces secretory IgA;
tumour tissue has a different immune composition. Because bulk RNA-seq measures whatever cells
are in the biopsy, this signal most plausibly reflects **how much lymphoid tissue was sampled**
rather than a change in gene regulation inside epithelial cells. It is the same phenomenon that
put four IGHV genes at the top of the DEG list (L9). This cannot be resolved without cell-type
deconvolution or single-cell data, neither of which is in scope. The interpretation in this
report therefore rests on the **non-immune** component of the down signal (95 of 132 GO terms;
32 of 50 KEGG pathways), which reflects loss of differentiated colonocyte function.

**L12 — "Neuroactive ligand-receptor interaction" should not be over-interpreted.** It is the
single most significant down-regulated KEGG pathway (padj 1.5e−11, 60 genes), but it is a very
large, heterogeneous catch-all containing hundreds of GPCRs from unrelated tissues. It is a
well-known frequent false-positive in tissue-comparison studies and is not treated as a finding
here.

**L13 — GSEA returned 1,661 significant gene sets**, which is far too many to interpret
individually and includes extensive parent/child redundancy (e.g. seven overlapping
ribosome-biogenesis terms in the top 10). Only the leading themes are reported. Unlike the ORA
results, the GSEA output was not redundancy-filtered.

**L14 — GSEA p-values are at the resolution floor.** The strongest sets share an identical
adjusted p-value of 2.83e−09, so they cannot be rank-ordered by significance; NES is used
instead.

**L15 — The UniProt screen used in Phase 5 was described incorrectly at first.** Absence of a
UniProt cross-reference in `org.Hs.eg.db` was initially written up as identifying genes with
"no protein product". That is not what it establishes — it is an annotation-coverage
observation, not a biotype call. Wording corrected in §4 and in `03_deg_visualization.R`;
authoritative biotypes added in §6A. On audit the screen made no consequential error (its one
top-10-relevant exclusion, CLCA4-AS1, is genuinely ncRNA), but the original claim was
overstated and is recorded here as a methodological correction rather than deleted.

**L16 — The recommended primary target is down-regulated.** CA7 is lost in tumour tissue and
the literature treats it as tumour-suppressive in colorectal tissue, so a docking study
against it cannot be presented as therapeutic inhibition. See §7 for the two defensible
framings. This is the single biggest weakness of the target selection and should be stated
openly in the Discussion rather than glossed over.

**L17 — One supporting publication is not independent.** The CA2/CA7/ITM2C early-detection
signature paper used GSE50760 as an input dataset, i.e. the same data we analysed. It cannot
be cited as external validation of our CA7 result.

**L18 — No experimental structure exists for half the top 10.** CLCA4, MS4A12, KRT80 and
CGREF1 have zero PDB entries; TMIGD1's single entry (8CD3) is a Scribble PDZ domain bound to a
TMIGD1 peptide rather than a structure of TMIGD1 itself. AlphaFold v6 models exist for all
ten, but an unvalidated predicted model is a weak basis for defining a docking pocket, which
is why none of these five was recommended.

**L19 — Target selection was constrained by the top-10 rule, by design.** MMP7 (log2FC +4.09,
padj 1.1e−06), a zinc metalloproteinase with abundant ligand-bound structures and a canonical
Wnt-target role in CRC, ranks 6th among up-regulated genes and therefore falls outside the
locked top 10. It was not substituted in. Worth noting in the Discussion as a candidate a
less restrictive ranking rule would have surfaced.

**L20 — The validation cohort supplies batch-corrected TPM, not raw counts.** DESeq2 could not
be applied, so a paired log2(TPM+1) difference was used instead. Batch correction can compress
genuine between-sample variation, so validation effect sizes are approximate and not directly
interchangeable with the DESeq2 estimates. Direction and consistency are the robust readouts.

**L21 — Validation confirms transcription only.** Reproducing a gene's expression change in a
second cohort says nothing about protein abundance, causality, or therapeutic value. Both
cohorts are bulk tissue, so both carry the tissue-composition caveat of L11 — reproducing a
composition effect in a second cohort does not convert it into tumour-cell-intrinsic biology.

**L22 — Only 6 of the 10 candidates belong to any enriched pathway.** Verified against the full
unsimplified GO BP result (404 down / 222 up terms) plus KEGG:
- members of a displayed programme: CA4, CA7, CDH3, CLCA4, ETV4, KRT80
- enriched only in an undisplayed theme: STC2 (decidualization, female pregnancy — GO
  annotations of little relevance to colon)
- **members of no enriched GO or KEGG term at all: CGREF1, MS4A12, TMIGD1**

MS4A12 and TMIGD1 are among the most colon-restricted genes in the genome and are sparsely
annotated for exactly that reason. Candidates were ranked on differential expression, not
pathway membership, so this reflects **annotation coverage, not absence of biology**. It is
recorded because a reader will otherwise ask why the strongest DEGs are missing from Figure 19.

**L23 — PubMed co-citation count is a crude literature proxy.** It rewards well-studied genes
and penalises novel ones. CA7's "Weak" literature call means it is understudied, not that
evidence contradicts it.

**L24 — The evidence-matrix thresholds are a judgement call.** The banding rules are printed in
`08_workflow_candidate_prioritization.R` so a reader can disagree with a specific boundary and
see precisely what would change. This is why no composite score is reported.

**L25 — Prioritisation is not therapeutic validation, and docking will not change that.**
Figure 20 ranks how well each candidate is supported by available evidence. Establishing a
therapeutic target requires functional and pharmacological experiments not performed here.
Docking output, when generated, is a **structural hypothesis and never evidence of efficacy**.
The direction problem for CA7 (L16) is unchanged by the validation result: reproducing that CA7
is lost in tumour reinforces it as a biomarker, and does **not** make inhibiting it therapeutic.

**L10 — GSM1228186 is confirmed normal-like on the DEG signature itself.** In Figure 6 it
clusters with the normal samples across the top 30 DEGs, not only on genome-wide PCA. Since
the paired design tests tumour-vs-normal *within* each patient, this patient contributes a
near-null contrast and therefore reduces power rather than creating false positives.

---

### Limitations added by the structure-based stages (see §9)

The MD-stage limitations, ordered by how much they constrain the conclusions. The docking-stage
limitations are logged separately as **D-L1 to D-L19** in `DOCKING_RECORD.md`.

**L26 — The ligand's zinc-binding group is parameterised by a sulfoximine analogy.** CGenFF has
no atom type for a sulfonamidate anion. Given the deprotonated sulfonamide it typed the group as
a **sulfoximine** (S=N, sp2 nitrogen) and reported penalties of **156.5 (parameter) / 110.0
(charge)** against its own threshold of 50 for *"poor analogy … mandate extensive
validation/optimization"*. The worst terms are borrowed from an amidinium and an aryl imine.
**The ligand's internal geometry around the zinc-binding group is therefore not trustworthy.**
The Zn–N distance is better founded, being governed by non-bonded terms. The parameters were
**not** hand-edited to reduce the penalty. Note the trade-off: the earlier neutral build had
acceptable penalties (45.0 / 37.7) but was the wrong chemical species; the anionic build was
chosen because net charge dominates the interaction with a non-bonded metal.

**L27 — Zn²⁺ was modelled as a non-bonded ion.** A +2 point charge with Lennard-Jones parameters
and **no bonded terms** to His94/96/119 or to the ligand. Nothing in the force field enforces
tetrahedral geometry or a coordination number. Consequences: the observed shell sits ~0.28 Å
longer than the crystallographic 1.94 Å; charge transfer is absent; and — the one that matters
most — **a −1 ligand beside an unshielded +2 point charge is strongly attracted for electrostatic
reasons alone**, so the perfect 100 % coordination and the 87.9 % burial are partly artefacts of
the charge model rather than evidence about the pose. A bonded model (MCPB.py, ZAFF, dummy atoms)
would reproduce the geometry better but is not generated automatically, requires QM work, and
would *impose* the coordination the simulation is meant to *test*.

**L28 — One trajectory, 6 ns.** Enough to show the assembled system is numerically stable. Not
enough for binding, affinity, residence time, unbinding or its absence, converged RMSF, or any
equilibrium property. With a single replica, real behaviour cannot be distinguished from one
trajectory's luck. Frame spacing is 100 ps, which further limits time resolution. **RMSF in
particular is not converged at 6 ns** and is reported as indicative only.

**L29 — The MD starting pose comes from a partially validated docking protocol.** The J8I
redocking reproduced the zinc head group (0.785 Å) but not the flexible tail, giving 4.12 Å
whole-ligand against a ≤ 2 Å criterion. MD does not repair this. A stable trajectory shows that
*this pose* is stable under *this force field*, not that it is the correct pose.

**L30 — The simulation is of (R)-chlorthalidone; the drug is a racemate.** Chlorthalidone has one
stereocentre (the carbinol carbon) and the docked pose is the R enantiomer. Simulating a single
enantiomer is normal practice, but the result speaks for that enantiomer only.

**L31 — All crystallographic waters were removed and the system re-solvated.** In carbonic
anhydrases the zinc-bound water/hydroxide is mechanistically central, so this is a real
simplification rather than a neutral choice.

**L32 — Smaller modelling choices that are assumptions, not measurements.** 13 alternate
side-chain conformations in 8Q3U were resolved to altloc A (occupancies tied at 0.45–0.50, none
within 8 Å of the zinc); Glu106 and Asp10 were modelled ionised at pH 7, standard but assumed;
and the receptor remains the engineered C185S/C219S His₆-tagged construct.

**L33 — Two analysis bugs were found and corrected during the MD stage, and are recorded because
both produced plausible-looking wrong numbers.** (i) Each 1 ns chunk restarts its clock at t = 0,
so naive concatenation of the six `.xtc` files reported a **6.6 ns** trajectory and double-counted
the five chunk boundaries; corrected to 61 frames spanning 0–6.0 ns, and every figure and table
uses the corrected set. (ii) Re-seeking a trajectory frame silently discards an applied
structural alignment, which made a pose-displacement table read ~15 Å of periodic-box drift
instead of ~1 Å of motion relative to the protein; caught because it contradicted the alignment
routine's own reported RMSD.

---

## 9. Structure-based follow-on — docking and molecular dynamics

Added 2026-08-19. Everything before this section concerns the RNA-seq analysis and is
unchanged. This section records what happened after target selection, so the record reflects the
whole project; the detailed logs live in their own files and are not duplicated here:

| Stage | Full record |
|---|---|
| Docking | `02_Docking\DOCKING_RECORD.md` |
| MD | `03_Molecular_Dynamics\MD_FINAL_REPORT.md` |
| MD run log, CHARMM-GUI log, ligand-protonation history | `03_Molecular_Dynamics\MD_RUN_LOG.md`, `CHARMMGUI_RECORD.md`, `LIGAND_PROTONATION_HISTORY.md` |

**The RNA-seq analysis, the notebook and Figures 1–20 were not modified by any of this.**

### 9.1 Docking — summary of what carried into MD

Target **CA7**, structure **PDB 8Q3U** (X-ray 1.10 Å, chain A + catalytic Zn²⁺). Receptor
prepared by removing the co-crystallised ligand J8I, glycerol and all waters while retaining
the zinc: 4,219 atoms, verified against RCSB atom counts and against the three UniProt-annotated
Zn²⁺-binding histidines.

- **Redocking validation was PARTIAL, not passed.** Plain AutoDock Vina failed at 10.07 Å.
  Diagnosis: a scoring failure, not a search failure — near-native poses were generated but
  ranked 5th–6th. A 2 × 2 control (Vina vs AutoDock4Zn × neutral vs anionic sulfonamide) showed
  that **only** AD4Zn *with* the anionic ligand recovered the binding mode, at 4.12 Å
  whole-ligand RMSD. The zinc-binding head group was reproduced (0.785 Å); the flexible tail
  was not (5.297 Å). The conventional ≤ 2 Å criterion set in advance was **not met**.
- **Screen of 20 ZINC20 compounds.** Geometry separated them perfectly (11/11 zinc-coordinating
  vs 0/9, no false positives); **affinity ranking did not** (7/11, no better than chance).
  Sulfisoxazole — a secondary sulfonamide that cannot form the anionic zinc bond — scored second
  best overall, which is why score alone was rejected as a selection criterion.
- **Selected candidate: chlorthalidone (ZINC000000057255)**, chosen on mechanism and geometry —
  primary sulfonamide, Zn–N 1.927 Å (crystallographic reference 1.94 Å), coordinating pose was
  rank 1 — with affinity used only as a secondary criterion. It is a **known**
  carbonic-anhydrase inhibitor, so recovering it is a coherence result, not a discovery.

### 9.2 MD system

| | |
|---|---|
| Contents | CA7 chain A (259 residues, 4–262) + real Zn²⁺ + chlorthalidone + 12,379 TIP3P waters + 0.15 M NaCl (34 Na⁺ / 34 Cl⁻) |
| Total atoms | **41,271** |
| Box | 76 × 76 × 76 Å cubic; 408.4 nm³ after NPT |
| Force fields | CHARMM36m (protein) + CGenFF (ligand) + TIP3P |
| Ligand | anionic sulfonamide, `RESI LIG −1.000`, 22 heavy + 10 H + one halogen virtual site |
| Zinc | real Zn²⁺, CHARMM `ZN2`, **non-bonded ion** |
| Built by | CHARMM-GUI jobs **8707215842** (ligand) and **8707261082** (system) |

The docked pose was carried into MD **without alteration** — every heavy-atom and polar-hydrogen
coordinate identical to the AutoDock4Zn output (verified to 0.000000 Å), with only bond orders,
the −1 formal charge and the missing non-polar hydrogens restored. Histidine tautomers were set
to match the crystallographic coordination: **His94 HSD, His96 HSD, His119 HSE**.

### 9.3 MD protocol

Minimisation (steepest descent) → **125 ps NVT** at 310 K, restrained → **250 ps NPT** at 1 bar,
restrained → **6 × 1 ns unrestrained NPT production** at 310 K / 1 bar, 2 fs timestep, PME,
1.2 nm cutoffs, LINCS on bonds to hydrogen. GROMACS 2026.3 (CUDA) on a GTX 1650.

The NPT equilibration stage is **not** part of CHARMM-GUI's generated protocol and was added
because NVT finished at −1094 ± 14 bar — the solvator's box was under tension by ~5 % in volume.
It brought the pressure to −34 bar and the box from 439 to 409 nm³; production then ran at
+2.1 ± 5.3 bar. Without it, the opening of "production" would have been box relaxation rather
than sampling.

The run was stopped after chunk 6 of a planned 10 by decision of the project owner. Every chunk
is a full 1 ns segment at identical settings, so the trajectory is 6 ns of valid production.

### 9.4 MD results

| Observable | Result over 6 ns |
|---|---|
| Zn — sulfonamide N | **2.214 ± 0.065 Å**, never above 2.424 |
| Zinc coordination number (< 2.6 Å) | **4 in 100 % of frames** |
| Protein backbone RMSD | mean **0.94 Å**, max 1.27 |
| Ligand heavy-atom RMSD (protein-fitted) | mean **1.55 Å**, max 2.04 |
| Radius of gyration | 17.77 ± 0.05 Å — no expansion |
| Cα RMSF | mean 0.63 Å; max 1.89 Å at the C-terminus |
| Thr199 — nearest ligand N/O | 2.85 ± 0.10 Å |
| Active-site contacts (10 residues) | **all maintained in 100 % of frames** |
| Ligand surface buried (SASA) | **87.9 ± 1.6 %** |
| Buried interface area | **320.4 ± 6.4 Å²**, trend −0.8 Å²/ns |

Displacement from production start to the 6 ns frame: protein Cα 1.114 Å, ligand heavy atoms
1.594 Å, **Zn²⁺ 0.538 Å**, zinc histidine side chains **0.681 Å**, Thr199 **0.651 Å** — the
active site moved *less* than the protein as a whole. The ligand's 1.59 Å is dominated by the
distal ring; the sulfonamide head stayed anchored on the metal.

**MD figure log** (`03_Molecular_Dynamics\results\`, all 300 dpi, limitations printed on each figure):

| Figure | Shows |
|---|---|
| M1 | Zn–ligand and Zn–His distances vs time |
| M2 | protein-backbone and ligand RMSD |
| M3 | per-residue Cα RMSF |
| M4 | four-panel stability summary |
| M5 | four-panel SASA summary |
| M6 | the 6 ns pose in the active site |
| M7 | production start vs 6 ns, same view |
| M8 | pocket surface — the ligand enclosed |

PyMOL session: `03_Molecular_Dynamics\results\final_pose\CA7_chlorthalidone_MD_final.pse`.

### 9.5 Two build failures, kept because they were caught by file audit

1. **Ligand Reader renamed the ligand atoms** (`S` vs `S1`), so topology and coordinates
   disagreed and the CHARMM-GUI PDB reader died with *"4 COORDINATES ARE STILL UNDEFINED"*.
   Fixed by letting Solution Builder run CGenFF itself, so both are generated in one pass.
2. **The ligand came back NEUTRAL** in the first successful build (`RESI LIG 0.000`, two
   hydrogens on the sulfonamide N). Root cause: **MOL2 cannot express a formal charge** — its
   charge column is a *partial* charge. The SDF written alongside it carried
   `M  CHG  1  22  -1` correctly throughout. Caught by auditing the built PSF and RTF, not the
   web interface — the same discipline that caught the Dockey ligand substitution during
   docking. Rebuilt from SMILES/SDF; only one energy minimisation was ever run on the neutral
   system and its data was deleted.

> **Generalisable lesson: never hand a charged ligand to a parameteriser as MOL2.** Use SMILES
> or SDF, and check the `RESI` line before doing anything else.

### 9.6 What the MD may and may not be used to claim

**Usable wording:**

> A 6 ns molecular-dynamics simulation was performed on the docked CA7–chlorthalidone complex to
> evaluate the structural stability of the predicted binding mode under CHARMM36m/CGenFF with
> explicit solvent. The complex remained intact, the protein fold was stable, and the zinc
> coordination and canonical active-site contacts were maintained throughout. The simulation is a
> technical stability assessment of the modelled complex; it does not measure binding affinity
> and does not constitute evidence of binding or inhibition.

**Not usable:** that MD confirms binding or inhibition; any free-energy or affinity statement;
that the zinc coordination was accurately reproduced; that 87.9 % burial implies tight binding;
that chlorthalidone is a novel CA7 inhibitor; or any therapeutic framing for colorectal cancer.

**L16 is unchanged by every result above.** CA7 is **down-regulated** in colorectal tumour.
Nothing in the docking or the MD makes inhibiting it a therapeutic strategy; the framing remains
biomarker / CA isoform-selectivity.
