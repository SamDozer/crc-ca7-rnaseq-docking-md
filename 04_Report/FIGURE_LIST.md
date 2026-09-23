# Figure list

Every figure in the report, the image file it came from, and the script
that produced that image. Report numbering is independent of the original
script numbering: figures were renumbered 1-19 for the narrative, and the
source column is the authoritative link back to the analysis.

## Main figures

| Report | Title | Source image | Produced by |
|---|---|---|---|
| Figure 1 | Project workflow and candidate prioritisation | `01_RNAseq/figures/Figure_20_workflow_candidate_prioritization.png` | `01_RNAseq/scripts/08_workflow_candidate_prioritization.R` |
| Figure 2 | Principal component analysis of the twelve samples | `01_RNAseq/figures/Figure_03_PCA.png` | `01_RNAseq/scripts/01_data_prep_and_qc.R` |
| Figure 3 | Volcano plot of the differential-expression result | `01_RNAseq/figures/Figure_07_volcano.png` | `01_RNAseq/scripts/03_deg_visualization.R` |
| Figure 4 | Expression heatmap of the top differentially expressed genes | `01_RNAseq/figures/Figure_09_DEG_heatmap.png` | `01_RNAseq/scripts/03_deg_visualization.R` |
| Figure 5 | GO Biological Process enrichment, up-regulated genes | `01_RNAseq/figures/Figure_12_GO_BP_upregulated.png` | `01_RNAseq/scripts/04_enrichment_analysis.R` |
| Figure 6 | GO Biological Process enrichment, down-regulated genes | `01_RNAseq/figures/Figure_13_GO_BP_downregulated.png` | `01_RNAseq/scripts/04_enrichment_analysis.R` |
| Figure 7 | The locked ten-gene candidate panel | `01_RNAseq/figures/Figure_10_top10_DEGs.png` | `01_RNAseq/scripts/03_deg_visualization.R` |
| Figure 8 | Independent validation in a second cohort | `01_RNAseq/figures/Figure_18_independent_validation.png` | `01_RNAseq/scripts/06_independent_validation.R` |
| Figure 9 | J8I redocking under AutoDock4Zn: partial validation | `02_Docking/results/figures/Figure_D2_J8I_redocking_validation.png` | `02_Docking/scripts/21_pymol_D2_redocking.pml` |
| Figure 10 | Docking score across the twenty compounds | `02_Docking/results/figures/Figure_D5_docking_affinity_20_compounds.png` | `02_Docking/scripts/19_final_tables_and_figures.py` |
| Figure 11 | Zinc–nitrogen distance across the twenty compounds | `02_Docking/results/figures/Figure_D6_Zn_N_distance_20_compounds.png` | `02_Docking/scripts/19_final_tables_and_figures.py` |
| Figure 12 | Docking score against zinc coordination geometry | `02_Docking/results/figures/Figure_D7_affinity_vs_ZnN.png` | `02_Docking/scripts/19_final_tables_and_figures.py` |
| Figure 13 | Chlorthalidone in the CA7 active site (docked pose) | `02_Docking/results/figures/Figure_D3_final_candidate_binding_mode.png` | `02_Docking/scripts/23_pymol_D3_candidate.pml` |
| Figure 14 | Zinc coordination shell over the 6 ns trajectory | `03_Molecular_Dynamics/results/Figure_M1_zinc_coordination.png` | `03_Molecular_Dynamics/scripts/05_analyse_trajectory.py` |
| Figure 15 | Protein and ligand RMSD over the trajectory | `03_Molecular_Dynamics/results/Figure_M2_rmsd.png` | `03_Molecular_Dynamics/scripts/05_analyse_trajectory.py` |
| Figure 16 | Per-residue backbone flexibility | `03_Molecular_Dynamics/results/Figure_M3_rmsf.png` | `03_Molecular_Dynamics/scripts/05_analyse_trajectory.py` |
| Figure 17 | Solvent-accessible surface area of the complex | `03_Molecular_Dynamics/results/Figure_M5_sasa.png` | `03_Molecular_Dynamics/scripts/06_sasa_analysis.py` |
| Figure 18 | The ligand enclosed in the pocket at 6 ns | `03_Molecular_Dynamics/results/Figure_M8_pocket_surface.png` | `03_Molecular_Dynamics/scripts/08_pymol_md_final.pml` |
| Figure 19 | Start versus end of the trajectory, same view | `03_Molecular_Dynamics/results/Figure_M7_pose_overlay.png` | `03_Molecular_Dynamics/scripts/08_pymol_md_final.pml` |

## Supplementary figures

| Report | Title | Source image(s) |
|---|---|---|
| Figure S1 | Library sizes and normalisation check | `01_RNAseq/figures/Figure_01_library_size.png`<br>`01_RNAseq/figures/Figure_02_normalisation_check.png` |
| Figure S2 | Dispersion estimates and p-value histogram | `01_RNAseq/figures/Figure_05_dispersion_estimates.png`<br>`01_RNAseq/figures/Figure_06_pvalue_histogram.png` |
| Figure S3 | KEGG pathway enrichment, up and down | `01_RNAseq/figures/Figure_14_KEGG_upregulated.png`<br>`01_RNAseq/figures/Figure_15_KEGG_downregulated.png` |
| Figure S4 | Gene set enrichment analysis | `01_RNAseq/figures/Figure_16_GSEA_NES.png` |
| Figure S5 | Measured active-site contacts of the docked pose | `02_Docking/results/figures/Figure_D4_final_candidate_2D_interactions.png` |
| Figure S6 | Pose rank versus zinc coordination, and screen summary | `02_Docking/results/figures/Figure_D8_pose_rank_vs_Zn_coordination.png`<br>`02_Docking/results/figures/Figure_D9_screen_summary.png` |
| Figure S7 | Molecular-dynamics stability summary panel | `03_Molecular_Dynamics/results/Figure_M4_summary.png` |

## Figures deliberately not used in the main text

`Figure_D2_screen_results.png` and `Figure_D1_redocking_validation.png` in
`02_Docking/figures/` are superseded early drafts. The `_raw_*.png`
files in `results/figures/` are un-annotated PyMOL renders kept as intermediates.
