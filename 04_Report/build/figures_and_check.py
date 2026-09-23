# -*- coding: utf-8 -*-
"""
figures_and_check.py — writes FIGURE_LIST.md and REPORT_DATA_CHECK.md.

FIGURE_LIST maps every report figure number to the actual source image and the
script that produced it. REPORT_DATA_CHECK lists every number quoted in the report
with the file it was read from, including the two places where the brief for the
report disagreed with the project files.
"""
import csv
import os

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

OUT = os.path.join(REPO_ROOT, "04_Report")
RNA = os.path.join(REPO_ROOT, "01_RNAseq")
DOCK = os.path.join(REPO_ROOT, "02_Docking")
MDP = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
os.makedirs(OUT, exist_ok=True)

R = os.path.join(RNA, "figures")
D = os.path.join(DOCK, "results", "figures")
M = os.path.join(MDP, "results")

# (report_no, short title, absolute source path, producing script)
FIGS = [
    (1,  "Project workflow and candidate prioritisation",
     os.path.join(R, "Figure_20_workflow_candidate_prioritization.png"),
     "01_RNAseq/scripts/08_workflow_candidate_prioritization.R"),
    (2,  "Principal component analysis of the twelve samples",
     os.path.join(R, "Figure_03_PCA.png"),
     "01_RNAseq/scripts/01_data_prep_and_qc.R"),
    (3,  "Volcano plot of the differential-expression result",
     os.path.join(R, "Figure_07_volcano.png"),
     "01_RNAseq/scripts/03_deg_visualization.R"),
    (4,  "Expression heatmap of the top differentially expressed genes",
     os.path.join(R, "Figure_09_DEG_heatmap.png"),
     "01_RNAseq/scripts/03_deg_visualization.R"),
    (5,  "GO Biological Process enrichment, up-regulated genes",
     os.path.join(R, "Figure_12_GO_BP_upregulated.png"),
     "01_RNAseq/scripts/04_enrichment_analysis.R"),
    (6,  "GO Biological Process enrichment, down-regulated genes",
     os.path.join(R, "Figure_13_GO_BP_downregulated.png"),
     "01_RNAseq/scripts/04_enrichment_analysis.R"),
    (7,  "The locked ten-gene candidate panel",
     os.path.join(R, "Figure_10_top10_DEGs.png"),
     "01_RNAseq/scripts/03_deg_visualization.R"),
    (8,  "Independent validation in a second cohort",
     os.path.join(R, "Figure_18_independent_validation.png"),
     "01_RNAseq/scripts/06_independent_validation.R"),
    (9,  "J8I redocking under AutoDock4Zn: partial validation",
     os.path.join(D, "Figure_D2_J8I_redocking_validation.png"),
     "02_Docking/scripts/21_pymol_D2_redocking.pml"),
    (10, "Docking score across the twenty compounds",
     os.path.join(D, "Figure_D5_docking_affinity_20_compounds.png"),
     "02_Docking/scripts/19_final_tables_and_figures.py"),
    (11, "Zinc–nitrogen distance across the twenty compounds",
     os.path.join(D, "Figure_D6_Zn_N_distance_20_compounds.png"),
     "02_Docking/scripts/19_final_tables_and_figures.py"),
    (12, "Docking score against zinc coordination geometry",
     os.path.join(D, "Figure_D7_affinity_vs_ZnN.png"),
     "02_Docking/scripts/19_final_tables_and_figures.py"),
    (13, "Chlorthalidone in the CA7 active site (docked pose)",
     os.path.join(D, "Figure_D3_final_candidate_binding_mode.png"),
     "02_Docking/scripts/23_pymol_D3_candidate.pml"),
    (14, "Zinc coordination shell over the 6 ns trajectory",
     os.path.join(M, "Figure_M1_zinc_coordination.png"),
     "03_Molecular_Dynamics/scripts/05_analyse_trajectory.py"),
    (15, "Protein and ligand RMSD over the trajectory",
     os.path.join(M, "Figure_M2_rmsd.png"),
     "03_Molecular_Dynamics/scripts/05_analyse_trajectory.py"),
    (16, "Per-residue backbone flexibility",
     os.path.join(M, "Figure_M3_rmsf.png"),
     "03_Molecular_Dynamics/scripts/05_analyse_trajectory.py"),
    (17, "Solvent-accessible surface area of the complex",
     os.path.join(M, "Figure_M5_sasa.png"),
     "03_Molecular_Dynamics/scripts/06_sasa_analysis.py"),
    (18, "The ligand enclosed in the pocket at 6 ns",
     os.path.join(M, "Figure_M8_pocket_surface.png"),
     "03_Molecular_Dynamics/scripts/08_pymol_md_final.pml"),
    (19, "Start versus end of the trajectory, same view",
     os.path.join(M, "Figure_M7_pose_overlay.png"),
     "03_Molecular_Dynamics/scripts/08_pymol_md_final.pml"),
]

SUPP = [
    ("S1", "Library sizes and normalisation check",
     [os.path.join(R, "Figure_01_library_size.png"),
      os.path.join(R, "Figure_02_normalisation_check.png")]),
    ("S2", "Dispersion estimates and p-value histogram",
     [os.path.join(R, "Figure_05_dispersion_estimates.png"),
      os.path.join(R, "Figure_06_pvalue_histogram.png")]),
    ("S3", "KEGG pathway enrichment, up and down",
     [os.path.join(R, "Figure_14_KEGG_upregulated.png"),
      os.path.join(R, "Figure_15_KEGG_downregulated.png")]),
    ("S4", "Gene set enrichment analysis",
     [os.path.join(R, "Figure_16_GSEA_NES.png")]),
    ("S5", "Measured active-site contacts of the docked pose",
     [os.path.join(D, "Figure_D4_final_candidate_2D_interactions.png")]),
    ("S6", "Pose rank versus zinc coordination, and screen summary",
     [os.path.join(D, "Figure_D8_pose_rank_vs_Zn_coordination.png"),
      os.path.join(D, "Figure_D9_screen_summary.png")]),
    ("S7", "Molecular-dynamics stability summary panel",
     [os.path.join(M, "Figure_M4_summary.png")]),
]

missing = [p for _, _, p, _ in FIGS if not os.path.exists(p)]
missing += [p for _, _, ps in SUPP for p in ps if not os.path.exists(p)]
if missing:
    raise SystemExit("MISSING FIGURES:\n  " + "\n  ".join(missing))

with open(os.path.join(OUT, "FIGURE_LIST.md"), "w", encoding="utf-8") as fh:
    fh.write("# Figure list\n\n")
    fh.write("Every figure in the report, the image file it came from, and the script\n")
    fh.write("that produced that image. Report numbering is independent of the original\n")
    fh.write("script numbering: figures were renumbered 1-19 for the narrative, and the\n")
    fh.write("source column is the authoritative link back to the analysis.\n\n")
    fh.write("## Main figures\n\n")
    fh.write("| Report | Title | Source image | Produced by |\n|---|---|---|---|\n")
    for n, t, p, s in FIGS:
        rel = os.path.relpath(p, REPO_ROOT).replace("\\", "/")
        fh.write(f"| Figure {n} | {t} | `{rel}` | `{s}` |\n")
    fh.write("\n## Supplementary figures\n\n")
    fh.write("| Report | Title | Source image(s) |\n|---|---|---|\n")
    for n, t, ps in SUPP:
        rel = "<br>".join("`" + os.path.relpath(p, REPO_ROOT).replace("\\", "/") + "`"
                          for p in ps)
        fh.write(f"| Figure {n} | {t} | {rel} |\n")
    fh.write("\n## Figures deliberately not used in the main text\n\n")
    fh.write("`Figure_D2_screen_results.png` and `Figure_D1_redocking_validation.png` in\n")
    fh.write("`02_Docking/figures/` are superseded early drafts. The `_raw_*.png`\n")
    fh.write("files in `results/figures/` are un-annotated PyMOL renders kept as intermediates.\n")

print(f"wrote FIGURE_LIST.md  ({len(FIGS)} main + {len(SUPP)} supplementary)")

# ---------------------------------------------------------------- data check
src = os.path.join(RNA, "REPORT_DATA_CHECK.csv")
rows = list(csv.DictReader(open(src, encoding="utf-8")))

with open(os.path.join(OUT, "REPORT_DATA_CHECK.md"), "w", encoding="utf-8") as fh:
    fh.write("# Report data check\n\n")
    fh.write("Every number quoted in the final report, re-derived from the result files by\n")
    fh.write("`01_RNAseq/scripts/10_verify_report_numbers.py` rather than copied from\n")
    fh.write("an earlier draft. Run that script to regenerate this table.\n\n")
    fh.write("## Two places where the brief and the files disagreed\n\n")
    fh.write("**1. Docking box size — both values are correct, for different stages.**\n"
             "The brief gives 22 x 22 x 22 A. The plain-Vina redocking runs in Dockey did use a\n"
             "22 A box (Dockey takes the size in angstrom directly). The AutoDock4Zn screen used\n"
             "an AutoGrid map of **58 x 58 x 58 points at 0.375 A spacing = 21.75 A**, read from\n"
             "`results/screen/grid/CA7_screen.gpf`. The report states each value where it applies\n"
             "rather than rounding one into the other.\n\n")
    fh.write("**2. Exhaustiveness values.** The brief lists 16, 64 and 100. The project record\n"
             "documents the escalation *to* 100 across Dockey runs 1-4 and gives the exact\n"
             "settings only for run 4 (exhaustiveness 100, seed 5678, 20 modes, 8 CPUs, energy\n"
             "range 4.00). The intermediate values are not recorded, so the report says\n"
             "exhaustiveness was raised across successive runs to a maximum of 100 and does not\n"
             "quote 16 or 64 as if they were logged.\n\n")
    fh.write("**Note on the three decoys.** propranolol, caffeine and diazepam have **no\n"
             "sulfonamide nitrogen**, so no Zn-N distance exists to measure. They are counted as\n"
             "non-coordinating, which is a stronger negative than a long distance would be.\n\n")
    fh.write("## Verified values\n\n")
    fh.write("| Item | Value | Source |\n|---|---|---|\n")
    for r in rows:
        if r["status"] == "FLAG":
            continue
        fh.write(f"| {r['item']} | {r['value']} | `{r['source']}` |\n")

print(f"wrote REPORT_DATA_CHECK.md  ({sum(1 for r in rows if r['status']!='FLAG')} verified values)")
