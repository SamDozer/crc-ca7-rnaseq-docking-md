# Report data check

Every number quoted in the final report, re-derived from the result files by
`01_RNAseq/scripts/10_verify_report_numbers.py` rather than copied from
an earlier draft. Run that script to regenerate this table.

## Two places where the brief and the files disagreed

**1. Docking box size — both values are correct, for different stages.**
The brief gives 22 x 22 x 22 A. The plain-Vina redocking runs in Dockey did use a
22 A box (Dockey takes the size in angstrom directly). The AutoDock4Zn screen used
an AutoGrid map of **58 x 58 x 58 points at 0.375 A spacing = 21.75 A**, read from
`results/screen/grid/CA7_screen.gpf`. The report states each value where it applies
rather than rounding one into the other.

**2. Exhaustiveness values.** The brief lists 16, 64 and 100. The project record
documents the escalation *to* 100 across Dockey runs 1-4 and gives the exact
settings only for run 4 (exhaustiveness 100, seed 5678, 20 modes, 8 CPUs, energy
range 4.00). The intermediate values are not recorded, so the report says
exhaustiveness was raised across successive runs to a maximum of 100 and does not
quote 16 or 64 as if they were logged.

**Note on the three decoys.** propranolol, caffeine and diazepam have **no
sulfonamide nitrogen**, so no Zn-N distance exists to measure. They are counted as
non-coordinating, which is a stronger negative than a long distance would be.

## Verified values

| Item | Value | Source |
|---|---|---|
| genes tested (rows in DESeq2_all_results.csv) | 19,089 | `results/DEG/DESeq2_all_results.csv` |
| FDR < 0.05 (no fold-change cut) | 5,038 | `recomputed from DESeq2_all_results.csv` |
| FDR < 0.05 AND |log2FC| >= 1 | 2,854 | `recomputed` |
|   up-regulated in tumour | 894 | `recomputed` |
|   down-regulated in tumour | 1,960 | `recomputed` |
| saved DEG files agree with recomputation | 2,854 / 894 / 1,960 | `DESeq2_significant/up/downregulated_DEGs.csv` |
| CA7 log2FC | -5.061 | `DESeq2_all_results.csv` |
| CA7 padj | 1.402e-12 | `DESeq2_all_results.csv` |
| locked top-10 panel | KRT80, ETV4, CDH3, STC2, CGREF1, CA4, MS4A12, CLCA4, TMIGD1, CA7 | `results/DEG/top10_DEGs.csv` |
| top-10 verified protein-coding | 10/10 | `top10_biotype_verification.csv` |
| compounds screened | 20 | `results/screen/final_screen_results.csv` |
| compounds with NO sulfonamide N (no distance measurable) | 3: propranolol, caffeine, diazepam | `final_screen_results.csv` |
|   none: Zn-N < 2.5 A | 0/3 | `final_screen_results.csv` |
|   primary sulfonamide: Zn-N < 2.5 A | 11/11 | `final_screen_results.csv` |
|   secondary sulfonamide: Zn-N < 2.5 A | 0/6 | `final_screen_results.csv` |
| primary sulfonamides coordinating | 11/11 | `final_screen_results.csv` |
| non-primary compounds coordinating | 0/9 | `final_screen_results.csv` |
| primary sulfonamides in the 11 best-scoring | 7/11 | `recomputed from final_screen_results.csv` |
| mean affinity, primary sulfonamides | -29.31 | `recomputed` |
| mean affinity, all others | -27.62 | `recomputed` |
| chlorthalidone ZINC ID | ZINC000000057255 | `final_screen_results.csv` |
| chlorthalidone AD4Zn score | -30.906 | `final_screen_results.csv` |
| chlorthalidone Zn-N | 1.927 A | `final_screen_results.csv` |
| chlorthalidone pose rank | 1 | `final_screen_results.csv` |
| chlorthalidone affinity rank of 20 | 1 | `recomputed` |
| receptor atoms (CA7_docking_clean.pdb) | 4,219 (4,218 protein + 1 Zn) | `structures/CA7_docking_clean.pdb` |
| grid points x spacing | 58x58x58 @ 0.375 A | `CA7_screen.gpf` |
| box side length | 21.75 A (22 A rounded) | `computed from the .gpf` |
| box centre | 19.409, 23.598, 3.367 | `CA7_screen.gpf` |
| MD build: ligand net charge is -1 (deprotonated sulfon | -1.0000 | `charmmgui_system_verification.csv` |
| MD build: salt is NaCl, not CHARMM-GUI's default KCl | POT 0   SOD 34   CLA 34 | `charmmgui_system_verification.csv` |
| MD build: Zn - sulfonamide N distance survived solvati | 1.927 A  (docked 1.927 A) | `charmmgui_system_verification.csv` |
| MD build: all three zinc histidines still coordinating | HSD94 NE2 1.996 A; HSD96 NE2 2.032 A; HS | `charmmgui_system_verification.csv` |
| MD build: no ion parked in the catalytic zinc site (>  | nearest ion SOD34 at 22.14 A | `charmmgui_system_verification.csv` |
| MD frames analysed | 61 (0-6.0 ns, 100 ps spacing) | `results/md_distances.csv` |
| MD Zn-N mean +/- sd | 2.214 +/- 0.065 A | `md_distances.csv` |
| MD Zn-N max | 2.424 A | `md_distances.csv` |
| MD frames 4-coordinate | 61/61 | `md_distances.csv` |
| MD Thr199 contact mean | 2.849 +/- 0.101 A | `md_distances.csv` |
| MD backbone RMSD mean / max | 0.94 / 1.27 A | `results/md_rmsd.csv` |
| MD ligand RMSD mean / max | 1.55 / 2.04 A | `results/md_rmsd.csv` |
| MD ligand surface buried | 87.9 +/- 1.6 % | `results/md_sasa.csv` |
| MD buried interface area | 320.4 +/- 6.4 A^2 | `results/md_sasa.csv` |
| MD Ca RMSF mean / max | 0.63 / 1.89 A (res 262) | `results/md_rmsf.csv` |
| MD ligand RESI charge | -1.000 | `charmm-gui-8707261082/lig/lig.rtf` |
| CGenFF parameter penalty | 156.500 | `lig.rtf` |
| CGenFF charge penalty | 110.012 | `lig.rtf` |
