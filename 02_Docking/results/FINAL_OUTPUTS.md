# FINAL OUTPUTS — CA7 docking project

Every path is relative to `02_Docking/`.
Nothing here was regenerated for presentation: all structures and numbers come
from the docking runs already performed.

---

## 1. START HERE

| File | What it is |
|---|---|
| `DOCKING_RECORD.md` | The full record — what was done, what failed, what was fixed, all numbers |
| `results/final_candidate/final_candidate_summary.txt` | The selected candidate, in plain language, with the selection logic |
| `results/screen/final_screen_results.csv` | The 20-compound screen, one row per compound — **load this in the notebook** |
| `03_Molecular_Dynamics\README_MD.md` | The MD stage — a **separate project**, built from the final candidate below |

---

## 2. THE SELECTED CANDIDATE — chlorthalidone (ZINC000000057255)

| File | Use |
|---|---|
| `results/final_candidate/CA7_ZINC000000057255_docked_complex.pdb` | **Open this in PyMOL.** CA7 + Zn²⁺ + docked ligand, actual docked coordinates |
| `results/final_candidate/ZINC000000057255_docked_ligand.pdb` | The ligand alone |
| `results/final_candidate/ZINC000000057255_best_pose.pdbqt` | The original docking output for the selected pose |
| `results/final_candidate/CA7_ZINC000000057255_final_pose.pse` | **PyMOL session** — reopen and rotate the exact Figure D3 view |
| `results/final_candidate/final_candidate_summary.txt` | Full write-up of the selection |
| `results/final_candidate/final_candidate_summary.csv` | Same values, machine-readable |
| `results/final_candidate/candidate_measured_contacts.csv` | Measured Zn / H-bond / hydrophobic contacts |

In the complex PDB: receptor is **chain A**, ligand is **resname LIG, chain B**.
PyMOL: `select lig, resn LIG` · `select zinc, elem ZN`

---

## 3. REDOCKING VALIDATION (J8I)

| File | Use |
|---|---|
| `results/redocking_validation/CA7_J8I_redocking_AD4Zn.pdb` | **Open this in PyMOL.** CA7 + Zn²⁺ + crystal J8I + docked J8I |
| `results/redocking_validation/J8I_crystal.pdb` | Crystallographic J8I alone |
| `results/redocking_validation/J8I_docked_AD4Zn.pdb` | AD4Zn docked J8I alone (rank 1) |
| `results/redocking_validation/J8I_docked_AD4Zn.pdbqt` | Docking output, selected pose |
| `results/redocking_validation/J8I_docked_AD4Zn_allposes.pdbqt` | All 20 docked poses |
| `results/redocking_validation/CA7_J8I_redocking_AD4Zn.pse` | PyMOL session for Figure D2 |

In the complex PDB: **chain C = crystallographic J8I**, **chain D = docked J8I**.
Both are in their true coordinate frames — **no superposition** — so the gap you
see is the real docking error.

> **This is a PARTIAL validation.** Zinc-binding head reproduced (head RMSD
> 0.785 Å, Zn–N 2.19 Å vs 1.942 Å experimental); flexible distal tail not
> reproduced (tail RMSD 5.297 Å; whole-ligand RMSD 4.120 Å).

---

## 4. FIGURES (all 300 dpi)

| File | Shows |
|---|---|
| `results/figures/Figure_D2_J8I_redocking_validation.png` / `.pdf` | Crystal vs docked J8I in CA7 — the partial validation |
| `results/figures/Figure_D3_final_candidate_binding_mode.png` / `.pdf` | Chlorthalidone in the CA7 zinc site |
| `results/figures/Figure_D4_final_candidate_2D_interactions.png` | Measured active-site contacts (distances only — see caveat below) |
| `results/figures/Figure_D5_docking_affinity_20_compounds.png` | Affinity, all 20 compounds |
| `results/figures/Figure_D6_Zn_N_distance_20_compounds.png` | Zn–N distance, all 20 compounds |
| `results/figures/Figure_D7_affinity_vs_ZnN.png` | Affinity vs Zn–N — the key comparison |
| `results/figures/Figure_D8_pose_rank_vs_Zn_coordination.png` | Was the correct pose the top-ranked pose? |
| `results/figures/Figure_D9_screen_summary.png` | Graphical summary of the whole screen |

**Figure D4 caveat:** PLIP was installed and attempted but failed on this system
(its Open Babel build lacks InChI support). D4 therefore reports **measured
distances only**, with the criteria printed on the figure. It is not a validated
interaction fingerprint and should not be described as one.

*Superseded:* `figures/Figure_D1_redocking_validation.png` and
`figures/Figure_D2_screen_results.png` are earlier drafts, kept for history.
Use the `results/figures/` versions.

---

## 5. RECEPTOR

| File | What it is |
|---|---|
| `structures/8Q3U.pdb`, `structures/8Q3U.cif` | Original deposition — **do not edit** |
| `structures/CA7_docking_clean.pdb` | Docking receptor: CA7 chain A + Zn²⁺, 4,219 atoms |
| `results/ad4zn/CA7_docking_clean.pdbqt` | Same, as PDBQT |
| `results/ad4zn/CA7_TZ.pdbqt` | **AD4Zn receptor** — adds 1 TZ zinc pseudo-atom |
| `results/screen/grid/CA7_TZ.pdbqt` | Copy used for the 20-compound screen |

---

## 6. AD4Zn GRIDS

| File | What it is |
|---|---|
| `results/screen/grid/CA7_screen.gpf` | **Grid parameter file for the screen** (union of all 20 ligand types) |
| `results/screen/grid/CA7_TZ.*.map` | 11 affinity maps (A, C, Cl, F, HD, N, NA, OA, S, e, d) |
| `results/screen/grid/CA7_screen.glg` | AutoGrid log |
| `results/screen/grid/AD4Zn.dat` | AutoDock4Zn force-field parameters |
| `results/ad4zn/CA7_TZ.gpf` + maps | Grids used for the J8I validation |
| `results/ad4zn_neutral/` | Neutral-ligand control grids and result |

Box for every run: centre **(19.409, 23.598, 3.367)**, 58³ points × 0.375 Å.

---

## 7. THE 20 COMPOUNDS

| File | What it is |
|---|---|
| `results/screen/compound_manifest.csv` | ZINC ID, SMILES, class, properties, provenance |
| `results/screen/ligand_prep_report.csv` | Preparation log |
| `results/screen/ligand_verification.csv` | **Pre-docking QC — all 20 passed** |
| `results/screen/ligands/<name>.pdbqt` | The 20 prepared ligands (docked as-is) |
| `results/screen/ligands/<name>.sdf` | 3D structures before PDBQT conversion |
| `results/screen/docked/<name>_docked.pdbqt` | **All poses for each compound** |
| `results/screen/docked/<name>.log` | Vina log per compound |
| `results/screen/screen_results.csv` | First-pass results table |
| `results/screen/final_screen_results.csv` | **Final table — use this one** |

Columns in `final_screen_results.csv`: `ZINC_ID, compound_name, class, role,
docking_affinity, best_pose_rank, n_poses, minimum_Zn_N_distance,
rank_of_min_Zn_N, top_pose_Zn_N, top_pose_coordinates, first_coordinating_rank,
first_coordinating_affinity, zinc_coordination_yes_no, selected_candidate_yes_no,
molecular_weight, smiles`

---

## 8. EARLIER RUNS (kept — they are part of the evidence)

| File | Why it matters |
|---|---|
| `results/J8I_neutral_directvina.pdbqt` / `.log` | Plain Vina, neutral ligand — **failed**, 10.07 Å |
| `results/J8I_anionic_directvina.pdbqt` / `.log` | Plain Vina, anionic ligand — **also failed**, 10.10 Å |
| `results/ad4zn_neutral/J8I_neutral_AD4Zn_out.pdbqt` | AD4Zn + neutral — **failed**, 10.07 Å |
| `results/ad4zn/J8I_anionic_AD4Zn_out.pdbqt` | AD4Zn + anionic — **worked**, 4.12 Å |
| `logs/pymol_transcript_2026-08-15.txt` | Original receptor-preparation session |

Together these are the 2 × 2 experiment showing **neither change alone was
sufficient** — both the AD4Zn force field and the anionic sulfonamide were required.

---

## 9. SCRIPTS (numbered in the order they were run)

| Script | Does |
|---|---|
| `01_receptor_preparation.pml` | 8Q3U → clean receptor (PyMOL) |
| `02_verify_receptor.pml` | Receptor checks (PyMOL) |
| `03_verify_clean_pdb.py` | Independent receptor verification |
| `04_diagnose_redocking.py` | Diagnosed the failed redocking |
| `05_make_anionic_sulfonamide_ligand.py` | First anionic ligand (superseded) |
| `05b_fix_anionic_columns.py` | Column-safe rebuild of the anionic ligand |
| `06_check_ligand_used.py` | **Caught Dockey re-preparing the ligand** |
| `07_controlled_redock.bat` | Controlled neutral vs anionic Vina runs |
| `08_score_all_poses.py` | Evaluates every pose, not just the top one |
| `09_pose_anatomy.py` | Splits pose error by molecular region |
| `10_summary_figure.py` | Early validation figure |
| `11_build_compound_manifest.py` | Built and verified the 20-compound set |
| `12_prepare_20_ligands.py` | SMILES → 3D → PDBQT for all 20 |
| `13_verify_20_ligands.py` | **Pre-docking QC on all 20** |
| `14_dock_20_compounds.bat` | The screen |
| `15_analyse_screen.py` | Screen analysis |
| `16_screen_figure.py` | Early screen figure |
| `17_export_structures.py` | Exported the presentation structures |
| `18_verify_exports.py` | **Confirmed exports kept the docked coordinates** |
| `19_final_tables_and_figures.py` | Final CSVs + Figures D5–D8 |
| `20_summary_figure_D9.py` | Figure D9 |
| `21_pymol_D2_redocking.pml` | Figure D2 render (PyMOL) |
| `22_annotate_3d_figures.py` | Annotates D2/D3, exports PNG + PDF |
| `23_pymol_D3_candidate.pml` | Figure D3 render + PyMOL session |
| `24_candidate_contacts.py` | Measured contacts + Figure D4 |
| `25_final_candidate_summary.py` | Final candidate summary |

**Note on Python:** use `py -3.11`, not `python`. MGLTools put Python 2.7 first
on this machine's PATH. `prepare_gpf4zn.py` is the exception — it needs
MGLTools' own Python 2.7.

---

## 10. TOOLS

| File | What it is |
|---|---|
| `tools/AD4Zn.dat` | AutoDock4Zn parameters (from the AutoDock-Vina repo, `data/`) |
| `tools/zinc_pseudo.py` | Adds the TZ zinc pseudo-atom |
| `tools/prepare_gpf4zn.py` | Builds the AD4Zn grid parameter file |
| `tools/autodock/autogrid4.exe` | Builds the affinity maps |
| `tools/autodock/autodock4.exe` | (not used — Vina ran the AD4 scoring) |
| `tools/autodocksuite-4.2.6.i86Windows.exe` | Installer, SHA-256 `306DC72A…48755` |

AutoDock Vina 1.2.7 lives outside this folder at
`02_Docking/inputs/dockey_plain_vina/vina_1.2.7_win.exe`.

---

## 11. TERMS TO USE CAREFULLY

- The AD4Zn number is a **docking score**, not a binding affinity. It is on the
  AD4 map scale and is **not comparable to Vina scores**.
- Chlorthalidone is the **selected docking candidate**, not a "hit", "best
  binder" or "drug".
- Chlorthalidone is a **known carbonic-anhydrase inhibitor** — recovering it is
  a coherence result, not a discovery.
- The correct phrasing for the screen outcome is *"11 compounds adopted predicted
  zinc-coordinating poses under the AD4Zn model"*, not *"11 compounds bind CA7"*.
- CA7 is **down-regulated** in colorectal tumour. Nothing here supports a claim
  that inhibiting CA7 treats colorectal cancer.
