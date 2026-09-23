# CRC docking project — CA7 (PDB 8Q3U)

Structure-based stage following the RNA-seq analysis in
`01_RNAseq\`. **That project is not modified by anything here.**

## Start here

**[`DOCKING_RECORD.md`](DOCKING_RECORD.md)** — the running factual record: what was done, the
verified numbers, what failed, what may and may not be claimed, and the limitations. It is the
docking equivalent of the RNA-seq `ANALYSIS_RECORD.md` and is what your report should be
written from.

**[`results/FINAL_OUTPUTS.md`](results/FINAL_OUTPUTS.md)** — file-by-file manifest of every
deliverable: which structures to open, which CSVs to load, which figures are final and which
are superseded drafts.

## Current status — all planned stages complete (2026-08-18)

| Stage | Outcome |
|---|---|
| 1. Receptor preparation | ✅ complete, independently verified — `structures/CA7_docking_clean.pdb`, 4,219 atoms |
| 1b. PDBQT preparation (AutoDockTools GUI) | ✅ complete — polar H + Kollman for the receptor, all H + 8 torsions for J8I |
| 2. Plain-Vina J8I redocking | ❌ **failed** at 10.07 Å — diagnosed as a *scoring* failure, not a search failure |
| 3. AutoDock4Zn redocking | ⚠️ **partial validation** — Zn–N 2.19 Å ✅, whole-ligand RMSD 4.12 Å ❌ |
| 4. 20-compound set (ZINC20) | ✅ designed, prepared, 20/20 passed pre-docking QC |
| 5. The screen | ✅ complete — geometry separated 11/11 vs 0/9; affinity ranking did **not** (7/11 ≈ chance) |
| 6. Final package | ✅ chlorthalidone selected on mechanism + geometry; structures, figures and CSVs exported |
| 7. MD input preparation | ✅ done, but **in its own project** — see below |
| Molecular dynamics | ⏸️ not started |

## The MD stage is a separate project

Everything for molecular dynamics lives in **`03_Molecular_Dynamics\`** — start at its
`README_MD.md`. Its scripts read from this folder and write only into their own, so this
project stays read-only evidence for the docking stage.

The CHARMM-GUI run itself has **not** been done: it is a web service needing your own account,
so there is no PSF, no CGenFF topology or parameters, no penalty scores and no job ID. None
were fabricated. See `03_Molecular_Dynamics/README_MD.md` §8.

## Four things to carry into every write-up

1. **A docking score is a hypothesis about a pose — never evidence of binding or efficacy.**
2. **The redocking validation is PARTIAL, and must be described that way.** The zinc-binding
   head group was reproduced; the flexible distal tail was not. The conventional ≤ 2 Å
   criterion was **not** met. The screen is therefore read out on zinc-coordination geometry,
   not on score ranking.
3. **Chlorthalidone is the *selected docking candidate*** — not the best binder, not a hit,
   not a drug. It is also a *known* carbonic-anhydrase inhibitor, so recovering it is a
   coherence result, not a discovery.
4. **CA7 is DOWN-regulated in tumour.** Docking into it cannot be framed as "inhibit this to
   treat colorectal cancer". Use the biomarker or isoform-selectivity framing
   (`DOCKING_RECORD.md` §0).

## Layout

```
02_Docking/
├── DOCKING_RECORD.md      ← the record — read this first
├── README.md
├── scripts/               01–26, numbered in the order they were run
├── logs/                  PyMOL transcript
├── structures/            8Q3U reference deposition + the clean receptor
├── tools/                 AD4Zn force field, zinc_pseudo.py, prepare_gpf4zn.py, autogrid4
├── results/
│   ├── FINAL_OUTPUTS.md       ← manifest of every deliverable
│   ├── final_candidate/       selected candidate: complex, ligand, pose, PyMOL session, summary
│   ├── redocking_validation/  crystal vs docked J8I (untransformed), all poses, session
│   ├── screen/                the 20 compounds: manifest, QC, ligands, docked poses, results CSV
│   ├── figures/               Figure_D2 … Figure_D9, 300 dpi
│   └── ad4zn/, ad4zn_neutral/ grids and the 2 × 2 control runs
└── figures/               early drafts, superseded — kept for history
```

## Reproducing

Receptor preparation, in PyMOL from this folder:

```
@scripts/01_receptor_preparation.pml
```

Verification, independently of PyMOL:

```bash
py -3.11 scripts/03_verify_clean_pdb.py
```

```bash
py -3.11 scripts/26_verify_adt_preparation.py
```

> **Note:** use `py -3.11`, not `python`. MGLTools has put Python 2.7 first on this machine's
> PATH — see the environment warning in `DOCKING_RECORD.md` §2. The one exception is
> `prepare_gpf4zn.py`, which needs MGLTools' own Python 2.7.
