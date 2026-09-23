# Docking inputs prepared outside the scripts

Files produced by hand before the scripted pipeline existed. Several scripts in
`../scripts/` read them, so they are kept here exactly as used.

| Folder | Contents |
|---|---|
| `manual_ADT_preparation/receptor/` | `CA7_docking_clean.pdb` and the receptor PDBQT prepared in AutoDockTools (polar hydrogens only, Kollman charges) |
| `manual_ADT_preparation/validation/` | the crystallographic ligand J8I as PDB/PDBQT (all hydrogens added, 8 active torsions), the anionic variant used in the 2 × 2 test, the original ADT file (`.orig`) and the best poses from the plain-Vina redocking runs 2–5 |
| `dockey_plain_vina/` | configuration, logs and output of the plain-Vina redocking run 4 made through Dockey 1.0.5 (seed 5678, exhaustiveness 100, 20 modes, energy range 4.00) |

How these files were prepared, and how the manual (AutoDockTools) and scripted
(RDKit + Meeko) preparation routes differ, is documented in `../DOCKING_RECORD.md` §2B.
The Vina executable that sat alongside these files is not redistributed — see
`../tools/README.md`.
