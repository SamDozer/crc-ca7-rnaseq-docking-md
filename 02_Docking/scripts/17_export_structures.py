# -*- coding: utf-8 -*-
"""
17_export_structures.py

Export presentation-ready structures from the EXISTING docking outputs.
No docking is re-run. Coordinates are copied verbatim - no superposition, no
fitting, no transformation - so every exported complex shows the actual docked
geometry relative to the receptor.

Produces
  results/final_candidate/      selected candidate: best pose, ligand PDB, complex PDB
  results/redocking_validation/ J8I crystal vs AD4Zn-docked, plus a 4-component complex

Run:  py -3.11 scripts/17_export_structures.py
"""
import csv
import os
import shutil

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PROJ = os.path.join(REPO_ROOT, "02_Docking")
SCREEN = os.path.join(PROJ, "results", "screen")
DOCKED = os.path.join(SCREEN, "docked")
AD4ZN = os.path.join(PROJ, "results", "ad4zn")
VAL_SRC = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
REC_PDB = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "receptor", "CA7_docking_clean.pdb")

FINAL = os.path.join(PROJ, "results", "final_candidate")
REDOCK = os.path.join(PROJ, "results", "redocking_validation")
for d in (FINAL, REDOCK):
    os.makedirs(d, exist_ok=True)

CANDIDATE = "chlorthalidone"
CANDIDATE_ZINC = "ZINC000000057255"

# AutoDock atom type -> element symbol
AD2EL = {"A": "C", "C": "C", "N": "N", "NA": "N", "OA": "O", "O": "O",
         "S": "S", "SA": "S", "HD": "H", "H": "H", "Cl": "CL", "F": "F",
         "Br": "BR", "I": "I", "P": "P", "Zn": "ZN", "ZN": "ZN", "TZ": "ZN"}


def read_models(path):
    """Return [(score, [raw pdbqt atom lines])] for each MODEL."""
    models, cur, score = [], [], None
    for line in open(path, errors="replace"):
        if line.startswith("MODEL"):
            cur, score = [], None
        elif line.startswith("REMARK VINA RESULT"):
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")):
            cur.append(line.rstrip("\n"))
        elif line.startswith("ENDMDL"):
            models.append((score, cur))
    if not models and cur:                       # single-model file, no MODEL records
        models.append((score, cur))
    return models


def pdbqt_atoms_to_pdb(lines, resname, chain, resi, start_serial=1, keep_h=True):
    """Convert PDBQT atom lines to PDB HETATM lines. Coordinates are untouched."""
    out, serial = [], start_serial
    for ln in lines:
        p = ln.ljust(80)
        adt = p[77:79].strip()
        el = AD2EL.get(adt, adt[:2].upper())
        if el == "H" and not keep_h:
            continue
        name = p[12:16].strip() or el
        out.append(
            f"HETATM{serial:>5} {name:<4}{'':1}{resname:>3} {chain}{resi:>4}{'':4}"
            f"{p[30:38]}{p[38:46]}{p[46:54]}"
            f"{1.00:>6.2f}{0.00:>6.2f}{'':10}{el:>2}"
        )
        serial += 1
    return out, serial


def read_receptor(path):
    """Receptor ATOM/HETATM lines, unchanged."""
    return [l.rstrip("\n") for l in open(path, errors="replace")
            if l.startswith(("ATOM  ", "HETATM"))]


def write_pdb(path, blocks, remarks):
    with open(path, "w") as fh:
        for r in remarks:
            fh.write(f"REMARK {r}\n")
        for b in blocks:
            for l in b:
                fh.write(l.rstrip() + "\n")
            fh.write("TER\n")
        fh.write("END\n")


# ===========================================================================
# 1. FINAL CANDIDATE
# ===========================================================================
print("=" * 76)
print(f"FINAL CANDIDATE: {CANDIDATE}  ({CANDIDATE_ZINC})")
print("=" * 76)

src = os.path.join(DOCKED, f"{CANDIDATE}_docked.pdbqt")
models = read_models(src)
score, atoms = models[0]                      # rank 1 - the coordinating pose
print(f"  poses in file          : {len(models)}")
print(f"  selected pose rank     : 1")
print(f"  affinity of that pose  : {score}")
print(f"  ligand heavy+H atoms   : {len(atoms)}")

# a) preserve the original docking output for the selected pose
pose_pdbqt = os.path.join(FINAL, f"{CANDIDATE_ZINC}_best_pose.pdbqt")
with open(pose_pdbqt, "w") as fh:
    fh.write(f"REMARK selected pose rank 1 of {len(models)}\n")
    fh.write(f"REMARK VINA RESULT:{score:>12.3f}      0.000      0.000\n")
    for l in atoms:
        fh.write(l + "\n")
print(f"  wrote {os.path.basename(pose_pdbqt)}")

# b) ligand alone as PDB
lig_lines, _ = pdbqt_atoms_to_pdb(atoms, "LIG", "B", 1)
write_pdb(os.path.join(FINAL, f"{CANDIDATE_ZINC}_docked_ligand.pdb"), [lig_lines],
          [f"{CANDIDATE} ({CANDIDATE_ZINC}) - AD4Zn docked pose, rank 1",
           f"AD4Zn affinity {score}",
           "coordinates as docked - NOT superposed or transformed"])
print(f"  wrote {CANDIDATE_ZINC}_docked_ligand.pdb")

# c) receptor + Zn + ligand complex
rec = read_receptor(REC_PDB)
write_pdb(os.path.join(FINAL, f"CA7_{CANDIDATE_ZINC}_docked_complex.pdb"),
          [rec, lig_lines],
          ["CA7 (PDB 8Q3U chain A) + catalytic Zn2+ + docked ligand",
           f"ligand: {CANDIDATE} ({CANDIDATE_ZINC}), resname LIG, chain B",
           f"AD4Zn affinity {score}; pose rank 1",
           "ligand is in ACTUAL docked coordinates relative to the receptor",
           "no superposition or coordinate transformation has been applied"])
print(f"  wrote CA7_{CANDIDATE_ZINC}_docked_complex.pdb  "
      f"({len(rec)} receptor + {len(lig_lines)} ligand atoms)")

# ===========================================================================
# 2. REDOCKING VALIDATION
# ===========================================================================
print()
print("=" * 76)
print("J8I REDOCKING VALIDATION (AD4Zn)")
print("=" * 76)

j8i_docked_src = os.path.join(AD4ZN, "J8I_anionic_AD4Zn_out.pdbqt")
jm = read_models(j8i_docked_src)
j_score, j_atoms = jm[0]
print(f"  docked poses in file   : {len(jm)}")
print(f"  exported pose rank     : 1   (affinity {j_score})")

# crystal J8I, converted from the untouched source pdbqt
cry_lines = [l.rstrip("\n") for l in open(os.path.join(VAL_SRC, "J8I_crystal.pdbqt"),
                                          errors="replace")
             if l.startswith(("ATOM  ", "HETATM"))]

cry_pdb, _ = pdbqt_atoms_to_pdb(cry_lines, "J8I", "C", 302)
doc_pdb, _ = pdbqt_atoms_to_pdb(j_atoms, "J8I", "D", 302)

write_pdb(os.path.join(REDOCK, "J8I_crystal.pdb"), [cry_pdb],
          ["J8I as observed crystallographically in PDB 8Q3U (chain C label)",
           "experimental reference - not modified"])
write_pdb(os.path.join(REDOCK, "J8I_docked_AD4Zn.pdb"), [doc_pdb],
          [f"J8I redocked with AutoDock4Zn, pose rank 1, affinity {j_score}",
           "actual docked coordinates - NOT superposed onto the crystal pose"])
shutil.copy2(j8i_docked_src, os.path.join(REDOCK, "J8I_docked_AD4Zn_allposes.pdbqt"))
with open(os.path.join(REDOCK, "J8I_docked_AD4Zn.pdbqt"), "w") as fh:
    fh.write(f"REMARK AD4Zn redocked J8I, pose rank 1 of {len(jm)}\n")
    fh.write(f"REMARK VINA RESULT:{j_score:>12.3f}      0.000      0.000\n")
    for l in j_atoms:
        fh.write(l + "\n")

write_pdb(os.path.join(REDOCK, "CA7_J8I_redocking_AD4Zn.pdb"),
          [rec, cry_pdb, doc_pdb],
          ["CA7 + Zn2+ + crystallographic J8I + AD4Zn-docked J8I",
           "chain C = crystallographic J8I (experimental)",
           "chain D = AD4Zn docked J8I (rank 1)",
           "PARTIAL VALIDATION: zinc-binding head reproduced (head RMSD 0.785 A,",
           "Zn-N 2.19 A docked vs 1.942 A experimental); distal flexible tail NOT",
           "reproduced (tail RMSD 5.297 A; whole-ligand RMSD 4.120 A).",
           "Both ligands are in their true coordinate frames - no fitting applied."])
print(f"  wrote J8I_crystal.pdb, J8I_docked_AD4Zn.pdb, "
      f"J8I_docked_AD4Zn.pdbqt, CA7_J8I_redocking_AD4Zn.pdb")

print()
print("All exports use unmodified coordinates from the saved docking outputs.")
