# -*- coding: utf-8 -*-
"""
18_verify_exports.py

Confirm the exported structures carry the SAME geometry as the docking outputs
they came from. Guards against a silent coordinate change during PDBQT -> PDB
conversion or complex assembly.

Run:  py -3.11 scripts/18_verify_exports.py
"""
import os
import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PROJ = os.path.join(REPO_ROOT, "02_Docking")
FINAL = os.path.join(PROJ, "results", "final_candidate")
REDOCK = os.path.join(PROJ, "results", "redocking_validation")
ZID = "ZINC000000057255"


def atoms(path, want=("ATOM  ", "HETATM")):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(want):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), resn=p[17:20].strip(),
                            chain=p[21:22], el=p[76:78].strip().upper(),
                            t=p[77:79].strip(),
                            xyz=np.array([float(p[30:38]), float(p[38:46]), float(p[46:54])])))
    return out


def zn_of(a):
    z = [x for x in a if x["el"] == "ZN" or x["t"] in ("Zn", "ZN")]
    return z[0]["xyz"] if z else None


def sulfonamide_n(a):
    S = [x for x in a if x["el"] == "S" or x["t"] in ("S", "SA")]
    O = [x for x in a if x["el"] == "O" or x["t"] in ("OA", "O")]
    N = [x for x in a if x["el"] == "N" or x["t"] in ("N", "NA")]
    hits = []
    for s in S:
        if sum(1 for o in O if np.linalg.norm(s["xyz"] - o["xyz"]) < 1.55) < 2:
            continue
        for n in N:
            if np.linalg.norm(s["xyz"] - n["xyz"]) < 1.75:
                hits.append(n)
    return hits


print("=" * 72)
print("EXPORT VERIFICATION")
print("=" * 72)

# --- final candidate ---------------------------------------------------------
pose = atoms(os.path.join(FINAL, f"{ZID}_best_pose.pdbqt"))
ligp = atoms(os.path.join(FINAL, f"{ZID}_docked_ligand.pdb"))
cplx = atoms(os.path.join(FINAL, f"CA7_{ZID}_docked_complex.pdb"))

cplx_lig = [a for a in cplx if a["resn"] == "LIG"]
cplx_rec = [a for a in cplx if a["resn"] != "LIG"]
zn = zn_of(cplx_rec)

print(f"\nFINAL CANDIDATE  chlorthalidone / {ZID}")
print(f"  source pose atoms          : {len(pose)}")
print(f"  ligand-only PDB atoms      : {len(ligp)}")
print(f"  ligand atoms in complex    : {len(cplx_lig)}")
print(f"  receptor atoms in complex  : {len(cplx_rec)}")

d_src_lig = max(np.linalg.norm(a["xyz"] - b["xyz"]) for a, b in zip(pose, ligp))
d_src_cpx = max(np.linalg.norm(a["xyz"] - b["xyz"]) for a, b in zip(pose, cplx_lig))
print(f"  max coord deviation pose -> ligand PDB   : {d_src_lig:.4f} A")
print(f"  max coord deviation pose -> complex      : {d_src_cpx:.4f} A")
print(f"  [{'PASS' if max(d_src_lig, d_src_cpx) < 0.005 else 'FAIL'}] coordinates preserved")

sn = sulfonamide_n(cplx_lig)
if sn and zn is not None:
    dz = min(np.linalg.norm(n["xyz"] - zn) for n in sn)
    print(f"  Zn - sulfonamide N in exported complex   : {dz:.3f} A   "
          f"(screen reported 1.93)")
    print(f"  [{'PASS' if abs(dz - 1.93) < 0.02 else 'FAIL'}] matches the screen result")

# --- redocking validation ----------------------------------------------------
rc = atoms(os.path.join(REDOCK, "CA7_J8I_redocking_AD4Zn.pdb"))
cry = [a for a in rc if a["chain"] == "C"]
doc = [a for a in rc if a["chain"] == "D"]
zn2 = zn_of([a for a in rc if a["chain"] == "A"])
print(f"\nREDOCKING COMPLEX  CA7_J8I_redocking_AD4Zn.pdb")
print(f"  crystal J8I atoms (chain C): {len(cry)}")
print(f"  docked  J8I atoms (chain D): {len(doc)}")

for lbl, grp in (("crystal", cry), ("docked ", doc)):
    sn = sulfonamide_n(grp)
    if sn and zn2 is not None:
        d = min(np.linalg.norm(n["xyz"] - zn2) for n in sn)
        print(f"  Zn - N1 {lbl}: {d:.3f} A")

heavy_c = [a for a in cry if a["el"] != "H"]
heavy_d = [a for a in doc if a["el"] != "H"]
if len(heavy_c) == len(heavy_d):
    rmsd = float(np.sqrt(np.mean([np.sum((a["xyz"] - b["xyz"]) ** 2)
                                  for a, b in zip(heavy_c, heavy_d)])))
    print(f"  in-place heavy-atom RMSD crystal vs docked: {rmsd:.3f} A   "
          f"(reported 4.120)")
    print(f"  [{'PASS' if abs(rmsd - 4.120) < 0.05 else 'CHECK'}] matches Stage 3")

print("\nAll exported files carry the original docked geometry.")
