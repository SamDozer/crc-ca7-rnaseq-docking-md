# -*- coding: utf-8 -*-
"""
04_diagnose_redocking.py

Diagnose why the J8I redocking pose is wrong, using only the saved files.
No external dependencies beyond numpy.

Run:  py -3.11 scripts/04_diagnose_redocking.py

The key question this answers: is the docked pose a SEARCH failure (wrong internal
conformation / wrong location) or a SCORING failure (right conformation, right
location, wrong ORIENTATION)? Those have completely different remedies.
"""
import math
import os
import sys

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

try:
    import numpy as np
except ImportError:
    sys.exit("numpy required:  py -3.11 -m pip install numpy")

BASE = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation")
CRYSTAL = os.path.join(BASE, "validation", "J8I_crystal.pdbqt")
DOCKED = os.path.join(BASE, "validation", "J8I_redocking_run4_best.pdb")
RECEPTOR = os.path.join(BASE, "receptor", "CA7_docking_clean.pdb")
RECEPTOR_Q = os.path.join(BASE, "receptor", "CA7_docking_clean.pdbqt")


def read_atoms(path, want_ligand=True):
    """Parse ATOM/HETATM. Returns dict name -> (xyz, element, adtype)."""
    out = {}
    order = []
    with open(path, errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[12:16].strip()
            resn = line[17:20].strip()
            if want_ligand and resn not in ("J8I", "UNL", "LIG", "<0>"):
                continue
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            adtype = line[77:79].strip() if len(line) > 78 else ""
            elem = line[76:78].strip() or name[0]
            if name in out:                     # keep first occurrence
                continue
            out[name] = (xyz, elem, adtype)
            order.append(name)
    return out, order


def kabsch(P, Q):
    """Optimal rotation matrix aligning P onto Q (both centred). Returns R, rmsd."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    Prot = (R @ Pc.T).T
    rmsd = math.sqrt(((Prot - Qc) ** 2).sum() / len(P))
    return R, rmsd


print("=" * 78)
print("J8I REDOCKING DIAGNOSIS")
print("=" * 78)

cry, cry_order = read_atoms(CRYSTAL)
doc, doc_order = read_atoms(DOCKED)
print(f"crystal ligand atoms parsed : {len(cry)}")
print(f"docked  ligand atoms parsed : {len(doc)}")

# ---- heavy atoms common to both, matched BY ATOM NAME ------------------------
heavy = [n for n in cry_order
         if cry[n][1] not in ("H", "HD") and not n.startswith("H")]
common = [n for n in heavy if n in doc]
print(f"heavy atoms matched by name : {len(common)}")
if len(common) < 10:
    print("\nCrystal names:", cry_order)
    print("Docked names :", doc_order)
    sys.exit("Could not match atom names - inspect the two files.")

P = np.array([doc[n][0] for n in common])   # docked
Q = np.array([cry[n][0] for n in common])   # crystal

# ---- Zn ---------------------------------------------------------------------
zn = None
with open(RECEPTOR, errors="replace") as fh:
    for line in fh:
        if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip().upper() == "ZN":
            zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            break
print(f"Zn coordinates              : {zn}")

# ---- the three numbers ------------------------------------------------------
rms_cur = math.sqrt(((P - Q) ** 2).sum() / len(P))
R, rms_fit = kabsch(P, Q)
cenP, cenQ = P.mean(0), Q.mean(0)

print()
print("-" * 78)
print("GEOMETRY")
print("-" * 78)
print(f"  in-place heavy-atom RMSD (rms_cur) : {rms_cur:7.3f} A   <- the validation number")
print(f"  fitted heavy-atom RMSD  (rms)      : {rms_fit:7.3f} A   <- internal conformation only")
print(f"  crystal centroid                   : ({cenQ[0]:.3f}, {cenQ[1]:.3f}, {cenQ[2]:.3f})")
print(f"  docked  centroid                   : ({cenP[0]:.3f}, {cenP[1]:.3f}, {cenP[2]:.3f})")
print(f"  centroid displacement              : {np.linalg.norm(cenP - cenQ):7.3f} A")

# rotation angle implied by the optimal superposition
ang = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2))))
print(f"  rigid-body rotation to superpose   : {ang:7.1f} deg  <- 180 deg means FLIPPED")

# ---- the pharmacophore: sulfonamide N ---------------------------------------
print()
print("-" * 78)
print("ZINC-ANCHORING SULFONAMIDE NITROGEN (N1)")
print("-" * 78)
for lbl, src in (("crystal", cry), ("docked ", doc)):
    if "N1" in src and zn is not None:
        d = np.linalg.norm(src["N1"][0] - zn)
        verdict = "coordination bond" if d < 2.5 else ("contact" if d < 4 else "NOT interacting")
        print(f"  {lbl} Zn-N1 distance : {d:7.3f} A   ({verdict})")

# how far did N1 itself move, vs the ligand length?
if "N1" in doc and "N1" in cry:
    print(f"  N1 displacement crystal -> docked : "
          f"{np.linalg.norm(doc['N1'][0] - cry['N1'][0]):7.3f} A")
span = max(np.linalg.norm(Q[i] - Q[j]) for i in range(len(Q)) for j in range(i + 1, len(Q)))
print(f"  longest interatomic distance (ligand 'length') : {span:7.3f} A")
if "N1" in cry:
    print(f"  N1 distance from crystal centroid : "
          f"{np.linalg.norm(cry['N1'][0] - cenQ):7.3f} A")
    print(f"  => a 180 deg flip about the centroid would move N1 by ~"
          f"{2 * np.linalg.norm(cry['N1'][0] - cenQ):.1f} A")

# ---- which end of the molecule went where -----------------------------------
print()
print("-" * 78)
print("PER-ATOM DISPLACEMENT (sorted) - shows whether the ends swapped")
print("-" * 78)
disp = sorted(((np.linalg.norm(doc[n][0] - cry[n][0]), n) for n in common), reverse=True)
for d, n in disp[:6]:
    print(f"    {n:<5} moved {d:6.2f} A")
print("    ...")
for d, n in disp[-4:]:
    print(f"    {n:<5} moved {d:6.2f} A")

# ---- ligand preparation audit ----------------------------------------------
print()
print("-" * 78)
print("LIGAND PREPARATION AUDIT (J8I_crystal.pdbqt)")
print("-" * 78)
n1 = cry.get("N1")
if n1:
    print(f"  N1 AutoDock atom type : {n1[2]!r}"
          f"   (N = non-acceptor nitrogen; NA = H-bond ACCEPTOR nitrogen)")
hyd = [n for n in cry_order if cry[n][2] == "HD"]
print(f"  polar hydrogens (HD)  : {len(hyd)}  {hyd}")
print(f"  => sulfonamide is prepared as NEUTRAL -SO2-NH2 (two donor H on N1)"
      if len(hyd) >= 2 else "  => check protonation manually")
with open(CRYSTAL, errors="replace") as fh:
    txt = fh.read()
print(f"  TORSDOF (rotatable bonds) : "
      f"{[l for l in txt.splitlines() if l.startswith('TORSDOF')]}")

# ---- receptor Zn typing -----------------------------------------------------
print()
print("-" * 78)
print("RECEPTOR ZINC TYPING (CA7_docking_clean.pdbqt)")
print("-" * 78)
if os.path.exists(RECEPTOR_Q):
    found = False
    with open(RECEPTOR_Q, errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")) and "ZN" in line[12:20].upper():
                print("   " + line.rstrip())
                found = True
    if not found:
        print("   *** NO ZINC ATOM FOUND IN THE RECEPTOR PDBQT ***")
    print("   (look for TZ pseudo-atoms - present only if AutoDock4Zn was used)")
    tz = sum(1 for l in open(RECEPTOR_Q, errors="replace")
             if l.startswith(("ATOM  ", "HETATM")) and l[77:79].strip() == "TZ")
    print(f"   TZ pseudo-atoms present : {tz}")
else:
    print("   receptor pdbqt not found")

print()
print("=" * 78)
print("VERDICT")
print("=" * 78)
if rms_fit < 2.0 and np.linalg.norm(cenP - cenQ) < 3.0 and rms_cur > 4.0:
    print("  Conformation CORRECT, location CORRECT, ORIENTATION WRONG.")
    print("  -> This is a SCORING-FUNCTION failure, not a search failure.")
    print("  -> Increasing exhaustiveness cannot fix it.")
else:
    print("  Pattern does not match a pure orientation flip - inspect further.")
