# -*- coding: utf-8 -*-
"""
05_make_anionic_sulfonamide_ligand.py

Produce a SINGLE-VARIABLE variant of the J8I ligand PDBQT in which the
sulfonamide nitrogen is deprotonated and typed as a hydrogen-bond ACCEPTOR.

WHY
---
In carbonic anhydrases the inhibitor binds as the ANIONIC sulfonamide,
R-SO2-NH(-), whose nitrogen coordinates the catalytic Zn2+ at ~1.9-2.0 A. In the
current J8I_crystal.pdbqt the sulfonamide is prepared as the NEUTRAL R-SO2-NH2:
N1 carries two donor hydrogens and is typed 'N', which in AutoDock typing means a
nitrogen that does NOT accept hydrogen bonds.

AutoDock Vina has no electrostatic term. Its only route to a favourable
metal-ligand interaction is the hydrogen-bond term, in which metal ions are typed
as donors and can pair with ACCEPTOR atoms. Typing N1 as a non-acceptor therefore
switches off the single term that could anchor the sulfonamide to the zinc.

WHAT THIS SCRIPT CHANGES  (exactly three things, nothing else)
  1. deletes one polar hydrogen from N1              -> R-SO2-NH(-)
  2. retypes N1 from 'N' to 'NA'                     -> acceptor
  3. sets the N1 partial charge to a negative value  -> cosmetic for Vina
                                                        (Vina ignores charges),
                                                        but correct for AutoDock4
Coordinates, torsion tree, TORSDOF and every other atom are left untouched, so a
re-dock isolates the protonation/typing variable.

Run:  py -3.11 scripts/05_make_anionic_sulfonamide_ligand.py
"""
import os
import shutil
import sys

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

BASE = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
SRC = os.path.join(BASE, "J8I_crystal.pdbqt")
DST = os.path.join(BASE, "J8I_crystal_anionic.pdbqt")

N_ATOM = "N1"        # sulfonamide nitrogen
DROP_H = "H1"        # one of its two polar hydrogens (H14 is kept)
NEW_TYPE = "NA"      # hydrogen-bond acceptor
NEW_CHARGE = -0.700  # plausible anionic sulfonamide N charge

if not os.path.exists(SRC):
    sys.exit(f"Not found: {SRC}")

lines = open(SRC, errors="replace").read().splitlines(keepends=True)
out, dropped, retyped = [], 0, 0

for line in lines:
    if line.startswith(("ATOM  ", "HETATM")):
        name = line[12:16].strip()
        if name == DROP_H:
            dropped += 1
            continue                                   # remove this hydrogen
        if name == N_ATOM:
            # PDBQT trailing fields: charge in cols 70-76, atom type in 77-79
            head = line[:70]
            line = f"{head}{NEW_CHARGE:>7.3f} {NEW_TYPE:<2}\n"
            retyped += 1
    out.append(line)

if dropped == 0 or retyped == 0:
    sys.exit(f"Expected to drop 1 H and retype 1 N; got {dropped} and {retyped}. "
             "Check atom names in the source file.")

# keep a backup of the original the first time this is run
bak = SRC + ".orig"
if not os.path.exists(bak):
    shutil.copy2(SRC, bak)

open(DST, "w").write("".join(out))

print("=" * 74)
print("ANIONIC SULFONAMIDE LIGAND WRITTEN")
print("=" * 74)
print(f"  source : {os.path.basename(SRC)}")
print(f"  output : {os.path.basename(DST)}")
print(f"  backup : {os.path.basename(bak)}")
print()
print(f"  hydrogens removed from {N_ATOM} : {dropped}  ({DROP_H})")
print(f"  {N_ATOM} retyped                 : N -> {NEW_TYPE} (acceptor)")
print(f"  {N_ATOM} charge set to           : {NEW_CHARGE}")
print()
print("  Verification - N1 and its remaining hydrogens in the new file:")
for line in open(DST, errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")):
        nm = line[12:16].strip()
        if nm in (N_ATOM, "H14", DROP_H):
            print("    " + line.rstrip())

print()
print("  NEXT: re-dock with this ligand, changing NOTHING else -")
print("        same receptor, same box centre/size, same seed, same exhaustiveness.")
print("        Then re-run scripts/04_diagnose_redocking.py against the new best pose.")
