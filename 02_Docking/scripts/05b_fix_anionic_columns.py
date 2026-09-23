# -*- coding: utf-8 -*-
"""
05b_fix_anionic_columns.py

Rebuild the anionic-sulfonamide ligand PDBQT with EXACT column preservation.

Why this exists: the first version (script 05) rewrote the N1 line with an
f-string, which widened the partial-charge field by one character and pushed the
atom-type field one column to the right. PDBQT is a fixed-column format, so this
is silently corrupting: prepare_gpf4zn.py read a spurious extra ligand type ('0')
from the shifted line.

This version edits the original line IN PLACE, character by character, so every
other column is byte-identical to the source file.

Run:  py -3.11 scripts/05b_fix_anionic_columns.py
"""
import os
import sys

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

VAL = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
SRC = os.path.join(VAL, "J8I_crystal.pdbqt")          # pristine original
DST = os.path.join(VAL, "J8I_crystal_anionic.pdbqt")  # overwritten, corrected

N_ATOM, DROP_H, NEW_TYPE, NEW_CHARGE = "N1", "H1", "NA", -0.700

if not os.path.exists(SRC):
    sys.exit(f"missing {SRC}")

lines = open(SRC, errors="replace").read().splitlines()

# Learn the exact charge/type column layout from an untouched atom line.
sample = next(l for l in lines if l.startswith(("ATOM  ", "HETATM")))
# PDBQT: cols 71-76 (1-based) = partial charge, 78-79 = AutoDock atom type
CH_S, CH_E, TY_S, TY_E = 70, 76, 77, 79
print("layout learned from a source line:")
print(f"  charge field [{CH_S}:{CH_E}] = {sample[CH_S:CH_E]!r}")
print(f"  type   field [{TY_S}:{TY_E}] = {sample[TY_S:TY_E]!r}")

out, dropped, retyped = [], 0, 0
for line in lines:
    if line.startswith(("ATOM  ", "HETATM")):
        name = line[12:16].strip()
        if name == DROP_H:
            dropped += 1
            continue
        if name == N_ATOM:
            padded = line.ljust(80)
            charge = f"{NEW_CHARGE:6.3f}"            # exactly 6 chars
            atype = NEW_TYPE.ljust(2)                # exactly 2 chars
            line = (padded[:CH_S] + charge + padded[CH_E:TY_S] + atype + padded[TY_E:]).rstrip()
            retyped += 1
    out.append(line)

if dropped != 1 or retyped != 1:
    sys.exit(f"expected 1 drop / 1 retype, got {dropped}/{retyped}")

open(DST, "w").write("\n".join(out) + "\n")

print(f"\nwrote {os.path.basename(DST)}  (dropped {DROP_H}, retyped {N_ATOM} -> {NEW_TYPE})")

# ---- verify: every line's type column, and column-identity with the source ----
print("\natom-type census (columns 78-79):")
census = {}
for line in open(DST, errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")):
        t = line.ljust(80)[TY_S:TY_E].strip()
        census[t] = census.get(t, 0) + 1
for t in sorted(census):
    print(f"   {t:<4} x{census[t]}")
if "" in census or "0" in census:
    print("   *** BLANK OR BOGUS TYPE PRESENT - do not use this file ***")
else:
    print("   all atom types well formed")

print("\nN1 line, source vs rebuilt:")
for lbl, p in (("source ", SRC), ("rebuilt", DST)):
    for line in open(p, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")) and line[12:16].strip() == N_ATOM:
            print(f"  {lbl}: {line.rstrip()!r}")

# confirm all OTHER lines are byte-identical to the source
src_atoms = {l[12:16].strip(): l.rstrip() for l in lines if l.startswith(("ATOM  ", "HETATM"))}
diff = 0
for line in open(DST, errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")):
        n = line[12:16].strip()
        if n != N_ATOM and src_atoms.get(n) != line.rstrip():
            diff += 1
print(f"\nnon-N1 atom lines differing from source: {diff}   (must be 0)")
