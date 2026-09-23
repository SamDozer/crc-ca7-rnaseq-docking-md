# -*- coding: utf-8 -*-
"""
06_check_ligand_used.py

Did the docking run actually USE the ligand file we supplied, or did the GUI
re-prepare the ligand and silently discard our edit?

This matters because a controlled single-variable experiment is only valid if the
variable actually changed. Comparing the N1 environment in the input file and in
the docked output answers it directly.

Run:  py -3.11 scripts/06_check_ligand_used.py
"""
import os

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

BASE = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")

FILES = [
    ("J8I_crystal.pdbqt",                   "input  - ORIGINAL neutral prep"),
    ("J8I_crystal_anionic.pdbqt",           "input  - our ANIONIC variant"),
    ("J8I_redocking_run4_best.pdb",         "output - run 4 (neutral ligand)"),
    ("J8I_anionic_redocking_run5_best.pdb", "output - run 5 (anionic requested)"),
]


def audit(path):
    atoms, hyd, n1 = 0, [], None
    for line in open(path, errors="replace"):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms += 1
        name = line[12:16].strip()
        elem = line[76:78].strip()
        adt = line[77:79].strip()
        if name.startswith("H") or elem == "H" or adt == "HD":
            hyd.append(name)
        if name == "N1":
            n1 = line.rstrip("\n")
    return atoms, hyd, n1


print("=" * 78)
print("WAS THE ANIONIC LIGAND ACTUALLY USED?")
print("=" * 78)

for fn, label in FILES:
    p = os.path.join(BASE, fn)
    if not os.path.exists(p):
        print(f"\n{fn}: NOT FOUND")
        continue
    atoms, hyd, n1 = audit(p)
    print(f"\n{label}")
    print(f"  file        : {fn}")
    print(f"  total atoms : {atoms}")
    print(f"  hydrogens   : {len(hyd)}  {hyd}")
    if n1:
        print(f"  N1 record   : {n1[30:].strip()}")

print()
print("=" * 78)
print("INTERPRETATION")
print("=" * 78)
a_in = audit(os.path.join(BASE, "J8I_crystal_anionic.pdbqt"))
a_out = audit(os.path.join(BASE, "J8I_anionic_redocking_run5_best.pdb"))
n_out = audit(os.path.join(BASE, "J8I_redocking_run4_best.pdb"))

print(f"  anionic INPUT      : {a_in[0]} atoms, {len(a_in[1])} H")
print(f"  run-5 OUTPUT       : {a_out[0]} atoms, {len(a_out[1])} H")
print(f"  run-4 OUTPUT       : {n_out[0]} atoms, {len(n_out[1])} H")
print()
if a_out[0] == a_in[0] and len(a_out[1]) == len(a_in[1]):
    print("  -> run 5 matches the anionic input. The variable WAS tested.")
else:
    print("  -> run 5 does NOT match the anionic input; it matches the NEUTRAL prep.")
    print("     The docking front-end RE-PREPARED the ligand and discarded our edit.")
    print("     Runs 4 and 5 therefore used the SAME ligand -> the near-identical")
    print("     RMSD (10.411 vs 10.406 A) is expected, and step 2 was NEVER TESTED.")
