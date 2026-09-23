# -*- coding: utf-8 -*-
"""
09_pose_anatomy.py

Break a docked pose down by chemical moiety, so "RMSD = 4.1 A" becomes a
statement about WHICH PART of the molecule is misplaced.

For J8I the relevant division is:
  ZINC-BINDING HEAD : sulfonamide + the benzene ring it sits on
  LINKER            : ethyl bridge
  TAIL              : piperidine + N-phenyl + propanamide (the fentanyl-like part)

Run:  py -3.11 scripts/09_pose_anatomy.py <pose.pdbqt> [rank]
"""
import math
import os
import sys

import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

VAL = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
REC = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "receptor", "CA7_docking_clean.pdb")
CRYSTAL = os.path.join(VAL, "J8I_crystal.pdbqt")

# Moiety assignment from the J8I connectivity in the PDBQT torsion tree
HEAD = ["S1", "O1", "O2", "N1", "C1", "C2", "C3", "C4", "C5", "C6"]
LINKER = ["C7", "C8"]
TAIL = ["N2", "C9", "C10", "C11", "C12", "C13", "N3", "C14", "O3",
        "C15", "C16", "C17", "C18", "C19", "C20", "C21", "C22"]


def read_single(path):
    d = {}
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            n = line[12:16].strip()
            if n not in d:
                d[n] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return d


def read_models(path):
    models, cur, score = [], {}, None
    for line in open(path, errors="replace"):
        if line.startswith("MODEL"):
            cur, score = {}, None
        elif line.startswith("REMARK VINA RESULT"):
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")):
            n = line[12:16].strip()
            if n not in cur:
                cur[n] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elif line.startswith("ENDMDL"):
            models.append((score, cur))
    return models


path = sys.argv[1] if len(sys.argv) > 1 else sys.exit("give a pose file")
rank = int(sys.argv[2]) if len(sys.argv) > 2 else 1

zn = None
for line in open(REC, errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break

cry = read_single(CRYSTAL)
models = read_models(path)
score, pose = models[rank - 1]

print("=" * 74)
print(f"POSE ANATOMY  —  {os.path.basename(path)}  rank {rank}  (affinity {score})")
print("=" * 74)


def group_rmsd(names):
    ns = [n for n in names if n in pose and n in cry]
    if not ns:
        return float("nan"), 0
    P = np.array([pose[n] for n in ns])
    Q = np.array([cry[n] for n in ns])
    return math.sqrt(((P - Q) ** 2).sum() / len(ns)), len(ns)


allheavy = [n for n in cry if not n.startswith("H")]
for label, names in (("WHOLE MOLECULE", allheavy),
                     ("zinc-binding HEAD (sulfonamide + ring)", HEAD),
                     ("LINKER (ethyl)", LINKER),
                     ("TAIL (piperidine + phenyl + propanamide)", TAIL)):
    r, n = group_rmsd(names)
    bar = "#" * min(40, int(r * 6))
    print(f"  {label:<42} RMSD {r:6.3f} A  (n={n:2d})  {bar}")

print()
if "N1" in pose:
    print(f"  Zn-N1  crystal {np.linalg.norm(cry['N1'] - zn):6.3f} A   "
          f"docked {np.linalg.norm(pose['N1'] - zn):6.3f} A")
if "S1" in pose:
    print(f"  Zn-S1  crystal {np.linalg.norm(cry['S1'] - zn):6.3f} A   "
          f"docked {np.linalg.norm(pose['S1'] - zn):6.3f} A")

print()
print("  per-atom displacement, largest first:")
disp = sorted(((np.linalg.norm(pose[n] - cry[n]), n) for n in allheavy if n in pose),
              reverse=True)
for d, n in disp[:8]:
    grp = "HEAD" if n in HEAD else ("LINK" if n in LINKER else "TAIL")
    print(f"    {n:<5} [{grp}] {d:6.2f} A")
print("    ...")
for d, n in disp[-5:]:
    grp = "HEAD" if n in HEAD else ("LINK" if n in LINKER else "TAIL")
    print(f"    {n:<5} [{grp}] {d:6.2f} A")
