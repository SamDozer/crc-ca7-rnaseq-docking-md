# -*- coding: utf-8 -*-
"""
08_score_all_poses.py

Evaluate EVERY pose in a Vina output, not only the top-ranked one.

Why this matters: if the correct pose appears anywhere in the output but is
ranked below an incorrect one, the search is capable of finding it and the
failure is purely in the SCORING. If the correct pose is absent from all modes,
that is a different (and worse) problem. The top pose alone cannot distinguish
these two cases.

Run:  py -3.11 scripts/08_score_all_poses.py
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
    sys.exit("numpy required")

VAL = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
REC = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "receptor", "CA7_docking_clean.pdb")
OUT = os.path.join(REPO_ROOT, "02_Docking", "results")

CRYSTAL = os.path.join(VAL, "J8I_crystal.pdbqt")

# Default runs; override from the command line as:  LABEL=path LABEL=path ...
RUNS = [
    ("NEUTRAL sulfonamide (control)", os.path.join(OUT, "J8I_neutral_directvina.pdbqt")),
    ("ANIONIC sulfonamide (test)",    os.path.join(OUT, "J8I_anionic_directvina.pdbqt")),
]
if len(sys.argv) > 1:
    RUNS = []
    for arg in sys.argv[1:]:
        lab, _, p = arg.partition("=")
        RUNS.append((lab, p))

RMSD_PASS, ZN_PASS = 2.0, 2.5


def read_single(path):
    d = {}
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            n = line[12:16].strip()
            if n not in d:
                d[n] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return d


def read_models(path):
    """Split a multi-MODEL pdbqt into [(score, {name: xyz}), ...]."""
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


zn = None
for line in open(REC, errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip().upper() == "ZN":
        zn = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        break

cry = read_single(CRYSTAL)
heavy = [n for n in cry if not n.startswith("H")]

print("=" * 82)
print("ALL-POSE EVALUATION   (acceptance: RMSD <= 2.0 A AND Zn-N1 < 2.5 A)")
print("=" * 82)
print(f"crystal Zn-N1 = {np.linalg.norm(cry['N1'] - zn):.3f} A")

summary = []
for label, path in RUNS:
    if not os.path.exists(path):
        print(f"\n{label}: output not found ({path})")
        continue
    models = read_models(path)
    print(f"\n{'-' * 82}\n{label}\n  file: {os.path.basename(path)}   poses: {len(models)}\n{'-' * 82}")
    print(f"  {'rank':>4} {'affinity':>9} {'RMSD(A)':>9} {'Zn-N1(A)':>9}   verdict")
    rows = []
    for i, (sc, m) in enumerate(models, 1):
        common = [n for n in heavy if n in m]
        P = np.array([m[n] for n in common])
        Q = np.array([cry[n] for n in common])
        rmsd = math.sqrt(((P - Q) ** 2).sum() / len(P))
        znn = np.linalg.norm(m["N1"] - zn) if "N1" in m else float("nan")
        ok = rmsd <= RMSD_PASS and znn < ZN_PASS
        rows.append((i, sc, rmsd, znn, ok))
        mark = "  <== PASSES" if ok else ""
        print(f"  {i:>4} {sc:>9.3f} {rmsd:>9.3f} {znn:>9.3f}{mark}")
    best_r = min(rows, key=lambda r: r[2])
    best_z = min(rows, key=lambda r: r[3])
    any_pass = any(r[4] for r in rows)
    print(f"\n  best RMSD  : {best_r[2]:.3f} A  at rank {best_r[0]} (affinity {best_r[1]:.3f})")
    print(f"  best Zn-N1 : {best_z[3]:.3f} A  at rank {best_z[0]} (affinity {best_z[1]:.3f})")
    print(f"  any pose satisfying BOTH criteria: {'YES' if any_pass else 'NO'}")
    summary.append((label, rows[0][2], rows[0][3], best_r[2], best_r[0], best_z[3], any_pass))

print()
print("=" * 82)
print("COMPARISON")
print("=" * 82)
print(f"  {'run':<32}{'top RMSD':>10}{'top Zn-N1':>11}{'best RMSD':>11}{'best Zn-N1':>12}{'pass':>7}")
for lab, tr, tz, br, brk, bz, ap in summary:
    print(f"  {lab:<32}{tr:>10.3f}{tz:>11.3f}{br:>11.3f}{bz:>12.3f}{'YES' if ap else 'NO':>7}")

if len(summary) == 2:
    print()
    d_rmsd = summary[1][1] - summary[0][1]
    d_zn = summary[1][2] - summary[0][2]
    print(f"  effect of deprotonating the sulfonamide:")
    print(f"    top-pose RMSD  : {summary[0][1]:.3f} -> {summary[1][1]:.3f} A   (change {d_rmsd:+.3f})")
    print(f"    top-pose Zn-N1 : {summary[0][2]:.3f} -> {summary[1][2]:.3f} A   (change {d_zn:+.3f})")
    if abs(d_rmsd) < 1.0 and abs(d_zn) < 1.0:
        print("    -> protonation state does NOT rescue the pose with standard Vina.")
        print("       Ligand preparation is now genuinely excluded as the sole cause.")
