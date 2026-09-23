# -*- coding: utf-8 -*-
"""
10_summary_figure.py

Figure D1 - the 2x2 protocol comparison and the anatomy of the AD4Zn pose.
Also prints the crystallographic B-factors by moiety, which bear directly on how
much of the residual RMSD is realistically attributable to docking error.

Run:  py -3.11 scripts/10_summary_figure.py
"""
import math
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

VAL = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation")
RES = os.path.join(REPO_ROOT, "02_Docking", "results")
FIG = os.path.join(REPO_ROOT, "02_Docking", "figures")
os.makedirs(FIG, exist_ok=True)

HEAD = ["S1", "O1", "O2", "N1", "C1", "C2", "C3", "C4", "C5", "C6"]
LINKER = ["C7", "C8"]
TAIL = ["N2", "C9", "C10", "C11", "C12", "C13", "N3", "C14", "O3",
        "C15", "C16", "C17", "C18", "C19", "C20", "C21", "C22"]

# ---- crystallographic B-factors by moiety -----------------------------------
bf = {}
for line in open(os.path.join(VAL, "J8I_crystal.pdbqt"), errors="replace"):
    if line.startswith(("ATOM  ", "HETATM")):
        n = line[12:16].strip()
        if not n.startswith("H"):
            bf[n] = float(line[60:66])

print("Crystallographic B-factors of J8I (PDB 8Q3U, 1.10 A):")
for lbl, grp in (("zinc-binding HEAD", HEAD), ("LINKER", LINKER), ("TAIL", TAIL)):
    v = [bf[n] for n in grp if n in bf]
    print(f"  {lbl:<20} mean B = {np.mean(v):5.1f}  (range {min(v):.1f}-{max(v):.1f}, n={len(v)})")
print("  -> a higher B-factor means the atom is genuinely more mobile in the crystal")

# ---- measured results (from the runs performed in this session) --------------
conditions = ["Vina\nneutral", "Vina\nanionic", "AD4Zn\nneutral", "AD4Zn\nanionic"]
top_rmsd = [10.068, 10.104, 10.068, 4.120]
top_znn1 = [15.745, 15.794, 15.913, 2.191]
moiety = {"zinc-binding\nHEAD": 0.785, "LINKER": 2.137, "TAIL": 5.297, "WHOLE": 4.120}

fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))

# Panel A - top-pose RMSD
ax = axes[0]
cols = ["#B0B7BE", "#B0B7BE", "#B0B7BE", "#1B7837"]
b = ax.bar(conditions, top_rmsd, color=cols, edgecolor="black", linewidth=0.7)
ax.axhline(2.0, ls="--", c="#D7301F", lw=1.6)
ax.text(3.45, 2.35, "2.0 A criterion", color="#D7301F", ha="right", fontsize=9)
for r, v in zip(b, top_rmsd):
    ax.text(r.get_x() + r.get_width() / 2, v + 0.25, f"{v:.2f}", ha="center", fontsize=9.5)
ax.set_ylabel("Top-pose heavy-atom RMSD (A)")
ax.set_title("A. Pose accuracy: only the combination works", fontweight="bold", fontsize=11)
ax.set_ylim(0, 12.5)

# Panel B - Zn-N1 distance
ax = axes[1]
b = ax.bar(conditions, top_znn1, color=cols, edgecolor="black", linewidth=0.7)
ax.axhline(1.942, ls="--", c="#2C7FB8", lw=1.6)
ax.text(0.0, 3.1, "crystal 1.94 A", color="#2C7FB8", ha="center", fontsize=9)
for r, v in zip(b, top_znn1):
    ax.text(r.get_x() + r.get_width() / 2, v + 0.4, f"{v:.2f}", ha="center", fontsize=9.5)
ax.set_ylabel("Zn - sulfonamide N1 distance (A)")
ax.set_title("B. The zinc anchor: formed only with AD4Zn + anionic",
             fontweight="bold", fontsize=11)
ax.set_ylim(0, 19)

# Panel C - moiety breakdown
ax = axes[2]
names = list(moiety.keys())
vals = [moiety[k] for k in names]
mcols = ["#1B7837", "#A6D96A", "#D7301F", "#4A4A4A"]
b = ax.barh(names[::-1], vals[::-1], color=mcols[::-1], edgecolor="black", linewidth=0.7)
ax.axvline(2.0, ls="--", c="#D7301F", lw=1.6)
for r, v in zip(b, vals[::-1]):
    ax.text(v + 0.12, r.get_y() + r.get_height() / 2, f"{v:.2f}", va="center", fontsize=9.5)
ax.set_xlabel("RMSD to crystal (A)")
ax.set_title("C. Where the residual error lives\n(AD4Zn + anionic, top pose)",
             fontweight="bold", fontsize=11)
ax.set_xlim(0, 6.6)

fig.suptitle("Figure D1. J8I redocking validation into CA7 (PDB 8Q3U): "
             "protocol comparison and pose anatomy",
             fontweight="bold", fontsize=13, y=1.00)
fig.text(0.5, -0.03,
         "All runs: identical receptor, box centre (19.409, 23.598, 3.367), 22 A box, seed 5678, "
         "exhaustiveness 100, 20 modes.  Only the scoring function and the ligand protonation differ.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
out = os.path.join(FIG, "Figure_D1_redocking_validation.png")
fig.savefig(out, dpi=300, bbox_inches="tight")
print(f"\nwrote {out}")
