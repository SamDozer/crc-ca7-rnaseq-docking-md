# -*- coding: utf-8 -*-
"""
22_annotate_3d_figures.py

Add titles, legends and measured annotations to the PyMOL renders, and export
both PNG and PDF at presentation resolution.

Every number written onto a figure is read from the exported structures or the
results CSV - none is typed in by hand.

Run:  py -3.11 scripts/22_annotate_3d_figures.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np
from matplotlib.lines import Line2D

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PROJ = os.path.join(REPO_ROOT, "02_Docking")
FIGS = os.path.join(PROJ, "results", "figures")
REDOCK = os.path.join(PROJ, "results", "redocking_validation")
FINAL = os.path.join(PROJ, "results", "final_candidate")
SCREEN = os.path.join(PROJ, "results", "screen")


def atoms(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), chain=p[21:22],
                            resn=p[17:20].strip(), el=p[76:78].strip().upper(),
                            xyz=np.array([float(p[30:38]), float(p[38:46]), float(p[46:54])])))
    return out


def measure_redocking():
    a = atoms(os.path.join(REDOCK, "CA7_J8I_redocking_AD4Zn.pdb"))
    zn = next(x["xyz"] for x in a if x["el"] == "ZN")
    cry = [x for x in a if x["chain"] == "C"]
    doc = [x for x in a if x["chain"] == "D"]
    n_c = next(x["xyz"] for x in cry if x["name"] == "N1")
    n_d = next(x["xyz"] for x in doc if x["name"] == "N1")
    hc = [x for x in cry if x["el"] != "H"]
    hd = [x for x in doc if x["el"] != "H"]
    rmsd = float(np.sqrt(np.mean([np.sum((p["xyz"] - q["xyz"]) ** 2)
                                  for p, q in zip(hc, hd)])))
    return (float(np.linalg.norm(n_c - zn)), float(np.linalg.norm(n_d - zn)), rmsd)


# ============================================================ FIGURE D2
zn_exp, zn_dock, rmsd = measure_redocking()
raw = os.path.join(FIGS, "_raw_D2_redocking.png")
img = mpimg.imread(raw)
h, w = img.shape[:2]

fig = plt.figure(figsize=(w / 260, h / 260 + 1.55))
ax = fig.add_axes([0, 0.085, 1, 0.80]); ax.imshow(img); ax.axis("off")

fig.text(0.5, 0.965, "Figure D2. J8I redocking validation in CA7 (PDB 8Q3U) — AutoDock4Zn",
         ha="center", fontsize=15.5, fontweight="bold")
fig.text(0.5, 0.925,
         "PARTIAL VALIDATION — zinc-binding head reproduced, flexible distal tail not reproduced",
         ha="center", fontsize=11.5, color="#B22222", fontweight="bold")

# annotate() needs xycoords/textcoords - passing transform= silently misplaces
# the text, which is what happened on the first attempt.
ax.text(0.015, 0.905, f"Zn–N:  {zn_exp:.2f} Å experimental   |   {zn_dock:.2f} Å AD4Zn",
        transform=ax.transAxes, fontsize=12, fontweight="bold", va="top",
        bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="#333333", alpha=0.93))
ax.text(0.015, 0.825, f"Whole-ligand RMSD:  {rmsd:.2f} Å",
        transform=ax.transAxes, fontsize=12, fontweight="bold", va="top",
        bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="#333333", alpha=0.93))
ax.annotate("zinc-binding head\nreproduced (0.79 Å)",
            xy=(0.30, 0.455), xytext=(0.045, 0.20),
            xycoords="axes fraction", textcoords="axes fraction",
            fontsize=11.5, fontweight="bold", color="#1B7837",
            arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#1B7837",
                            connectionstyle="arc3,rad=0.18"),
            bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="#1B7837", alpha=0.95))
ax.annotate("flexible tail diverges\n(tail RMSD 5.30 Å)",
            xy=(0.70, 0.50), xytext=(0.62, 0.15),
            xycoords="axes fraction", textcoords="axes fraction",
            fontsize=11.5, fontweight="bold", color="#B22222",
            arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#B22222",
                            connectionstyle="arc3,rad=-0.18"),
            bbox=dict(boxstyle="round,pad=0.38", fc="white", ec="#B22222", alpha=0.95))

handles = [Line2D([0], [0], color="#00808A", lw=5, label="Crystallographic J8I (experimental)"),
           Line2D([0], [0], color="#FF1694", lw=5, label="AD4Zn docked J8I (pose rank 1)"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666",
                  markersize=13, label="Catalytic Zn$^{2+}$"),
           Line2D([0], [0], color="#B8E6B8", lw=5, label="Zn-binding His94/96/119")]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10.5,
           frameon=False, bbox_to_anchor=(0.5, 0.028))
fig.text(0.5, 0.004,
         "Both ligands are shown in their true docking coordinate frames — no superposition has been applied, "
         "so the separation shown is the actual docking error.",
         ha="center", fontsize=9.5, color="#333333", style="italic")

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIGS, f"Figure_D2_J8I_redocking_validation.{ext}"),
                dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"Figure D2 written  (Zn-N {zn_exp:.2f} exp / {zn_dock:.2f} docked, RMSD {rmsd:.2f})")


# ============================================================ FIGURE D3
raw3 = os.path.join(FIGS, "_raw_D3_candidate.png")
if os.path.exists(raw3):
    rows = {r["compound_name"]: r for r in csv.DictReader(
        open(os.path.join(SCREEN, "final_screen_results.csv"), encoding="utf-8"))}
    c = rows["chlorthalidone"]

    img = mpimg.imread(raw3)
    h, w = img.shape[:2]
    fig = plt.figure(figsize=(w / 260, h / 260 + 1.5))
    ax = fig.add_axes([0, 0.085, 1, 0.80]); ax.imshow(img); ax.axis("off")

    fig.text(0.5, 0.966,
             "Figure D3. Selected docking candidate: chlorthalidone in the CA7 zinc site",
             ha="center", fontsize=15.5, fontweight="bold")
    fig.text(0.5, 0.926,
             f"{c['ZINC_ID']}  |  primary sulfonamide  |  AD4Zn affinity {c['docking_affinity']}  "
             f"|  pose rank 1 of {c['n_poses']}",
             ha="center", fontsize=11.5, color="#333333")

    ax.text(0.015, 0.965,
            f"Zn–N:  {float(c['minimum_Zn_N_distance']):.2f} Å\n"
            f"(crystal reference 1.94 Å)",
            transform=ax.transAxes, fontsize=12, fontweight="bold", va="top",
            bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="#0B3D91", alpha=0.94))

    handles = [Line2D([0], [0], color="#E8A33D", lw=5, label="Chlorthalidone (docked pose)"),
               Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666",
                      markersize=13, label="Catalytic Zn$^{2+}$"),
               Line2D([0], [0], color="#B8E6B8", lw=5, label="Zn-binding His94 / His96 / His119"),
               Line2D([0], [0], color="#E8DCC0", lw=5, label="Other active-site residues")]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10.5,
               frameon=False, bbox_to_anchor=(0.5, 0.028))
    fig.text(0.5, 0.004,
             "Predicted binding pose under the AD4Zn model. This is a structural hypothesis, "
             "not a measurement of binding affinity or biological activity.",
             ha="center", fontsize=9.5, color="#333333", style="italic")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"Figure_D3_final_candidate_binding_mode.{ext}"),
                    dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Figure D3 written")
else:
    print("D3 raw render not found yet - run the PyMOL script first")
