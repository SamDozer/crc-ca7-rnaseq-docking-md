# -*- coding: utf-8 -*-
"""
make_overview.py — the one-picture summary of the whole project (docs/pipeline_overview.png).

Every number on the figure is taken from 04_Report/REPORT_DATA_CHECK.md, which is itself
re-derived from the result files by 01_RNAseq/scripts/10_verify_report_numbers.py.
The thumbnails are the project's own figures, unmodified.

Run:  python docs/make_overview.py
"""
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
R = os.path.join(REPO_ROOT, "01_RNAseq", "figures")
D = os.path.join(REPO_ROOT, "02_Docking", "results", "figures")
M = os.path.join(REPO_ROOT, "03_Molecular_Dynamics", "results")
OUT = os.path.join(REPO_ROOT, "docs", "pipeline_overview.png")

INK, MUTED, RULE = "#16233b", "#51596b", "#d9dde5"

STAGES = [
    dict(
        n="1", title="RNA-seq & functional enrichment", color="#2166ac", tint="#eef4fb",
        points=[
            "GSE50760: tumour vs matched normal colon, 6 patients (12 samples)",
            "DESeq2, paired design  ~ patient + condition",
            "19,089 genes tested  →  5,038 at FDR < 0.05  →  2,854 DEGs with |log2FC| ≥ 1",
            "894 up  ·  1,960 down in tumour",
            "GO / KEGG / GSEA: proliferation up; differentiated epithelium and transport lost",
        ],
        thumbs=[(os.path.join(R, "Figure_07_volcano.png"), "Volcano plot"),
                (os.path.join(R, "Figure_13_GO_BP_downregulated.png"), "GO BP, down-regulated")],
    ),
    dict(
        n="2", title="Candidate panel, validation & target choice", color="#6a3d9a",
        tint="#f4effa",
        points=[
            "Ten-gene panel locked; all ten verified protein-coding (NCBI / Ensembl)",
            "Reproduced 10/10 in an independent 34-patient cohort (GSE292858), 97.8 % agreement",
            "CA7 selected: log2FC −5.06, padj 1.4 × 10⁻¹², 1.10 Å ligand-bound structure (PDB 8Q3U)",
            "CA7 is DOWN in tumour → studied as a structural / biomarker target, not a therapy",
        ],
        thumbs=[(os.path.join(R, "Figure_10_top10_DEGs.png"), "Locked top-10 panel"),
                (os.path.join(R, "Figure_18_independent_validation.png"),
                 "Independent validation")],
    ),
    dict(
        n="3", title="Zinc-site docking (AutoDock4Zn)", color="#c2570c", tint="#fdf2ea",
        points=[
            "Plain Vina redocking of J8I failed (10.07 Å) — a scoring failure, not a search failure",
            "2 × 2 test: only AutoDock4Zn + anionic sulfonamide recovered the zinc anchor "
            "(head 0.785 Å; whole ligand 4.12 Å → partial validation)",
            "20-compound ZINC20 screen: Zn–N < 2.5 Å in 11/11 primary sulfonamides vs 0/9 controls",
            "Docking score did NOT separate the classes (7/11 in the top 11)",
            "Chlorthalidone selected: Zn–N 1.93 Å (crystal 1.94 Å) — a known CA inhibitor",
        ],
        thumbs=[(os.path.join(D, "Figure_D7_affinity_vs_ZnN.png"), "Geometry vs score"),
                (os.path.join(D, "Figure_D3_final_candidate_binding_mode.png"),
                 "Chlorthalidone docked pose")],
    ),
    dict(
        n="4", title="Molecular dynamics (CHARMM36m + CGenFF)", color="#1b7f5e", tint="#ecf7f2",
        points=[
            "CHARMM-GUI build: CA7 + Zn²⁺ + anionic ligand, TIP3P, 0.15 M NaCl — 41,271 atoms",
            "GROMACS 2026.3 (GPU): minimisation → 125 ps NVT → 250 ps NPT → 6 ns production",
            "Zn–N 2.214 ± 0.065 Å; site four-coordinate in 100 % of frames",
            "Backbone RMSD 0.94 Å · ligand RMSD 1.55 Å · 87.9 % of ligand surface buried",
        ],
        thumbs=[(os.path.join(M, "Figure_M1_zinc_coordination.png"), "Zinc shell over 6 ns"),
                (os.path.join(M, "Figure_M8_pocket_surface.png"), "Ligand in the pocket, 6 ns")],
    ),
]

FOOT = ("Scope — computational structural evidence only: not proof of binding or inhibition, "
        "and no therapeutic claim (CA7 is down-regulated in colorectal cancer).   "
        "Main limits — partial redocking validation · non-bonded zinc model · CGenFF analogy "
        "penalty 156.5 for the sulfonamide · one 6 ns trajectory.")

# ---------------------------------------------------------------- layout (inches)
W = 12.0
WRAP, LINE_IN, BULLET_GAP_IN = 52, 0.222, 0.10
HEAD_IN, TITLE_IN, CAP_IN, GAP_IN, FOOT_IN, MARGIN_IN = 1.75, 0.95, 0.42, 0.26, 0.95, 0.30

for s in STAGES:
    s["wrapped"] = [textwrap.wrap(p, WRAP) for p in s["points"]]
    text_h = sum(len(w) * LINE_IN + BULLET_GAP_IN for w in s["wrapped"])
    s["h_in"] = max(TITLE_IN + text_h + CAP_IN, 3.15)

H = HEAD_IN + sum(s["h_in"] for s in STAGES) + GAP_IN * (len(STAGES) - 1) + FOOT_IN + 2 * MARGIN_IN
fig = plt.figure(figsize=(W, H), dpi=200)
fig.patch.set_facecolor("white")
fy = lambda inches_from_top: 1 - inches_from_top / H        # noqa: E731
fh = lambda inches: inches / H                               # noqa: E731


def box(x, y, w, h, fc, ec, lw=1.2, r=0.010):
    # zorder below the thumbnail axes, or the opaque tint hides the images
    fig.patches.append(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                      transform=fig.transFigure, fc=fc, ec=ec, lw=lw,
                                      zorder=-10))


# ------------------------------------------------------------------ header
fig.text(0.04, fy(MARGIN_IN + 0.10), "From RNA-seq to a simulated protein–ligand complex",
         fontsize=27, weight="bold", color=INK, va="top")
fig.text(0.04, fy(MARGIN_IN + 0.72), "Colorectal cancer  ·  carbonic anhydrase VII (CA7)  ·  "
         "zinc-aware docking  ·  molecular dynamics", fontsize=14.5, color=MUTED, va="top")
fig.text(0.04, fy(MARGIN_IN + 1.10), "Hossam Mahmoud El-Basiouny", fontsize=13, color=INK,
         va="top", style="italic")

# ------------------------------------------------------------------ stages
TX0 = 0.105
TH0, THW = 0.550, 0.200
cursor = MARGIN_IN + HEAD_IN
for i, s in enumerate(STAGES):
    top_in, h_in = cursor, s["h_in"]
    y0, bh = fy(top_in + h_in), fh(h_in)
    box(0.03, y0, 0.94, bh, s["tint"], s["color"], lw=1.6)

    fig.patches.append(FancyBboxPatch((0.045, fy(top_in + 0.72)), 0.045, fh(0.52),
                                      boxstyle="round,pad=0,rounding_size=0.008",
                                      transform=fig.transFigure, fc=s["color"], ec="none",
                                      zorder=-5))
    fig.text(0.0675, fy(top_in + 0.46), s["n"], fontsize=19, weight="bold", color="white",
             ha="center", va="center")
    fig.text(TX0, fy(top_in + 0.46), s["title"], fontsize=17.5, weight="bold",
             color=s["color"], va="center")

    yy = top_in + TITLE_IN
    for lines in s["wrapped"]:
        fig.text(TX0, fy(yy), "•", fontsize=13, color=s["color"], va="top", weight="bold")
        fig.text(TX0 + 0.016, fy(yy), "\n".join(lines), fontsize=12.2, color=INK, va="top",
                 linespacing=1.28)
        yy += len(lines) * LINE_IN + BULLET_GAP_IN

    # thumbnails fill the band height, captions underneath
    ax_top, ax_bot = top_in + 0.22, top_in + h_in - CAP_IN
    for k, (path, cap) in enumerate(s["thumbs"]):
        x = TH0 + k * (THW + 0.01)
        ax = fig.add_axes([x, fy(ax_bot), THW, fh(ax_bot - ax_top)], zorder=5)
        ax.imshow(mpimg.imread(path))
        ax.set_axis_off()
        fig.text(x + THW / 2, fy(top_in + h_in - 0.20), cap, fontsize=10.5, color=MUTED,
                 ha="center", va="center")

    if i < len(STAGES) - 1:
        fig.patches.append(FancyArrowPatch((0.0675, fy(top_in + h_in + 0.02)),
                                           (0.0675, fy(top_in + h_in + GAP_IN - 0.01)),
                                           transform=fig.transFigure, arrowstyle="-|>",
                                           mutation_scale=18, color=MUTED, lw=1.6))
    cursor += h_in + GAP_IN

# ------------------------------------------------------------------ footer
ftop = cursor - GAP_IN + 0.22
box(0.03, fy(ftop + FOOT_IN - 0.15), 0.94, fh(FOOT_IN - 0.15), "#f5f6f8", RULE, lw=1.0)
fig.text(0.045, fy(ftop + (FOOT_IN - 0.15) / 2), "\n".join(textwrap.wrap(FOOT, 128)),
         fontsize=10.6, color=MUTED, va="center", linespacing=1.35)

fig.savefig(OUT, dpi=200, facecolor="white")
print(f"wrote {os.path.relpath(OUT, REPO_ROOT)}  ({W:.0f} x {H:.1f} in)")