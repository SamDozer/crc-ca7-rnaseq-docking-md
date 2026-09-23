# -*- coding: utf-8 -*-
"""
make_overview.py — the one-picture summary of the whole project (docs/pipeline_overview.png).

Every number on the figure is taken from 04_Report/REPORT_DATA_CHECK.md, which is itself
re-derived from the result files by 01_RNAseq/scripts/10_verify_report_numbers.py.
The panels are the project's own figures, unmodified.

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
            "GSE50760: primary tumour vs matched normal colon, 6 patients (12 samples)",
            "DESeq2 with a patient-blocked design  ~ patient + condition",
            "19,089 genes tested  →  5,038 at FDR < 0.05  →  2,854 DEGs with |log2FC| ≥ 1 "
            "(894 up · 1,960 down in tumour)",
            "GO / KEGG / GSEA: proliferation and ribosome biogenesis up; differentiated "
            "epithelium, ion transport and immune/lymphoid programmes down",
        ],
        rows=[
            [(os.path.join(R, "Figure_03_PCA.png"), "PCA — tumour vs normal"),
             (os.path.join(R, "Figure_07_volcano.png"), "Volcano plot"),
             (os.path.join(R, "Figure_09_DEG_heatmap.png"), "Top DEG heatmap")],
            [(os.path.join(R, "Figure_12_GO_BP_upregulated.png"), "GO BP — up in tumour"),
             (os.path.join(R, "Figure_13_GO_BP_downregulated.png"), "GO BP — down in tumour"),
             (os.path.join(R, "Figure_16_GSEA_NES.png"), "GSEA — normalised enrichment")],
        ],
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
        rows=[
            [(os.path.join(R, "Figure_10_top10_DEGs.png"), "Locked ten-gene panel"),
             (os.path.join(R, "Figure_18_independent_validation.png"),
              "Independent validation (GSE292858)"),
             (os.path.join(R, "Figure_19_integrated_pathway_gene_network.png"),
              "Pathway–gene network")],
        ],
    ),
    dict(
        n="3", title="Zinc-site docking (AutoDock4Zn)", color="#c2570c", tint="#fdf2ea",
        points=[
            "Plain Vina redocking of J8I failed (10.07 Å) — a scoring failure, not a search failure",
            "2 × 2 test: only AutoDock4Zn + anionic sulfonamide recovered the zinc anchor "
            "(head group 0.785 Å; whole ligand 4.12 Å → partial validation)",
            "20-compound ZINC20 screen: Zn–N < 2.5 Å in 11/11 primary sulfonamides vs 0/9 controls; "
            "the docking score did NOT separate the classes",
            "Chlorthalidone selected: Zn–N 1.93 Å (crystal 1.94 Å) — a known CA inhibitor",
        ],
        rows=[
            [(os.path.join(D, "Figure_D2_J8I_redocking_validation.png"), "J8I redocking control"),
             (os.path.join(D, "Figure_D7_affinity_vs_ZnN.png"), "Zn–N geometry vs score"),
             (os.path.join(D, "Figure_D3_final_candidate_binding_mode.png"),
              "Chlorthalidone docked pose")],
        ],
    ),
    dict(
        n="4", title="Molecular dynamics (CHARMM36m + CGenFF)", color="#1b7f5e", tint="#ecf7f2",
        points=[
            "CHARMM-GUI build: CA7 + Zn²⁺ + anionic chlorthalidone, TIP3P, 0.15 M NaCl — 41,271 atoms",
            "GROMACS 2026.3 on GPU: minimisation → 125 ps NVT → 250 ps NPT → 6 ns production at 310 K",
            "Zn–N 2.214 ± 0.065 Å; zinc site four-coordinate in 61/61 frames",
            "Backbone RMSD 0.94 Å · ligand RMSD 1.55 Å · Cα RMSF 0.63 Å · 87.9 % of ligand surface buried",
        ],
        rows=[
            [(os.path.join(M, "Figure_M1_zinc_coordination.png"), "Zinc shell over 6 ns"),
             (os.path.join(M, "Figure_M2_rmsd.png"), "Protein and ligand RMSD"),
             (os.path.join(M, "Figure_M3_rmsf.png"), "Per-residue RMSF")],
            [(os.path.join(M, "Figure_M5_sasa.png"), "Solvent-accessible surface"),
             (os.path.join(M, "Figure_M7_pose_overlay.png"), "Start vs 6 ns pose"),
             (os.path.join(M, "Figure_M8_pocket_surface.png"), "Ligand in the pocket, 6 ns")],
        ],
    ),
]

FOOT = ("Scope — computational structural evidence only: not proof of binding or inhibition, "
        "and no therapeutic claim (CA7 is down-regulated in colorectal cancer).   "
        "Main limits — partial redocking validation · non-bonded zinc model · CGenFF analogy "
        "penalty 156.5 for the sulfonamide · one 6 ns trajectory.")

# ---------------------------------------------------------------- layout (inches)
W = 12.0
X0_IN, X1_IN = 0.36, 11.64            # band edges
PX0_IN, PX1_IN = 0.60, 11.40          # panel row extent
PANEL_GAP_IN, MAX_PANEL_H = 0.22, 3.30
WRAP, LINE_IN, BULLET_GAP_IN = 104, 0.245, 0.09
HEAD_IN, TITLE_IN, CAP_IN, ROW_GAP_IN, GAP_IN, FOOT_IN, MARGIN_IN = \
    1.75, 0.92, 0.36, 0.14, 0.34, 0.95, 0.30

for s in STAGES:
    s["wrapped"] = [textwrap.wrap(p, WRAP) for p in s["points"]]
    s["text_h"] = sum(len(w) * LINE_IN + BULLET_GAP_IN for w in s["wrapped"])
    s["row_h"] = []
    for row in s["rows"]:
        ars = []
        for path, _ in row:
            im = mpimg.imread(path)
            ars.append(im.shape[1] / im.shape[0])
        avail = (PX1_IN - PX0_IN) - PANEL_GAP_IN * (len(row) - 1)
        s["row_h"].append((min(avail / sum(ars), MAX_PANEL_H), ars))
    s["h_in"] = (TITLE_IN + s["text_h"] + 0.12
                 + sum(h + CAP_IN for h, _ in s["row_h"])
                 + ROW_GAP_IN * (len(s["rows"]) - 1) + 0.18)

H = HEAD_IN + sum(s["h_in"] for s in STAGES) + GAP_IN * (len(STAGES) - 1) + FOOT_IN + 2 * MARGIN_IN
fig = plt.figure(figsize=(W, H), dpi=200)
fig.patch.set_facecolor("white")
fx = lambda inches: inches / W                               # noqa: E731
fy = lambda inches_from_top: 1 - inches_from_top / H        # noqa: E731
fh = lambda inches: inches / H                               # noqa: E731


def box(x, y, w, h, fc, ec, lw=1.2, r=0.010):
    # zorder below the panel axes, or the opaque tint hides the images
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
cursor = MARGIN_IN + HEAD_IN
for i, s in enumerate(STAGES):
    top_in, h_in = cursor, s["h_in"]
    box(fx(X0_IN), fy(top_in + h_in), fx(X1_IN - X0_IN), fh(h_in), s["tint"], s["color"], lw=1.6)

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
        fig.text(TX0, fy(yy), "•", fontsize=13.5, color=s["color"], va="top", weight="bold")
        fig.text(TX0 + 0.016, fy(yy), "\n".join(lines), fontsize=12.8, color=INK, va="top",
                 linespacing=1.28)
        yy += len(lines) * LINE_IN + BULLET_GAP_IN

    # rows of full-width panels, equal height per row, caption under each
    yy += 0.12
    for row, (ph, ars) in zip(s["rows"], s["row_h"]):
        widths = [a * ph for a in ars]
        total = sum(widths) + PANEL_GAP_IN * (len(row) - 1)
        x = (PX0_IN + PX1_IN) / 2 - total / 2
        for (path, cap), w in zip(row, widths):
            ax = fig.add_axes([fx(x), fy(yy + ph), fx(w), fh(ph)], zorder=5)
            ax.imshow(mpimg.imread(path))
            ax.set_axis_off()
            fig.patches.append(FancyBboxPatch((fx(x), fy(yy + ph)), fx(w), fh(ph),
                                              boxstyle="square,pad=0",
                                              transform=fig.transFigure, fc="white",
                                              ec=RULE, lw=0.8, zorder=-4))
            fig.text(fx(x + w / 2), fy(yy + ph + CAP_IN / 2), cap, fontsize=11.5,
                     color=MUTED, ha="center", va="center", weight="semibold")
            x += w + PANEL_GAP_IN
        yy += ph + CAP_IN + ROW_GAP_IN

    if i < len(STAGES) - 1:
        fig.patches.append(FancyArrowPatch((0.0675, fy(top_in + h_in + 0.02)),
                                           (0.0675, fy(top_in + h_in + GAP_IN - 0.01)),
                                           transform=fig.transFigure, arrowstyle="-|>",
                                           mutation_scale=18, color=MUTED, lw=1.6))
    cursor += h_in + GAP_IN

# ------------------------------------------------------------------ footer
ftop = cursor - GAP_IN + 0.22
box(fx(X0_IN), fy(ftop + FOOT_IN - 0.15), fx(X1_IN - X0_IN), fh(FOOT_IN - 0.15), "#f5f6f8",
    RULE, lw=1.0)
fig.text(0.045, fy(ftop + (FOOT_IN - 0.15) / 2), "\n".join(textwrap.wrap(FOOT, 128)),
         fontsize=10.6, color=MUTED, va="center", linespacing=1.35)

fig.savefig(OUT, dpi=200, facecolor="white")
print(f"wrote {os.path.relpath(OUT, REPO_ROOT)}  ({W:.0f} x {H:.1f} in)")
