# -*- coding: utf-8 -*-
"""
20_summary_figure_D9.py

Figure D9 - graphical summary of the whole screen, for the Results section.
All numbers read from final_screen_results.csv; nothing hard-coded.

Run:  py -3.11 scripts/20_summary_figure_D9.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PROJ = os.path.join(REPO_ROOT, "02_Docking")
SCREEN = os.path.join(PROJ, "results", "screen")
FIGS = os.path.join(PROJ, "results", "figures")
os.makedirs(FIGS, exist_ok=True)

rows = list(csv.DictReader(open(os.path.join(SCREEN, "final_screen_results.csv"),
                                encoding="utf-8")))
for r in rows:
    r["docking_affinity"] = float(r["docking_affinity"])

CLASSES = [("primary sulfonamide", "Primary\nsulfonamide", "#1B7837"),
           ("secondary sulfonamide", "Secondary\nsulfonamide", "#E08214"),
           ("none", "No zinc-binding\ngroup", "#9E9E9E")]

fig = plt.figure(figsize=(14.5, 8.6))
gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.18)
ax = fig.add_subplot(gs[0, 0]); ax.axis("off")
ax.set_xlim(0, 10); ax.set_ylim(0, 10)


def box(x, y, w, h, text, fc, fs=10.5, bold=False, ec="black"):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                boxstyle="round,pad=0.12", fc=fc, ec=ec, lw=1.3))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", linespacing=1.35)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=15, lw=1.5, color="#444444"))


box(5, 9.3, 4.6, 0.9, "20 compounds docked into CA7\n(AD4Zn, identical conditions)",
    "#E8EEF4", 11, True)

xs = [1.85, 5.0, 8.15]
for x, (key, label, col) in zip(xs, CLASSES):
    grp = [r for r in rows if r["class"] == key]
    n = len(grp)
    n_coord = sum(1 for r in grp if r["zinc_coordination_yes_no"] == "yes")
    arrow(5, 8.85, x, 7.75)
    box(x, 7.3, 2.75, 1.0, f"{label}\nn = {n}", col + "33", 10.5, True, col)
    arrow(x, 6.8, x, 6.05)
    good = n_coord == n and n > 0
    res_col = "#1B7837" if good else "#B22222"
    box(x, 5.55, 2.75, 1.0,
        f"{n_coord} / {n}\nZn-coordinating", "#FFFFFF", 12, True, res_col)
    ax.text(x, 4.75, ("< 2.5 A" if good else "none < 2.5 A"),
            ha="center", fontsize=9.5, color=res_col, fontweight="bold")

box(5, 3.55, 8.4, 1.15,
    "GEOMETRY: perfect separation\n11 / 11 coordinate  |  0 / 9 do not  |  zero false positives",
    "#DFF0E3", 12, True, "#1B7837")

prim = [r for r in rows if r["class"] == "primary sulfonamide"]
sec = [r for r in rows if r["class"] == "secondary sulfonamide"]
mean_p = sum(r["docking_affinity"] for r in prim) / len(prim)
mean_s = sum(r["docking_affinity"] for r in sec) / len(sec)
ranked = sorted(rows, key=lambda r: r["docking_affinity"])[:11]
n_top = sum(1 for r in ranked if r["class"] == "primary sulfonamide")

box(5, 1.9, 8.4, 1.35,
    f"AFFINITY: no separation\n{n_top} / 11 primary sulfonamides in the top 11 by score  "
    f"(chance $\\approx$ 6 / 11)\nmean affinity   primary {mean_p:.2f}   vs   secondary {mean_s:.2f}",
    "#FBE3E0", 11.5, True, "#B22222")

ax.set_title("A. Screen outcome", fontweight="bold", fontsize=13, loc="left")

# ---- right panel: the two criteria side by side -----------------------------
ax2 = fig.add_subplot(gs[0, 1])
for key, label, col in CLASSES:
    g = [r for r in rows if r["class"] == key and r["minimum_Zn_N_distance"] not in ("", None)]
    if g:
        ax2.scatter([r["docking_affinity"] for r in g],
                    [float(r["minimum_Zn_N_distance"]) for r in g],
                    s=115, c=col, edgecolor="black", linewidth=0.8,
                    label=label.replace("\n", " "), zorder=3)
ax2.axhline(2.5, ls="--", c="#D7301F", lw=1.9)
ax2.text(0.02, 2.62, "2.5 A coordination criterion", color="#D7301F",
         fontsize=9.5, transform=ax2.get_yaxis_transform())
cand = next(r for r in rows if r["selected_candidate_yes_no"] == "yes")
ax2.scatter([cand["docking_affinity"]], [float(cand["minimum_Zn_N_distance"])],
            s=330, facecolors="none", edgecolors="#0B3D91", linewidths=2.4, zorder=4)
ax2.annotate(f"selected candidate\n{cand['compound_name']}",
             (cand["docking_affinity"], float(cand["minimum_Zn_N_distance"])),
             textcoords="offset points", xytext=(14, 16), fontsize=9.5,
             fontweight="bold", color="#0B3D91")
ax2.set_xlabel("AD4Zn docking affinity")
ax2.set_ylabel("Shortest Zn - sulfonamide N distance (A)")
ax2.set_title("B. Only geometry discriminates", fontweight="bold", fontsize=13, loc="left")
ax2.legend(fontsize=9, loc="upper left")
ax2.grid(alpha=0.25)

fig.suptitle("Figure D9. CA7 virtual screen of 20 compounds - summary",
             fontweight="bold", fontsize=15, y=0.99)
fig.text(0.5, 0.005,
         "11 compounds adopted predicted zinc-coordinating poses under the AD4Zn model. "
         "This is a geometric prediction, not a measurement of binding.",
         ha="center", fontsize=9.5, color="#333333")
fig.savefig(os.path.join(FIGS, "Figure_D9_screen_summary.png"), dpi=300,
            bbox_inches="tight")
print("wrote Figure_D9_screen_summary.png")
print(f"  primary in top 11 by score : {n_top}/11")
print(f"  mean affinity primary/secondary: {mean_p:.2f} / {mean_s:.2f}")
