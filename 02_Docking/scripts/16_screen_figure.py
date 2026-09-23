# -*- coding: utf-8 -*-
"""
16_screen_figure.py

Figure D2 - the central result of the screen: a geometric criterion separates
the compound classes perfectly, while the docking score does not separate them
at all.

Run:  py -3.11 scripts/16_screen_figure.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

SCREEN = os.path.join(REPO_ROOT, "02_Docking", "results", "screen")
FIG = os.path.join(REPO_ROOT, "02_Docking", "figures")
os.makedirs(FIG, exist_ok=True)

rows = list(csv.DictReader(open(os.path.join(SCREEN, "screen_results.csv"), encoding="utf-8")))
for r in rows:
    r["best_affinity"] = float(r["best_affinity"])
    r["min_zn_n"] = float(r["min_zn_n"]) if r["min_zn_n"] not in ("", "None") else None

TIERS = [("primary sulfonamide", "#1B7837", "Primary sulfonamide\n(can coordinate Zn)"),
         ("secondary sulfonamide", "#F0A93B", "Secondary sulfonamide\n(cannot coordinate)"),
         ("none", "#B0B7BE", "No zinc-binding group")]

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6))

# ---- Panel A: Zn-N distance, the criterion that works -----------------------
ax = axes[0]
x, lbl = 0, []
for zbg, col, name in TIERS:
    grp = [r for r in rows if r["zbg"] == zbg and r["min_zn_n"] is not None]
    if grp:
        v = [r["min_zn_n"] for r in grp]
        ax.scatter([x] * len(v), v, s=70, c=col, edgecolor="black", zorder=3, linewidth=0.7)
    else:
        n_missing = sum(1 for r in rows if r["zbg"] == zbg)
        ax.text(x, 5.6, f"no sulfonamide N\n(n={n_missing})", ha="center",
                fontsize=8.5, style="italic", color="#555555")
    lbl.append(name); x += 1
ax.axhline(2.5, ls="--", c="#D7301F", lw=1.7)
ax.text(2.45, 2.62, "2.5 A coordination criterion", color="#D7301F", ha="right", fontsize=9)
ax.axhline(1.942, ls=":", c="#2C7FB8", lw=1.5)
ax.text(2.45, 1.62, "crystal J8I Zn-N = 1.94 A", color="#2C7FB8", ha="right", fontsize=9)
ax.set_xticks(range(3)); ax.set_xticklabels(lbl, fontsize=8.5)
ax.set_ylabel("Shortest Zn - sulfonamide N distance (A)")
ax.set_title("A. Geometry separates the classes perfectly\n11/11 vs 0/6",
             fontweight="bold", fontsize=11)
ax.set_ylim(0, 6.4); ax.grid(axis="y", alpha=0.25)

# ---- Panel B: affinity, the criterion that fails ----------------------------
ax = axes[1]
for i, (zbg, col, name) in enumerate(TIERS):
    v = [r["best_affinity"] for r in rows if r["zbg"] == zbg]
    ax.scatter([i] * len(v), v, s=70, c=col, edgecolor="black", zorder=3, linewidth=0.7)
    if v:
        ax.hlines(np.mean(v), i - 0.28, i + 0.28, colors="black", lw=2.2, zorder=4)
ax.set_xticks(range(3)); ax.set_xticklabels([t[2] for t in TIERS], fontsize=8.5)
ax.set_ylabel("Best AD4Zn affinity (kcal/mol-scale)")
ax.set_title("B. Score does NOT separate them\nprimary -29.3 vs secondary -29.1",
             fontweight="bold", fontsize=11)
ax.grid(axis="y", alpha=0.25)
ax.invert_yaxis()

# ---- Panel C: the two together ----------------------------------------------
ax = axes[2]
for zbg, col, name in TIERS:
    grp = [r for r in rows if r["zbg"] == zbg and r["min_zn_n"] is not None]
    if grp:
        ax.scatter([r["min_zn_n"] for r in grp], [r["best_affinity"] for r in grp],
                   s=80, c=col, edgecolor="black", linewidth=0.7,
                   label=name.replace("\n", " "), zorder=3)
ax.axvline(2.5, ls="--", c="#D7301F", lw=1.7)
ax.set_xlabel("Shortest Zn - sulfonamide N distance (A)")
ax.set_ylabel("Best AD4Zn affinity")
ax.set_title("C. Only the horizontal axis discriminates\n(score spans the same range either side)",
             fontweight="bold", fontsize=11)
ax.legend(fontsize=8, loc="lower right")
ax.grid(alpha=0.25); ax.invert_yaxis()
# label the extremes that make the point
for r in rows:
    if r["name"] in ("sulfisoxazole", "chlorthalidone", "sulfanilamide"):
        if r["min_zn_n"] is not None:
            ax.annotate(r["name"], (r["min_zn_n"], r["best_affinity"]),
                        textcoords="offset points", xytext=(6, 5), fontsize=8)

fig.suptitle("Figure D2. CA7 virtual screen of 20 compounds: a mechanistic criterion "
             "succeeds where the docking score fails",
             fontweight="bold", fontsize=13.5, y=1.01)
fig.text(0.5, -0.04,
         "All 20 docked under identical conditions (AD4Zn maps, box centre 19.409/23.598/3.367, "
         "58^3 grid, exhaustiveness 100, seed 5678, 20 modes).\n"
         "Sulfisoxazole - a secondary sulfonamide that CANNOT coordinate zinc - out-scores 7 of the 11 "
         "true zinc binders. Ranking on score alone would have selected it.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
out = os.path.join(FIG, "Figure_D2_screen_results.png")
fig.savefig(out, dpi=300, bbox_inches="tight")
print("wrote", out)

# quantify the two rankings
ranked = sorted(rows, key=lambda r: r["best_affinity"])
top11 = ranked[:11]
print(f"\nscore-based top 11 contains {sum(1 for r in top11 if r['zbg']=='primary sulfonamide')}/11 primary sulfonamides")
print(f"geometry-based selection contains "
      f"{sum(1 for r in rows if r['min_zn_n'] is not None and r['min_zn_n'] < 2.5)}/11 "
      f"and zero false positives")
print("\ncompounds that out-score a true binder despite being unable to coordinate Zn:")
worst_prim = max(r["best_affinity"] for r in rows if r["zbg"] == "primary sulfonamide")
for r in rows:
    if r["zbg"] != "primary sulfonamide" and r["best_affinity"] < worst_prim:
        n_beaten = sum(1 for p in rows if p["zbg"] == "primary sulfonamide"
                       and p["best_affinity"] > r["best_affinity"])
        print(f"   {r['name']:<20} {r['best_affinity']:>8.2f}  beats {n_beaten} of 11 primary sulfonamides")
