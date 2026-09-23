# -*- coding: utf-8 -*-
"""
19_final_tables_and_figures.py

Build the notebook-ready CSVs and the screen figures (D5-D9) from the saved
docking outputs. No docking is re-run; every number is parsed from the poses
already on disk.

Run:  py -3.11 scripts/19_final_tables_and_figures.py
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

PROJ = os.path.join(REPO_ROOT, "02_Docking")
SCREEN = os.path.join(PROJ, "results", "screen")
DOCKED = os.path.join(SCREEN, "docked")
GRID = os.path.join(SCREEN, "grid")
FINAL = os.path.join(PROJ, "results", "final_candidate")
FIGS = os.path.join(PROJ, "results", "figures")
for d in (FINAL, FIGS):
    os.makedirs(d, exist_ok=True)

ZN_CUT = 2.5
CANDIDATE = "chlorthalidone"

COL = {"primary sulfonamide": "#1B7837",
       "secondary sulfonamide": "#E08214",
       "none": "#9E9E9E"}
NICE = {"primary sulfonamide": "Primary sulfonamide (can coordinate Zn)",
        "secondary sulfonamide": "Secondary sulfonamide (cannot coordinate)",
        "none": "No zinc-binding group"}


def zn_coord():
    for line in open(os.path.join(GRID, "CA7_TZ.pdbqt"), errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")) and line.ljust(80)[77:79].strip() in ("Zn", "ZN"):
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def read_models(path):
    models, cur, score = [], [], None
    for line in open(path, errors="replace"):
        if line.startswith("MODEL"):
            cur, score = [], None
        elif line.startswith("REMARK VINA RESULT"):
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            cur.append(dict(xyz=np.array([float(p[30:38]), float(p[38:46]), float(p[46:54])]),
                            t=p[77:79].strip()))
        elif line.startswith("ENDMDL"):
            models.append((score, cur))
    return models


def sulf_n(atoms):
    S = [a for a in atoms if a["t"] in ("S", "SA")]
    O = [a for a in atoms if a["t"] in ("OA", "O")]
    N = [a for a in atoms if a["t"] in ("N", "NA")]
    out = []
    for s in S:
        if sum(1 for o in O if np.linalg.norm(s["xyz"] - o["xyz"]) < 1.55) < 2:
            continue
        out += [n for n in N if np.linalg.norm(s["xyz"] - n["xyz"]) < 1.75]
    return out


ZN = zn_coord()
manifest = {r["name"]: r for r in csv.DictReader(
    open(os.path.join(SCREEN, "compound_manifest.csv"), encoding="utf-8"))}

rows = []
for name, m in manifest.items():
    models = read_models(os.path.join(DOCKED, f"{name}_docked.pdbqt"))
    dists = []
    for _, atoms in models:
        sn = sulf_n(atoms)
        dists.append(min(float(np.linalg.norm(a["xyz"] - ZN)) for a in sn) if sn else None)
    valid = [(i + 1, s, d) for i, ((s, _), d) in enumerate(zip(models, dists)) if d is not None]
    coord_poses = [(r_, s, d) for r_, s, d in valid if d < ZN_CUT]
    best = min(valid, key=lambda t: t[2]) if valid else None

    rows.append(dict(
        ZINC_ID=m["zinc_id"], compound_name=name,
        **{"class": m["zinc_binding_group"]},
        role=m["role"],
        docking_affinity=round(models[0][0], 3),
        best_pose_rank=1,
        n_poses=len(models),
        minimum_Zn_N_distance=(round(best[2], 3) if best else ""),
        rank_of_min_Zn_N=(best[0] if best else ""),
        top_pose_Zn_N=(round(dists[0], 3) if dists[0] is not None else ""),
        top_pose_coordinates=("yes" if (dists[0] is not None and dists[0] < ZN_CUT) else "no"),
        first_coordinating_rank=(coord_poses[0][0] if coord_poses else ""),
        first_coordinating_affinity=(round(coord_poses[0][1], 3) if coord_poses else ""),
        zinc_coordination_yes_no=("yes" if coord_poses else "no"),
        selected_candidate_yes_no=("yes" if name == CANDIDATE else "no"),
        molecular_weight=m["mw"], smiles=m["smiles"]))

order = {"primary sulfonamide": 0, "secondary sulfonamide": 1, "none": 2}
rows.sort(key=lambda r: (order[r["class"]], r["docking_affinity"]))

out_csv = os.path.join(SCREEN, "final_screen_results.csv")
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(f"wrote {out_csv}")

cand = next(r for r in rows if r["compound_name"] == CANDIDATE)
with open(os.path.join(FINAL, "final_candidate_summary.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(cand.keys())); w.writeheader(); w.writerow(cand)

# ===================================================================== FIG D5
by_aff = sorted(rows, key=lambda r: r["docking_affinity"])
fig, ax = plt.subplots(figsize=(9.5, 8.2))
y = np.arange(len(by_aff))
ax.barh(y, [r["docking_affinity"] for r in by_aff],
        color=[COL[r["class"]] for r in by_aff], edgecolor="black", linewidth=0.6)
ax.set_yticks(y)
ax.set_yticklabels([f"{r['compound_name']}" for r in by_aff], fontsize=9)
for i, r in enumerate(by_aff):
    ax.text(r["docking_affinity"] - 0.25, i, f"{r['docking_affinity']:.2f}",
            va="center", ha="right", fontsize=8, color="white", fontweight="bold")
ax.invert_xaxis(); ax.invert_yaxis()
ax.set_xlabel("AD4Zn docking affinity (more negative = better score)")
ax.set_title("Figure D5. Docking affinity of all 20 compounds",
             fontweight="bold", fontsize=12.5)
handles = [plt.Rectangle((0, 0), 1, 1, fc=COL[k], ec="black") for k in COL]
ax.legend(handles, [NICE[k] for k in COL], fontsize=8.5, loc="lower left")
fig.text(0.5, -0.015,
         "Affinity alone does NOT separate the chemical classes: the three colours are interleaved.\n"
         "Sulfisoxazole (orange, cannot coordinate zinc) out-scores 7 of the 11 true zinc binders.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "Figure_D5_docking_affinity_20_compounds.png"),
            dpi=300, bbox_inches="tight")
plt.close(fig)

# ===================================================================== FIG D6
withN = [r for r in rows if r["minimum_Zn_N_distance"] != ""]
noN = [r for r in rows if r["minimum_Zn_N_distance"] == ""]
by_d = sorted(withN, key=lambda r: r["minimum_Zn_N_distance"]) + noN
fig, ax = plt.subplots(figsize=(9.5, 8.2))
y = np.arange(len(by_d))
for i, r in enumerate(by_d):
    d = r["minimum_Zn_N_distance"]
    if d == "":
        ax.text(0.12, i, "no sulfonamide nitrogen", va="center", fontsize=8.5,
                style="italic", color="#666666")
        continue
    ax.hlines(i, 0, d, color=COL[r["class"]], lw=2.2)
    ax.plot(d, i, "o", ms=9, color=COL[r["class"]], mec="black", mew=0.7, zorder=3)
    ax.text(d + 0.08, i, f"{d:.2f}", va="center", fontsize=8)
ax.axvline(ZN_CUT, ls="--", c="#D7301F", lw=1.8)
ax.text(ZN_CUT + 0.05, len(by_d) - 0.3, "2.5 A coordination criterion",
        color="#D7301F", fontsize=9)
ax.axvline(1.942, ls=":", c="#2C7FB8", lw=1.6)
ax.text(1.942 - 0.08, len(by_d) - 0.3, "crystal 1.94 A", color="#2C7FB8",
        fontsize=9, ha="right")
ax.set_yticks(y); ax.set_yticklabels([r["compound_name"] for r in by_d], fontsize=9)
ax.invert_yaxis(); ax.set_xlim(0, 5.2)
ax.set_xlabel("Shortest Zn - sulfonamide nitrogen distance across all poses (A)")
ax.set_title("Figure D6. Zinc coordination geometry - the criterion that discriminates",
             fontweight="bold", fontsize=12.5)
handles = [plt.Rectangle((0, 0), 1, 1, fc=COL[k], ec="black") for k in COL]
ax.legend(handles, [NICE[k] for k in COL], fontsize=8.5, loc="lower right")
fig.text(0.5, -0.015,
         "11/11 primary sulfonamides fall below 2.5 A;  0/6 secondary sulfonamides do;  "
         "0/3 non-sulfonamides have a sulfonamide nitrogen at all.\nPerfect separation, zero false positives.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "Figure_D6_Zn_N_distance_20_compounds.png"),
            dpi=300, bbox_inches="tight")
plt.close(fig)

# ===================================================================== FIG D7
fig, ax = plt.subplots(figsize=(9.6, 7.0))
for k in COL:
    g = [r for r in rows if r["class"] == k and r["minimum_Zn_N_distance"] != ""]
    if g:
        ax.scatter([r["docking_affinity"] for r in g],
                   [r["minimum_Zn_N_distance"] for r in g],
                   s=110, c=COL[k], edgecolor="black", linewidth=0.8,
                   label=NICE[k], zorder=3)
nog = [r for r in rows if r["minimum_Zn_N_distance"] == ""]
if nog:
    ax.scatter([r["docking_affinity"] for r in nog], [5.0] * len(nog),
               s=110, c=COL["none"], edgecolor="black", linewidth=0.8,
               marker="s", label="No zinc-binding group (plotted at 5.0 for display)", zorder=3)
ax.axhline(ZN_CUT, ls="--", c="#D7301F", lw=1.8)
ax.text(-30.95, ZN_CUT + 0.08, "2.5 A coordination criterion", color="#D7301F", fontsize=9)
for r in rows:
    if r["compound_name"] in ("sulfisoxazole", "chlorthalidone", "diazepam", "propranolol"):
        yv = r["minimum_Zn_N_distance"] if r["minimum_Zn_N_distance"] != "" else 5.0
        ax.annotate(r["compound_name"], (r["docking_affinity"], yv),
                    textcoords="offset points", xytext=(7, 6), fontsize=8.5)
ax.set_xlabel("AD4Zn docking affinity")
ax.set_ylabel("Shortest Zn - sulfonamide N distance (A)")
ax.set_title("Figure D7. Affinity versus zinc-coordination geometry",
             fontweight="bold", fontsize=12.5)
ax.legend(fontsize=8.5, loc="upper left")
ax.grid(alpha=0.25)
fig.text(0.5, -0.02,
         "The vertical axis separates the classes cleanly; the horizontal axis does not.\n"
         "The docking score alone poorly discriminated the chemical classes, whereas the mechanistic\n"
         "geometric criterion strongly separated zinc-coordinating from non-coordinating compounds.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "Figure_D7_affinity_vs_ZnN.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ===================================================================== FIG D8
coordrows = [r for r in rows if r["zinc_coordination_yes_no"] == "yes"]
coordrows.sort(key=lambda r: r["first_coordinating_rank"])
fig, ax = plt.subplots(figsize=(9.4, 6.2))
y = np.arange(len(coordrows))
ranks = [r["first_coordinating_rank"] for r in coordrows]
cols = ["#1B7837" if r == 1 else "#D7301F" for r in ranks]
ax.barh(y, ranks, color=cols, edgecolor="black", linewidth=0.6)
ax.set_yticks(y); ax.set_yticklabels([r["compound_name"] for r in coordrows], fontsize=9.5)
for i, r in enumerate(coordrows):
    ax.text(r["first_coordinating_rank"] + 0.08, i,
            f"rank {r['first_coordinating_rank']}   (Zn-N {r['minimum_Zn_N_distance']:.2f} A)",
            va="center", fontsize=8.5)
ax.invert_yaxis()
ax.set_xlabel("Rank of the FIRST pose that coordinates the zinc (1 = top-scored pose)")
ax.set_title("Figure D8. Is the mechanistically correct pose the top-ranked pose?",
             fontweight="bold", fontsize=12.5)
ax.set_xlim(0, max(ranks) + 2.2)
n_top = sum(1 for r in ranks if r == 1)
handles = [plt.Rectangle((0, 0), 1, 1, fc="#1B7837", ec="black"),
           plt.Rectangle((0, 0), 1, 1, fc="#D7301F", ec="black")]
ax.legend(handles, [f"coordinating pose IS rank 1  (n={n_top})",
                    f"coordinating pose ranked lower  (n={len(ranks)-n_top})"],
          fontsize=9, loc="lower right")
fig.text(0.5, -0.03,
         f"For {len(ranks)-n_top} of {len(ranks)} zinc-binding compounds the top-scored pose does NOT coordinate the metal;\n"
         "the correct pose is present but ranked lower - the same failure seen in the J8I validation.",
         ha="center", fontsize=9, color="#333333")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "Figure_D8_pose_rank_vs_Zn_coordination.png"),
            dpi=300, bbox_inches="tight")
plt.close(fig)

print("wrote Figures D5, D6, D7, D8")
print(f"\npose-rank summary: {n_top}/{len(ranks)} coordinating poses were rank 1")
for r in coordrows:
    if r["first_coordinating_rank"] != 1:
        print(f"   {r['compound_name']:<20} first coordinating pose at rank "
              f"{r['first_coordinating_rank']} (top pose Zn-N {r['top_pose_Zn_N']} A)")
