# -*- coding: utf-8 -*-
"""
15_analyse_screen.py

Analyse the complete 20-compound screen.

The screen tests one pre-registered prediction:

    A validated AD4Zn protocol should rank the 11 PRIMARY sulfonamides above the
    9 compounds that cannot coordinate zinc, and should place the sulfonamide
    nitrogen of the former within coordination distance (< 2.5 A) of the Zn2+.

Two quantities are reported for every compound, and BOTH matter:
  * best AD4Zn affinity across all poses
  * shortest Zn - sulfonamide-N distance across all poses

Score alone is not used to call a hit. A compound that scores well without
placing its zinc-binding group on the metal has not reproduced the mechanism the
protocol was validated for.

Run:  py -3.11 scripts/15_analyse_screen.py
"""
import csv
import math
import os

import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

SCREEN = os.path.join(REPO_ROOT, "02_Docking", "results", "screen")
DOCKED = os.path.join(SCREEN, "docked")
GRID = os.path.join(SCREEN, "grid")
FIG = os.path.join(REPO_ROOT, "02_Docking", "figures")
os.makedirs(FIG, exist_ok=True)

ZN_COORD = 2.5   # coordination-distance criterion, as used in Stage 3


def zn_from_receptor():
    p = os.path.join(GRID, "CA7_TZ.pdbqt")
    for line in open(p, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")) and line.ljust(80)[77:79].strip() in ("Zn", "ZN"):
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return None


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


def sulfonamide_n(atoms):
    """Geometric identification: N within 1.75 A of an S bearing >=2 O at <1.55 A."""
    out = []
    S = [a for a in atoms if a["t"] in ("S", "SA")]
    O = [a for a in atoms if a["t"] in ("OA", "O")]
    N = [a for a in atoms if a["t"] in ("N", "NA")]
    for s in S:
        if sum(1 for o in O if np.linalg.norm(s["xyz"] - o["xyz"]) < 1.55) < 2:
            continue
        for n in N:
            if np.linalg.norm(s["xyz"] - n["xyz"]) < 1.75:
                out.append(n)
    return out


zn = zn_from_receptor()
manifest = {r["name"]: r for r in csv.DictReader(
    open(os.path.join(SCREEN, "compound_manifest.csv"), encoding="utf-8"))}

rows = []
for name, m in manifest.items():
    path = os.path.join(DOCKED, f"{name}_docked.pdbqt")
    if not os.path.exists(path):
        rows.append(dict(name=name, zbg=m["zinc_binding_group"], role=m["role"],
                         status="missing", best_affinity=None, top_affinity=None,
                         min_zn_n=None, top_zn_n=None, coordinates=None, n_poses=0))
        continue
    models = read_models(path)
    best_aff = min(s for s, _ in models)
    top_aff, top_atoms = models[0]

    def zn_dist(atoms):
        sn = sulfonamide_n(atoms)
        if not sn or zn is None:
            return None
        return min(float(np.linalg.norm(a["xyz"] - zn)) for a in sn)

    per_pose = [zn_dist(a) for _, a in models]
    valid = [d for d in per_pose if d is not None]
    rows.append(dict(
        name=name, zbg=m["zinc_binding_group"], role=m["role"], status="ok",
        n_poses=len(models),
        top_affinity=round(top_aff, 3), best_affinity=round(best_aff, 3),
        top_zn_n=(round(per_pose[0], 3) if per_pose[0] is not None else None),
        min_zn_n=(round(min(valid), 3) if valid else None),
        coordinates=(bool(valid) and min(valid) < ZN_COORD)))

order = {"primary sulfonamide": 0, "secondary sulfonamide": 1, "none": 2}
rows.sort(key=lambda r: (order.get(r["zbg"], 9), r["best_affinity"] if r["best_affinity"] is not None else 0))

print("=" * 104)
print("CA7 SCREEN - 20 COMPOUNDS, AD4Zn PROTOCOL")
print("=" * 104)
print(f"{'compound':<21}{'zinc-binding group':<23}{'top aff':>9}{'best aff':>10}"
      f"{'top Zn-N':>10}{'min Zn-N':>10}   coordinates?")
print("-" * 104)
last = None
for r in rows:
    if r["zbg"] != last:
        print(f"  --- {r['zbg'].upper()} ---")
        last = r["zbg"]
    zn_top = f"{r['top_zn_n']:.2f}" if r["top_zn_n"] is not None else "  -"
    zn_min = f"{r['min_zn_n']:.2f}" if r["min_zn_n"] is not None else "  -"
    coord = "YES" if r["coordinates"] else ("no" if r["min_zn_n"] is not None else "n/a")
    print(f"{r['name']:<21}{r['zbg']:<23}{r['top_affinity']:>9}{r['best_affinity']:>10}"
          f"{zn_top:>10}{zn_min:>10}   {coord}")

with open(os.path.join(SCREEN, "screen_results.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

# ------------------------------------------------------------------ hypothesis
prim = [r for r in rows if r["zbg"] == "primary sulfonamide" and r["status"] == "ok"]
sec = [r for r in rows if r["zbg"] == "secondary sulfonamide" and r["status"] == "ok"]
non = [r for r in rows if r["zbg"] == "none" and r["status"] == "ok"]

print()
print("=" * 104)
print("PRE-REGISTERED PREDICTION")
print("=" * 104)
n_coord_p = sum(1 for r in prim if r["coordinates"])
n_coord_s = sum(1 for r in sec if r["coordinates"])
print(f"  primary sulfonamides forming Zn coordination (<{ZN_COORD} A): "
      f"{n_coord_p} / {len(prim)}")
print(f"  secondary sulfonamides forming Zn coordination            : "
      f"{n_coord_s} / {len(sec)}")
print(f"  non-sulfonamides (no zinc-binding group)                  : "
      f"0 / {len(non)} by construction")

def meanaff(g):
    v = [r["best_affinity"] for r in g if r["best_affinity"] is not None]
    return sum(v) / len(v) if v else float("nan")

print()
print(f"  mean best affinity, primary sulfonamides   : {meanaff(prim):8.2f}")
print(f"  mean best affinity, secondary sulfonamides : {meanaff(sec):8.2f}")
print(f"  mean best affinity, non-sulfonamides       : {meanaff(non):8.2f}")

ranked = sorted([r for r in rows if r["status"] == "ok"], key=lambda r: r["best_affinity"])
top11 = ranked[:11]
n_prim_in_top11 = sum(1 for r in top11 if r["zbg"] == "primary sulfonamide")
print()
print(f"  ENRICHMENT: primary sulfonamides in the top 11 by affinity: "
      f"{n_prim_in_top11} / 11   (11/11 = perfect separation, ~6/11 = chance)")

print()
print(f"  results table: {os.path.join(SCREEN, 'screen_results.csv')}")
