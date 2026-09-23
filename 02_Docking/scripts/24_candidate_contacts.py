# -*- coding: utf-8 -*-
"""
24_candidate_contacts.py

Measured active-site contacts for the selected candidate.

WHY THIS IS NOT A "2D INTERACTION DIAGRAM"
------------------------------------------
PLIP was installed and attempted, but failed on this system: its bundled Open
Babel build has no InChI support ("inchikey is not a recognised Open Babel
format"). Rather than hand-draw an interaction map - which would mean asserting
interaction types no tool had verified - this script reports only what can be
measured directly from the saved pose, with the criteria written on the figure:

  Zn coordination   ligand N/O within 2.6 A of the Zn2+
  H-bond candidate  donor-acceptor heavy-atom pair < 3.5 A AND, where the
                    hydrogen is present in the file, D-H...A angle > 120 deg
  hydrophobic       ligand C ... protein C within 4.5 A

These are contacts, not validated interaction assignments. Anything that cannot
be measured (water-mediated bridges, precise protonation, desolvation) is absent
by design rather than guessed.

Run:  py -3.11 scripts/24_candidate_contacts.py
"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

PROJ = os.path.join(REPO_ROOT, "02_Docking")
FINAL = os.path.join(PROJ, "results", "final_candidate")
FIGS = os.path.join(PROJ, "results", "figures")
CPLX = os.path.join(FINAL, "CA7_ZINC000000057255_docked_complex.pdb")

DONOR_ACC = {"N", "O"}


def load(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), resn=p[17:20].strip(),
                            chain=p[21:22], resi=p[22:27].strip(),
                            el=(p[76:78].strip() or p[12:14].strip()).upper(),
                            xyz=np.array([float(p[30:38]), float(p[38:46]), float(p[46:54])])))
    return out


atoms = load(CPLX)
lig = [a for a in atoms if a["resn"] == "LIG"]
rec = [a for a in atoms if a["resn"] != "LIG"]
prot = [a for a in rec if a["el"] != "ZN"]
zn = next(a for a in rec if a["el"] == "ZN")


def d(a, b):
    return float(np.linalg.norm(a["xyz"] - b["xyz"]))


def nearest_h(heavy, pool):
    hs = [x for x in pool if x["el"] == "H" and d(heavy, x) < 1.3]
    return hs


contacts = []

# --- zinc coordination -------------------------------------------------------
for a in lig:
    if a["el"] in DONOR_ACC:
        dist = d(a, zn)
        if dist < 2.6:
            contacts.append(dict(type="Zn coordination", ligand_atom=a["el"],
                                 partner="ZN 301", distance=round(dist, 2),
                                 angle=""))

# --- hydrogen-bond candidates -----------------------------------------------
for la in lig:
    if la["el"] not in DONOR_ACC:
        continue
    for pa in prot:
        if pa["el"] not in DONOR_ACC:
            continue
        dist = d(la, pa)
        if dist >= 3.5:
            continue
        ang = ""
        for donor, acc in ((la, pa), (pa, la)):
            for h in nearest_h(donor, atoms):
                v1 = donor["xyz"] - h["xyz"]
                v2 = acc["xyz"] - h["xyz"]
                c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9)
                a_deg = math.degrees(math.acos(max(-1, min(1, c))))
                if a_deg > 120:
                    ang = round(a_deg, 0)
        if ang != "":
            contacts.append(dict(type="H-bond candidate", ligand_atom=la["el"],
                                 partner=f"{pa['resn']}{pa['resi']} {pa['name']}",
                                 distance=round(dist, 2), angle=ang))

# --- hydrophobic contacts ----------------------------------------------------
hydro = {}
for la in [a for a in lig if a["el"] == "C"]:
    for pa in [a for a in prot if a["el"] == "C"]:
        dist = d(la, pa)
        if dist < 4.5:
            key = f"{pa['resn']}{pa['resi']}"
            hydro[key] = min(hydro.get(key, 99), dist)
for k, v in sorted(hydro.items(), key=lambda kv: kv[1]):
    contacts.append(dict(type="hydrophobic contact", ligand_atom="C",
                         partner=k, distance=round(v, 2), angle=""))

with open(os.path.join(FINAL, "candidate_measured_contacts.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["type", "ligand_atom", "partner", "distance", "angle"])
    w.writeheader(); w.writerows(contacts)

print(f"{'type':<22}{'lig':<5}{'partner':<20}{'dist':>7}{'angle':>8}")
print("-" * 64)
for c in contacts:
    print(f"{c['type']:<22}{c['ligand_atom']:<5}{c['partner']:<20}"
          f"{c['distance']:>7}{str(c['angle']):>8}")

# ------------------------------------------------------------------ figure D4
zn_c = [c for c in contacts if c["type"] == "Zn coordination"]
hb = [c for c in contacts if c["type"] == "H-bond candidate"]
hp = [c for c in contacts if c["type"] == "hydrophobic contact"][:8]
groups = [("Zn coordination", zn_c, "#4A4A4A"),
          ("H-bond candidates", hb, "#2C7FB8"),
          ("Hydrophobic contacts (closest 8)", hp, "#E08214")]

fig, ax = plt.subplots(figsize=(9.6, 6.6))
y, ticks, labels, colors = 0, [], [], []
for title, grp, col in groups:
    if not grp:
        continue
    for c in grp:
        ticks.append(y)
        labels.append(f"{c['partner']}   ({c['ligand_atom']})")
        colors.append(col)
        ax.barh(y, c["distance"], color=col, edgecolor="black", linewidth=0.6, height=0.65)
        ax.text(c["distance"] + 0.05, y, f"{c['distance']:.2f} Å"
                + (f"   {c['angle']:.0f}°" if c["angle"] != "" else ""),
                va="center", fontsize=9)
        y += 1
    y += 0.8

ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=9)
ax.invert_yaxis()
ax.set_xlabel("Measured distance (Å)")
ax.set_xlim(0, 5.6)
ax.axvline(2.6, ls="--", c="#4A4A4A", lw=1.3)
ax.set_title("Figure D4. Measured active-site contacts — chlorthalidone (docked pose rank 1)",
             fontweight="bold", fontsize=12.5)
handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="black") for _, g, c in groups if g]
ax.legend(handles, [t for t, g, _ in groups if g], fontsize=9, loc="lower right")
fig.text(0.5, -0.055,
         "These are DISTANCE MEASUREMENTS from the saved pose, not validated interaction assignments.\n"
         "Criteria: Zn coordination = ligand N/O within 2.6 Å;  H-bond candidate = donor–acceptor < 3.5 Å with D–H···A > 120°;\n"
         "hydrophobic = ligand C within 4.5 Å of protein C.  PLIP could not be used (its Open Babel build lacks InChI support),\n"
         "so no interaction type has been asserted beyond what these geometric criteria measure.",
         ha="center", fontsize=8.6, color="#333333")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "Figure_D4_final_candidate_2D_interactions.png"),
            dpi=300, bbox_inches="tight")
print(f"\nwrote Figure_D4 and candidate_measured_contacts.csv "
      f"({len(contacts)} contacts: {len(zn_c)} Zn, {len(hb)} H-bond, {len(hydro)} hydrophobic residues)")
