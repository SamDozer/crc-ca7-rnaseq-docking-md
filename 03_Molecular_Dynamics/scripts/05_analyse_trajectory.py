# -*- coding: utf-8 -*-
"""
05_analyse_trajectory.py   (03_Molecular_Dynamics)

Analyse the 6 ns production trajectory of CA7 + Zn2+ + chlorthalidone.

READ FIRST — what this can and cannot show
------------------------------------------
This is a TECHNICAL STABILITY CHECK of the assembled system, not a test of the
binding mode and not evidence about binding. Three limitations bound every number
produced here:

  D-L14  Zn2+ is a NON-BONDED ion. Nothing in the force field enforces tetrahedral
         geometry or a coordination number. Zn-ligand distances are an OUTCOME of
         electrostatics + Lennard-Jones, not a constraint - and equally, they are
         not a measurement of real coordination chemistry.
  D-L17  CGenFF has no atom type for a sulfonamidate anion and typed the group as a
         SULFOXIMINE (S=N, sp2 N), param penalty 156.5 vs its own threshold of 50.
         The ligand's INTERNAL geometry around the zinc-binding group is not
         trustworthy. The Zn-N distance is better founded than the S-N geometry
         because it is governed by non-bonded terms.
  D-L19  6 ns, ONE trajectory. Enough to show the system is numerically stable.
         Not enough for binding, residence time, converged RMSF, or any equilibrium
         property; and with one replica, real behaviour cannot be told from luck.

Outputs:  results/*.csv  and  results/Figure_M1..M4*.png

Run (from 03_Molecular_Dynamics):
      py -3.11 scripts/05_analyse_trajectory.py
"""
import csv
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import MDAnalysis as mda
from MDAnalysis.analysis import rms, align

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

warnings.filterwarnings("ignore")

MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
RUN = os.path.join(MD, "md_run")
OUT = os.path.join(MD, "results")
os.makedirs(OUT, exist_ok=True)

PSF = os.path.join(RUN, "step3_input.psf")
XTCS = [os.path.join(RUN, f"step5_{i}.xtc") for i in range(1, 7)]
REF = os.path.join(RUN, "step4.2_equilibration_npt.gro")   # production frame 0

missing = [x for x in XTCS if not os.path.exists(x)]
if missing:
    raise SystemExit(f"missing trajectory chunks: {missing}")

print("=" * 78)
print("TRAJECTORY ANALYSIS — 6 ns, CA7 + Zn2+ + chlorthalidone")
print("=" * 78)

u = mda.Universe(PSF, XTCS)

# --- build a correct global time axis -------------------------------------
# Each 1 ns chunk was launched by its own grompp, so every chunk's .xtc restarts
# its clock at t = 0 (verified: all six run 0 -> 1000 ps). Concatenating them
# naively gives 66 frames that look like 6.6 ns and silently counts the chunk
# boundaries twice - the frame at t=0 of chunk i is the SAME structure as
# t=1000 ps of chunk i-1. Rebuild the axis from the chunk index and drop the
# duplicated boundary frames.
gtime, keep, offset, prev = [], [], 0.0, None
for i, ts in enumerate(u.trajectory):
    if prev is not None and ts.time < prev:      # clock reset => new chunk
        offset += prev
    dup = prev is not None and ts.time < prev    # first frame of a new chunk
    gtime.append((offset + ts.time) / 1000.0)
    keep.append(not dup)
    prev = ts.time
gtime = np.array(gtime)
keep = np.array(keep)
u.trajectory[0]

print(f"  chunks {len(XTCS)}   raw frames {len(u.trajectory)}   "
      f"duplicated boundary frames dropped {int((~keep).sum())}")
print(f"  analysed frames {int(keep.sum())}   spacing 100 ps   "
      f"span {gtime[keep][0]:.1f} - {gtime[keep][-1]:.1f} ns   atoms {len(u.atoms)}")

zn = u.select_atoms("resname ZN2")
lig = u.select_atoms("resname LIG")
lig_heavy = lig.select_atoms("not name H* and not name LP*")
ligN = lig.select_atoms("name N2")                       # the sulfonamide N
prot = u.select_atoms("protein")
bb = u.select_atoms("backbone")

HIS = {"HSD94": "NE2", "HSD96": "NE2", "HSE119": "ND1"}
his_sel = {}
for tag, atom in HIS.items():
    rn, ri = tag[:3], int(tag[3:])
    his_sel[tag] = u.select_atoms(f"resname {rn} and resid {ri} and name {atom}")

thr199 = u.select_atoms("resid 199 and name OG1 N")
lig_polar = lig.select_atoms("name N* O*")

CONTACT_RES = [5, 62, 64, 65, 67, 92, 121, 198, 199, 200]
contact_sel = {r: u.select_atoms(f"resid {r} and not name H*") for r in CONTACT_RES}

# ---------------------------------------------------------------- per frame
rows = []
for i, ts in enumerate(u.trajectory):
    if not keep[i]:
        continue
    t = gtime[i]
    znp = zn.positions[0]
    d_znn = float(np.linalg.norm(ligN.positions[0] - znp))
    d_his = {k: float(np.linalg.norm(v.positions[0] - znp)) for k, v in his_sel.items()}
    # Thr199 -- ligand polar heavy-atom minimum distance
    d_thr = float(np.min(np.linalg.norm(
        lig_polar.positions[:, None, :] - thr199.positions[None, :, :], axis=-1)))
    ncoord = sum(1 for v in d_his.values() if v < 2.6) + (1 if d_znn < 2.6 else 0)
    row = dict(time_ns=round(t, 4), Zn_N=d_znn, **{f"Zn_{k}": v for k, v in d_his.items()},
               Thr199_min=d_thr, Zn_coord_n=ncoord)
    for r, sel in contact_sel.items():
        row[f"contact_{r}"] = float(np.min(np.linalg.norm(
            lig_heavy.positions[:, None, :] - sel.positions[None, :, :], axis=-1)))
    rows.append(row)

with open(os.path.join(OUT, "md_distances.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

t = np.array([r["time_ns"] for r in rows])
znn = np.array([r["Zn_N"] for r in rows])
his_t = {k: np.array([r[f"Zn_{k}"] for r in rows]) for k in HIS}
thr_t = np.array([r["Thr199_min"] for r in rows])
coord_t = np.array([r["Zn_coord_n"] for r in rows])


def stats(a):
    return a.mean(), a.std(), a.min(), a.max()


print("\n  ZINC SITE over 6 ns          mean ±  sd     min    max   start")
print("  " + "-" * 66)
for lab, arr in [("Zn -- ligand N2", znn)] + [(f"Zn -- {k}", v) for k, v in his_t.items()]:
    m, s, lo, hi = stats(arr)
    print(f"  {lab:<22}{m:6.3f} ± {s:5.3f}  {lo:6.3f} {hi:6.3f}  {arr[0]:6.3f}")
m, s, lo, hi = stats(thr_t)
print(f"  {'Thr199 -- ligand':<22}{m:6.3f} ± {s:5.3f}  {lo:6.3f} {hi:6.3f}  {thr_t[0]:6.3f}")
print(f"\n  coordination number (<2.6 A): mean {coord_t.mean():.2f}, "
      f"4-coordinate in {100*np.mean(coord_t == 4):.1f}% of frames")
print(f"  Zn--N within 2.6 A in {100*np.mean(znn < 2.6):.1f}% of frames; "
      f"never above {znn.max():.2f} A")

# ------------------------------------------------------------------- RMSD
u.trajectory[0]
R = rms.RMSD(u, u, select="backbone",
             groupselections=["resname LIG and not name H* and not name LP*",
                              "protein and not name H*"]).run()
rmsd_bb = R.results.rmsd[keep, 2]
rmsd_lig = R.results.rmsd[keep, 3]
rmsd_hv = R.results.rmsd[keep, 4]

with open(os.path.join(OUT, "md_rmsd.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(["time_ns", "backbone_rmsd", "ligand_rmsd", "protein_heavy_rmsd"])
    w.writerows(zip(t, rmsd_bb, rmsd_lig, rmsd_hv))

print(f"\n  backbone RMSD   final {rmsd_bb[-1]:5.2f} A   mean {rmsd_bb.mean():5.2f}   max {rmsd_bb.max():5.2f}")
print(f"  ligand   RMSD   final {rmsd_lig[-1]:5.2f} A   mean {rmsd_lig.mean():5.2f}   max {rmsd_lig.max():5.2f}")

# ------------------------------------------------------------------- RMSF
u.trajectory[0]
avg = align.AverageStructure(u, u, select="protein and name CA").run()
align.AlignTraj(u, avg.results.universe, select="protein and name CA", in_memory=True).run()
ca = u.select_atoms("protein and name CA")
F = rms.RMSF(ca).run()
with open(os.path.join(OUT, "md_rmsf.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(["resid", "resname", "rmsf"])
    w.writerows(zip(ca.resids, ca.resnames, F.results.rmsf))
print(f"  Ca RMSF         mean {F.results.rmsf.mean():5.2f} A   max {F.results.rmsf.max():5.2f} "
      f"at residue {ca.resids[np.argmax(F.results.rmsf)]}")

# --------------------------------------------------------- radius of gyration
rg = []
for i, ts in enumerate(u.trajectory):
    if keep[i]:
        rg.append(prot.radius_of_gyration())
rg = np.array(rg)
print(f"  radius of gyration  mean {rg.mean():5.2f} A   sd {rg.std():4.2f}   "
      f"start {rg[0]:5.2f}  end {rg[-1]:5.2f}")

# ============================================================== figures
CAV = ("6 ns, single trajectory · Zn²⁺ modelled as a NON-BONDED ion (D-L14) · "
       "CGenFF typed the anionic sulfonamide as a sulfoximine, penalty 156.5 (D-L17)\n"
       "This is a technical stability check of the assembled system — NOT evidence "
       "that chlorthalidone binds or inhibits CA7.")

# --- M1 zinc site ---------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 5.6))
ax.plot(t, znn, lw=1.1, color="#B2182B", label="Zn — ligand N2 (sulfonamide)")
for (k, v), c in zip(his_t.items(), ["#2166AC", "#4393C3", "#92C5DE"]):
    ax.plot(t, v, lw=0.9, color=c, alpha=.85, label=f"Zn — {k}")
ax.axhline(1.94, ls=":", c="k", lw=1.2)
ax.text(t[-1], 1.94, "  crystallographic Zn–N 1.94 Å", va="center", fontsize=8.5)
ax.axhline(2.6, ls="--", c="grey", lw=1)
ax.text(t[-1], 2.6, "  2.6 Å coordination cutoff", va="center", fontsize=8.5, color="grey")
ax.set_xlabel("time (ns)"); ax.set_ylabel("distance (Å)")
ax.set_title("Figure M1. Zinc coordination shell over 6 ns", fontweight="bold", fontsize=12.5)
ax.legend(fontsize=8.5, ncol=2, loc="upper left"); ax.set_xlim(0, t[-1])
fig.text(0.5, -0.10, CAV, ha="center", fontsize=8.2, color="#333")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "Figure_M1_zinc_coordination.png"),
                                dpi=300, bbox_inches="tight"); plt.close(fig)

# --- M2 RMSD --------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 5.2))
ax.plot(t, rmsd_bb, lw=1.2, color="#2166AC", label="protein backbone")
ax.plot(t, rmsd_lig, lw=1.2, color="#B2182B", label="ligand heavy atoms (protein-fitted)")
ax.set_xlabel("time (ns)"); ax.set_ylabel("RMSD (Å)")
ax.set_title("Figure M2. RMSD relative to the production starting structure",
             fontweight="bold", fontsize=12.5)
ax.legend(fontsize=9); ax.set_xlim(0, t[-1])
fig.text(0.5, -0.10, CAV, ha="center", fontsize=8.2, color="#333")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "Figure_M2_rmsd.png"),
                                dpi=300, bbox_inches="tight"); plt.close(fig)

# --- M3 RMSF --------------------------------------------------------------
fig, ax = plt.subplots(figsize=(11, 4.6))
ax.plot(ca.resids, F.results.rmsf, lw=1.0, color="#333")
for r, lab in [(94, "His94"), (96, "His96"), (119, "His119"), (199, "Thr199")]:
    if r in set(ca.resids):
        ax.axvline(r, color="#B2182B", lw=0.8, alpha=.6)
        ax.text(r, ax.get_ylim()[1]*0.94, lab, rotation=90, fontsize=7.5,
                ha="right", color="#B2182B")
ax.set_xlabel("residue (PDB 8Q3U numbering)"); ax.set_ylabel("Cα RMSF (Å)")
ax.set_title("Figure M3. Per-residue flexibility", fontweight="bold", fontsize=12.5)
fig.text(0.5, -0.13, CAV + "\nRMSF is NOT converged at 6 ns — indicative only.",
         ha="center", fontsize=8.2, color="#333")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "Figure_M3_rmsf.png"),
                                dpi=300, bbox_inches="tight"); plt.close(fig)

# --- M4 summary panel -----------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(12, 7.4))
axes[0, 0].plot(t, znn, lw=1.1, color="#B2182B"); axes[0, 0].axhline(1.94, ls=":", c="k")
axes[0, 0].set_title("Zn — sulfonamide N", fontsize=10.5); axes[0, 0].set_ylabel("Å")
axes[0, 1].plot(t, thr_t, lw=1.1, color="#1B7837"); axes[0, 1].axhline(3.5, ls="--", c="grey")
axes[0, 1].set_title("Thr199 — nearest ligand N/O", fontsize=10.5)
axes[1, 0].plot(t, rg, lw=1.1, color="#762A83")
axes[1, 0].set_title("radius of gyration", fontsize=10.5)
axes[1, 0].set_ylabel("Å"); axes[1, 0].set_xlabel("time (ns)")
axes[1, 1].plot(t, coord_t, lw=1.1, color="#4A4A4A")
axes[1, 1].set_ylim(-0.2, 4.5); axes[1, 1].set_yticks([0, 1, 2, 3, 4])
axes[1, 1].set_title("Zn coordination number (< 2.6 Å)", fontsize=10.5)
axes[1, 1].set_xlabel("time (ns)")
for a in axes.flat:
    a.set_xlim(0, t[-1])
fig.suptitle("Figure M4. Stability summary — CA7 + Zn²⁺ + chlorthalidone, 6 ns",
             fontweight="bold", fontsize=13)
fig.text(0.5, -0.04, CAV, ha="center", fontsize=8.2, color="#333")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "Figure_M4_summary.png"),
                                dpi=300, bbox_inches="tight"); plt.close(fig)

print(f"\n  wrote 3 CSVs and 4 figures -> {OUT}")
