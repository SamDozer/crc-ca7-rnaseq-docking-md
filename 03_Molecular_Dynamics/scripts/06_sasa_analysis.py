# -*- coding: utf-8 -*-
"""
06_sasa_analysis.py   (03_Molecular_Dynamics)

Solvent-accessible surface area over the 6 ns production trajectory, using the
PBC-corrected chunks written by md_run/sasa.sh.

Three surfaces are computed, each on its own atom subset, because SASA depends on
which atoms are present:

  A  protein alone      protein atoms only            -> how exposed the fold is
  B  ligand alone       ligand atoms only             -> the ligand's free surface
  C  complex            protein + ligand together     -> what solvent still sees

From these:
  buried interface area  = (A + B - C) / 2
  fraction of ligand buried = 1 - (ligand surface within C) / B

Algorithm: Shrake-Rupley (mdtraj), probe radius 1.4 A (water).

INTERPRETATION LIMITS — the same three that bound every other MD number here:
  D-L14  Zn2+ is a non-bonded ion; the pocket geometry it holds is a force-field
         outcome, not measured coordination chemistry.
  D-L17  the ligand's zinc-binding group is parameterised by a sulfoximine analogy
         (CGenFF penalty 156.5), so its internal geometry - and hence its own
         surface - carries that uncertainty.
  D-L19  6 ns, one trajectory. A stable buried area is NOT a binding affinity and
         NOT evidence that chlorthalidone binds CA7.

Run (from 03_Molecular_Dynamics):
      py -3.11 scripts/06_sasa_analysis.py
"""
import csv
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import mdtraj as md

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

warnings.filterwarnings("ignore")

MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
RUN = os.path.join(MD, "md_run")
SASA_DIR = os.path.join(RUN, "sasa_out")
OUT = os.path.join(MD, "results")
os.makedirs(OUT, exist_ok=True)

TOP = os.path.join(RUN, "step3_input.pdb")
XTCS = [os.path.join(SASA_DIR, f"whole_{i}.xtc") for i in range(1, 7)]

missing = [x for x in XTCS if not os.path.exists(x)]
if missing:
    raise SystemExit(f"missing PBC-corrected chunks: {missing}\n"
                     f"run:  wsl bash md_run/sasa.sh")

print("=" * 78)
print("SASA ANALYSIS — 6 ns, CA7 + Zn2+ + chlorthalidone")
print("=" * 78)

traj = md.load(XTCS, top=TOP)
print(f"  loaded {traj.n_frames} raw frames, {traj.n_atoms} atoms")

# --- same boundary-frame correction as 05_analyse_trajectory.py -------------
# Every chunk restarts its clock at 0, so frame 0 of chunk i duplicates the last
# frame of chunk i-1. Drop those; rebuild the true time axis.
per_chunk = traj.n_frames // len(XTCS)
keep = np.ones(traj.n_frames, bool)
for c in range(1, len(XTCS)):
    keep[c * per_chunk] = False
gtime = np.concatenate([np.arange(per_chunk) * 0.1 + c
                        for c in range(len(XTCS))])[keep]
traj = traj[keep]
print(f"  dropped {int((~keep).sum())} duplicated boundary frames -> "
      f"{traj.n_frames} frames, {gtime[0]:.1f}-{gtime[-1]:.1f} ns")

top = traj.topology
prot_idx = top.select("protein")
lig_idx = top.select("resname LIG and not name LP1")
cplx_idx = np.sort(np.concatenate([prot_idx, lig_idx]))
print(f"  protein atoms {len(prot_idx)}   ligand atoms {len(lig_idx)}   "
      f"complex {len(cplx_idx)}")
if len(lig_idx) != 32:
    raise SystemExit(f"expected 32 ligand atoms (22 heavy + 10 H), got {len(lig_idx)}")

# --------------------------------------------------------------- three SASAs
def sasa_nm2(indices, per_atom=False):
    sub = traj.atom_slice(indices)
    a = md.shrake_rupley(sub, probe_radius=0.14, mode="atom")
    return a if per_atom else a.sum(axis=1)


print("\n  computing Shrake-Rupley surfaces (probe 1.4 A) ...")
A_prot = sasa_nm2(prot_idx)
B_lig = sasa_nm2(lig_idx)
cplx_atom = sasa_nm2(cplx_idx, per_atom=True)
C_total = cplx_atom.sum(axis=1)

# which columns of the complex are the ligand?
lig_in_cplx = np.isin(cplx_idx, lig_idx)
C_lig = cplx_atom[:, lig_in_cplx].sum(axis=1)
C_prot = cplx_atom[:, ~lig_in_cplx].sum(axis=1)

buried_total = A_prot + B_lig - C_total          # nm^2, both faces
buried_iface = buried_total / 2.0
frac_lig_buried = 1.0 - (C_lig / B_lig)

# nm^2 -> A^2
to_A2 = 100.0
rows = []
for i, t in enumerate(gtime):
    rows.append(dict(time_ns=round(float(t), 4),
                     protein_alone_A2=A_prot[i] * to_A2,
                     ligand_alone_A2=B_lig[i] * to_A2,
                     complex_A2=C_total[i] * to_A2,
                     protein_in_complex_A2=C_prot[i] * to_A2,
                     ligand_in_complex_A2=C_lig[i] * to_A2,
                     buried_interface_A2=buried_iface[i] * to_A2,
                     ligand_fraction_buried=frac_lig_buried[i]))

with open(os.path.join(OUT, "md_sasa.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def line(lab, arr, unit="Å²"):
    print(f"  {lab:<32}{arr.mean():9.1f} ± {arr.std():5.1f}   "
          f"{arr.min():8.1f} {arr.max():8.1f}   {unit}")


print(f"\n  {'quantity':<32}{'mean ± sd':>17}   {'min':>8} {'max':>8}")
print("  " + "-" * 72)
line("protein alone", A_prot * to_A2)
line("protein within the complex", C_prot * to_A2)
line("ligand alone (free surface)", B_lig * to_A2)
line("ligand within the complex", C_lig * to_A2)
line("buried interface area", buried_iface * to_A2)
print(f"  {'ligand fraction buried':<32}{frac_lig_buried.mean():9.3f} ± "
      f"{frac_lig_buried.std():5.3f}   {frac_lig_buried.min():8.3f} "
      f"{frac_lig_buried.max():8.3f}")

drift_p = np.polyfit(gtime, A_prot * to_A2, 1)[0]
drift_b = np.polyfit(gtime, buried_iface * to_A2, 1)[0]
print(f"\n  protein SASA trend      {drift_p:+7.1f} Å²/ns")
print(f"  buried interface trend  {drift_b:+7.1f} Å²/ns")

# ================================================================== figures
CAV = ("6 ns, single trajectory · Zn²⁺ non-bonded (D-L14) · ligand zinc-binding group "
       "parameterised by a sulfoximine analogy, CGenFF penalty 156.5 (D-L17)\n"
       "Buried surface area is a geometric measure. It is NOT a binding affinity and "
       "NOT evidence that chlorthalidone binds or inhibits CA7.")

fig, axes = plt.subplots(2, 2, figsize=(12, 7.4))

axes[0, 0].plot(gtime, A_prot * to_A2, lw=1.2, color="#2166AC")
axes[0, 0].set_title("Protein SASA (protein alone)", fontsize=10.5)
axes[0, 0].set_ylabel("Å²")

axes[0, 1].plot(gtime, B_lig * to_A2, lw=1.2, color="#999999", label="ligand alone")
axes[0, 1].plot(gtime, C_lig * to_A2, lw=1.2, color="#B2182B", label="ligand in complex")
axes[0, 1].fill_between(gtime, C_lig * to_A2, B_lig * to_A2, color="#B2182B", alpha=.15)
axes[0, 1].set_title("Ligand surface — free vs bound (shaded = buried)", fontsize=10.5)
axes[0, 1].legend(fontsize=8.5)

axes[1, 0].plot(gtime, buried_iface * to_A2, lw=1.2, color="#1B7837")
axes[1, 0].set_title("Buried interface area", fontsize=10.5)
axes[1, 0].set_ylabel("Å²"); axes[1, 0].set_xlabel("time (ns)")

axes[1, 1].plot(gtime, frac_lig_buried * 100, lw=1.2, color="#762A83")
axes[1, 1].set_ylim(0, 100)
axes[1, 1].set_title("Percentage of the ligand surface buried", fontsize=10.5)
axes[1, 1].set_ylabel("%"); axes[1, 1].set_xlabel("time (ns)")

for a in axes.flat:
    a.set_xlim(0, gtime[-1])
fig.suptitle("Figure M5. Solvent-accessible surface area — CA7 + chlorthalidone, 6 ns",
             fontweight="bold", fontsize=13)
fig.text(0.5, -0.04, CAV, ha="center", fontsize=8.2, color="#333")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "Figure_M5_sasa.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

print(f"\n  wrote md_sasa.csv and Figure_M5_sasa.png -> {OUT}")
