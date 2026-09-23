# -*- coding: utf-8 -*-
"""
07_export_md_structures.py   (03_Molecular_Dynamics)

Export presentation structures from the 6 ns trajectory.

WHAT IS EXPORTED
  CA7_chlorthalidone_MD_t0.pdb      production frame 0 (after NPT equilibration)
  CA7_chlorthalidone_MD_final.pdb   the 6 ns frame  <- the final MD pose
  CA7_chlorthalidone_MD_overlay.pdb both, for a start-vs-end comparison
  md_pose_displacement.csv          how far everything actually moved

ON COORDINATE HANDLING - the one transformation applied, and why
  The whole system translates and rotates freely inside the periodic box, so raw
  frames cannot be compared to each other directly: the ligand would appear to
  have moved kilometres. Both frames are therefore rigid-body aligned on the
  PROTEIN Ca atoms of production frame 0. Ligand motion in the exported files is
  then motion RELATIVE TO THE PROTEIN, which is the quantity of interest.

  Nothing else is changed. No minimisation, no idealisation, no cherry-picking of
  a "good" frame - the exported final pose is the last frame of the trajectory,
  not the best one.

  Waters and ions are dropped except for waters within 5 A of the ligand in the
  final frame, which are kept in a separate file because active-site hydration is
  worth being able to look at.

Run (from 03_Molecular_Dynamics):
      py -3.11 scripts/07_export_md_structures.py
"""
import csv
import os
import warnings

import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

warnings.filterwarnings("ignore")

MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
RUN = os.path.join(MD, "md_run")
SASA = os.path.join(RUN, "sasa_out")
OUT = os.path.join(MD, "results", "final_pose")
os.makedirs(OUT, exist_ok=True)

PSF = os.path.join(RUN, "step3_input.psf")
XTCS = [os.path.join(SASA, f"whole_{i}.xtc") for i in range(1, 7)]

missing = [x for x in XTCS if not os.path.exists(x)]
if missing:
    raise SystemExit(f"missing PBC-corrected chunks: {missing}  (run md_run/sasa.sh)")

print("=" * 78)
print("EXPORT MD STRUCTURES — production frame 0 and the 6 ns frame")
print("=" * 78)

u = mda.Universe(PSF, XTCS)
n_chunk = len(u.trajectory) // len(XTCS)
first_i, last_i = 0, len(u.trajectory) - 1
print(f"  {len(u.trajectory)} raw frames; exporting index {first_i} (t=0 ns) "
      f"and {last_i} (t=6.0 ns)")

solute = u.select_atoms("protein or resname ZN2 LIG")
ca = "protein and name CA"

# reference = production frame 0
u.trajectory[first_i]
ref = mda.Universe(PSF, XTCS)
ref.trajectory[first_i]

# ---------------------------------------------------------------- frame 0
u.trajectory[first_i]
align.alignto(u, ref, select=ca)
# capture the whole AtomGroup in one array; per-atom .position reads are views on
# the live timestep and do not survive a frame change
sol_idx = solute.indices
row_of = {int(ix): k for k, ix in enumerate(sol_idx)}
pos_t0_arr = solute.positions.copy()
solute.write(os.path.join(OUT, "CA7_chlorthalidone_MD_t0.pdb"))
print(f"  wrote CA7_chlorthalidone_MD_t0.pdb        ({len(solute)} atoms)")

# ------------------------------------------------------------- final frame
u.trajectory[last_i]
rmsd_align = align.alignto(u, ref, select=ca)
print(f"  protein Ca RMSD after alignment: {rmsd_align[1]:.3f} A")
solute.write(os.path.join(OUT, "CA7_chlorthalidone_MD_final.pdb"))
print(f"  wrote CA7_chlorthalidone_MD_final.pdb     ({len(solute)} atoms)")

# active-site waters in the final frame
shell = u.select_atoms("(byres (resname TIP3 and around 5.0 resname LIG)) "
                       "or protein or resname ZN2 LIG")
nwat = len(shell.select_atoms("resname TIP3").residues)
shell.write(os.path.join(OUT, "CA7_chlorthalidone_MD_final_hydrated.pdb"))
print(f"  wrote CA7_chlorthalidone_MD_final_hydrated.pdb  "
      f"(+{nwat} waters within 5 A of the ligand)")

# ------------------------------------------------------------- the overlay
# chain A/B = t0 protein/ligand, chain C/D = 6 ns protein/ligand
with open(os.path.join(OUT, "CA7_chlorthalidone_MD_overlay.pdb"), "w") as fh:
    fh.write("REMARK   MD START (t=0 production) vs FINAL (t=6 ns)\n")
    fh.write("REMARK   both rigid-body aligned on protein CA of production frame 0;\n")
    fh.write("REMARK   ligand displacement shown is motion RELATIVE TO THE PROTEIN.\n")
    fh.write("REMARK   chain A = protein t0    chain B = ligand+Zn t0\n")
    fh.write("REMARK   chain C = protein 6 ns  chain D = ligand+Zn 6 ns\n")
    ser = 0

    def dump(atoms, positions, chain_prot, chain_lig):
        global ser
        for a in atoms:
            p = positions[row_of[int(a.index)]] if positions is not None else a.position
            ch = chain_lig if a.resname in ("LIG", "ZN2") else chain_prot
            ser += 1
            nm = a.name if len(a.name) == 4 else f" {a.name:<3}"
            el = (a.element if hasattr(a, "element") and a.element else a.name[0]).upper()
            fh.write(f"HETATM{ser:>5} {nm}{a.resname[:3]:>4} {ch}"
                     f"{a.resid:>4}    {p[0]:>8.3f}{p[1]:>8.3f}{p[2]:>8.3f}"
                     f"  1.00  0.00          {el:>2}\n")
        fh.write("TER\n")

    dump(solute, pos_t0_arr, "A", "B")
    dump(solute, None, "C", "D")
    fh.write("END\n")
print("  wrote CA7_chlorthalidone_MD_overlay.pdb")

# -------------------------------------------------- what actually moved
# NOTE: do NOT re-seek to last_i here. Seeking reloads raw coordinates from the
# trajectory and silently discards the alignment applied above, which makes every
# displacement below the box drift (~15 A) rather than the motion relative to the
# protein (~1 A). The universe is already on the aligned final frame.
rows = []


def rmsd_of(sel_str, label):
    sel = u.select_atoms(sel_str)
    a = pos_t0_arr[[row_of[int(i)] for i in sel.indices]]
    b = sel.positions
    d = np.linalg.norm(a - b, axis=1)
    rows.append(dict(group=label, n_atoms=len(sel),
                     rmsd_A=round(float(np.sqrt((d ** 2).mean())), 3),
                     max_disp_A=round(float(d.max()), 3)))
    return rows[-1]


for s, lab in [("protein and name CA", "protein Ca"),
               ("protein and backbone", "protein backbone"),
               ("resname LIG and not name H* and not name LP1", "ligand heavy atoms"),
               ("resname ZN2", "Zn2+"),
               ("resname HSD HSE and resid 94 96 119 and not name H*",
                "zinc histidines (side chains)"),
               ("protein and resid 199 and not name H*", "Thr199")]:
    r = rmsd_of(s, lab)
    print(f"  {r['group']:<32} n={r['n_atoms']:>5}   "
          f"RMSD {r['rmsd_A']:6.3f} A   max {r['max_disp_A']:6.3f} A")

with open(os.path.join(OUT, "md_pose_displacement.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["group", "n_atoms", "rmsd_A", "max_disp_A"])
    w.writeheader(); w.writerows(rows)

# -------------------------------------------------- final-frame geometry
zn = u.select_atoms("resname ZN2").positions[0]
ligN = u.select_atoms("resname LIG and name N2").positions[0]
print(f"\n  FINAL FRAME (6 ns) geometry:")
print(f"    Zn -- ligand N2   {np.linalg.norm(ligN - zn):.3f} A")
for tag, at in (("HSD94", "NE2"), ("HSD96", "NE2"), ("HSE119", "ND1")):
    rn, ri = tag[:3], int(tag[3:])
    p = u.select_atoms(f"resname {rn} and resid {ri} and name {at}").positions[0]
    print(f"    Zn -- {tag:<8} {at}  {np.linalg.norm(p - zn):.3f} A")

print(f"\n  -> {OUT}")
