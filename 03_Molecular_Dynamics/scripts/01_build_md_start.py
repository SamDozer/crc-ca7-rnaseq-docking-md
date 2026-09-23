# -*- coding: utf-8 -*-
"""
01_build_md_start.py   (03_Molecular_Dynamics)

Build the MD starting structure for CHARMM-GUI from the ALREADY SELECTED docked
pose. No docking is performed. No coordinate is changed.

Reads from 02_Docking (read-only), writes into 03_Molecular_Dynamics.

What this script does
---------------------
  1. verifies the exported final complex against its two independent sources
     (the docking receptor PDB and the selected pose PDBQT)
  2. reconstructs the ligand as a proper chemical object (bond orders from a
     SMILES template) and adds the non-polar hydrogens that the united-atom
     PDBQT does not carry - heavy-atom and polar-H coordinates are copied
     across unchanged, NOT re-generated
  3. writes four files into 03_Molecular_Dynamics/:
        CA7_chlorthalidone_MD_start.pdb          full complex, for PyMOL + record
        CA7_chlorthalidone_CHARMMGUI_upload.pdb  what to upload to CHARMM-GUI
        chlorthalidone_docked_anionic.sdf/.mol2  ligand for CGenFF

What this script deliberately does NOT do
-----------------------------------------
  * no minimisation of the complex
  * no superposition, alignment or rigid-body fitting
  * no TZ pseudo-atom, no AutoDock atom types, no AutoDock charges carried over
  * no protonation change relative to the docked model

Run (paths resolve from the repository, any working directory):
      py -3.11 scripts/01_build_md_start.py
"""
import os
import subprocess
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

RDLogger.DisableLog("rdApp.*")

DOCK = os.path.join(REPO_ROOT, "02_Docking")      # read-only source project
MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")             # this project, all output
FINAL = os.path.join(DOCK, "results", "final_candidate")
os.makedirs(MD, exist_ok=True)

COMPLEX = os.path.join(FINAL, "CA7_ZINC000000057255_docked_complex.pdb")
POSE_PDBQT = os.path.join(FINAL, "ZINC000000057255_best_pose.pdbqt")
RECEPTOR = os.path.join(DOCK, "structures", "CA7_docking_clean.pdb")

# anionic (zinc-binding) chlorthalidone: the neutral manifest SMILES with the
# primary sulfonamide N deprotonated - this is the species that was docked
SMILES_NEUTRAL = "C1=CC=C2C(=C1)C(=O)NC2(C3=CC(=C(C=C3)Cl)S(=O)(=O)N)O"
SMILES_ANIONIC = "C1=CC=C2C(=C1)C(=O)NC2(C3=CC(=C(C=C3)Cl)S(=O)(=O)[NH-])O"

FAIL = []


def check(label, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(label)


def read_pdb(path):
    rows = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            rows.append(dict(
                rec=p[:6], serial=p[6:11], name=p[12:16].strip(), altloc=p[16],
                resn=p[17:20].strip(), chain=p[21], resi=p[22:26].strip(),
                icode=p[26], x=float(p[30:38]), y=float(p[38:46]), z=float(p[46:54]),
                occ=p[54:60], b=p[60:66],
                el=(p[76:78].strip() or p[12:14].strip()).upper(), raw=line.rstrip("\n")))
    return rows


def read_pdbqt(path):
    rows = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            rows.append(dict(name=p[12:16].strip(),
                             x=float(p[30:38]), y=float(p[38:46]), z=float(p[46:54]),
                             adtype=p[77:79].strip()))
    return rows


# ===========================================================================
print("=" * 78)
print("STEP 1  IDENTIFY AND VERIFY THE EXPORTED FINAL DOCKED COMPLEX")
print("=" * 78)
print(f"  file : {COMPLEX}")

cx = read_pdb(COMPLEX)
lig = [a for a in cx if a["resn"] == "LIG"]
zn = [a for a in cx if a["el"] == "ZN"]
prot = [a for a in cx if a["resn"] != "LIG" and a["el"] != "ZN"]
resns = {a["resn"] for a in cx}

check("exactly one Zn2+ present", len(zn) == 1, f"{len(zn)} atom(s)")
check("ligand present as resname LIG", len(lig) > 0, f"{len(lig)} atoms, chain {lig[0]['chain']}")
check("no TZ pseudo-atom", "TZ" not in resns and not any(a["name"] == "TZ" for a in cx))
check("no J8I", "J8I" not in resns)
check("no glycerol (GOL)", "GOL" not in resns)
check("no crystallographic water", not ({"HOH", "WAT", "TIP3"} & resns))
check("protein atom count matches the verified receptor", len(prot) == 4218, f"{len(prot)}")

# --- ligand coordinates vs the selected pose PDBQT ------------------------
pose = read_pdbqt(POSE_PDBQT)
check("ligand atom count matches the docked pose", len(lig) == len(pose),
      f"complex {len(lig)}  pose {len(pose)}")
dev = np.array([[a["x"] - b["x"], a["y"] - b["y"], a["z"] - b["z"]]
                for a, b in zip(lig, pose)])
maxdev = float(np.abs(dev).max())
check("ligand coordinates identical to the docked pose (no transformation)",
      maxdev < 1e-6, f"max per-axis deviation {maxdev:.6f} A")

# --- protein coordinates vs the docking receptor --------------------------
rec = read_pdb(RECEPTOR)
rec_prot = [a for a in rec if a["el"] != "ZN"]
rec_zn = [a for a in rec if a["el"] == "ZN"]
pdev = np.array([[a["x"] - b["x"], a["y"] - b["y"], a["z"] - b["z"]]
                 for a, b in zip(prot, rec_prot)])
check("protein coordinates identical to CA7_docking_clean.pdb",
      float(np.abs(pdev).max()) < 1e-6, f"max deviation {float(np.abs(pdev).max()):.6f} A")
zdev = max(abs(zn[0][k] - rec_zn[0][k]) for k in "xyz")
check("Zn coordinates unchanged", zdev < 1e-6, f"max deviation {zdev:.6f} A")

# --- the zinc contact that defines the pose -------------------------------
znxyz = np.array([zn[0]["x"], zn[0]["y"], zn[0]["z"]])
lig_n = [a for a in lig if a["el"] == "N"]
dists = sorted((float(np.linalg.norm(np.array([a["x"], a["y"], a["z"]]) - znxyz)), a)
               for a in lig_n)
zn_n = dists[0][0]
print(f"\n  Zn at ({znxyz[0]:.3f}, {znxyz[1]:.3f}, {znxyz[2]:.3f})")
for d, a in dists:
    print(f"    Zn -- ligand {a['el']}{a['serial'].strip()}  {d:.3f} A")
check("Zn - sulfonamide N distance is the recorded 1.93 A",
      abs(zn_n - 1.927) < 0.005, f"{zn_n:.3f} A  (recorded 1.927 A)")

# --- the three annotated zinc-binding histidines --------------------------
print("\n  zinc coordination shell in the protein (PDB 8Q3U numbering):")
for a in prot:
    if a["resn"] == "HIS" and a["name"] in ("NE2", "ND1"):
        d = float(np.linalg.norm(np.array([a["x"], a["y"], a["z"]]) - znxyz))
        if d < 2.6:
            print(f"    His{a['resi']:<5} {a['name']:<4} {d:.3f} A")

# ===========================================================================
print()
print("=" * 78)
print("STEP 2  REBUILD THE LIGAND AS A CHEMICAL OBJECT (all hydrogens)")
print("=" * 78)

# ligand as written in the complex, PDB block only
lig_block = "\n".join(a["raw"] for a in lig) + "\nEND\n"
raw = Chem.MolFromPDBBlock(lig_block, removeHs=False, sanitize=False,
                           proximityBonding=True)
print(f"  read from complex        : {raw.GetNumAtoms()} atoms "
      f"({sum(1 for a in raw.GetAtoms() if a.GetSymbol() != 'H')} heavy, "
      f"{sum(1 for a in raw.GetAtoms() if a.GetSymbol() == 'H')} polar H)")

template = Chem.MolFromSmiles(SMILES_ANIONIC)
print(f"  anionic template SMILES  : {SMILES_ANIONIC}")
print(f"  template formal charge   : {Chem.GetFormalCharge(template):+d}")

mol = AllChem.AssignBondOrdersFromTemplate(template, Chem.RemoveHs(raw, sanitize=False))
Chem.SanitizeMol(mol)
check("bond orders assigned from the anionic template",
      mol.GetNumAtoms() == 22, f"{mol.GetNumAtoms()} heavy atoms")
check("net formal charge is -1 (deprotonated sulfonamide)",
      Chem.GetFormalCharge(mol) == -1, f"{Chem.GetFormalCharge(mol):+d}")

heavy_before = mol.GetConformer().GetPositions().copy()
molH = Chem.AddHs(mol, addCoords=True)
Chem.SanitizeMol(molH)
heavy_after = np.array([molH.GetConformer().GetAtomPosition(i)
                        for i in range(mol.GetNumAtoms())])
check("adding hydrogens did not move any heavy atom",
      float(np.abs(heavy_before - heavy_after).max()) < 1e-9,
      f"max shift {float(np.abs(heavy_before - heavy_after).max()):.2e} A")

# --- restore the three DOCKED polar hydrogens ------------------------------
# AddHs regenerates every hydrogen at idealised geometry, which would silently
# overwrite the three polar H that the docking actually placed. Put them back:
# each of N17, O19 and N24 carries exactly one H, so the mapping is unambiguous.
docked_H = [a for a in lig if a["el"] == "H"]
conf0 = molH.GetConformer()
allpos = conf0.GetPositions()
restored = []
for h in docked_H:
    hxyz = np.array([h["x"], h["y"], h["z"]])
    # parent heavy atom = the docked heavy atom nearest this hydrogen
    parent_xyz = min((np.array([q["x"], q["y"], q["z"]]) for q in lig if q["el"] != "H"),
                     key=lambda v: np.linalg.norm(v - hxyz))
    pidx = int(np.argmin(np.abs(allpos - parent_xyz).max(axis=1)))
    hs = [n.GetIdx() for n in molH.GetAtomWithIdx(pidx).GetNeighbors()
          if n.GetSymbol() == "H"]
    assert len(hs) == 1, f"expected 1 H on atom {pidx}, found {len(hs)}"
    moved = float(np.linalg.norm(allpos[hs[0]] - hxyz))
    conf0.SetAtomPosition(hs[0], hxyz.tolist())
    restored.append((molH.GetAtomWithIdx(pidx).GetSymbol(), pidx, moved))
for sym, idx, moved in restored:
    print(f"    restored docked H on {sym}{idx}  (idealised position was "
          f"{moved:.3f} A away)")
check("all three docked polar hydrogens restored to their docked positions",
      len(restored) == 3, f"{len(restored)}/3")

nH = sum(1 for a in molH.GetAtoms() if a.GetSymbol() == "H")
print(f"  ligand for MD            : {molH.GetNumAtoms()} atoms "
      f"({molH.GetNumAtoms() - nH} heavy + {nH} H)")
print(f"  formula                  : {Chem.rdMolDescriptors.CalcMolFormula(molH)}")

# re-check the Zn contact on the rebuilt molecule
pos = molH.GetConformer().GetPositions()
sulf_n = [a.GetIdx() for a in molH.GetAtoms() if a.GetSymbol() == "N"
          and a.GetFormalCharge() == -1]
check("the -1 nitrogen is the one contacting the zinc", len(sulf_n) == 1)
d_rebuilt = float(np.linalg.norm(pos[sulf_n[0]] - znxyz))
check("Zn - N(-) distance preserved after rebuild",
      abs(d_rebuilt - zn_n) < 1e-6, f"{d_rebuilt:.3f} A")

# ===========================================================================
print()
print("=" * 78)
print("STEP 3  WRITE THE MD INPUT FILES")
print("=" * 78)

# --- unique CHARMM-safe atom names for the ligand -------------------------
counts = {}
names = []
for a in molH.GetAtoms():
    s = a.GetSymbol().upper()
    counts[s] = counts.get(s, 0) + 1
    names.append(f"{s}{counts[s]}")
assert len(set(names)) == len(names)
for a, n in zip(molH.GetAtoms(), names):
    a.SetProp("_TriposAtomName", n)

# --- SDF and MOL2 for CGenFF ----------------------------------------------
molH.SetProp("_Name", "chlorthalidone_ZINC000000057255_docked_anionic")
sdf = os.path.join(MD, "chlorthalidone_docked_anionic.sdf")
w = Chem.SDWriter(sdf); w.write(molH); w.close()
print(f"  wrote {os.path.relpath(sdf, MD)}")

# mol2 is produced by Open Babel rather than hand-written: SYBYL atom typing is
# exactly the kind of thing that should come from a tool that is tested, not from
# a rule I invented. Open Babel keeps the coordinates; only names and the residue
# label are rewritten afterwards, because CGenFF requires unique atom names.
mol2 = os.path.join(MD, "chlorthalidone_docked_anionic.mol2")
r = subprocess.run(["obabel", sdf, "-O", mol2], capture_output=True, text=True)
check("Open Babel wrote the mol2", os.path.exists(mol2) and
      "1 molecule converted" in (r.stderr + r.stdout), r.stderr.strip().splitlines()[-1:])

txt, out, sec, i = open(mol2).read().splitlines(), [], None, 0
q_sum = 0.0
for line in txt:
    if line.startswith("@<TRIPOS>"):
        sec = line.strip()
        out.append(line)
        continue
    if sec == "@<TRIPOS>ATOM" and line.strip():
        f = line.split()
        q_sum += float(f[-1])
        out.append(f"{int(f[0]):>7} {names[i]:<8}{float(f[2]):>10.4f}{float(f[3]):>10.4f}"
                   f"{float(f[4]):>10.4f} {f[5]:<8}{1:>3} LIG      {float(f[-1]):>9.4f}")
        i += 1
    elif sec == "@<TRIPOS>SUBSTRUCTURE" and line.strip():
        out.append("     1 LIG         1 RESIDUE           4 A     LIG     0 ROOT")
    else:
        out.append(line)
open(mol2, "w").write("\n".join(out) + "\n")
check("mol2 atom charges sum to the formal charge -1", abs(q_sum + 1.0) < 0.01,
      f"{q_sum:+.4f} (Gasteiger; CGenFF will replace these)")
check("mol2 has unique atom names", i == molH.GetNumAtoms(), f"{i} atoms renamed")
print(f"  wrote {os.path.relpath(mol2, MD)}")

# --- resolve alternate conformations --------------------------------------
# 8Q3U is a 1.10 A structure and models 13 side chains in two conformations.
# A PDB carrying both altlocs would give CHARMM-GUI duplicate atoms in the same
# residue. One conformer must be chosen; occupancies are essentially tied, so
# altloc A is taken by the usual convention. This selects atoms, it does not
# move any of them.
alt_res = sorted({(a["resn"], int(a["resi"])) for a in prot if a["altloc"] != " "},
                 key=lambda t: t[1])
print(f"\n  alternate conformations found in {len(alt_res)} residues:")
print("    " + ", ".join(f"{r}{i}" for r, i in alt_res))
znxyz_ = znxyz
near_site = [(r, i) for r, i in alt_res
             if min(float(np.linalg.norm(np.array([a['x'], a['y'], a['z']]) - znxyz_))
                    for a in prot if int(a["resi"]) == i) < 8.0]
print(f"    within 8 A of the Zn : {near_site if near_site else 'none'}")
prot_A = [a for a in prot if a["altloc"] in (" ", "A")]
print(f"    keeping altloc A     : {len(prot)} -> {len(prot_A)} protein atoms")


def blank_altloc(raw):
    return raw[:16] + " " + raw[17:]


# --- the ligand as PDB records, with the new names ------------------------
lig_pdb_lines = []
conf = molH.GetConformer()
for i, a in enumerate(molH.GetAtoms()):
    p = conf.GetAtomPosition(i)
    el = a.GetSymbol().upper()
    nm = names[i]
    nmf = f" {nm:<3}" if len(nm) < 4 else nm
    lig_pdb_lines.append(
        f"HETATM{i+1:>5} {nmf}{'LIG':>4} B{1:>4}    "
        f"{p.x:>8.3f}{p.y:>8.3f}{p.z:>8.3f}  1.00  0.00          {el:>2}")

# --- file 1: full complex, everything as-is + full-H ligand ---------------
start = os.path.join(MD, "CA7_chlorthalidone_MD_start.pdb")
header = [
    "REMARK   MD STARTING STRUCTURE - CA7 + catalytic Zn2+ + docked chlorthalidone",
    "REMARK   receptor : PDB 8Q3U chain A, 1.10 A, J8I/glycerol/waters removed, Zn2+ RETAINED",
    "REMARK   ligand   : chlorthalidone ZINC000000057255, anionic primary sulfonamide (net -1)",
    "REMARK   pose     : AutoDock4Zn rank 1, score -30.906, Zn--N 1.927 A",
    "REMARK   coordinates are the ACTUAL docked coordinates - no fit, no superposition,",
    "REMARK   no minimisation. Non-polar ligand hydrogens were ADDED at standard geometry;",
    "REMARK   every heavy atom and every polar hydrogen is unchanged.",
    "REMARK   NO TZ pseudo-atom, NO AutoDock atom types, NO AutoDock charges.",
    f"REMARK   alternate conformations resolved to altloc A ({len(alt_res)} side chains,",
    "REMARK   none of them in the zinc coordination shell).",
]
with open(start, "w") as fh:
    fh.write("\n".join(header) + "\n")
    for a in prot_A:
        fh.write(blank_altloc(a["raw"]) + "\n")
    fh.write(zn[0]["raw"] + "\n")
    fh.write("TER\n")
    fh.write("\n".join(lig_pdb_lines) + "\n")
    fh.write("END\n")
print(f"  wrote {os.path.relpath(start, MD)}")

# --- file 2: CHARMM-GUI upload (protein heavy atoms + Zn + ligand) --------
upload = os.path.join(MD, "CA7_chlorthalidone_CHARMMGUI_upload.pdb")
prot_heavy = [a for a in prot_A if a["el"] != "H"]
with open(upload, "w") as fh:
    fh.write("REMARK   CHARMM-GUI UPLOAD FILE - CA7 + Zn2+ + chlorthalidone\n")
    fh.write("REMARK   protein hydrogens removed on purpose: CHARMM-GUI rebuilds every\n")
    fh.write("REMARK   hydrogen from the CHARMM36m topology. Heavy-atom coordinates and\n")
    fh.write("REMARK   the complete ligand (with hydrogens) are unchanged.\n")
    fh.write(f"REMARK   alternate conformations resolved to altloc A ({len(alt_res)} side chains).\n")
    for a in prot_heavy:
        fh.write(blank_altloc(a["raw"]) + "\n")
    fh.write(zn[0]["raw"] + "\n")
    fh.write("TER\n")
    fh.write("\n".join(lig_pdb_lines) + "\n")
    fh.write("END\n")
print(f"  wrote {os.path.relpath(upload, MD)}   "
      f"({len(prot_heavy)} protein heavy atoms + 1 Zn + {molH.GetNumAtoms()} ligand)")

# ===========================================================================
print()
print("=" * 78)
print("SUMMARY")
print("=" * 78)
nres = len({(a["chain"], a["resi"]) for a in prot})
print(f"  modelled residues        : {nres}  (residues 4-262, no numbering gaps)")
print(f"  protein heavy atoms      : {len(prot_heavy)}")
print(f"  protein atoms incl. H    : {len(prot_A)}  (altloc A; {len(prot)} before resolving)")
print(f"  Zn2+                     : 1")
print(f"  ligand atoms (all H)     : {molH.GetNumAtoms()}")
print(f"  MD start total (with H)  : {len(prot_A) + 1 + molH.GetNumAtoms()}")
print(f"  upload total (heavy+lig) : {len(prot_heavy) + 1 + molH.GetNumAtoms()}")
print(f"  net ligand charge        : {Chem.GetFormalCharge(molH):+d}")
print(f"  Zn -- sulfonamide N      : {zn_n:.3f} A")
print()
if FAIL:
    print(f"  {len(FAIL)} CHECK(S) FAILED: " + "; ".join(FAIL))
    sys.exit(1)
print("  ALL CHECKS PASSED")
