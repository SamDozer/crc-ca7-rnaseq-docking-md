# -*- coding: utf-8 -*-
"""
02_verify_md_start.py

INDEPENDENT verification of the MD starting structure. This script does not
share any code path with 01_build_md_start.py - it re-reads the written files
from disk and re-derives every number, so a mistake in the builder cannot be
confirmed by its own output.

It also estimates the solvated system size so that the numbers CHARMM-GUI
reports can be checked against an expectation instead of accepted blindly.
Every estimate is labelled as such.

Run (from 03_Molecular_Dynamics):
      py -3.11 scripts/02_verify_md_start.py
"""
import csv
import os
import sys

import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

DOCK = os.path.join(REPO_ROOT, "02_Docking")      # read-only source project
MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")             # this project
START = os.path.join(MD, "CA7_chlorthalidone_MD_start.pdb")
UPLOAD = os.path.join(MD, "CA7_chlorthalidone_CHARMMGUI_upload.pdb")
POSE = os.path.join(DOCK, "results", "final_candidate", "ZINC000000057255_best_pose.pdbqt")
RECEPTOR = os.path.join(DOCK, "structures", "CA7_docking_clean.pdb")

FAIL = []
LOG = []


def check(label, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))
    LOG.append(dict(check=label, result="PASS" if ok else "FAIL", detail=detail))
    if not ok:
        FAIL.append(label)


def load(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), altloc=p[16],
                            resn=p[17:20].strip(),
                            chain=p[21], resi=p[22:26].strip(),
                            el=(p[76:78].strip() or p[12:14].strip()).upper(),
                            xyz=np.array([float(p[30:38]), float(p[38:46]),
                                          float(p[46:54])])))
    return out


print("=" * 78)
print("INDEPENDENT VERIFICATION OF THE MD STARTING STRUCTURE")
print("=" * 78)
print(f"  {START}\n")

a = load(START)
lig = [x for x in a if x["resn"] == "LIG"]
zn = [x for x in a if x["el"] == "ZN"]
prot = [x for x in a if x["resn"] != "LIG" and x["el"] != "ZN"]

# ---------------------------------------------------------------- presence
check("Zn2+ exists", len(zn) == 1, f"{len(zn)} atom, at "
      f"({zn[0]['xyz'][0]:.3f}, {zn[0]['xyz'][1]:.3f}, {zn[0]['xyz'][2]:.3f})")
check("chlorthalidone exists (resname LIG)", len(lig) == 32,
      f"{len(lig)} atoms = 22 heavy + 10 H")

formula = {}
for x in lig:
    formula[x["el"]] = formula.get(x["el"], 0) + 1
check("ligand composition is C14 H10 Cl1 N2 O4 S1",
      formula == {"C": 14, "H": 10, "CL": 1, "N": 2, "O": 4, "S": 1},
      " ".join(f"{k}{v}" for k, v in sorted(formula.items())))

# --------------------------------------------------------------- absences
resns = {x["resn"] for x in a}
names = {x["name"] for x in a}
els = {x["el"] for x in a}
check("no TZ pseudo-atom", "TZ" not in resns and "TZ" not in names and "TZ" not in els)
check("no J8I", "J8I" not in resns)
check("no glycerol", "GOL" not in resns)
check("no crystallographic or bulk water", not ({"HOH", "WAT", "TIP3"} & resns))

# AutoDock-only atom types must not survive anywhere in the file
raw = open(START, errors="replace").read()
adonly = []
for line in raw.splitlines():
    if line.startswith(("ATOM  ", "HETATM")):
        el = line.ljust(80)[76:78].strip().upper()
        if el not in {"C", "N", "O", "S", "H", "CL", "ZN"}:
            adonly.append(el)
check("no AutoDock-only atom types (A, NA, OA, HD, SA, TZ) in the element column",
      not adonly, f"unexpected: {sorted(set(adonly))}" if adonly else
      "elements present: " + " ".join(sorted(els)))
check("no partial-charge column carried over from PDBQT",
      all(len(l.rstrip()) <= 80 for l in raw.splitlines() if l.startswith(("ATOM  ", "HETATM"))))

# ------------------------------------------------------- geometry unchanged
def pdbqt_xyz(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append((p[77:79].strip(),
                        np.array([float(p[30:38]), float(p[38:46]), float(p[46:54])])))
    return out


pose = pdbqt_xyz(POSE)
# match the 25 docked atoms into the 32-atom MD ligand by exact coordinate
md_xyz = np.array([x["xyz"] for x in lig])
matched, worst = 0, 0.0
for _, p in pose:
    d = np.abs(md_xyz - p).max(axis=1).min()
    worst = max(worst, float(d))
    if d < 1e-6:
        matched += 1
check("all 25 docked atoms are present at their exact docked coordinates",
      matched == 25 and worst < 1e-6,
      f"{matched}/25 matched, worst deviation {worst:.6f} A")

rec = load(RECEPTOR)
rec_prot_all = [x for x in rec if x["el"] != "ZN"]
rec_prot = [x for x in rec_prot_all if x["altloc"] in (" ", "A")]
rec_zn = [x for x in rec if x["el"] == "ZN"][0]
n_alt = len({x["resi"] for x in rec_prot_all if x["altloc"] != " "})
check("no alternate conformations remain (CHARMM-GUI would see duplicate atoms)",
      not any(x["altloc"] != " " for x in a),
      f"{n_alt} side chains had altlocs in 8Q3U; altloc A retained")
check("protein atom count = the altloc-A subset of the docking receptor",
      len(prot) == len(rec_prot),
      f"{len(prot)} vs {len(rec_prot)}  ({len(rec_prot_all)} before resolving)")
pmax = max(float(np.abs(x["xyz"] - y["xyz"]).max()) for x, y in zip(prot, rec_prot))
check("protein coordinates unchanged (selection only, no movement)",
      pmax < 1e-6, f"max deviation {pmax:.6f} A")
zmax = float(np.abs(zn[0]["xyz"] - rec_zn["xyz"]).max())
check("Zn coordinates unchanged", zmax < 1e-6, f"max deviation {zmax:.6f} A")

# --------------------------------------------------------- the zinc contact
znp = zn[0]["xyz"]
ligN = sorted((float(np.linalg.norm(x["xyz"] - znp)), x)
              for x in lig if x["el"] == "N")
check("Zn - sulfonamide N distance is 1.93 A",
      abs(ligN[0][0] - 1.927) < 0.005, f"{ligN[0][0]:.3f} A")

his = []
for x in prot:
    if x["resn"] == "HIS" and x["name"] in ("NE2", "ND1"):
        d = float(np.linalg.norm(x["xyz"] - znp))
        if d < 2.6:
            his.append((x["resi"], x["name"], d))
check("the three annotated Zn-binding histidines are still coordinating",
      len(his) == 3 and {h[0] for h in his} == {"94", "96", "119"},
      "; ".join(f"His{r} {n} {d:.3f} A" for r, n, d in his))
coord = len(his) + 1
check("zinc coordination number is 4 (tetrahedral: 3 His + ligand N-)",
      coord == 4, f"{coord}")

# --------------------------------------------------------------- the upload
u = load(UPLOAD)
check("upload file exists and carries no hydrogens on the protein",
      not any(x["el"] == "H" for x in u if x["resn"] != "LIG"),
      f"{len(u)} atoms total, "
      f"{sum(1 for x in u if x['resn'] == 'LIG')} of them ligand")
uz = [x for x in u if x["el"] == "ZN"]
check("upload file still contains the Zn2+ and the ligand",
      len(uz) == 1 and sum(1 for x in u if x["resn"] == "LIG") == 32)

# =========================================================================
print()
print("=" * 78)
print("SOLVATED SYSTEM SIZE - ESTIMATE ONLY, TO BE CHECKED AGAINST CHARMM-GUI")
print("=" * 78)

allxyz = np.array([x["xyz"] for x in a])
ext = allxyz.max(axis=0) - allxyz.min(axis=0)
print(f"  solute extent (x, y, z)  : {ext[0]:.1f} x {ext[1]:.1f} x {ext[2]:.1f} A")

PAD = 10.0                      # CHARMM-GUI default edge distance
box = ext + 2 * PAD
vol = float(np.prod(box))
print(f"  rectangular box, 10 A pad: {box[0]:.1f} x {box[1]:.1f} x {box[2]:.1f} A"
      f"   ({vol/1000:.0f} nm^3)")

# solute excluded volume from mass and partial specific volume
res_ids = {(x["chain"], x["resi"]) for x in prot}
nres = len(res_ids)
resnums = sorted(int(r) for _, r in res_ids)
gaps = [(p, q) for p, q in zip(resnums, resnums[1:]) if q - p > 1]
print(f"  modelled residues        : {nres}  ({resnums[0]}-{resnums[-1]}, "
      f"{'no numbering gaps' if not gaps else f'gaps {gaps}'})")
mass = nres * 110.0 + 338.8      # ~110 Da mean residue + ligand
v_solute = mass * 0.73 * 1e24 / 6.022e23     # cm^3/g -> A^3
v_water = vol - v_solute
n_wat = int(v_water * 0.0334)                # bulk TIP3P number density
n_ion = int(v_water * 0.15 * 6.022e-4)       # 0.15 mol/L in A^-3

POS = {"ARG": 1, "LYS": 1}
NEG = {"ASP": -1, "GLU": -1}
res_list = {}
for x in prot:
    res_list[(x["chain"], x["resi"])] = x["resn"]
q_prot = sum(POS.get(r, 0) + NEG.get(r, 0) for r in res_list.values())
q_tot = q_prot + 2 - 1           # + Zn(2+) + ligand(1-)
print(f"  Arg {sum(1 for r in res_list.values() if r=='ARG')}  "
      f"Lys {sum(1 for r in res_list.values() if r=='LYS')}  "
      f"Asp {sum(1 for r in res_list.values() if r=='ASP')}  "
      f"Glu {sum(1 for r in res_list.values() if r=='GLU')}  "
      f"His {sum(1 for r in res_list.values() if r=='HIS')} (neutral at pH 7)")
print()
print(f"  ESTIMATED water molecules: ~{n_wat:,}")
print(f"  ESTIMATED ions at 0.15 M : ~{n_ion} Na+ / ~{n_ion} Cl- before neutralising")
print(f"  system charge before ions: {q_prot:+d} (protein) {2:+d} (Zn) {-1:+d} (ligand) "
      f"= {q_tot:+d}")
print(f"  after neutralising       :  0  "
      f"({'add ' + str(abs(q_tot)) + ' extra ' + ('Cl-' if q_tot > 0 else 'Na+')})")
print(f"  ESTIMATED total atoms    : ~{len(a) + n_wat*3 + 2*n_ion:,}")
print()
print("  These are ESTIMATES from box volume and bulk water density. CHARMM-GUI")
print("  will report its own numbers - record those, not these. They should agree")
print("  to within a few per cent; a large disagreement means something is wrong.")

with open(os.path.join(MD, "md_start_verification.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["check", "result", "detail"])
    w.writeheader(); w.writerows(LOG)

print()
if FAIL:
    print(f"  {len(FAIL)} CHECK(S) FAILED: " + "; ".join(FAIL))
    sys.exit(1)
print(f"  ALL {len(LOG)} CHECKS PASSED  ->  md_start_verification.csv")
