# -*- coding: utf-8 -*-
"""
04_verify_charmmgui_system.py   (03_Molecular_Dynamics)

Verify the built CHARMM-GUI system before any dynamics is run.

CHARMM-GUI's own pages report what it INTENDED to build. This script reads what
it ACTUALLY wrote - the PSF, the solvated PDB and the generated inputs - and
re-derives every number independently.

Checks, each of which catches a real failure mode:
  * salt is sodium, not CHARMM-GUI's default potassium
  * the ligand survived into the PSF, with net charge -1
  * the whole system is electroneutral
  * no ion has been parked in the catalytic zinc site by Monte-Carlo placement
  * the docked pose and the zinc coordination survived solvation
  * box, waters and ion counts against the pre-build estimates
  * CGenFF penalties for the ligand are reported, whatever they are

Run (from 03_Molecular_Dynamics):
      py -3.11 scripts/04_verify_charmmgui_system.py
"""
import csv
import glob
import os
import re
import sys

import numpy as np

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

MD = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
JOB = sys.argv[1] if len(sys.argv) > 1 else "8707261082"

cands = [d for d in glob.glob(os.path.join(MD, "**", f"charmm-gui-{JOB}"), recursive=True)]
if not cands:
    sys.exit(f"could not find charmm-gui-{JOB} under {MD}")
CG = cands[0]

PSF = os.path.join(CG, "step3_pbcsetup.psf")
PDB = os.path.join(CG, "step3_pbcsetup.pdb")
LIGPRM = os.path.join(CG, "lig", "lig.prm")
LIGRTF = os.path.join(CG, "lig", "lig.rtf")
GRO = os.path.join(CG, "gromacs", "step3_input.gro")

FAIL, WARN, LOG = [], [], []


def check(label, ok, detail="", warn_only=False):
    tag = "PASS" if ok else ("WARN" if warn_only else "FAIL")
    print(f"  [{tag}] {label}" + (f"   {detail}" if detail else ""))
    LOG.append(dict(check=label, result=tag, detail=detail))
    if not ok:
        (WARN if warn_only else FAIL).append(label)


# ---------------------------------------------------------------- PSF reader
def read_psf(path):
    """Return list of atom dicts from an X-PLOR/CHARMM PSF."""
    lines = open(path, errors="replace").read().splitlines()
    i = next(k for k, l in enumerate(lines) if "!NATOM" in l)
    n = int(lines[i].split()[0])
    atoms = []
    for l in lines[i + 1:i + 1 + n]:
        f = l.split()
        # id segid resid resname name type charge mass ...
        atoms.append(dict(idx=int(f[0]), seg=f[1], resi=f[2], resn=f[3],
                          name=f[4], type=f[5], q=float(f[6]), mass=float(f[7])))
    return atoms


def read_pdb(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), resn=p[17:21].strip(),
                            chain=p[21], resi=p[22:26].strip(),
                            xyz=np.array([float(p[30:38]), float(p[38:46]),
                                          float(p[46:54])]),
                            seg=p[72:76].strip()))
    return out


print("=" * 78)
print(f"CHARMM-GUI SYSTEM VERIFICATION - job {JOB}")
print("=" * 78)
print(f"  {CG}\n")

psf = read_psf(PSF)
pdb = read_pdb(PDB)
print(f"  PSF atoms {len(psf):,}   solvated PDB atoms {len(pdb):,}\n")
check("PSF and solvated PDB have the same atom count", len(psf) == len(pdb),
      f"{len(psf)} vs {len(pdb)}")

# ------------------------------------------------------------- 1. the salt
byres = {}
for a in psf:
    byres.setdefault(a["resn"], set()).add((a["seg"], a["resi"]))
n = {k: len(v) for k, v in byres.items()}
pot, sod, cla = n.get("POT", 0), n.get("SOD", 0), n.get("CLA", 0)
wat = n.get("TIP3", 0)
check("salt is NaCl, not CHARMM-GUI's default KCl", pot == 0,
      f"POT {pot}   SOD {sod}   CLA {cla}")

# --------------------------------------------------- 2. the ligand and zinc
lig = [a for a in psf if a["resn"] == "LIG"]
zn = [a for a in psf if a["resn"] == "ZN2"]
check("ligand LIG present in the PSF", len(lig) > 0, f"{len(lig)} particles")
check("zinc present in the PSF as residue ZN2", len(zn) == 1,
      f"{len(zn)}, type {zn[0]['type'] if zn else '-'}, charge "
      f"{zn[0]['q'] if zn else '-'}")

lp = [a for a in lig if a["mass"] == 0.0 or a["name"].startswith("LP")]
real = [a for a in lig if a not in lp]
check("ligand has 32 real atoms (22 heavy + 10 H)", len(real) == 32,
      f"{len(real)} real + {len(lp)} massless virtual site(s): "
      f"{[a['name'] for a in lp]}")

qlig = sum(a["q"] for a in lig)
check("ligand net charge is -1 (deprotonated sulfonamide preserved)",
      abs(qlig + 1.0) < 1e-3, f"{qlig:+.4f}")

qtot = sum(a["q"] for a in psf)
check("whole system is electroneutral", abs(qtot) < 1e-2, f"{qtot:+.4f}")

qsolute = sum(a["q"] for a in psf if a["resn"] not in ("TIP3", "SOD", "CLA", "POT"))
print(f"\n  charge breakdown: solute {qsolute:+.3f}   "
      f"Na+ {sod:+d}   Cl- {-cla:+d}   total {qtot:+.3f}")

# ---------------------------------------------- 3. geometry after solvation
znxyz = [a["xyz"] for a in pdb if a["resn"] == "ZN2"][0]
ligp = [a for a in pdb if a["resn"] == "LIG"]
ligN = sorted((float(np.linalg.norm(a["xyz"] - znxyz)), a) for a in ligp
              if a["name"].startswith("N"))
check("Zn - sulfonamide N distance survived solvation",
      1.85 < ligN[0][0] < 2.05, f"{ligN[0][0]:.3f} A  (docked 1.927 A)")

his = []
for a in pdb:
    if a["resn"] in ("HSD", "HSE", "HSP") and a["name"] in ("NE2", "ND1"):
        d = float(np.linalg.norm(a["xyz"] - znxyz))
        if d < 2.6:
            his.append((a["resi"], a["resn"], a["name"], d))
check("all three zinc histidines still coordinating", len(his) == 3,
      "; ".join(f"{r}{i} {nm} {d:.3f} A" for i, r, nm, d in his))
check("coordination number is 4 (3 His + ligand N-)", len(his) + 1 == 4,
      f"{len(his) + 1}")

# ------------------------------------- 4. no ion parked in the active site
ions = [a for a in pdb if a["resn"] in ("SOD", "CLA", "POT")]
dmin = min((float(np.linalg.norm(a["xyz"] - znxyz)), a["resn"], a["resi"])
           for a in ions)
check("no ion parked in the catalytic zinc site (> 6 A from Zn)", dmin[0] > 6.0,
      f"nearest ion {dmin[1]}{dmin[2]} at {dmin[0]:.2f} A")

lig_centre = np.mean([a["xyz"] for a in ligp], axis=0)
dlig = min((float(np.linalg.norm(a["xyz"] - lig_centre)), a["resn"], a["resi"])
           for a in ions)
check("no ion sitting on the ligand (> 6 A from its centroid)", dlig[0] > 6.0,
      f"nearest ion {dlig[1]}{dlig[2]} at {dlig[0]:.2f} A", warn_only=True)

# ---------------------------------------------------------------- 5. the box
box = None
if os.path.exists(GRO):
    last = open(GRO, errors="replace").read().splitlines()[-1].split()
    box = [float(x) * 10 for x in last[:3]]          # nm -> A
if box:
    print(f"\n  box (from gromacs/step3_input.gro): "
          f"{box[0]:.2f} x {box[1]:.2f} x {box[2]:.2f} A"
          f"   = {box[0]*box[1]*box[2]/1000:.0f} nm^3")

print(f"  waters (TIP3)            : {wat:,}")
print(f"  Na+ (SOD) / Cl- (CLA)    : {sod} / {cla}")
print(f"  total atoms              : {len(psf):,}")

EST = dict(box=(66.1, 79.4, 63.2), wat=9911, ion=26, tot=33854)
print("\n  against the pre-build estimates (README_MD.md S7):")
if box:
    for lab, got, exp in zip("xyz", box, EST["box"]):
        print(f"    box {lab}   {got:7.1f} A   est {exp:6.1f} A   "
              f"{100*(got-exp)/exp:+6.1f} %")
print(f"    waters  {wat:7,}     est {EST['wat']:6,}   "
      f"{100*(wat-EST['wat'])/EST['wat']:+6.1f} %")
print(f"    atoms   {len(psf):7,}     est {EST['tot']:6,}   "
      f"{100*(len(psf)-EST['tot'])/EST['tot']:+6.1f} %")
check("built system is within 25 % of the pre-build estimate",
      abs(len(psf) - EST["tot"]) / EST["tot"] < 0.25,
      f"{len(psf):,} vs {EST['tot']:,} estimated")

# ------------------------------------------------------- 6. CGenFF penalties
print()
print("=" * 78)
print("CGenFF PENALTIES  (limitation D-L17)")
print("=" * 78)
pen = []
for path in (LIGRTF, LIGPRM):
    if not os.path.exists(path):
        continue
    for ln, line in enumerate(open(path, errors="replace"), 1):
        m = re.search(r"penalty\s*=\s*([\d.]+)", line, re.I)
        if m:
            pen.append((os.path.basename(path), ln, float(m.group(1)),
                        line.rstrip()))
if not pen:
    check("CGenFF penalty annotations found in lig.rtf / lig.prm", False,
          "none found - check the Ligand Reader job (8701713951) output instead",
          warn_only=True)
else:
    pen.sort(key=lambda t: -t[2])
    worst = pen[0][2]
    print(f"  {len(pen)} annotated penalties; highest = {worst:.3f}\n")
    print("  the 12 highest:")
    for f, ln, v, line in pen[:12]:
        print(f"    {v:8.3f}  {f}:{ln}  {line.strip()[:88]}")
    print()
    check("no CGenFF penalty above 50 (the 'needs re-optimisation' threshold)",
          worst < 50, f"highest {worst:.3f}")
    check("no CGenFF penalty above 10 (the 'note it in the report' threshold)",
          worst < 10, f"highest {worst:.3f}", warn_only=True)

# ------------------------------------------------------------------- output
with open(os.path.join(MD, "charmmgui_system_verification.csv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["check", "result", "detail"])
    w.writeheader(); w.writerows(LOG)

print()
print("=" * 78)
if FAIL:
    print(f"  {len(FAIL)} CHECK(S) FAILED: " + "; ".join(FAIL))
if WARN:
    print(f"  {len(WARN)} warning(s): " + "; ".join(WARN))
if not FAIL:
    print(f"  ALL {len(LOG) - len(WARN)} HARD CHECKS PASSED")
print("  -> charmmgui_system_verification.csv")
sys.exit(1 if FAIL else 0)
