    # -*- coding: utf-8 -*-
"""
12_prepare_20_ligands.py

ZINC_ID -> 3D structure -> correct protonation -> PDBQT, for all 20 compounds.

ONE PIPELINE FOR EVERY COMPOUND, WITH ONE CHEMICALLY JUSTIFIED EXCEPTION
------------------------------------------------------------------------
Every ligand goes through identical steps: RDKit 3D embedding (ETKDGv3, fixed
seed), MMFF94 optimisation, then Meeko PDBQT preparation.

The single difference is the protonation state of the sulfonamide nitrogen:

  PRIMARY sulfonamides (11)   prepared ANIONIC, R-SO2-NH(-), nitrogen typed NA.
                              This is the species that actually binds carbonic
                              anhydrase: the deprotonated nitrogen coordinates
                              the catalytic Zn2+ (Zn-N 1.94 A in PDB 8Q3U), and
                              Stage 3 of this project showed AD4Zn only works
                              when that nitrogen is typed as an acceptor.

  SECONDARY sulfonamides (6)  prepared NEUTRAL. Their sulfonamide nitrogen is
  and non-sulfonamides (3)    substituted and cannot form the anionic zinc
                              coordination, so deprotonating them would be
                              chemically wrong, not merely conservative.

This is NOT an advantage handed to the positives. It is the difference in
chemistry that the screen is testing. Every compound is prepared in the state it
would actually adopt at the zinc site. Documented here so it cannot be mistaken
for a thumb on the scale.

Run:  py -3.11 scripts/12_prepare_20_ligands.py
"""
import csv
import os
import subprocess
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

RDLogger.DisableLog("rdApp.*")

SCREEN = os.path.join(REPO_ROOT, "02_Docking", "results", "screen")
LIGDIR = os.path.join(SCREEN, "ligands")
os.makedirs(LIGDIR, exist_ok=True)
import shutil  # noqa: E402
# Meeko's command-line preparer, found on PATH (installed by `pip install meeko`)
MK = (shutil.which("mk_prepare_ligand") or shutil.which("mk_prepare_ligand.py")
      or "mk_prepare_ligand.py")

PRIMARY = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3;H2]")
SEED = 0xC0FFEE


def deprotonate_primary_sulfonamide(mol):
    """Set the primary sulfonamide N to formal charge -1 with one hydrogen."""
    m = Chem.RWMol(mol)
    hits = m.GetSubstructMatches(PRIMARY)
    n_changed = 0
    for match in hits:
        n_idx = match[-1]                      # the nitrogen in the SMARTS
        atom = m.GetAtomWithIdx(n_idx)
        if atom.GetFormalCharge() == 0:
            atom.SetFormalCharge(-1)
            atom.SetNumExplicitHs(1)           # NH2 -> NH(-)
            atom.SetNoImplicit(True)
            n_changed += 1
    if n_changed:
        Chem.SanitizeMol(m)
    return m.GetMol(), n_changed


def build_3d(smiles, anionic):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, 0
    n_dep = 0
    if anionic:
        mol, n_dep = deprotonate_primary_sulfonamide(mol)
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, ps) != 0:                 # retry with random coords
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, ps) != 0:
            return None, n_dep
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    except Exception:
        pass                                                 # geometry still usable
    return mol, n_dep


def check_sulfonamide_n_type(pdbqt_path):
    """VERIFY (do not modify) the AutoDock type of the sulfonamide nitrogen.

    The nitrogen is identified GEOMETRICALLY - an N within 1.75 A of an S that
    itself carries two O atoms within 1.55 A - so the check does not depend on
    atom ordering or naming surviving the RDKit -> Meeko round trip.

    An earlier version of this script FORCED any nitrogen with charge < -0.35 to
    type NA. That was wrong: Meeko already types the deprotonated sulfonamide N
    as NA, and the rule was silently retyping unrelated nitrogens (for example
    the aniline NH2 of sulfanilamide) that Meeko had deliberately typed N. The
    script now only inspects and reports.
    """
    atoms = []
    for line in open(pdbqt_path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            atoms.append(dict(
                name=p[12:16].strip(),
                xyz=(float(p[30:38]), float(p[38:46]), float(p[46:54])),
                q=float(p[70:76]) if p[70:76].strip() else 0.0,
                t=p[77:79].strip()))

    def d(a, b):
        return sum((a["xyz"][i] - b["xyz"][i]) ** 2 for i in range(3)) ** 0.5

    found = []
    for s in [a for a in atoms if a["t"] in ("S", "SA")]:
        oxy = [o for o in atoms if o["t"] in ("OA", "O") and d(s, o) < 1.55]
        if len(oxy) < 2:
            continue                                   # not a sulfonyl
        for n in [a for a in atoms if a["t"] in ("N", "NA")]:
            if d(s, n) < 1.75:
                found.append((n["t"], round(n["q"], 3)))
    return found


rows = list(csv.DictReader(open(os.path.join(SCREEN, "compound_manifest.csv"),
                                encoding="utf-8")))
print(f"{'compound':<20}{'ZINC ID':<20}{'ZBG':<22}{'prep':<10}{'atoms':>6}{'tors':>6}  NA")
print("-" * 104)

report = []
for r in rows:
    name, zid, smi = r["name"], r["zinc_id"], r["smiles"]
    anionic = (r["zinc_binding_group"] == "primary sulfonamide")
    mol, n_dep = build_3d(smi, anionic)
    if mol is None:
        print(f"{name:<20}{zid:<20}{'EMBED FAILED':<22}")
        report.append(dict(name=name, zinc_id=zid, status="embed_failed"))
        continue

    sdf = os.path.join(LIGDIR, f"{name}.sdf")
    w = Chem.SDWriter(sdf); w.write(mol); w.close()

    pdbqt = os.path.join(LIGDIR, f"{name}.pdbqt")
    # --rigid_macrocycles is applied to EVERY compound so the pipeline stays
    # identical. Without it Meeko breaks large rings and inserts CG/G0 "glue"
    # pseudo-atoms, for which AutoGrid has no parameters and therefore cannot
    # build affinity maps. In this set only diazepam (7-membered benzodiazepine
    # ring) is affected; for the other 19 the flag changes nothing.
    cmd = [MK, "-i", sdf, "-o", pdbqt, "--rigid_macrocycles"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(pdbqt):
        print(f"{name:<20}{zid:<20}{'MEEKO FAILED':<22} {res.stderr.strip()[:40]}")
        report.append(dict(name=name, zinc_id=zid, status="meeko_failed"))
        continue

    sulf_n = check_sulfonamide_n_type(pdbqt)
    types = ",".join(t for t, q in sulf_n) if sulf_n else "-"
    charges = ",".join(str(q) for t, q in sulf_n) if sulf_n else "-"

    txt = open(pdbqt, errors="replace").read()
    natoms = sum(1 for l in txt.splitlines() if l.startswith(("ATOM  ", "HETATM")))
    tors = [l for l in txt.splitlines() if l.startswith("TORSDOF")]
    tors_n = tors[0].split()[1] if tors else "?"

    prep = "ANIONIC" if anionic else "neutral"
    flag = ""
    if anionic and "NA" not in types:
        flag = "  <== sulfonamide N NOT typed NA"
    print(f"{name:<20}{zid:<20}{r['zinc_binding_group']:<22}{prep:<10}"
          f"{natoms:>6}{tors_n:>6}  {types:<8}{flag}")
    report.append(dict(name=name, zinc_id=zid, status="ok", prep=prep,
                       atoms=natoms, torsdof=tors_n, n_deprotonated=n_dep,
                       sulfonamide_N_type=types, sulfonamide_N_charge=charges))

with open(os.path.join(SCREEN, "ligand_prep_report.csv"), "w", newline="",
          encoding="utf-8") as fh:
    keys = sorted({k for d in report for k in d})
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(report)

ok = sum(1 for d in report if d.get("status") == "ok")
print(f"\nprepared {ok} / {len(rows)} ligands -> {LIGDIR}")
print(f"report: {os.path.join(SCREEN, 'ligand_prep_report.csv')}")
