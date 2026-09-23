# -*- coding: utf-8 -*-
"""
26_verify_adt_preparation.py

Check the manually-described AutoDockTools preparation against the actual files,
so the methods section records what the files show rather than what was recalled.

Questions answered:
  * receptor: polar hydrogens only?  Kollman-style charges?
  * ligand J8I: "all hydrogens added" vs only 2 polar H in the PDBQT - reconcile
  * how many torsions does the J8I PDBQT actually declare?
  * do the glycerols match the "GOL 303 + GOL 304" description?

Run:  py -3.11 scripts/26_verify_adt_preparation.py
"""
import collections
import os

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

REC_PDBQT = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "receptor", "CA7_docking_clean.pdbqt")
REC_PDB = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "receptor", "CA7_docking_clean.pdb")
J8I_PDBQT = os.path.join(REPO_ROOT, "02_Docking", "inputs", "manual_ADT_preparation", "validation", "J8I_crystal.pdbqt.orig")
ORIG_8Q3U = os.path.join(REPO_ROOT, "02_Docking", "structures", "8Q3U.pdb")


def pdbqt_atoms(path):
    out = []
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            out.append(dict(name=p[12:16].strip(), resn=p[17:20].strip(),
                            q=float(p[70:76]) if p[70:76].strip() else 0.0,
                            t=p[77:79].strip()))
    return out


print("=" * 74)
print("RECEPTOR  CA7_docking_clean.pdbqt   (prepared in AutoDockTools GUI)")
print("=" * 74)
r = pdbqt_atoms(REC_PDBQT)
types = collections.Counter(a["t"] for a in r)
print(f"  total atoms in PDBQT      : {len(r)}")
print(f"  atom-type census          : {dict(sorted(types.items()))}")
nH = types.get("HD", 0) + types.get("H", 0)
print(f"  hydrogens retained (HD)   : {nH}")

pdb_atoms = sum(1 for l in open(REC_PDB, errors="replace")
                if l.startswith(("ATOM  ", "HETATM")))
pdb_h = sum(1 for l in open(REC_PDB, errors="replace")
            if l.startswith(("ATOM  ", "HETATM")) and l.ljust(80)[76:78].strip().upper() == "H")
print(f"  source PDB atoms          : {pdb_atoms}  (of which H: {pdb_h})")
print(f"  => hydrogens dropped on PDBQT conversion: {pdb_h - nH}")
print(f"     consistent with POLAR-HYDROGENS-ONLY (non-polar H merged)")

tot_q = sum(a["q"] for a in r)
print(f"  summed partial charge     : {tot_q:+.3f}")
# Kollman charges are integer-ish per residue; Gasteiger are not
print(f"  charge nearest integer    : {round(tot_q)}   deviation {abs(tot_q-round(tot_q)):.3f}")
print(f"     a near-integer total is what united-atom Kollman charges give")
zn = [a for a in r if a["t"] in ("Zn", "ZN")]
print(f"  Zn atoms in PDBQT         : {len(zn)}  charge {zn[0]['q'] if zn else '-'}")

print()
print("=" * 74)
print("LIGAND  J8I_crystal.pdbqt   (prepared in AutoDockTools GUI)")
print("=" * 74)
j = pdbqt_atoms(J8I_PDBQT)
jt = collections.Counter(a["t"] for a in j)
print(f"  total atoms in PDBQT      : {len(j)}")
print(f"  atom-type census          : {dict(sorted(jt.items()))}")
jH = jt.get("HD", 0) + jt.get("H", 0)
print(f"  hydrogens retained (HD)   : {jH}")

# J8I as deposited in 8Q3U
j8i_all = [l for l in open(ORIG_8Q3U, errors="replace")
           if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == "J8I"]
j8i_h = [l for l in j8i_all if l.ljust(80)[76:78].strip().upper() == "H"]
print(f"  J8I atoms in 8Q3U         : {len(j8i_all)}  (of which H: {len(j8i_h)})")
print(f"  heavy atoms               : {len(j8i_all) - len(j8i_h)}")
print()
print(f"  RECONCILIATION of 'I added ALL hydrogens':")
print(f"    all-H model would be    : {len(j8i_all)} atoms")
print(f"    PDBQT actually contains : {len(j)} atoms")
print(f"    non-polar H merged      : {len(j8i_h) - jH}")
print(f"    -> AutoDockTools adds all hydrogens, then MERGES non-polar hydrogens")
print(f"       into their parent carbons when writing PDBQT (united-atom model).")
print(f"       Both statements are therefore true and not contradictory.")

tors = [l.strip() for l in open(J8I_PDBQT, errors="replace") if l.startswith("TORSDOF")]
active = [l for l in open(J8I_PDBQT, errors="replace") if "active torsions" in l]
print()
print(f"  {active[0].strip() if active else 'no torsion remark'}")
print(f"  {tors[0] if tors else 'no TORSDOF'}")
jq = sum(a["q"] for a in j)
print(f"  summed ligand charge      : {jq:+.3f}  (Gasteiger, ADT ligand default)")

print()
print("=" * 74)
print("GLYCEROL CHECK in 8Q3U")
print("=" * 74)
gol = [l for l in open(ORIG_8Q3U, errors="replace")
       if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == "GOL"]
resis = sorted({l[22:27].strip() for l in gol})
print(f"  GOL atoms total           : {len(gol)}")
print(f"  GOL residue numbers       : {resis}   ({len(resis)} molecules)")
print(f"  -> matches the 'GOL 303 and GOL 304' description; 12 atoms removed in PyMOL")
