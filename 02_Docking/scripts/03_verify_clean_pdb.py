# -*- coding: utf-8 -*-
"""
03_verify_clean_pdb.py

Independent verification of CA7_docking_clean.pdb, performed directly on the saved
file rather than trusting the PyMOL session transcript. Parses ATOM/HETATM records
with no external dependencies so it runs anywhere.

Run:  python scripts/03_verify_clean_pdb.py
"""
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STRUCT = os.path.join(HERE, "..", "structures")
CLEAN = os.path.join(STRUCT, "CA7_docking_clean.pdb")
ORIG = os.path.join(STRUCT, "8Q3U.pdb")


def parse(path):
    """Return list of dicts for ATOM/HETATM records (PDB column spec)."""
    atoms = []
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                atoms.append({
                    "record": line[0:6].strip(),
                    "name":   line[12:16].strip(),
                    "resn":   line[17:20].strip(),
                    "chain":  line[21:22].strip(),
                    "resi":   line[22:27].strip(),
                    "elem":   line[76:78].strip().upper(),
                })
    return atoms


def report(path, label):
    if not os.path.exists(path):
        print(f"MISSING: {path}")
        return None
    a = parse(path)
    print("=" * 74)
    print(f"{label}  —  {os.path.basename(path)}")
    print("=" * 74)
    print(f"  total atom records        : {len(a):,}")
    print(f"  hydrogens                 : {sum(1 for x in a if x['elem'] == 'H'):,}")
    print(f"  non-hydrogen              : {sum(1 for x in a if x['elem'] != 'H'):,}")
    chains = collections.Counter(x["chain"] for x in a)
    print(f"  chains                    : {dict(chains)}")
    het = collections.Counter(x["resn"] for x in a if x["record"] == "HETATM")
    print(f"  HETATM residue types      : {dict(het) if het else 'none'}")
    for probe in ("J8I", "GOL", "HOH"):
        n = sum(1 for x in a if x["resn"] == probe)
        print(f"  {probe:<4} atoms                : {n}")
    zn = [x for x in a if x["elem"] == "ZN"]
    print(f"  ZN atoms                  : {len(zn)}"
          + (f"   (resi {zn[0]['resi']}, chain {zn[0]['chain']})" if zn else ""))
    ca = [x for x in a if x["name"] == "CA" and x["record"] == "ATOM"]
    print(f"  alpha carbons (residues)  : {len(ca)}")
    prot = sum(1 for x in a if x["record"] == "ATOM")
    print(f"  ATOM (protein) records    : {prot:,}")
    return a


clean = report(CLEAN, "DOCKING RECEPTOR")
orig = report(ORIG, "ORIGINAL DEPOSITION")

print()
print("=" * 74)
print("CROSS-CHECKS")
print("=" * 74)
ok = True
if clean is not None:
    checks = [
        ("total atoms == 4219", len(clean) == 4219),
        ("J8I removed", sum(1 for x in clean if x["resn"] == "J8I") == 0),
        ("GOL removed", sum(1 for x in clean if x["resn"] == "GOL") == 0),
        ("waters removed", sum(1 for x in clean if x["resn"] == "HOH") == 0),
        ("exactly one Zn", sum(1 for x in clean if x["elem"] == "ZN") == 1),
        ("single chain A", set(x["chain"] for x in clean) == {"A"}),
        ("272 modelled residues", sum(1 for x in clean
                                      if x["name"] == "CA" and x["record"] == "ATOM") == 272),
    ]
    for desc, passed in checks:
        print(f"  [{'PASS' if passed else 'FAIL'}] {desc}")
        ok &= passed

if orig is not None and clean is not None:
    removed = len(orig) - len(clean)
    j8i = sum(1 for x in orig if x["resn"] == "J8I")
    gol = sum(1 for x in orig if x["resn"] == "GOL")
    hoh = sum(1 for x in orig if x["resn"] == "HOH")
    print()
    print(f"  original atoms            : {len(orig):,}")
    print(f"  J8I + GOL + HOH in original: {j8i} + {gol} + {hoh} = {j8i + gol + hoh}")
    print(f"  atoms removed              : {removed}")
    match = (removed == j8i + gol + hoh)
    print(f"  [{'PASS' if match else 'FAIL'}] removal arithmetic is exact")
    ok &= match

print()
print("SEQADV records in the original deposition:")
if os.path.exists(ORIG):
    with open(ORIG, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("SEQADV"):
                print("   " + line.rstrip())

print()
print("OVERALL:", "ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
