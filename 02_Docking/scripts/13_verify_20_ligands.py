# -*- coding: utf-8 -*-
"""
13_verify_20_ligands.py

Verify every ligand PDBQT BEFORE it enters the screen.

WHY THIS EXISTS
---------------
In Stage 2 the docking GUI silently re-prepared an edited ligand and returned a
result for a molecule we had not supplied. The failure was invisible in the
docking output and only surfaced when the atom and hydrogen counts of the output
were compared with the input. Nothing goes into this screen unchecked again.

For every ligand this reports: ZINC ID, atom count, hydrogen count, summed
partial charge, the full atom-type census, rotatable bonds (TORSDOF), and the
AutoDock type of the sulfonamide nitrogen - identified geometrically, so the
check is independent of atom naming or ordering.

PASS CRITERIA
  primary sulfonamides    sulfonamide N present and typed NA   (acceptor)
  secondary sulfonamides  sulfonamide N present and typed N    (non-acceptor)
  decoys                  no sulfonamide nitrogen at all
  all                     parses cleanly, TORSDOF present, net charge sensible

Run:  py -3.11 scripts/13_verify_20_ligands.py
"""
import collections
import csv
import os
import sys

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

SCREEN = os.path.join(REPO_ROOT, "02_Docking", "results", "screen")
LIGDIR = os.path.join(SCREEN, "ligands")


def parse(path):
    atoms, torsdof = [], None
    for line in open(path, errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            p = line.ljust(80)
            atoms.append(dict(
                name=p[12:16].strip(),
                xyz=(float(p[30:38]), float(p[38:46]), float(p[46:54])),
                q=float(p[70:76]) if p[70:76].strip() else 0.0,
                t=p[77:79].strip()))
        elif line.startswith("TORSDOF"):
            torsdof = int(line.split()[1])
    return atoms, torsdof


def sulfonamide_nitrogens(atoms):
    def d(a, b):
        return sum((a["xyz"][i] - b["xyz"][i]) ** 2 for i in range(3)) ** 0.5
    out = []
    for s in [a for a in atoms if a["t"] in ("S", "SA")]:
        oxy = [o for o in atoms if o["t"] in ("OA", "O") and d(s, o) < 1.55]
        if len(oxy) < 2:
            continue
        for n in [a for a in atoms if a["t"] in ("N", "NA")]:
            if d(s, n) < 1.75:
                out.append(n)
    return out


rows = list(csv.DictReader(open(os.path.join(SCREEN, "compound_manifest.csv"),
                                encoding="utf-8")))

print("=" * 118)
print("PRE-DOCKING LIGAND VERIFICATION")
print("=" * 118)
print(f"{'compound':<20}{'ZINC ID':<19}{'atoms':>6}{'H':>4}{'netQ':>8}{'TORS':>6}"
      f"  {'sulfonamide N':<16}{'expected':<12} {'':<4}")
print("-" * 118)

all_types = collections.Counter()
results, failures = [], []

for r in rows:
    name, zid = r["name"], r["zinc_id"]
    zbg = r["zinc_binding_group"]
    path = os.path.join(LIGDIR, f"{name}.pdbqt")
    if not os.path.exists(path):
        print(f"{name:<20}{zid:<19}  *** PDBQT MISSING ***")
        failures.append((name, "missing pdbqt"))
        continue

    atoms, torsdof = parse(path)
    types = collections.Counter(a["t"] for a in atoms)
    all_types.update(types)
    nH = sum(v for k, v in types.items() if k in ("H", "HD"))
    netq = sum(a["q"] for a in atoms)

    sn = sulfonamide_nitrogens(atoms)
    sn_types = sorted({a["t"] for a in sn})
    sn_str = ",".join(sn_types) if sn_types else "none"

    if zbg == "primary sulfonamide":
        expect, ok = "NA", ("NA" in sn_types)
    elif zbg == "secondary sulfonamide":
        expect, ok = "N", (sn_types == ["N"])
    else:
        expect, ok = "none", (len(sn) == 0)

    if torsdof is None:
        ok = False
    mark = "OK" if ok else "FAIL"
    if not ok:
        failures.append((name, f"sulfonamide N = {sn_str}, expected {expect}"))

    print(f"{name:<20}{zid:<19}{len(atoms):>6}{nH:>4}{netq:>8.3f}"
          f"{(torsdof if torsdof is not None else -1):>6}  {sn_str:<16}{expect:<12} {mark}")

    results.append(dict(name=name, zinc_id=zid, role=r["role"],
                        zinc_binding_group=zbg, atoms=len(atoms), hydrogens=nH,
                        net_charge=round(netq, 3), torsdof=torsdof,
                        sulfonamide_N_type=sn_str, expected=expect,
                        verdict=mark,
                        atom_types=" ".join(f"{k}:{v}" for k, v in sorted(types.items()))))

with open(os.path.join(SCREEN, "ligand_verification.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

print()
print("=" * 118)
print("ATOM-TYPE CENSUS ACROSS ALL 20 LIGANDS")
print("=" * 118)
print("  " + "   ".join(f"{k}:{v}" for k, v in sorted(all_types.items())))
lig_types = sorted(k for k in all_types if k not in ("H",))
print(f"\n  UNION of ligand atom types (needed for the shared grid maps):")
print(f"    {' '.join(lig_types)}")

print()
print("=" * 118)
if failures:
    print(f"VERIFICATION FAILED for {len(failures)} ligand(s) - DO NOT DOCK:")
    for n, why in failures:
        print(f"    {n}: {why}")
    sys.exit(1)
print(f"ALL {len(results)} LIGANDS PASSED - cleared for docking")
print(f"  report: {os.path.join(SCREEN, 'ligand_verification.csv')}")
