# -*- coding: utf-8 -*-
"""
11_build_compound_manifest.py

Build the 20-compound screening set as a verified manifest.

DESIGN (fixed before any docking, so the screen is a test and not a fishing trip)
  5  POSITIVE CONTROLS  known carbonic-anhydrase inhibitors, several of which are
                        present as co-crystallised ligands in CA7/CA4 structures
                        we catalogued earlier - so their binding is established
                        experimentally, not assumed.
  12 TEST COMPOUNDS     carry the primary-sulfonamide zinc-binding pharmacophore
                        but were developed against other targets (antibacterial
                        sulfonamides, thiazide diuretics, a coxib); their activity
                        against CA7 specifically is not well characterised.
  3  DECOYS             drug-like, no zinc-binding group at all. If the protocol
                        cannot reject these it is not discriminating.

ZINC IDs were retrieved from the ZINC20 web interface. SMILES and molecular
properties come from PubChem, which also lets us VERIFY the pharmacophore
assignment rather than trusting the design table.

Run:  py -3.11 scripts/11_build_compound_manifest.py
"""
import csv
import json
import os
import ssl
import time
import urllib.parse
import urllib.request

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

OUT = os.path.join(REPO_ROOT, "02_Docking", "results", "screen")
os.makedirs(OUT, exist_ok=True)
ctx = ssl.create_default_context()

# name, ZINC20 id, role
COMPOUNDS = [
    ("acetazolamide",      "ZINC000003813042", "positive_control"),
    ("methazolamide",      "ZINC000100019188", "positive_control"),
    ("ethoxzolamide",      "ZINC000000056721", "positive_control"),
    ("dorzolamide",        "ZINC000001530621", "positive_control"),
    ("brinzolamide",       "ZINC000003953037", "positive_control"),

    ("sulfanilamide",      "ZINC000095576074", "test"),
    ("sulfamethoxazole",   "ZINC000000089763", "test"),
    ("sulfadiazine",       "ZINC000000120319", "test"),
    ("sulfathiazole",      "ZINC000000121458", "test"),
    ("sulfapyridine",      "ZINC000000002105", "test"),
    ("sulfamerazine",      "ZINC000000057501", "test"),
    ("sulfisoxazole",      "ZINC000096006009", "test"),
    ("hydrochlorothiazide","ZINC000000896569", "test"),
    ("chlorthalidone",     "ZINC000000057255", "test"),
    ("indapamide",         "ZINC000000643114", "test"),
    ("celecoxib",          "ZINC000002570895", "test"),
    ("furosemide",         "ZINC000000035804", "test"),

    ("caffeine",           "ZINC000000001084", "decoy"),
    ("propranolol",        "ZINC000000020240", "decoy"),
    ("diazepam",           "ZINC000000006427", "decoy"),
]

# Co-crystallised evidence gathered earlier in this project (PDB entries we
# actually queried), recorded so the positive-control claim is auditable.
CRYSTAL_EVIDENCE = {
    "acetazolamide": "CA7 3ML5 (AZM); CA4 5JN8",
    "ethoxzolamide": "CA7 3MDZ (EZL); CA4 5JN9",
    "methazolamide": "CA4 5KU6 (MZM)",
    "dorzolamide":   "CA4 3FW3 (ETS)",
    "brinzolamide":  "-",
}

PROPS = "ConnectivitySMILES,MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,RotatableBondCount"


def pubchem(name, tries=4):
    url = (f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{urllib.parse.quote(name)}/property/{PROPS}/JSON")
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "manifest/1.0"})
            with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
                return json.loads(r.read())["PropertyTable"]["Properties"][0]
        except Exception:
            time.sleep(3 * (i + 1))
    return None


from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

# Proper SMARTS, not string matching. The distinction below is the single most
# important chemical fact in this screen:
#
#   PRIMARY sulfonamide  R-SO2-NH2   -> deprotonates to R-SO2-NH(-), which is the
#                                       group that coordinates the catalytic Zn2+.
#                                       This is the carbonic-anhydrase pharmacophore.
#   SECONDARY sulfonamide R-SO2-NH-R' -> the nitrogen is substituted and cannot
#                                       form the required anionic zinc coordination,
#                                       so these are generally NOT CA inhibitors.
#
# Several classic "sulfa" antibacterials are SECONDARY sulfonamides. They look
# like CA inhibitors to a naive substructure filter but should not bind.
PRIMARY_SULFONAMIDE = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3;H2]")
ANY_SULFONAMIDE = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3]")


def classify_zbg(smi):
    """Return (zinc_binding_group, expectation) for a SMILES string."""
    m = Chem.MolFromSmiles(smi) if smi else None
    if m is None:
        return "unparsed", "unknown"
    if m.HasSubstructMatch(PRIMARY_SULFONAMIDE):
        return "primary sulfonamide", "binder"
    if m.HasSubstructMatch(ANY_SULFONAMIDE):
        return "secondary sulfonamide", "non-binder"
    return "none", "non-binder"


rows = []
print(f"{'name':<20}{'role':<17}{'MW':>7}  {'zinc-binding group':<22}{'expect':<12} SMILES")
print("-" * 122)
for name, zid, role in COMPOUNDS:
    p = pubchem(name)
    smi = p.get("ConnectivitySMILES", "") if p else ""
    zbg, expect = classify_zbg(smi)
    rows.append(dict(
        name=name, zinc_id=zid, role=role, smiles=smi,
        mw=p.get("MolecularWeight", "") if p else "",
        xlogp=p.get("XLogP", "") if p else "",
        hbd=p.get("HBondDonorCount", "") if p else "",
        hba=p.get("HBondAcceptorCount", "") if p else "",
        rotb=p.get("RotatableBondCount", "") if p else "",
        zinc_binding_group=zbg, expectation=expect,
        crystal_evidence=CRYSTAL_EVIDENCE.get(name, "-")))
    print(f"{name:<20}{role:<17}{str(p.get('MolecularWeight','') if p else 'FAIL'):>7}  "
          f"{zbg:<22}{expect:<12} {smi[:40]}")
    time.sleep(0.25)

path = os.path.join(OUT, "compound_manifest.csv")
with open(path, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print()
print("=" * 78)
print("SET COMPOSITION BY ZINC-BINDING GROUP  (this is what the screen tests)")
print("=" * 78)
tiers = {}
for r in rows:
    tiers.setdefault(r["zinc_binding_group"], []).append(r["name"])
for zbg in ("primary sulfonamide", "secondary sulfonamide", "none"):
    names = tiers.get(zbg, [])
    exp = "SHOULD bind Zn" if zbg == "primary sulfonamide" else "should NOT bind Zn"
    print(f"\n  {zbg.upper():<24} n={len(names):<3} {exp}")
    for n in names:
        print(f"      - {n}")

print()
print("=" * 78)
print(f"  total compounds : {len(rows)}")
print(f"  manifest        : {path}")
print()
print("  NOTE: the six classic sulfa antibacterials are SECONDARY sulfonamides.")
print("  They pass a naive 'contains sulfonamide' filter but their nitrogen is")
print("  substituted, so they should NOT coordinate the catalytic zinc. They form")
print("  a far more demanding negative class than the unrelated decoys, because")
print("  discriminating them requires the protocol to be sensitive to the exact")
print("  chemistry of the zinc-binding group rather than to gross shape.")
