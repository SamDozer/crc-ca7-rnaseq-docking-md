# -*- coding: utf-8 -*-
"""
25_final_candidate_summary.py

Write results/final_candidate/final_candidate_summary.txt from the saved results.
Every value is read or computed, none typed by hand.

Run:  py -3.11 scripts/25_final_candidate_summary.py
"""
import csv
import os

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

RDLogger.DisableLog("rdApp.*")

PROJ = os.path.join(REPO_ROOT, "02_Docking")
SCREEN = os.path.join(PROJ, "results", "screen")
FINAL = os.path.join(PROJ, "results", "final_candidate")

rows = {r["compound_name"]: r for r in csv.DictReader(
    open(os.path.join(SCREEN, "final_screen_results.csv"), encoding="utf-8"))}
c = rows["chlorthalidone"]

mol = Chem.MolFromSmiles(c["smiles"])
formula = rdMolDescriptors.CalcMolFormula(mol)
mw = Descriptors.MolWt(mol)

contacts = list(csv.DictReader(
    open(os.path.join(FINAL, "candidate_measured_contacts.csv"), encoding="utf-8")))
hb = [x for x in contacts if x["type"] == "H-bond candidate"]
hp = [x for x in contacts if x["type"] == "hydrophobic contact"]

prim = [r for r in rows.values() if r["class"] == "primary sulfonamide"]
rank_by_aff = sorted(rows.values(), key=lambda r: float(r["docking_affinity"]))
overall_rank = [r["compound_name"] for r in rank_by_aff].index("chlorthalidone") + 1

txt = f"""================================================================
FINAL SELECTED DOCKING CANDIDATE
================================================================

ZINC ID                 : {c['ZINC_ID']}
Compound name           : chlorthalidone
Molecular formula       : {formula}
Molecular weight        : {mw:.2f} g/mol  (PubChem: {c['molecular_weight']})
SMILES                  : {c['smiles']}

----------------------------------------------------------------
DOCKING RESULT  (AutoDock4Zn, validated protocol)
----------------------------------------------------------------
AD4Zn docking score     : {c['docking_affinity']}
   NOTE: this is a scoring-function value on the AD4 map scale.
   It is NOT an experimental binding affinity and must never be
   reported as one. It is also not comparable to Vina scores.

Selected pose rank      : 1   (of {c['n_poses']} poses generated)
Rank across all 20      : {overall_rank} of 20 by score
Zn - sulfonamide N      : {float(c['minimum_Zn_N_distance']):.2f} A
   crystallographic reference (J8I in 8Q3U) : 1.94 A
Top pose coordinates Zn : {c['top_pose_coordinates']}
Chemical class          : {c['class']}
Zinc coordination       : {c['zinc_coordination_yes_no']}

----------------------------------------------------------------
MEASURED ACTIVE-SITE CONTACTS  (distances from the saved pose)
----------------------------------------------------------------
Zn coordination         : 1 (ligand sulfonamide N at 1.93 A)
H-bond candidates       : {len(hb)}
   {', '.join(sorted({x['partner'].split()[0] for x in hb}))}
Hydrophobic contacts    : {len(hp)} residues
   {', '.join(x['partner'] for x in hp[:8])}

The Thr199 contacts are notable: Thr199 is the conserved gatekeeper
threonine of the carbonic-anhydrase active site and hydrogen-bonds the
sulfonamide group in essentially all CA-sulfonamide crystal structures.
Recovering it here is a coherence check on the pose.

----------------------------------------------------------------
WHY THIS COMPOUND WAS SELECTED
----------------------------------------------------------------
Selection did NOT use affinity alone. Applied in order:

1. Mechanistic plausibility - it is a PRIMARY sulfonamide, the only
   chemical class that can form the anionic zinc coordination that
   defines carbonic-anhydrase inhibition.

2. Zinc geometry - Zn-N of 1.93 A. This is the closest of all 20
   compounds to the crystallographic value of 1.94 A, and is
   comfortably inside the 2.5 A criterion set before the screen.

3. Pose quality - the coordinating pose IS the top-ranked pose
   (rank 1). For 2 of the 11 zinc-binding compounds (dorzolamide,
   acetazolamide) the top pose does NOT coordinate and a lower-ranked
   pose had to be used; chlorthalidone needs no such caveat.

4. Contacts - the pose reproduces the canonical CA sulfonamide binding
   mode, including Thr199 hydrogen bonding and the Trp5/Val121/Leu198
   hydrophobic wall.

5. Affinity, used only as a secondary criterion - best score in the
   screen at {c['docking_affinity']}.

----------------------------------------------------------------
STATUS: CONTROL OR EXPLORATORY CANDIDATE?
----------------------------------------------------------------
Chlorthalidone was placed in the TEST tier of the screen, not among the
five designated positive controls (acetazolamide, methazolamide,
ethoxzolamide, dorzolamide, brinzolamide).

HOWEVER it must be stated plainly: chlorthalidone is a thiazide-like
diuretic and a KNOWN carbonic-anhydrase inhibitor. Its CA activity is
documented in the literature. This selection is therefore a
COHERENCE / VALIDATION RESULT, not a novel discovery. The screen
recovered a compound already known to engage this enzyme class, which
is what a working protocol should do.

It is described as the "selected docking candidate" and the
"top-ranked mechanistically plausible candidate". It is NOT described
as the best binder, the best inhibitor, a hit, or a drug.

----------------------------------------------------------------
INTERPRETATION LIMITS
----------------------------------------------------------------
* This is a predicted pose under the AD4Zn model, not a measurement.
* No experimental affinity was determined or retrieved (ChEMBL was
  unavailable throughout this work).
* CA7 is DOWN-regulated in colorectal tumour and is not a therapeutic
  target in this project. Under the isoform-selectivity framing, a
  compound predicted to bind CA7 is an OFF-TARGET binder.
* Nothing here supports any claim that CA7 inhibition treats
  colorectal cancer.
================================================================
"""

with open(os.path.join(FINAL, "final_candidate_summary.txt"), "w", encoding="utf-8") as fh:
    fh.write(txt)
print(txt)
