# =============================================================================
# 02_verify_receptor.pml
#
# Verification checks for the docking receptor. Run AFTER 01_receptor_preparation.pml
#   @scripts/02_verify_receptor.pml
#
# EXPECTED OUTPUT (all must match, or do not proceed to docking):
#   total atoms .................. 4219
#   chain A atoms ................ 4219
#   atoms outside chain A ........    0
#   protein atoms ................ 4218
#   J8I atoms ....................    0
#   GOL atoms ....................    0
#   solvent atoms ................    0
#   Zn atoms .....................    1
#   modelled residues (CA) ....... 272
#
# Internal consistency: 4218 protein + 1 Zn = 4219 total
#
# Independent cross-check against the RCSB deposition:
#   deposited non-H 2358 + deposited H 2101      = 4459
#   4459 - 57 (J8I) - 12 (GOL) - 171 (waters)    = 4219  <- exact
# =============================================================================

print "=========== RECEPTOR VERIFICATION ==========="

print "total atoms (expect 4219):"
count_atoms ca7_docking

print "chain A atoms (expect 4219):"
count_atoms ca7_docking and chain A

print "atoms outside chain A (expect 0):"
count_atoms ca7_docking and not chain A

print "protein atoms (expect 4218):"
count_atoms ca7_docking and polymer.protein

print "J8I atoms (expect 0):"
count_atoms ca7_docking and resn J8I

print "GOL atoms (expect 0):"
count_atoms ca7_docking and resn GOL

print "solvent atoms (expect 0):"
count_atoms ca7_docking and solvent

print "Zn atoms (expect 1):"
count_atoms ca7_docking and elem Zn

print "modelled residues / alpha carbons (expect 272):"
count_atoms ca7_docking and polymer.protein and name CA

# --- reference structure: the experimental binding pocket --------------------
# Used later to centre the AutoDock Vina search box on the crystallographic
# ligand position rather than on guessed coordinates.
print "pocket atoms within 5 A of J8I in the reference structure (expect 212):"
select pocket, 8Q3U within 5 of resn J8I
count_atoms pocket

print "============================================="
print "If every number matches, the receptor is ready for PDBQT preparation."
