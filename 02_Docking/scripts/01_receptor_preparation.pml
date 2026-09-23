# =============================================================================
# 01_receptor_preparation.pml
#
# Reproducible receptor preparation for CA7 docking, from PDB 8Q3U.
# Run in PyMOL:   @scripts/01_receptor_preparation.pml
#   (or: File > Run Script...)
#
# WHAT THIS PRODUCES
#   structures/CA7_docking_clean.pdb  =  CA7 chain A + catalytic Zn2+, nothing else
#
# WHY EACH STEP
#   - the co-crystallised ligand J8I must be removed, or the docking engine would
#     be searching a pocket that already contains the answer
#   - glycerol (GOL) is a cryoprotectant from the crystallisation buffer, not part
#     of the biological receptor
#   - crystallographic waters are removed for this baseline protocol (a modelling
#     choice, not a neutral one - see DOCKING_RECORD.md limitation D-L3)
#   - the Zn2+ is DELIBERATELY KEPT: it is the catalytic metal of the enzyme and
#     removing it would destroy the active site
#
# The original 8Q3U object is left untouched throughout so it remains available as
# the experimental reference for the J8I redocking validation.
# =============================================================================

# ---- 1. load the deposition -------------------------------------------------
load structures/8Q3U.pdb, 8Q3U

# ---- 2. work on a COPY, never on the reference ------------------------------
create ca7_docking, 8Q3U

# ---- 3. strip everything that is not receptor -------------------------------
remove ca7_docking and resn J8I      # co-crystallised fentanyl-derivative inhibitor
remove ca7_docking and resn GOL      # glycerol cryoprotectant
remove solvent and ca7_docking       # crystallographic waters

# ---- 4. display: receptor cartoon, Zn as a sphere ---------------------------
hide everything, ca7_docking
show cartoon, ca7_docking
show spheres, ca7_docking and elem Zn
color gray70,  ca7_docking and elem Zn

# ---- 5. inspect the zinc environment ----------------------------------------
# NOTE: 'within 4 of' reports PROXIMITY, not coordination. Do not describe every
# residue listed here as a metal ligand - see DOCKING_RECORD.md section 5.
select zn_site, ca7_docking within 4 of elem Zn
show sticks, zn_site
zoom zn_site, 8

# List the atoms near the zinc. (A 'distance()' call inside iterate raises
# NameError - that function is not in the iterate namespace.)
iterate zn_site, print(resn, resi, name, elem)

# ---- 6. save the docking receptor -------------------------------------------
save structures/CA7_docking_clean.pdb, ca7_docking

print "-----------------------------------------------------------"
print "Receptor written to structures/CA7_docking_clean.pdb"
print "Now run 02_verify_receptor.pml before using it for docking."
print "-----------------------------------------------------------"
