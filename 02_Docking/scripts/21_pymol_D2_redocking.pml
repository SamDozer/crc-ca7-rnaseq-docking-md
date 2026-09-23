# =============================================================================
# 21_pymol_D2_redocking.pml
#
# Figure D2 - J8I redocking validation, rendered in the ACTUAL docking coordinate
# frame. No alignment, no superposition: the separation you see between the two
# ligands is the real docking error, not a rendering choice.
#
#   chain C = crystallographic J8I   (experimental reference)
#   chain D = AD4Zn-docked J8I       (pose rank 1)
#
# Run:  PyMOLWin.exe -cq scripts/21_pymol_D2_redocking.pml
# =============================================================================

reinitialize
set retain_order, 1
load results/redocking_validation/CA7_J8I_redocking_AD4Zn.pdb, complex

# ---- split into named objects (coordinates untouched) -----------------------
create CA7,        complex and chain A and polymer
create ZincIon,    complex and chain A and elem ZN
create J8I_crystal, complex and chain C
create J8I_docked,  complex and chain D
delete complex

# ---- global look -------------------------------------------------------------
bg_color white
set ray_opaque_background, 1
hide everything

show cartoon, CA7
color grey85, CA7
set cartoon_transparency, 0.55, CA7

show spheres, ZincIon
color grey40, ZincIon
set sphere_scale, 0.45, ZincIon

# ---- the two ligands, contrasting colours ------------------------------------
show sticks, J8I_crystal and not hydro
color deepteal, J8I_crystal and elem C
util.cnc("J8I_crystal and not elem C")

show sticks, J8I_docked and not hydro
color hotpink, J8I_docked and elem C
util.cnc("J8I_docked and not elem C")

set stick_radius, 0.16
set valence, 0

# ---- active-site residues that line the pocket -------------------------------
select pocket_res, byres (CA7 within 5 of J8I_crystal) and sidechain
show sticks, pocket_res and not hydro
color wheat, pocket_res and elem C
set stick_radius, 0.09, pocket_res
set stick_transparency, 0.35, pocket_res

# the three conserved zinc-binding histidines (PDB numbering)
select zn_his, CA7 and resi 94+96+119 and sidechain
show sticks, zn_his and not hydro
color palegreen, zn_his and elem C
set stick_radius, 0.13, zn_his
set stick_transparency, 0.0, zn_his

# ---- the coordination bonds being compared -----------------------------------
distance d_exp, ZincIon, J8I_crystal and name N1
distance d_dock, ZincIon, J8I_docked and name N1
color deepteal, d_exp
color hotpink, d_dock
set dash_width, 3.5
set dash_gap, 0.28
hide labels, d_exp
hide labels, d_dock

# ---- view: centred on the zinc site, both ligands in frame -------------------
orient (J8I_crystal or J8I_docked or ZincIon)
zoom (J8I_crystal or J8I_docked or ZincIon), 5.0
turn x, -12
turn y, 8

set ray_shadows, 0
set antialias, 2
set specular, 0.25
set ambient, 0.22
set direct, 0.55
set depth_cue, 0
set ray_trace_mode, 0

png results/figures/_raw_D2_redocking.png, width=2600, height=1900, dpi=300, ray=1

save results/redocking_validation/CA7_J8I_redocking_AD4Zn.pse
