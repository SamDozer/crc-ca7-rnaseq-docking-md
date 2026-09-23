# 08_pymol_md_final.pml
#
# PyMOL session + figures for the FINAL MD POSE (t = 6 ns).
#
# The structures are the last frame of the trajectory, rigid-body aligned on the
# protein Ca of production frame 0. No minimisation, no idealisation, and no frame
# was chosen for looking good - this is the end of the run.
#
# Run from 03_Molecular_Dynamics:
#   pymol -cq scripts/08_pymol_md_final.pml

reinitialize
cd results/final_pose

bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set cartoon_side_chain_helper, 1
set cartoon_transparency, 0.80
set label_size, 20
set label_color, black
set label_outline_color, white
set label_position, (0, 0, 4)
set dash_width, 3.5
set dash_gap, 0.28
set dash_radius, 0.045
set sphere_scale, 0.42
set stick_radius, 0.13
set surface_quality, 1
set two_sided_lighting, on
set specular, 0.2

# ===========================================================================
# objects
# ===========================================================================
load CA7_chlorthalidone_MD_final_hydrated.pdb, FINAL
create CA7,    FINAL and polymer
create ZINC,   FINAL and resn ZN2
create LIGAND, FINAL and resn LIG and not name LP1
create WATERS, FINAL and resn TIP3
delete FINAL

load CA7_chlorthalidone_MD_t0.pdb, T0
create LIG_t0, T0 and resn LIG and not name LP1
delete T0

hide everything

# --- non-polar hydrogens off everywhere: they add nothing and hide the pose --
hide (hydro and not (neighbor (elem N+O)))

# ---- protein -------------------------------------------------------------
show cartoon, CA7
color grey90, CA7

# ---- zinc-binding histidines --------------------------------------------
select ZnHis, CA7 and resi 94+96+119 and sidechain
show sticks, ZnHis
color palecyan, ZnHis
util.cnc("ZnHis")

# ---- measured contact shell ---------------------------------------------
select Shell, CA7 and resi 5+62+64+65+67+92+121+198+199+200 and sidechain
show sticks, Shell
color wheat, Shell
util.cnc("Shell")
set stick_radius, 0.09, Shell

# ---- zinc ----------------------------------------------------------------
show spheres, ZINC
color grey30, ZINC

# ---- ligand --------------------------------------------------------------
show sticks, LIGAND
color marine, LIGAND
util.cnc("LIGAND")
set stick_radius, 0.20, LIGAND

# ---- the t = 0 ligand, for the overlay only -----------------------------
show sticks, LIG_t0
color grey55, LIG_t0
set stick_radius, 0.09, LIG_t0
disable LIG_t0

# ---- active-site waters --------------------------------------------------
show nb_spheres, WATERS
color skyblue, WATERS
set nb_spheres_size, 0.22
disable WATERS

hide (hydro and not (neighbor (elem N+O)))

# ===========================================================================
# measurements
# ===========================================================================
distance Zn_N,      ZINC, LIGAND and name N2
distance Zn_His,    ZINC, ZnHis and name NE2+ND1 and (ZINC around 2.8)
distance Thr199_HB, LIGAND and name N*+O*, CA7 and resi 199 and name OG1, 3.5
color black,    Zn_N
color grey35,   Zn_His
color deepteal, Thr199_HB
hide labels, Zn_His
set dash_length, 0.22
hide labels, Thr199_HB

# ---- residue labels ------------------------------------------------------
# Labelled on the COORDINATING atom itself, not on CB, so the text sits where the
# interaction is. CHARMM renames histidine by tautomer, HSD/HSE. The labels read
# His because that is what the residue is - tautomers are stated in the caption.
# NOTE: never put a semicolon in a .pml comment - PyMOL splits commands on ";"
# before it strips comments, so the text after one is executed as Python.
# Labels go on OUTER side-chain atoms, not the coordinating ones: three ligands
# converging on one metal means anything labelled at the contact point collides.
set label_size, 16
set label_position, (0, 0, 6)
label CA7 and resi 94  and name CE1, "His94"
label CA7 and resi 96  and name CE1, "His96"
label CA7 and resi 119 and name CE1, "His119"
label CA7 and resi 199 and name CG2, "Thr199"
# per-selection offsets: His119 and Thr199 project onto nearly the same point
set label_position, (0,  3.5, 6), CA7 and resi 119
set label_position, (0, -3.5, 6), CA7 and resi 199
set label_position, (-2, 1.5, 6), CA7 and resi 94
set label_size, 18
set label_color, black, Zn_N

# ===========================================================================
# FIGURE M6 — the final pose in the active site
# ===========================================================================
orient LIGAND or ZINC or ZnHis
zoom LIGAND or ZINC, 4.0
turn y, -25
turn x, 12
png ../Figure_M6_final_pose.png, width=2400, height=1800, dpi=300, ray=1

# ===========================================================================
# FIGURE M7 — start vs final ligand pose (same view)
# ===========================================================================
enable LIG_t0
hide sticks, Shell
hide labels
hide labels, Zn_N
png ../Figure_M7_pose_overlay.png, width=2400, height=1800, dpi=300, ray=1

# ===========================================================================
# FIGURE M8 — pocket surface, showing how enclosed the ligand is
# ===========================================================================
disable LIG_t0
show sticks, Shell
set transparency, 0.35
set surface_color, grey75, CA7
show surface, CA7
hide cartoon, CA7
png ../Figure_M8_pocket_surface.png, width=2400, height=1800, dpi=300, ray=1
hide surface, CA7
show cartoon, CA7

# ===========================================================================
# session — everything loaded, nothing pre-decided for the viewer
# ===========================================================================
enable LIG_t0
enable WATERS
show labels, Zn_N
save CA7_chlorthalidone_MD_final.pse

print "-------------------------------------------------------------"
print "MD FINAL POSE (t = 6 ns)"
print "objects: CA7 / ZINC / LIGAND / LIG_t0 / WATERS ; selections ZnHis, Shell"
print "saved results/final_pose/CA7_chlorthalidone_MD_final.pse"
print "figures: Figure_M6_final_pose / M7_pose_overlay / M8_pocket_surface"
print "-------------------------------------------------------------"
