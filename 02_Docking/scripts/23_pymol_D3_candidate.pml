# =============================================================================
# 23_pymol_D3_candidate.pml
#
# Figure D3 - the selected docking candidate (chlorthalidone, ZINC000000057255)
# in the CA7 active site, in its ACTUAL docked coordinates (pose rank 1).
#
# Only the residues lining the pocket are shown as sticks; the rest of the
# protein stays as a transparent cartoon so the binding site is readable.
#
# Run:  PyMOLWin.exe -cq scripts/23_pymol_D3_candidate.pml
# =============================================================================

reinitialize
set retain_order, 1
load results/final_candidate/CA7_ZINC000000057255_docked_complex.pdb, complex

create CA7,     complex and chain A and polymer
create ZincIon, complex and chain A and elem ZN
create LIG,     complex and resn LIG
delete complex

bg_color white
set ray_opaque_background, 1
hide everything

show cartoon, CA7
color grey88, CA7
set cartoon_transparency, 0.62, CA7

show spheres, ZincIon
color grey40, ZincIon
set sphere_scale, 0.45, ZincIon

# ---- the candidate ligand ----------------------------------------------------
show sticks, LIG and not hydro
color brightorange, LIG and elem C
util.cnc("LIG and not elem C")
set stick_radius, 0.19, LIG

# ---- only the residues that actually line the pocket -------------------------
select pocket_res, byres (CA7 within 4.5 of LIG) and sidechain
show sticks, pocket_res and not hydro
color wheat, pocket_res and elem C
set stick_radius, 0.10, pocket_res
set stick_transparency, 0.30, pocket_res

# the three conserved zinc-binding histidines, drawn solid
select zn_his, CA7 and resi 94+96+119 and sidechain
show sticks, zn_his and not hydro
color palegreen, zn_his and elem C
set stick_radius, 0.14, zn_his
set stick_transparency, 0.0, zn_his

# Thr199 gatekeeper, part of the canonical CA active site
select thr199, CA7 and resi 199 and sidechain
show sticks, thr199 and not hydro
color lightblue, thr199 and elem C
set stick_radius, 0.12, thr199
set stick_transparency, 0.0, thr199

# ---- the zinc coordination bond ---------------------------------------------
distance zn_bond, ZincIon, LIG and elem N within 2.6 of ZincIon
color black, zn_bond
set dash_width, 4.0
set dash_gap, 0.25
hide labels, zn_bond

# ---- labels: only the few that matter ---------------------------------------
# Meeko names ligand atoms by element alone (C, N, O, S...), so there is no "S1"
# to hang a label on. A pseudoatom at the ligand centroid is used instead.
set label_size, 19
set label_color, black
set label_outline_color, white
set label_position, (2.2, 1.6, 2.2)

label ZincIon, "Zn2+"
set label_position, (-3.0, -2.6, 2.0), ZincIon
label zn_his and name CB, "%s%s" % (resn, resi)
label thr199 and name CB, "%s%s" % (resn, resi)

# ligand label pushed well clear of the sticks so it never sits on the molecule
pseudoatom lig_label, selection=(LIG and elem C), label="chlorthalidone"
set label_color, deepblue, lig_label
set label_size, 23, lig_label
set label_position, (-4.5, -8.5, 0), lig_label
hide everything, lig_label
show label, lig_label

orient (LIG or ZincIon)
zoom (LIG or ZincIon), 5.5
turn x, -10
turn y, -15

set ray_shadows, 0
set antialias, 2
set specular, 0.25
set ambient, 0.24
set direct, 0.55
set depth_cue, 0

png results/figures/_raw_D3_candidate.png, width=2600, height=1900, dpi=300, ray=1

save results/final_candidate/CA7_ZINC000000057255_final_pose.pse
