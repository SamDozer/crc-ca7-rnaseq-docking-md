# 03_pymol_md_start.pml
#
# Build CA7_chlorthalidone_MD_start.pse from the MD starting PDB.
# View only - no coordinate is touched.
#
# Run from 03_Molecular_Dynamics:
#   pymol -cq scripts/03_pymol_md_start.pml

reinitialize

load CA7_chlorthalidone_MD_start.pdb, MD_start

hide everything

# ---- protein ---------------------------------------------------------------
create CA7,        MD_start and polymer
create ZINC,       MD_start and elem Zn
create CHLORTHAL,  MD_start and resn LIG
delete MD_start

show cartoon, CA7
color grey80, CA7
set cartoon_transparency, 0.35, CA7

# ---- the three annotated zinc-binding histidines ---------------------------
select ZnHis, CA7 and resi 94+96+119 and not (name C+N+O)
show sticks, ZnHis
color palecyan, ZnHis
util.cnc("ZnHis")

# ---- gatekeeper Thr199 and the rest of the measured contact shell ----------
select Contacts, CA7 and resi 5+62+64+65+67+92+121+198+199+200 and not (name C+N+O)
show lines, Contacts
color wheat, Contacts

# ---- zinc ------------------------------------------------------------------
show spheres, ZINC
color grey40, ZINC
set sphere_scale, 0.42, ZINC

# ---- ligand ----------------------------------------------------------------
show sticks, CHLORTHAL
color marine, CHLORTHAL
util.cnc("CHLORTHAL")
set stick_radius, 0.16, CHLORTHAL

# ---- the coordination that defines the pose --------------------------------
# ligand sulfonamide N is the negatively charged nitrogen: the N nearest the Zn
distance Zn_N,  ZINC, CHLORTHAL and elem N and (ZINC around 2.5)
distance ZnHis_bonds, ZINC, CA7 and resi 94+96+119 and elem N and (ZINC around 2.5)
distance Thr199_HB, CHLORTHAL and elem N+O, CA7 and resi 199 and elem N+O, 3.5
color black,  Zn_N
color grey50, ZnHis_bonds
color deepteal, Thr199_HB
set dash_width, 3.0
set dash_gap, 0.30
hide labels, ZnHis_bonds
hide labels, Thr199_HB

# ---- presentation ----------------------------------------------------------
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set cartoon_side_chain_helper, 1
set label_size, 16
set label_color, black

orient CHLORTHAL
zoom CHLORTHAL, 6

set_view (\
     1.000000000,    0.000000000,    0.000000000,\
     0.000000000,    1.000000000,    0.000000000,\
     0.000000000,    0.000000000,    1.000000000,\
     0.000000000,    0.000000000,  -60.000000000,\
    14.500000000,   24.500000000,    7.500000000,\
    30.000000000,   90.000000000,  -20.000000000 )
orient CHLORTHAL or ZINC
zoom CHLORTHAL or ZINC, 5

save CA7_chlorthalidone_MD_start.pse

print "----------------------------------------------------------------"
print "MD starting complex loaded. Objects: CA7 / ZINC / CHLORTHAL"
iterate_state 1, ZINC, print("Zn at %8.3f %8.3f %8.3f" % (x, y, z))
print "Zn--N distance measured in object 'Zn_N'"
print "saved CA7_chlorthalidone_MD_start.pse"
print "----------------------------------------------------------------"
