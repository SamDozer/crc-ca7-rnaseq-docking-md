# Molecular dynamics of the docked CA7–chlorthalidone complex

**Final report — MD stage.** Human carbonic anhydrase VII (CA7, PDB 8Q3U chain A) with its
catalytic Zn²⁺ and the docked pose of chlorthalidone (ZINC000000057255), simulated for 6 ns in
explicit solvent under CHARMM36m + CGenFF.

| | |
|---|---|
| Date | 2026-08-18 → 2026-08-19 |
| System | 41,271 atoms — CA7 + Zn²⁺ + chlorthalidone + 12,379 TIP3P waters + 0.15 M NaCl |
| Production | 6 × 1 ns NPT, 310 K, 1 bar, single trajectory |
| Engine | GROMACS 2026.3 (CUDA) on an NVIDIA GTX 1650 |
| CHARMM-GUI jobs | Ligand Reader **8707215842**, Solution Builder **8707261082** |
| Superseded jobs | 8701713951, 8701920721 — neutral ligand, rebuilt (§4.2) |
| Outcome | **the assembled system is numerically stable over 6 ns** |

---

## 1. What this study is, and what it is not

**It is:** a molecular-dynamics evaluation of the *structural stability* of the docked
CA7–chlorthalidone complex — a check that a chemically consistent CHARMM36m/CGenFF model of the
complex can be built, solvated and integrated without the protein unfolding, the box
misbehaving, or the pose falling apart.

**It is not** evidence that chlorthalidone binds CA7, inhibits CA7, or that CA7 inhibition has
anything to do with colorectal cancer.

### The sentence to use

> A 6 ns molecular-dynamics simulation was performed on the docked CA7–chlorthalidone complex
> to evaluate the structural stability of the predicted binding mode under CHARMM36m/CGenFF
> with explicit solvent. The complex remained intact, the protein fold was stable, and the
> zinc coordination and the canonical active-site contacts were maintained throughout. The
> simulation is a technical stability assessment of the modelled complex; it does not measure
> binding affinity and does not constitute evidence of binding or inhibition.

### The sentences that would be false

| ❌ | ✅ |
|---|---|
| "MD confirms chlorthalidone binds CA7" | "the docked binding mode remained structurally stable over 6 ns under this force field" |
| "MD shows chlorthalidone inhibits CA7" | "no inhibition was measured; the simulation reports structural persistence only" |
| "the binding free energy is …" | nothing — no free energy was calculated |
| "the Zn coordination was accurately reproduced" | "Zn²⁺ was modelled as a non-bonded ion; the coordination geometry is an outcome of the simulation, not a constraint, and sits ~0.28 Å longer than crystallographic" |
| "87.9 % of the ligand is buried, so it binds tightly" | "87.9 % of the ligand surface was buried in the pocket — a geometric measure, not an affinity" |
| "chlorthalidone is a novel CA7 inhibitor" | "chlorthalidone is a **known** carbonic-anhydrase inhibitor; recovering it is a coherence result, not a discovery" |
| "inhibiting CA7 treats colorectal cancer" | "CA7 is **down-regulated** in colorectal tumour; this work addresses the site as a biomarker / isoform-selectivity question" |

Carried forward from the docking stage and still binding here: the J8I redocking validation was
**partial** (zinc head group reproduced at 0.785 Å, flexible tail not, whole-ligand 4.12 Å
against a ≤ 2 Å criterion). MD does not repair that. The starting pose is a prediction from a
partially validated protocol, and the simulation inherits that.

---

## 2. Results in brief

| Observable | Result over 6 ns |
|---|---|
| Zn — sulfonamide N | **2.214 ± 0.065 Å**, never above 2.424 |
| Zinc coordination number (< 2.6 Å) | **4 in 100 % of frames** |
| Protein backbone RMSD | mean **0.94 Å**, max 1.27 |
| Ligand heavy-atom RMSD (protein-fitted) | mean **1.55 Å**, max 2.04 |
| Radius of gyration | **17.77 ± 0.05 Å** — no expansion |
| Cα RMSF | mean 0.63 Å; maximum 1.89 Å at the C-terminus |
| Ligand surface buried | **87.9 ± 1.6 %** |
| Buried interface area | **320.4 ± 6.4 Å²**, trend −0.8 Å²/ns |
| Active-site contacts (10 residues) | **all maintained in 100 % of frames** |
| Temperature / pressure / density | 309.9 K / −5.8 bar / 1034.7 kg m⁻³ in the final chunk |

Nothing drifted, nothing dissociated, no chunk produced a warning.

**How much of that is the model rather than the chemistry** is the subject of §6. In particular,
a −1 ligand sitting beside an unshielded +2 point charge is strongly attracted for electrostatic
reasons alone, so the perfect 100 % coordination is partly an artefact of the zinc treatment.

---

## 3. The system

### 3.1 Provenance

```
PDB 8Q3U — human CA7, X-ray 1.10 Å, chain A + Zn²⁺ + J8I + glycerol + 171 waters
      │  PyMOL: remove J8I, glycerol, all waters — KEEP the catalytic Zn²⁺
      ▼
CA7_docking_clean.pdb                                    4,219 atoms, verified
      │  AutoDock4Zn screen of 20 ZINC20 compounds; chlorthalidone selected on
      │  mechanism + zinc geometry, not on score
      ▼
CA7_ZINC000000057255_docked_complex.pdb        AD4Zn rank 1, Zn–N 1.927 Å
      │  scripts/01_build_md_start.py — no docking, no fitting, no minimisation
      ▼
CA7_chlorthalidone_CHARMMGUI_upload.pdb  +  chlorthalidone_docked_anionic.sdf
      │  CHARMM-GUI jobs 8707215842 (ligand) and 8707261082 (system)
      ▼
41,271-atom solvated system
```

### 3.2 Composition, as verified from the built files

| | |
|---|---|
| Protein | CA7 chain A, 259 modelled residues (4–262, no gaps), 13 alternate side-chain conformations resolved to altloc A |
| Metal | one real Zn²⁺, CHARMM residue `ZN2`, charge +2, **non-bonded** |
| Ligand | chlorthalidone, `RESI LIG −1.000`, 22 heavy + 10 H + one `LP1` halogen virtual site |
| Water | 12,379 TIP3P |
| Ions | **34 Na⁺ / 34 Cl⁻** — equal, because the solute is neutral |
| Box | 76.0 × 76.0 × 76.0 Å cubic; 408.4 nm³ after NPT |

### 3.3 Chemistry decisions

**Ligand protonation — the anionic sulfonamide.** Carbonic-anhydrase inhibition by sulfonamides
proceeds through the sulfonamidate anion: the deprotonated nitrogen displaces the zinc-bound
water and coordinates Zn²⁺. The docking established the same empirically — in the 2 × 2 control
the neutral ligand failed under *both* scoring functions (10.07 Å), and only AutoDock4Zn with
the anion recovered the binding mode (4.12 Å).

**Histidine tautomers.** CHARMM has no metal-coordinating histidine type, so the tautomer
decides which nitrogen faces the metal. Set from the measured crystallographic geometry:

| Residue | Coordinating atom | Tautomer | Reason |
|---|---|---|---|
| His94 | NE2 (1.997 Å) | `HSD` | H on ND1, NE2 lone pair free |
| His96 | NE2 (2.029 Å) | `HSD` | H on ND1 |
| His119 | ND1 (2.024 Å) | `HSE` | H on NE2, ND1 free |

UniProt P43166 numbering: His96, His98, His121.

**Other protonation.** Glu106 and Asp10 kept ionised at pH 7 (CHARMM-GUI's `GLUP`/`ASPP`
suggestions removed). Glu106 sits in the conserved His94–Glu106–Thr199 network and is
conventionally modelled ionised; that is an assumption, recorded as one.

---

## 4. How the system was built, including what failed

Three builds were attempted. Two failed. Both failures are kept because each was caught by
auditing the files the program actually produced rather than the interface's summary — the same
discipline that caught the Dockey ligand substitution during docking.

### 4.1 Failure 1 — atom-name mismatch

Ligand Reader was run first (job 8701713951) and its `lig.rtf`/`lig.prm` handed to Solution
Builder. The PDB reader died:

```
Attempt to construct a hydrogen forming an angle with the unknown atom HETB 1 LIG S
4 COORDINATES ARE STILL UNDEFINED
```

Ligand Reader had **renamed and reordered** the ligand atoms (`S` vs `S1`, `CL` vs `CL1`, plus
an `LP1` lone pair), so the topology and the coordinates disagreed — CHARMM matches them by atom
name. **Fixed** by letting Solution Builder run CGenFF itself on the same input, so topology and
coordinates are generated in one pass and the names agree by construction. No atom was renamed
by hand and no dummy atom was added.

### 4.2 Failure 2 — the ligand came back neutral

Job 8701920721 built cleanly, and the ligand was wrong:

```
RESI LIG            0.000        ← should be −1.000
ATOM N2     NG321  -0.814        ← neutral sp3 amine
BOND N2   H10
BOND N2   H11                    ← a SECOND hydrogen on the sulfonamide N
```

Four independent confirmations: `RESI LIG` = 0.000; 33 real ligand atoms instead of 32; solute
charge +1 instead of 0; and CHARMM-GUI adding **35 Cl⁻ against 34 Na⁺** — faithfully
neutralising a system that should not have needed it.

**Root cause: MOL2 cannot express a formal charge.** Its charge column is a *partial* charge
(ours were Gasteiger and did sum to −1.0000, which is what made the file look right). CGenFF saw
a nitrogen bonded to one sulfur and one hydrogen — an under-valent neutral amine — and completed
the valence. The error originated in this project's own preparation advice, which recommended
MOL2 on the false grounds that it carries formal charge. **The SDF written alongside it had
carried `M  CHG  1  22  -1` correctly the whole time.**

**Fixed** by rebuilding from SMILES/SDF (jobs 8707215842, 8707261082). One energy minimisation
was run on the neutral system before the problem was found; its data was deleted. Full record:
`LIGAND_PROTONATION_HISTORY.md`.

> **The generalisable lesson: never hand a charged ligand to a parameteriser as MOL2.**
> Use SMILES or SDF, and check the resulting `RESI` line before doing anything else.

### 4.3 The cost of the fix — CGenFF types the anion as a sulfoximine

The rebuild gives the correct charge but a worse parameter set:

```
RESI lig  -1.000 ! param penalty= 156.500 ; charge penalty= 110.012
ATOM S   SG3O1  0.793 ! typer WARNING: sulfoximine not explicitly supported
ATOM N2  NG2D1 -0.576
```

| | Neutral build | **Anionic build (used)** |
|---|---|---|
| Species | wrong | **correct** |
| param penalty | 45.0 | **156.5** |
| charge penalty | 37.7 | **110.0** |
| Sulfonamide N type | `NG321` (sp3, 2 H) | **`NG2D1`** (sp2, **doubly bonded**) |

CGenFF has no atom type for a sulfonamidate anion. Given `[NH-]` on a sulfonyl sulfur its typer
fell back on a **sulfoximine** — R–S(=O)(=O)=NH, with an S=N double bond and an sp2 nitrogen.
The worst terms are `HGP1–NG2D1–SG3O1` dihedrals at 156.5 borrowed from an **amidinium**, and
the `SG3O1–NG2D1–HGP1` angle at 129 from an **aryl imine**. CGenFF's own manual: above 50 means
*"poor analogy … mandate extensive validation/optimization."*

**Neither build is right.** The anionic one was chosen because Zn²⁺ is a non-bonded ion, so its
interaction with the ligand is electrostatics plus Lennard-Jones and nothing else — which makes
net charge the dominant quantity, and a poor analogy for the *internal* S–N geometry the smaller
error. **The parameters were not hand-edited to reduce the penalty.**

### 4.4 Verification before any dynamics

`scripts/04_verify_charmmgui_system.py` re-derives everything from the PSF and the solvated PDB.
**12 of 13 checks pass**; the single failure is the CGenFF penalty ceiling above, which is the
known limitation rather than a build error.

| Check | Result |
|---|---|
| Ligand net charge | **−1.000** ✅ |
| Ligand atoms | 32 real + 1 `LP1` ✅ |
| System electroneutral | 0.000 ✅ |
| Salt is NaCl not KCl | `POT 0` ✅ |
| Zn–ligand N unchanged from docking | **1.927 Å** ✅ |
| Three zinc histidines coordinating | 1.996 / 2.032 / 2.030 Å ✅ |
| Nearest ion to Zn²⁺ | **22.14 Å** — nothing parked in the active site ✅ |
| CGenFF penalty ≤ 50 | ❌ **156.5** — §4.3 |

---

## 5. Protocol

### 5.1 Stages

| Stage | Settings | Result |
|---|---|---|
| Minimisation | steepest descent, 5,000 steps max, `emtol` 1000 kJ/mol/nm, restraints BB 400 / SC 40 | converged in **16 steps**, −6.130 × 10⁵ kJ/mol |
| NVT equilibration | 125 ps, `dt` 1 fs, 310 K (v-rescale), restrained | 308.6 ± 1.6 K, **pressure −1094 bar** |
| **NPT equilibration** | **250 ps**, `dt` 2 fs, 310 K, 1 bar (C-rescale), restrained | pressure **−34 bar**, box 439 → **409 nm³** |
| Production | 6 × 1 ns, `dt` 2 fs, 310 K, 1 bar, **unrestrained**, frames every 100 ps | see §6 |

Common to all: Verlet, PME, 1.2 nm cutoffs with force-switch from 1.0 nm, h-bonds constrained
(LINCS), CHARMM36m + CGenFF + TIP3P.

### 5.2 Three deviations from CHARMM-GUI's generated protocol, and why

**(a) `-maxwarn -1` removed, not replaced.** CHARMM-GUI's csh README passes it; GROMACS 2023+
rejects it as not a positive integer, and had it worked it would have suppressed *every*
warning. Checked directly: the standard stages raise **zero** warnings, so nothing is being
hidden. This decision paid off immediately — see (c).

**(b) An NPT equilibration stage was added.** CHARMM-GUI's solution protocol goes minimisation →
NVT → NPT *production*, with no NPT equilibration. NVT finished at **−1094 ± 14 bar**: the
solvator's box is under tension by roughly 5 % in volume. Entering production there would have
spent the opening of "production" relaxing the box rather than sampling. `step4.2_equilibration_npt.mdp`
is a six-line diff against CHARMM-GUI's own `step4.1`, with the barostat block copied verbatim
from `step5_production.mdp`. It brought the pressure to −34 bar and the box from 439 to 409 nm³;
production chunk 1 then ran at **+2.1 ± 5.3 bar** with a potential-energy drift of 7 kJ/mol out
of 546,000.

**(c) `refcoord_scaling = com` added to that stage.** `grompp` refused the new file:

```
WARNING 1: You are using pressure coupling with absolute position restraints,
           this will give artifacts. Use the refcoord_scaling option.
Fatal error: Too many warnings (1).
```

It is right — under NPT the barostat rescales every coordinate while absolute restraints hold
their references fixed in the lab frame, dragging restrained atoms relative to the solvent.
**Fixed, not suppressed.** This is the one real warning the project produced, and blanket
`-maxwarn` would have swallowed it.

**(d) `-update gpu` could not be used.** GPU-resident integration failed:
*"Update task can not run on the GPU … Virtual sites are not supported."* The cause is the
ligand's CGenFF halogen lone pair (`LONEPAIR COLI LP1 CL C4`). Non-bonded, PME and bonded forces
still run on the GPU; only integration stays on the CPU. The virtual site was **not** removed to
work around it — it is a legitimate part of the halogen model.

### 5.3 Performance

| Chunk | ns/day | Wall time |
|---|---|---|
| 1 | 43.33 | 33.4 min |
| 2 | 38.39 | 37.6 min |
| 3 | 33.25 | 43.4 min |
| 4 | 40.33 | 35.8 min |
| 5 | 45.68 | 31.6 min |
| 6 | 35.36 | 40.8 min |

Fluctuating 33–46 ns/day, averaging 36.3 min/ns on a GTX 1650. The run was stopped after chunk 6
by decision of the project owner; chunks 7–10 were not run. `step5_production.mdp` is unchanged,
so every chunk is a full, valid 1 ns segment at identical settings.

---

## 6. Results

### 6.1 A trajectory-handling error that was found and corrected

Each 1 ns chunk was launched by its own `grompp`, so **every chunk's `.xtc` restarts its clock at
t = 0** (verified: all six run 0 → 1000 ps). Naive concatenation gives 66 frames that look like
6.6 ns and counts each chunk boundary twice, because frame t = 0 of chunk *i* is the same
structure as t = 1000 ps of chunk *i−1*. Corrected by rebuilding the time axis from the chunk
index and dropping the 5 duplicated frames: **61 frames, 100 ps apart, spanning 0–6.0 ns.** The
first analysis run reported "6.6 ns" and is superseded. All numbers below use the corrected set.

Frame spacing is 100 ps (`nstxout-compressed = 50000` at `dt` 2 fs) — coarse, and a limit on
anything needing fine time resolution.

### 6.2 Zinc coordination — the primary observable

| Contact | mean ± sd (Å) | min | max | t = 0 |
|---|---|---|---|---|
| **Zn — ligand N2** | **2.214 ± 0.065** | 2.092 | 2.424 | 2.201 |
| Zn — HSD94 NE2 | 2.280 ± 0.066 | 2.128 | 2.416 | 2.174 |
| Zn — HSD96 NE2 | 2.207 ± 0.067 | 2.110 | 2.507 | 2.215 |
| Zn — HSE119 ND1 | 2.220 ± 0.071 | 2.095 | 2.473 | 2.265 |

**Four-coordinate in 100 % of frames.** The shell sits ~0.28 Å longer than the crystallographic
1.94 Å and *stays* there — a systematic offset of the non-bonded metal model, not a drift. It
appeared before dynamics began: minimisation alone took Zn–N from 1.936 to 2.068 Å.

### 6.3 Global stability

| | |
|---|---|
| Protein backbone RMSD | mean 0.94 Å, max 1.27, final 1.12 |
| Ligand heavy-atom RMSD | mean 1.55 Å, max 2.04, final 1.60 |
| Cα RMSF | mean 0.63 Å; max 1.89 Å at residue 262 (C-terminus) |
| Radius of gyration | 17.77 ± 0.05 Å (17.60 → 17.78) |

A sub-1 Å backbone RMSD over 6 ns is a stable fold. **RMSF is not converged at 6 ns** and is
reported as indicative only.

### 6.4 Active-site contacts

Minimum heavy-atom distance from the ligand to each residue of the docking contact shell:

| Residue | mean ± sd (Å) | min | max | frames < 4.5 Å |
|---|---|---|---|---|
| Thr200 | 2.84 ± 0.16 | 2.60 | 3.27 | **100 %** |
| **Thr199** | **2.85 ± 0.10** | 2.67 | 3.22 | **100 %** |
| Gln67 | 2.89 ± 0.39 | 2.50 | 4.23 | **100 %** |
| Gln92 | 3.04 ± 0.15 | 2.78 | 3.52 | **100 %** |
| Asn62 | 3.34 ± 0.22 | 2.86 | 3.82 | **100 %** |
| Ser65 | 3.43 ± 0.17 | 2.93 | 3.81 | **100 %** |
| Leu198 | 3.51 ± 0.21 | 3.13 | 3.99 | **100 %** |
| Val121 | 3.58 ± 0.20 | 3.23 | 4.16 | **100 %** |
| His64 | 3.63 ± 0.27 | 3.08 | 4.28 | **100 %** |
| Trp5 | 3.78 ± 0.23 | 3.41 | 4.38 | **100 %** |

Every contact measured in the docked pose persisted for the whole trajectory. **Thr199** — the
conserved gatekeeper threonine that hydrogen-bonds the sulfonamide in essentially all
CA–sulfonamide crystal structures — held at 2.85 ± 0.10 Å.

### 6.5 Solvent-accessible surface area

Shrake–Rupley, probe radius 1.4 Å, on PBC-corrected coordinates.

| Quantity | mean ± sd (Å²) | min | max |
|---|---|---|---|
| Protein alone | 12,370 ± 186 | 11,984 | 12,748 |
| Protein within the complex | 12,171 ± 185 | 11,786 | 12,542 |
| Ligand alone (free surface) | 502.4 ± 4.0 | 494.8 | 511.5 |
| **Ligand within the complex** | **60.9 ± 8.3** | 40.6 | 88.1 |
| **Buried interface area** | **320.4 ± 6.4** | 309.4 | 338.0 |
| **Ligand fraction buried** | **87.9 ± 1.6 %** | 82.7 % | 91.8 % |

The ligand is **deeply enclosed** — only ~61 Å² of its 502 Å² surface remains solvent-exposed —
and the burial is steady: the interface trend is **−0.8 Å²/ns**, essentially flat, with no
partial-exit events. Protein SASA drifts **+68.8 Å²/ns** (~3 % over the run), consistent with
ordinary side-chain relaxation rather than unfolding, which the flat radius of gyration confirms.

> **Buried surface area is a geometric measure.** It correlates loosely with affinity across
> large datasets; it is not an affinity, and a single well-buried pose is not evidence of
> binding.

### 6.6 The final pose

The 6 ns frame — the **last** frame of the trajectory, not a selected one — was exported for
inspection. Both it and production frame 0 are rigid-body aligned on the protein Cα of frame 0,
because the whole system translates and rotates freely in the periodic box; without that, the
ligand would appear to have moved a box-length. **Ligand motion in these files is motion
relative to the protein**, which is the quantity of interest. Nothing else was changed: no
minimisation, no idealisation, no frame chosen for looking good.

**Displacement from production start to 6 ns:**

| Group | n | RMSD (Å) | max displacement (Å) |
|---|---|---|---|
| Protein Cα | 259 | 1.114 | 3.708 |
| Protein backbone | 1,035 | 1.118 | 3.765 |
| **Ligand heavy atoms** | 22 | **1.594** | 2.796 |
| Zn²⁺ | 1 | **0.538** | 0.538 |
| Zinc histidine side chains | 30 | **0.681** | 1.177 |
| Thr199 | 7 | **0.651** | 0.800 |

The active site moved less than the protein as a whole: the zinc shifted 0.54 Å and its three
histidines 0.68 Å, against 1.11 Å for the backbone. The ligand's 1.59 Å is dominated by the
distal ring — the sulfonamide head stayed anchored, which is what Figure M7 shows directly.

**Final-frame geometry:** Zn–ligand N **2.302 Å**; Zn–His94 2.128, Zn–His96 2.317,
Zn–His119 2.141 Å. Still four-coordinate at the end of the run.

| Figure | Shows |
|---|---|
| **M6** `Figure_M6_final_pose.png` | the 6 ns pose in the active site — Zn²⁺, the three coordinating histidines, Thr199, and the Zn–N distance |
| **M7** `Figure_M7_pose_overlay.png` | production start (grey) vs 6 ns (blue) in the same view — the head group superimposes on the zinc, the distal ring tilts |
| **M8** `Figure_M8_pocket_surface.png` | the pocket as a molecular surface, showing the enclosure behind the 87.9 % burial figure |

`CA7_chlorthalidone_MD_final.pse` is the PyMOL session with everything loaded — protein, zinc,
both ligand poses, the 14 active-site waters within 5 Å, and the measured distances — so the
view can be changed rather than taken on trust.

> Histidines appear as `HSD`/`HSE` in the structure files: that is CHARMM's tautomer-specific
> naming (§3.3), not a different residue. The figures label them His94, His96, His119.

---

## 7. Limitations

Ordered by how much they constrain the conclusions.

**D-L17 — the ligand's zinc-binding group is parameterised by a sulfoximine analogy.**
CGenFF penalties **156.5 (parameter) / 110.0 (charge)** against its own threshold of 50 for
"poor analogy … mandate extensive validation/optimization". The S–N bond is treated as a double
bond and the nitrogen as sp2. **The ligand's internal geometry around the sulfonamide is not
trustworthy.** The Zn–N *distance* is better founded, being governed by non-bonded terms, but
anything depending on the S–N geometry or the N–H orientation carries this uncertainty. §4.3.

**D-L14 — Zn²⁺ is a non-bonded ion.** A +2 point charge with Lennard-Jones parameters and no
bonded terms to His94/96/119 or the ligand. Nothing enforces tetrahedral geometry or a
coordination number of four. Consequences: the observed shell sits 0.28 Å long; charge transfer
is absent; and — the one that matters most — **a −1 ligand beside an unshielded +2 point charge
is strongly attracted for electrostatic reasons alone**, so the 100 % coordination and the 87.9 %
burial are partly artefacts of the charge model rather than evidence about the pose.

**D-L19 — one trajectory, 6 ns.** Enough to show numerical stability. Not enough for binding,
affinity, residence time, unbinding (or its absence), converged RMSF, or any equilibrium
property. With a single replica, real behaviour cannot be distinguished from one trajectory's
luck. 100 ps frame spacing further limits time resolution.

**D-L15 — the starting pose comes from a partially validated protocol.** J8I redocking
reproduced the zinc head group (0.785 Å) but not the flexible tail (4.12 Å whole-ligand against
a ≤ 2 Å criterion). A stable trajectory shows *this pose* is stable under *this force field* —
not that it is the correct pose.

**D-L16 — the simulation is of (R)-chlorthalidone; the drug is a racemate.**

**D-L3 — all crystallographic waters were removed.** In carbonic anhydrases the zinc-bound
water/hydroxide is mechanistically central. The system was solvated from scratch.

**D-L4 — the receptor is an engineered construct** (C185S, C219S, His₆ tag), all surface-exposed
and distant from the site.

**Additional, specific to this stage:**

- 13 alternate side-chain conformations in 8Q3U were resolved to altloc A; occupancies were tied
  (0.45–0.50) and none lies within 8 Å of the zinc, so the choice is a convention.
- Glu106 and Asp10 were modelled ionised — standard at pH 7, but an assumption.
- Production frames are 100 ps apart.

---

## 8. Files

All paths relative to `03_Molecular_Dynamics\`.

### Documents

| File | Contents |
|---|---|
| **`MD_FINAL_REPORT.md`** | this document |
| `MD_RUN_LOG.md` | the runs themselves, chunk by chunk, with every failure |
| `CHARMMGUI_RECORD.md` | the CHARMM-GUI session — all four jobs, both failed builds |
| `LIGAND_PROTONATION_HISTORY.md` | the neutral-ligand episode, resolved |
| `README_MD.md` | why each preparation decision was made |
| `MD_PREPARATION_CHECKLIST.md` | the pre-flight checklist as worked through |

### Results

| File | Contents |
|---|---|
| `results/Figure_M1_zinc_coordination.png` | Zn–ligand and Zn–His distances vs time |
| `results/Figure_M2_rmsd.png` | backbone and ligand RMSD |
| `results/Figure_M3_rmsf.png` | per-residue Cα RMSF |
| `results/Figure_M4_summary.png` | four-panel stability summary |
| `results/Figure_M5_sasa.png` | four-panel SASA summary |
| `results/Figure_M6_final_pose.png` | **the 6 ns pose** in the active site |
| `results/Figure_M7_pose_overlay.png` | production start vs 6 ns, same view |
| `results/Figure_M8_pocket_surface.png` | pocket surface — the ligand enclosed |
| `results/final_pose/CA7_chlorthalidone_MD_final.pse` | **PyMOL session** for the final pose |
| `results/final_pose/CA7_chlorthalidone_MD_final.pdb` | the 6 ns frame, protein + Zn²⁺ + ligand |
| `results/final_pose/CA7_chlorthalidone_MD_final_hydrated.pdb` | same, plus the 14 waters within 5 Å of the ligand |
| `results/final_pose/CA7_chlorthalidone_MD_t0.pdb` | production frame 0, for comparison |
| `results/final_pose/CA7_chlorthalidone_MD_overlay.pdb` | both frames in one file (chains A/B = t0, C/D = 6 ns) |
| `results/final_pose/md_pose_displacement.csv` | per-group RMSD and maximum displacement |
| `results/md_distances.csv` | per-frame zinc, Thr199 and all 10 contact distances |
| `results/md_rmsd.csv`, `md_rmsf.csv`, `md_sasa.csv` | the underlying data |
| `charmmgui_system_verification.csv` | the 13 pre-simulation checks |
| `md_start_verification.csv` | the 19 structure-preparation checks |

All figures carry the limitations printed on the figure itself, so they cannot be lifted into a
report without them.

### Structures and trajectory

| File | Contents |
|---|---|
| `CA7_chlorthalidone_MD_start.pdb` / `.pse` | the docked complex, for PyMOL |
| `chlorthalidone_docked_anionic.sdf` | **the ligand file to parameterise from** (`M CHG 1 22 -1`) |
| `chlorthalidone_docked_anionic.mol2` | ⚠️ loses the formal charge — kept only as a coordinate record |
| `md_run/step3_input.{gro,pdb,psf}`, `topol.top` | the built system |
| `md_run/step5_1..6.{xtc,gro,edr,log}` | the 6 ns production trajectory |
| `md_run/sasa_out/whole_1..6.xtc` | PBC-corrected copies used for SASA |
| `charmm-gui_8707261082_system/charmm-gui-8707261082/` | the live CHARMM-GUI download |

### Scripts

| Script | Does |
|---|---|
| `scripts/01_build_md_start.py` | docked complex → MD input, preserving every coordinate |
| `scripts/02_verify_md_start.py` | 19 independent checks on that structure |
| `scripts/03_pymol_md_start.pml` | the PyMOL session |
| `scripts/04_verify_charmmgui_system.py` | 13 checks on the built CHARMM-GUI system |
| `scripts/05_analyse_trajectory.py` | zinc, RMSD, RMSF, Rg, contacts, Figures M1–M4 |
| `scripts/06_sasa_analysis.py` | Shrake–Rupley SASA, Figure M5 |
| `scripts/07_export_md_structures.py` | exports the final pose, aligned on protein Cα |
| `scripts/08_pymol_md_final.pml` | the PyMOL session and Figures M6–M8 |
| `scripts/install_cuda_gromacs.sh` | CUDA GROMACS into WSL |
| `md_run/run_md.sh` | the run driver — aborts if the ligand charge is not −1.000 |
| `md_run/sasa.sh` | PBC correction of the production chunks |

---

## 9. Reproducing this

```bash
bash scripts/install_cuda_gromacs.sh
```

```bash
cd 03_Molecular_Dynamics/md_run && GMX="$HOME/miniforge3/envs/md/bin/gmx" CNTMAX=6 bash run_md.sh all
```

```bash
py -3.11 scripts/05_analyse_trajectory.py
```

```bash
py -3.11 scripts/06_sasa_analysis.py
```

```bash
py -3.11 scripts/07_export_md_structures.py
```

```bash
pymol -cq scripts/08_pymol_md_final.pml
```

Environment: Windows 10 + WSL2 Ubuntu-24.04, GROMACS 2026.3-conda_forge (CUDA, AVX2_256),
NVIDIA GTX 1650 4 GB, Intel i5-10300H, Python 3.11 with MDAnalysis 2.10 / mdtraj 1.11 /
RDKit 2026.03.

---

## 10. Methods paragraph for the report

> The docked CA7–chlorthalidone complex was prepared for molecular dynamics without altering the
> predicted pose: heavy-atom and polar-hydrogen coordinates were carried over unchanged from the
> AutoDock4Zn output (Zn–N 1.927 Å), bond orders and the −1 formal charge of the sulfonamidate
> anion were restored from an SDF template, and the non-polar hydrogens absent from the
> united-atom docking file were added at standard geometry. Alternate side-chain conformations
> in PDB 8Q3U were resolved to altloc A. The system was built with CHARMM-GUI (job 8707261082)
> using CHARMM36m for the protein, CGenFF for the ligand and TIP3P water, in a cubic box with a
> 10 Å edge distance, neutralised with 0.15 M NaCl (34 Na⁺, 34 Cl⁻), giving 41,271 atoms. The
> catalytic Zn²⁺ was retained and modelled as a non-bonded ion; the coordinating histidines were
> assigned tautomers matching the crystallographic geometry (His94 HSD, His96 HSD, His119 HSE).
> The system was energy-minimised (steepest descent), equilibrated for 125 ps under NVT and
> 250 ps under NPT with positional restraints on protein and ligand heavy atoms, and simulated
> for 6 ns of unrestrained NPT production at 310 K and 1 bar with a 2 fs timestep, PME
> electrostatics, 1.2 nm cutoffs and LINCS constraints on bonds to hydrogen, using GROMACS
> 2026.3. Analysis used MDAnalysis and mdtraj.
>
> CGenFF assigned the deprotonated sulfonamide by analogy to a sulfoximine, with parameter and
> charge penalties of 156.5 and 110.0 respectively; the ligand's internal geometry around the
> zinc-binding group should therefore be treated as approximate. Together with the non-bonded
> zinc model and the single 6 ns trajectory, the simulation is reported as a structural
> stability assessment of the modelled complex and not as evidence of binding.
