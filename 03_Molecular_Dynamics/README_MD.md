# MD stage — CA7 + Zn²⁺ + chlorthalidone, prepared for CHARMM-GUI

**What this is:** a molecular-dynamics *evaluation of the structural stability of the docked
CA7–chlorthalidone complex.* Nothing here proves that chlorthalidone binds CA7, that it
inhibits CA7, or that CA7 inhibition treats colorectal cancer. See §12 before writing anything
for a report.

**Status:** CHARMM-GUI **complete**. Live system is job **8707261082** — ligand correctly
anionic (`RESI LIG −1.000`), 41,271 atoms, 34 Na⁺ / 34 Cl⁻. Simulation running from `md_run/`.
For current state read **`CHARMMGUI_RECORD.md`** (session log, including two failed builds) and
**`MD_RUN_LOG.md`** (the runs themselves); this file is the reference for *why* each decision
was made.

> **Two ligand limitations carry into everything downstream.** The first build produced a
> **neutral** ligand and was rebuilt (`LIGAND_PROTONATION_HISTORY.md`); the rebuild has the
> right charge but CGenFF types the group as a **sulfoximine** with a parameter penalty of
> **156.5** against its own threshold of 50 (`CHARMMGUI_RECORD.md` §11, limitation D-L17).

---

## 1. Read this first — which file goes into CHARMM-GUI

> **⚠️ Corrected 2026-08-18 by what actually happened.** The two-upload route below —
> generate the ligand `.str` in Ligand Reader, then hand it to Solution Builder — **fails**.
> Ligand Reader renames and reorders the ligand atoms when it builds the topology, so the RTF
> and the coordinate file disagree and the PDB reader dies with *"4 COORDINATES ARE STILL
> UNDEFINED"*. Full diagnosis in `CHARMMGUI_RECORD.md` §2.
>
> **The route that works:** upload only `CA7_chlorthalidone_CHARMMGUI_upload.pdb` to Solution
> Builder, and in the `LIG` section tick **"Use CHARMM General Force Field to generate CHARMM
> top & par files"** with **"MOL2 file uploaded from"** → `chlorthalidone_docked_anionic.mol2`.
> Solution Builder then generates topology and coordinates in one pass, so the atom names agree
> by construction. Running Ligand Reader separately is still useful as a dry run — it is where
> you read the CGenFF penalties — but its `.str` is not what you build with.

| Order | Upload this file | To this CHARMM-GUI module | Produces |
|---|---|---|---|
| optional | `chlorthalidone_docked_anionic.sdf`, **or** the SMILES `[NH-]S(=O)(=O)c1cc([C@]2(O)NC(=O)c3ccccc32)ccc1Cl` | **Ligand Reader & Modeler** | a dry run — confirms the chemistry and gives you the **CGenFF penalty report**. Its `.str` is *not* used downstream. **Do not use the MOL2 — it loses the −1 charge (`CHARMMGUI_RECORD.md` §9)** |
| **required** | `CA7_chlorthalidone_CHARMMGUI_upload.pdb` | **Solution Builder**, with the built-in CGenFF option fed the same `.mol2` | PSF, coordinates, and all simulation inputs |

> **Do not upload `CA7_chlorthalidone_MD_start.pdb` to CHARMM-GUI.** That one carries the
> experimental hydrogens from the 1.10 Å crystal structure; it exists so you can open the
> complex in PyMOL and so the record has one file showing the complete starting state. The
> `..._CHARMMGUI_upload.pdb` file is the same structure with protein hydrogens removed, because
> CHARMM-GUI rebuilds every hydrogen from the CHARMM36m topology anyway and its own hydrogens
> are the ones that will be consistent with the force field.
>
> **Never upload any `.pdbqt` file.** PDBQT carries AutoDock atom types (`A`, `NA`, `OA`, `HD`)
> and AutoDock partial charges. Neither means anything in CHARMM, and the TZ zinc pseudo-atom
> is a docking construct that must not enter an MD system. None of it is present in the files
> above — this was verified, not assumed (§4).

### Why the ligand needs its own upload

A PDB file records where atoms are. It does **not** record bond orders, formal charges, or
which nitrogen is deprotonated. If you hand CHARMM-GUI only the complex PDB, it has to guess
the chemistry of an unfamiliar molecule — and the single most important chemical fact about
this ligand is that its sulfonamide nitrogen carries a **−1 charge**, which is exactly the kind
of thing PDB cannot express.

> **⚠️ Corrected 2026-08-18 — and MOL2 cannot express it either.** MOL2's charge column is a
> *partial* charge; the format has no formal-charge field. CGenFF therefore saw an under-valent
> neutral amine and added a second hydrogen, rebuilding the neutral R–SO₂–NH₂. The **SDF** is
> the file that carries it (`M  CHG  1  22  -1`), and SMILES carries it unambiguously as
> `[NH-]`. Full diagnosis and the fix in `CHARMMGUI_RECORD.md` §9. Prefer **SMILES or SDF**
> over MOL2 for any charged ligand.

---

## 2. Every file in this project

```
03_Molecular_Dynamics\          ← you are here; a separate project, like the other two
├── README_MD.md                     why every decision was made  (this file)
├── CHARMMGUI_RECORD.md              what was actually run in CHARMM-GUI, incl. failures
├── MD_PREPARATION_CHECKLIST.md
├── CA7_chlorthalidone_MD_start.pdb
├── CA7_chlorthalidone_MD_start.pse
├── CA7_chlorthalidone_CHARMMGUI_upload.pdb
├── chlorthalidone_docked_anionic.mol2
├── chlorthalidone_docked_anionic.sdf
├── md_start_verification.csv
├── LIGAND_PROTONATION_HISTORY.md    the neutral-ligand episode, resolved
├── MD_RUN_LOG.md                    the simulation runs themselves
├── charmmgui_system_verification.csv
├── charmm-gui_8707215842_ligand\   Ligand Reader  job 8707215842
├── charmm-gui_8707261082_system\        Solution Builder job 8707261082  ← LIVE
├── md_run\                          the run directory (clean path) + run_md.sh
└── scripts\
    ├── 01_build_md_start.py
    ├── 02_verify_md_start.py
    ├── 03_pymol_md_start.pml
    ├── 04_verify_charmmgui_system.py
    └── install_cuda_gromacs.sh
```

The scripts **read** from `02_Docking` and write only into this
folder. The docking project is never modified — treat it as read-only evidence.
`01_RNAseq` is untouched by any of this.

Unpack each CHARMM-GUI download into `charmm-gui/<job id>_<stage>/` so the whole MD stage
lives in one place and every number can be traced back to the job that produced it.

| File | What it is |
|---|---|
| `CA7_chlorthalidone_MD_start.pdb` | **The MD starting complex.** CA7 chain A + real Zn²⁺ + docked chlorthalidone, all hydrogens. Open this in PyMOL. |
| `CA7_chlorthalidone_MD_start.pse` | PyMOL session — same complex, with the Zn coordination and the Thr199 contacts already drawn |
| `CA7_chlorthalidone_CHARMMGUI_upload.pdb` | **What you upload to Solution Builder** — protein heavy atoms + Zn²⁺ + full ligand |
| `chlorthalidone_docked_anionic.mol2` | ⚠️ **Do not use for parameterisation** — MOL2 loses the −1 formal charge (§1). Kept only as a coordinate/bond record |
| `chlorthalidone_docked_anionic.sdf` | ✅ **The file to parameterise from** — carries `M  CHG  1  22  -1` |
| `md_start_verification.csv` | The 19 verification checks and their results |
| `MD_PREPARATION_CHECKLIST.md` | Tick-box checklist to work through before launching anything |
| `CHARMMGUI_RECORD.md` | **The CHARMM-GUI session log** — job IDs, the failed first build, the fix, what is still outstanding |
| `charmm-gui/` | Unpacked job downloads, one folder per job ID |
| `README_MD.md` | this file |

Built by `scripts/01_build_md_start.py`, verified independently by `scripts/02_verify_md_start.py`,
rendered by `scripts/03_pymol_md_start.pml`.

---

## 3. Where the starting structure came from

```
PDB 8Q3U (X-ray, 1.10 Å, human CA7 + Zn²⁺ + J8I + glycerol + 171 waters)
        │  PyMOL: remove J8I, glycerol, all waters — KEEP the Zn²⁺
        ▼
02_Docking/structures/CA7_docking_clean.pdb          4,219 atoms, verified
        │  AutoDock4Zn screen of 20 ZINC20 compounds
        ▼
02_Docking/results/final_candidate/CA7_ZINC000000057255_docked_complex.pdb
        │  03_Molecular_Dynamics/scripts/01_build_md_start.py
        │  no docking, no fitting, no minimisation
        ▼
03_Molecular_Dynamics/CA7_chlorthalidone_MD_start.pdb
```

**The exact source file, identified not guessed:**

```
02_Docking\results\final_candidate\CA7_ZINC000000057255_docked_complex.pdb
```

Confirmed to contain chlorthalidone (ZINC000000057255) at the selected AD4Zn rank-1 pose
(score −30.906, Zn–N 1.927 Å), the real Zn²⁺, no J8I, no glycerol, no water and no TZ
pseudo-atom, with ligand coordinates matching `ZINC000000057255_best_pose.pdbqt` to
**0.000000 Å**.

### What `scripts/01_build_md_start.py` changed, and what it did not

**Changed — three things, all of them necessary, none of them a coordinate:**

1. **Bond orders and formal charge restored.** The docked file is a PDB; PDB has no chemistry.
   The ligand was rebuilt as a real molecule using the anionic SMILES as a template, so the
   deprotonated sulfonamide is explicit rather than implied.
2. **Seven non-polar hydrogens added.** AutoDock uses a united-atom convention: aromatic C–H
   hydrogens are merged into their carbons and simply do not exist in the docked file. CHARMM36m
   is an all-atom force field, so they have to be there. They were placed at standard geometry.
   The three *polar* hydrogens that docking did place were **put back at their docked positions**
   after the rebuild — RDKit would otherwise have silently overwritten them with idealised ones
   (which were 0.28, 0.40 and 0.81 Å away).
3. **Alternate conformations resolved.** See the box below.

**Not changed — verified numerically in §4:** every heavy-atom coordinate, the Zn position, the
ligand pose, the Zn–N distance. No minimisation, no superposition, no alignment, no re-docking.

> ### ⚠️ Something found during preparation: 8Q3U models 13 side chains twice
>
> At 1.10 Å resolution the deposition includes **alternate conformations (altloc A and B)** for
> Ser14, Arg27, Ser50, Met55, Thr60, Ser73, Thr80, Lys91, Ser129, Ser136, Pro215, Ser217 and
> Ser228 — 182 atoms in each alternative. A PDB carrying both would give CHARMM-GUI two sets of
> atoms inside the same residue, which is a well-known way to produce a broken PSF.
>
> **Resolved to altloc A.** The occupancies are essentially tied (0.45–0.50 each), so there is
> no "higher occupancy" conformer to prefer and the choice is a convention, not a measurement.
> **None of the 13 lies within 8 Å of the zinc**, so the coordination site and the ligand
> contacts are unaffected. This selects atoms; it does not move any.
>
> Protein atoms: 4,218 → **4,036** (2,054 heavy). This is a selection, so "coordinates
> unchanged" still holds and was still checked.
>
> This also corrects a number in `DOCKING_RECORD.md`: the receptor has **259 modelled residues
> (4–262, no gaps)**, not 272. The 272 was a count of Cα atoms, and 13 of those Cα atoms are
> the duplicate alternate conformations.

---

## 4. Verification of the starting structure

`scripts/02_verify_md_start.py` re-reads the written files from disk and re-derives everything
independently of the builder, so a bug in the builder cannot confirm itself. **All 19 checks
pass.** Re-run any time:

```bash
py -3.11 scripts/02_verify_md_start.py
```

| Check | Result |
|---|---|
| Zn²⁺ exists | ✅ 1 atom at (12.724, 26.040, 9.911) |
| chlorthalidone exists | ✅ 32 atoms = 22 heavy + 10 H |
| ligand composition | ✅ C₁₄H₁₀ClN₂O₄S |
| **no TZ pseudo-atom** | ✅ |
| **no J8I** | ✅ |
| **no glycerol** | ✅ |
| **no crystallographic or bulk water** | ✅ |
| **no AutoDock-only atom types** | ✅ elements present: C, Cl, H, N, O, S, Zn |
| no PDBQT partial-charge column carried over | ✅ |
| all 25 docked atoms at their exact docked coordinates | ✅ 25/25, worst deviation 0.000000 Å |
| no alternate conformations remain | ✅ 13 resolved to altloc A |
| protein coordinates unchanged | ✅ max deviation 0.000000 Å |
| Zn coordinates unchanged | ✅ max deviation 0.000000 Å |
| **Zn – sulfonamide N distance** | ✅ **1.927 Å** (docking value 1.927 Å) |
| the three annotated Zn-binding histidines still coordinate | ✅ His94 NE2 1.997 Å · His96 NE2 2.032 Å · His119 ND1 2.030 Å |
| zinc coordination number | ✅ 4 — tetrahedral, 3 His + ligand N⁻ |

His94 / His96 / His119 are PDB 8Q3U numbering. In UniProt P43166 numbering (offset +2) these
are **His96, His98 and His121** — the three residues UniProt annotates as Zn²⁺-binding.

---

## 5. The ligand: protonation state, and why

### What is being simulated

**Chlorthalidone, deprotonated at the primary sulfonamide nitrogen — net charge −1.**

```
     R–SO₂–NH₂   (neutral, what you buy)
          │  −H⁺
          ▼
     R–SO₂–NH⁻   (anionic, what binds zinc)  ←— this one
```

| | |
|---|---|
| ZINC ID | ZINC000000057255 |
| Formula (as simulated) | C₁₄H₁₀ClN₂O₄S⁻ |
| Atoms | 32 (22 heavy + 10 H) |
| Net formal charge | **−1** |
| Deprotonated atom | the sulfonamide N, named `N2` in the mol2 — the one 1.927 Å from the Zn |
| Still protonated | the lactam N–H (`N1`) and the tertiary hydroxyl (`O2`) |
| SMILES as simulated | `C1=CC=C2C(=C1)C(=O)NC2(C3=CC(=C(C=C3)Cl)S(=O)(=O)[NH-])O` |

### Why this is the chemically right choice

This is not a modelling convenience — it is the mechanism of the entire enzyme family.
Carbonic-anhydrase inhibition by sulfonamides proceeds through the **sulfonamidate anion**:
the deprotonated nitrogen displaces the zinc-bound water/hydroxide and coordinates Zn²⁺
directly. The neutral NH₂ group has no lone pair available to do this. Every CA–sulfonamide
crystal structure, including the J8I complex in 8Q3U that this project started from, shows the
nitrogen — not an oxygen — on the metal.

The docking stage established the same thing empirically rather than by assumption. In the
2 × 2 control experiment (`DOCKING_RECORD.md` §12B), the neutral ligand failed under **both**
scoring functions (10.07 Å and 10.07 Å); only AutoDock4Zn **with** the anionic ligand recovered
the binding mode (4.12 Å). Carrying the neutral form into MD would simulate a species the
docking demonstrated does not bind.

### How this corresponds to the docking model — and where the correspondence stops

| | Docking (AutoDock4Zn) | MD (CHARMM36m + CGenFF) |
|---|---|---|
| Deprotonated sulfonamide N | ✅ yes | ✅ yes — same atom, same position |
| N atom type | `NA` (AutoDock acceptor) | assigned by CGenFF |
| Partial charges | Meeko/Gasteiger, −0.560 on that N | **assigned by CGenFF — do not copy** |
| Zn interaction | `NA`–`TZ` pseudo-atom term | electrostatics + Lennard-Jones (§6) |

The `NA` type and the AutoDock charges are **not transferable**. They are numbers from a
docking scoring function, fitted for that function alone. Copying them into CHARMM would be
mixing two force fields, which is meaningless. What carries over is the **chemistry** — which
atom is deprotonated and where every atom sits — and nothing else. This is why the mol2 is the
handoff format: it carries bonds, hydrogens and charge, and CGenFF re-derives everything else
from scratch.

### One honesty note about the molecule itself

Chlorthalidone has **one stereocentre** (the carbinol carbon, `C7`). The docked pose — and
therefore the MD starting structure — is the **(R)** enantiomer. The clinical drug is a
**racemate**. Simulating one enantiomer is normal practice and is fine, but the simulation
speaks for (R)-chlorthalidone, not for the racemate, and the report should say so.

---

## 6. The zinc — the part that needs the most care

This is the single most important limitation of the whole MD stage, so it gets stated plainly
before anything else: **adding a Zn²⁺ ion to a CHARMM system does not give you a physically
accurate model of catalytic zinc coordination.** Do not write anything that implies it does.

### What CHARMM-GUI will actually do

**Option A — the non-bonded ion model.** This is what standard CHARMM36m + CHARMM-GUI gives
you, and you should expect it. Zn²⁺ becomes a single particle from the CHARMM ion topology
(residue `ZN2`) with:

- a formal charge of **+2**
- a Lennard-Jones radius and well depth
- **no bonds, no angles, no dihedrals to anything**

The tetrahedral geometry with His94, His96, His119 and the ligand nitrogen is then held
together *only* by Coulomb attraction and LJ repulsion. Nothing in the force field knows the
site should be tetrahedral, and nothing knows the coordination number should be four.

**What that means in practice — the known failure modes, so you recognise them:**

- **The geometry is not enforced.** Histidine ligands can rotate away or exchange; the
  coordination number can drift from four.
- **Charge transfer is missing.** Real Zn²⁺ in a protein site is not a bare +2 point charge;
  a significant amount of electron density is donated by the ligands. A +2 point charge
  over-polarises its surroundings.
- **The anionic ligand may be held too tightly for the wrong reason.** A −1 ligand next to an
  unshielded +2 ion feels a very strong electrostatic pull. If chlorthalidone stays put, part
  of that stability is a point-charge artefact, not evidence of a good binding mode. This cuts
  directly against the conclusion you might want to draw — which is exactly why it must be
  written down before you look at the trajectory.
- **The CHARMM Zn²⁺ parameters were derived for the hydrated ion**, not for a tetrahedral
  protein site.

**Option B — an explicit bonded model** (bonds and angles Zn–NE2/ND1/N⁻, from QM: MCPB.py,
ZAFF, or a cationic-dummy-atom model). This reproduces the geometry far better. **CHARMM-GUI
does not generate it automatically.** Building it properly means quantum-chemistry
calculations, force-constant fitting and validation — a project in itself, and well beyond an
undergraduate MD stage. It also *imposes* the coordination, so it cannot be used to *test*
whether the coordination is stable.

**Option C — non-bonded ion plus explicit distance restraints** on the four Zn–ligand contacts.
A defensible middle ground, but it has the same problem: restraining the Zn–N distance and then
reporting that the Zn–N distance was stable is circular.

### The recommendation, and its consequence

**Use Option A — the CHARMM-GUI default non-bonded ion — and treat the zinc coordination as a
measured observable rather than an enforced assumption.**

Reasoning: it is the standard, reproducible, defensible choice for a project at this level; it
requires no invented parameters; and — the decisive point — it is the only one of the three
that lets the Zn–N distance be a *result*. Under Option B or C you would be measuring your own
restraint.

Then hold yourself to what that buys you:

- **Report the Zn–N distance as a time series**, not a single number. It is the primary
  observable of this simulation.
- **Expect drift.** A non-bonded model typically settles longer than the crystallographic
  1.94 Å. Some lengthening is the model, not the chemistry.
- If the coordination **holds**, the correct sentence is *"the docked binding mode was stable
  over the simulated time under a non-bonded zinc model"* — never *"chlorthalidone binds CA7"*.
- If the coordination **breaks down**, that is a finding about the **model**, and it must be
  reported, not quietly discarded. It is not evidence that chlorthalidone fails to bind.

**Do not invent Zn parameters.** If CHARMM-GUI reports a missing parameter involving the zinc,
stop and write down exactly what it says. Do not fill it in by analogy.

---

## 7. The system to build

Nothing exotic. These are the standard choices, and the reason for each.

| Setting | Value | Why |
|---|---|---|
| Protein force field | **CHARMM36m** | the current CHARMM protein force field; `m` is the revision with corrected backbone behaviour for disordered regions |
| Ligand force field | **CGenFF** via Ligand Reader & Modeler | the general small-molecule force field designed to be compatible with CHARMM36 |
| Water model | **TIP3P** (CHARMM-modified) | the water model CHARMM36m was parameterised with. Mixing in a different water model breaks that consistency |
| Box | **rectangular**, 10 Å minimum edge distance | keeps the protein and its periodic images apart |
| Ions | **0.15 M NaCl**, then neutralise | approximates physiological ionic strength; a periodic system must have zero net charge |
| Boundary | periodic (PME electrostatics) | avoids surface artefacts on a finite droplet |

### Numbers to expect — and to check against

These are **estimates** computed from box volume and bulk water density in
`scripts/02_verify_md_start.py`. **Record CHARMM-GUI's numbers, not these.** They should agree to
within a few per cent; a large disagreement means something went wrong upstream.

| Quantity | Estimate | CHARMM-GUI's value — fill in |
|---|---|---|
| Solute extent | 46.1 × 59.4 × 43.2 Å | — |
| Box (10 Å pad) | ≈ 66 × 79 × 63 Å | ______ |
| Water molecules | ≈ 9,900 | ______ |
| Na⁺ | ≈ 26 | ______ |
| Cl⁻ | ≈ 26 | ______ |
| Total atoms | ≈ 34,000 | ______ |

**System charge:** protein −1 (13 Arg + 13 Lys − 14 Asp − 13 Glu; the 12 histidines are neutral
at pH 7, and the standard charged termini cancel) **+2** (Zn²⁺) **−1** (chlorthalidone) =
**0**. The complex is already neutral, so the ions added should be very close to a
**symmetric 0.15 M NaCl** with no extra counter-ions. If CHARMM-GUI adds a large imbalance,
something has gone wrong with the ligand charge or a titratable residue — go back and check
before building.

---

## 8. What could NOT be produced here, and what you must do

**Read this section before looking for the PSF.** Being straight about this matters more than
handing over a folder that looks complete.

> **Superseded 2026-08-18.** The operator has since run both stages. Ligand Reader job
> **8701713951** and Solution Builder job **8701920721** exist, the PDB reader stage has
> passed, and topology/parameters/PSF/coordinates have been generated. Current state is in
> **`CHARMMGUI_RECORD.md`**. The rest of this section is kept because the constraint still
> holds — I cannot run CHARMM-GUI or read its output myself, so every number from it has to
> be read out of the downloaded files and recorded by hand.

CHARMM-GUI is a **web service**. It requires a registered account, its jobs run on its own
servers, and the PSF, the CGenFF `.str` and the simulation inputs are all generated *there*.
I have no account, cannot log in on your behalf, and cannot submit a job for you.

CGenFF itself is the same story: the atom-typing and charge-assignment program runs on the
ParamChem/SilcsBio servers or from a licensed local binary. Neither is present on this
machine — `cgenff` is not installed, and no MD engine is either (`gmx`, `namd`, `charmm`,
`openmm` all absent; RDKit, Open Babel, MDAnalysis, mdtraj and ProLIF are present, which
matters for §11).

**Therefore the following cannot be given to you, and no version of them has been fabricated:**

| Requested | Status |
|---|---|
| CGenFF topology file for chlorthalidone | ❌ **not produced** — CGenFF must generate it |
| CGenFF parameter file | ❌ **not produced** — same |
| **CGenFF penalty scores** | ❌ **not produced** — a penalty is CGenFF's own output. Any number here would be invented, so there is none. §9 says what to expect and what to record |
| CHARMM-GUI PSF | ❌ **not produced** — CHARMM-GUI generates it |
| CHARMM-GUI coordinate file | ❌ **not produced** — same |
| Minimisation / equilibration / production inputs | ❌ **not produced as files** — CHARMM-GUI generates them. §10 specifies exactly what they should contain so you can check them |
| **CHARMM-GUI job ID** | ❌ **none exists.** A job ID is issued when a job is submitted. No job was submitted |

Everything upstream of the web service **is** done: the verified starting structure, the
correctly protonated ligand in a format CGenFF accepts, the system specification, the expected
numbers, and the protocol. §9 and §10 are the instructions for the part only you can run.

If you want, log in to CHARMM-GUI and I can walk the browser through it with you — but the
account and the submission have to be yours.

---

## 9. Running CHARMM-GUI — step by step

Version note: CHARMM-GUI's interface changes between releases. Step names are stable; exact
page layout may differ. Where a step says *check*, actually check it.

### Stage 1 — Ligand Reader & Modeler

1. Go to **charmm-gui.org** → log in → **Input Generator** → **Ligand Reader & Modeler**.
2. Upload `chlorthalidone_docked_anionic.mol2`. Keep **mol2** as the format.
3. Confirm on the display page:
   - **32 atoms**, formula **C₁₄H₁₀ClN₂O₄S**
   - net charge **−1**
   - one sulfonamide N carrying **one** hydrogen (not two)
   - the chlorine is present
   - the hydroxyl and the lactam N–H are both still protonated
4. Let it run CGenFF. **Record the penalty report verbatim.** Read the guide below, then
   download the ligand `.str`.

#### Reading the CGenFF penalties — what to expect, honestly

CGenFF reports a **charge penalty** and a **parameter penalty** for every assignment it makes
by analogy. The conventional reading is:

| Penalty | Meaning |
|---|---|
| **0 – 10** | analogy is good; use as-is |
| **10 – 50** | acceptable; note it in the report |
| **> 50** | poor analogy; the parameter should really be re-optimised before quantitative work |

I am **not** predicting numbers for this molecule — that would be inventing a result. But you
should know where to look, because a deprotonated sulfonamide is genuinely an unusual group:

- **the anionic sulfonamide nitrogen and the S–N bond** — the group carrying the −1 charge and
  the group doing the zinc coordination. This is the one to check first, and the one most
  likely to score high.
- the sulfonyl **S(=O)₂** environment
- the **carbinolamine** carbon (a carbon bearing both OH and N) — an uncommon motif
- the chlorine on the aromatic ring is routine; expect low penalties there

**If penalties on the sulfonamide come back high (> 50):** do not suppress it and do not
hand-edit the parameter file. Write the number down, keep it, and state in the report that the
zinc-binding group is the least well parameterised part of the ligand — which is a real and
relevant caveat given that this same group is the whole basis of the binding mode. Proper
re-optimisation is QM work and out of scope here; saying so is the honest move.

Record, from the actual output:

- ligand residue name (expect `LIG`) → ______
- `.str` filename → ______
- highest charge penalty → ______ on atom(s) ______
- highest parameter penalty → ______ on ______
- every warning, verbatim → ______

### Stage 2 — Solution Builder

1. **Input Generator** → **Solution Builder**. Upload
   `CA7_chlorthalidone_CHARMMGUI_upload.pdb`, format **PDB**.
2. **Model/Chain selection.** You should see three things — confirm all three:
   - chain **A**, protein, **259 residues** → `PROA`
   - **ZN** hetero → keep, it maps to the CHARMM ion residue `ZN2`
   - **LIG** hetero → keep, and in its section tick **"Use CHARMM General Force Field to
     generate CHARMM top & par files"** with **"MOL2 file uploaded from"** →
     `chlorthalidone_docked_anionic.mol2`. **Do not upload the `.str` from Stage 1** — that
     route fails on an atom-naming mismatch (`CHARMMGUI_RECORD.md` §2)
   > If the ligand is silently dropped here, stop. Everything downstream would be a simulation
   > of the apo protein.
3. **Do not let it add or model missing residues** at the termini. Residues 4–262 are what the
   crystal structure supports; rebuilt termini are guesses.
4. **Protonation / pH.** Default pH 7. Check the three zinc histidines — CHARMM has no special
   metal-coordinating histidine type, so they will come out as neutral `HSD` or `HSE`.
   **Record which tautomer each of His94, His96 and His119 gets**, because the tautomer
   determines which nitrogen faces the zinc. If a tautomer points the *wrong* nitrogen at the
   metal, fix it here — this is the one protonation choice in the whole build that genuinely
   matters. From the crystal structure the coordinating atoms are **His94 NE2, His96 NE2,
   His119 ND1**.
5. **Waterbox.** Rectangular, **10 Å** edge distance.
6. **Ions.** **0.15 M NaCl**, Monte-Carlo placement, neutralising.
7. **Force field.** CHARMM36m, TIP3P.
8. **Output.** Tick the engine you will actually run (§10 recommends OpenMM). Also tick CHARMM
   inputs if you want the reference `.inp` files to read.
9. Download the tarball. **Write the job ID down** — it is your reproducibility record and
   CHARMM-GUI keeps the job retrievable for a limited time.

After download, record: box dimensions ______ · waters ______ · Na⁺ ______ · Cl⁻ ______ ·
total atoms ______ · system charge before/after neutralisation ______ / ______ · job ID ______

---

## 10. Minimisation, equilibration, production

**Use CHARMM-GUI's generated inputs.** They encode a protocol that has been used in thousands
of published simulations. Do not replace them with something hand-written.

Solution Builder generates, in run order (filenames vary slightly by version and engine — check
the `README` in the tarball, which is authoritative):

| Stage | Typical file | What happens |
|---|---|---|
| 1 | `step4.0_minimization` | steepest-descent / conjugate-gradient energy minimisation |
| 2 | `step4.1_equilibration` | short NVT with positional restraints |
| 3 | `step5_production` | unrestrained NPT production |

### The gap you need to fill, and how — minimally

CHARMM-GUI's solution protocol goes minimisation → one short restrained NVT → production. You
asked for five stages (minimisation, heating, NVT, NPT, production), and the extra two are
worth having for a complex containing a metal site. The right way to add them is to **copy
CHARMM-GUI's own equilibration input and change only the listed fields** — not to write a new
protocol.

| # | Stage | Base it on | Change only this | Length |
|---|---|---|---|---|
| 1 | Minimisation | `step4.0` as generated | nothing | 5,000 steps or to convergence |
| 2 | Heating | copy of `step4.1` | ramp temperature 0 → 310 K | 100 ps |
| 3 | NVT equilibration | copy of `step4.1` | constant 310 K, keep restraints | 250 ps |
| 4 | NPT equilibration | copy of `step4.1` | switch to NPT, 1 bar; step restraints down in 3–4 blocks to zero | 1 ns total |
| 5 | Production | `step5` as generated | nothing except length | see §11 |

Standard settings that should already be in the generated files — confirm rather than change:
310 K, 1 bar, 2 fs timestep with hydrogen bonds constrained (SHAKE/LINCS), PME electrostatics,
12 Å cutoff with force switching from 10 Å, Nosé–Hoover or Langevin thermostat.

### What is restrained, and why it is released gradually

Early on, restrain **protein heavy atoms and all ligand heavy atoms** — the backbone hardest,
side chains more weakly. What is *not* restrained is water and ions, and that is the entire
point.

CHARMM-GUI drops the solute into a lattice of water molecules placed by geometry, not by
physics. At time zero there are waters in bad contacts, an unrelaxed hydrogen-bond network, and
no solvation shell around the charged groups. If everything were free to move at once, those
local bad contacts would release as large forces on the solute, and the structure you carefully
preserved to 0.000000 Å would distort in the first few picoseconds — for a numerical reason,
not a physical one.

Restraints let the **solvent** relax around a fixed solute first. Then the restraints come off
in steps, so the protein relaxes into a solvent environment that is already sensible. Releasing
them abruptly just relocates the shock to a later timestep.

**For this system specifically:** the zinc site is exactly where an early distortion would do
the most damage, because it is held together only by non-bonded forces (§6). Keep the ligand
heavy atoms restrained through the NVT stage.

**Equilibration is finished — and production may begin — when, over the last few hundred ps:**
box volume and density are flat (density ≈ 1.00 g/cm³), potential energy is flat, temperature
sits at 310 ± 2 K, protein backbone RMSD has plateaued, and the Zn–N distance is not drifting
monotonically. **Production data starts after that point.** Equilibration frames are never
included in the analysis.

---

## 11. Production run and analysis

### How long

> **Decided 2026-08-18: ≤ 10 ns, single trajectory** — the operator's call, recorded in
> `DECISION_neutral_ligand.md`. That is the CHARMM-GUI default (10 × 1 ns chunks). It is enough
> to show the assembled system is **numerically stable** and nothing more. Combined with the
> neutral ligand (**D-L18**) it means the run is a technical check, not a test of the binding
> mode. The recommendation below is retained as the standard for a study that intends to draw
> conclusions about the pose.

**Standard recommendation (not what is being run here): 3 independent replicas of 100 ns**,
differing only in the random seed used to generate initial velocities. If compute is tight:
**3 × 50 ns**. If you can only do one run, 100 ns — but say plainly in the report that a single
trajectory is a weak test.

Why three short runs beat one long one here: MD is chaotic, and a single trajectory can be
stable by luck or unstable by luck. Three replicas that agree are evidence; one replica is an
anecdote. This is the cheapest available improvement to the quality of the conclusion.

Why 100 ns is a sensible target: it is long enough for side chains, loops and the solvation
shell to relax and for a genuinely bad pose to fall apart, and it is achievable on a single GPU
for a ~34,000-atom system in roughly a day. It is **not** long enough to observe unbinding, to
sample large conformational changes, or to estimate a binding free energy — and no claim of
that kind may be made from it.

### Compute — what this machine can actually do (measured 2026-08-18)

| | |
|---|---|
| GPU | **NVIDIA GeForce GTX 1650, 4 GB**, driver 561.03 — CUDA-capable, visible inside WSL |
| CPU | Intel i5-10300H, 4 cores / 8 threads |
| RAM | 15.8 GB host, ~7 GB visible to WSL |
| WSL | **Ubuntu-24.04 already installed** |
| GROMACS | **2023.3 already installed** at `/usr/bin/gmx` — but **GPU support: disabled**, SIMD only **SSE4.1** |

The installed GROMACS is Ubuntu's generic CPU package. On 41,273 atoms that is a few ns/day —
fine for minimisation and the 125 ps equilibration, **not viable for production**. Two ways to
fix it, both keeping the same input files:

1. **CUDA GROMACS in WSL** — `conda install -c conda-forge "gromacs=*=nompi_cuda*"` inside
   Ubuntu. Uses the GTX 1650. Expect roughly **20–40 ns/day** on this hardware; measure it from
   the `Performance:` line in the first chunk's `.log` rather than trusting that estimate.
2. **OpenMM on Windows** — `conda install -c conda-forge openmm`. CHARMM-GUI generated the
   `openmm/` folder in the same job, so no rebuild is needed to switch.

**Realistic plan for a GTX 1650 laptop:** 1 × 100 ns is ~3–5 days of continuous running;
3 × 50 ns is ~5–7 days. A free Colab T4 is roughly 2–3× faster and can carry the extra
replicas if the laptop cannot. Note the i5-10300H is a laptop chip and will thermally throttle
on multi-day runs.

**Run directory:** `md_run/` — a copy of the job's `gromacs/` folder at a path with no spaces
or parentheses (the original download path has both, which breaks shell quoting). `run_md.sh`
there is a bash port of CHARMM-GUI's csh README with pre-flight checks and restartability:

```bash
cd 03_Molecular_Dynamics/md_run && bash run_md.sh check
```

Running off `/mnt/c` goes through WSL's 9p filesystem and is slow. For production, copy the
folder into the WSL filesystem (`cp -r . ~/md`) and run there.

### WebGRO — assessed and rejected

The UAMS **WebGRO "Protein in Water Simulation"** tool was considered as a way to run the
simulation without local compute. It cannot be used for this project, for reasons that are not
a matter of preference:

| | |
|---|---|
| **Ligands are deleted** | Its own submission page: *"any external water … and/or ligands associated with the target protein will be automatically removed before simulation."* That removes chlorthalidone, leaving apo CA7. The primary observable of this study — the Zn–N distance — would not exist |
| Force fields | GROMOS96 43a1 / 54a7, CHARMM27, AMBER99SB-ILDN. **No CHARMM36m, no CGenFF** — so the ligand parameters generated in job 8701920721 could not be used even if the ligand survived |
| Water model | SPC or TIP4P only. **No TIP3P**, which is what CHARMM36m is parameterised with |
| Zinc | no stated support for metal ions; treatment unknown |
| Length | 25 ns maximum |
| Analysis | RMSD, RMSF, Rg, SASA, H-bonds — no ligand contacts, no metal–ligand distance |

The site's front page does describe simulating proteins *"alone or in complex with ligands"*,
which contradicts the submission page. Even taking the more generous reading, the force-field
and water-model options alone rule it out: using WebGRO would discard the CGenFF ligand
parameters, the CHARMM36m protein force field, the verified histidine tautomers and the
protonation work, and rebuild a different system from scratch — a **larger** rebuild than
fixing the ligand charge in CHARMM-GUI, not a smaller one.

### What to measure

| Observable | Question it answers |
|---|---|
| **Zn–N(sulfonamide) distance** | **the primary observable.** Does the coordination survive under a non-bonded zinc model? |
| Zn–His NE2/ND1 distances (×3) | does the metal site itself hold together, independent of the ligand? |
| Ligand heavy-atom RMSD (protein-fitted) | does the pose stay put, or does it rearrange? |
| Protein backbone RMSD | is the protein stable, or is the whole simulation drifting? |
| Per-residue RMSF | which regions are flexible; is the active site rigid? |
| Radius of gyration | does the fold stay compact? |
| Thr199 H-bond occupancy | is the canonical CA sulfonamide contact maintained? |
| Contact frequency: Trp5, Asn62, His64, Ser65, Gln67, Gln92, Val121, Leu198, Thr200 | does the measured docking contact shell persist? |

MDAnalysis 2.10, mdtraj 1.11 and ProLIF 2.2 are already installed — enough for all of the
above.

---

## 12. Wording — what this stage may and may not claim

**Describe the work as:**

> a molecular-dynamics evaluation of the structural stability of the docked CA7–chlorthalidone
> complex

**Never write:**

| ❌ Do not write | ✅ Write instead |
|---|---|
| "MD proves chlorthalidone binds CA7" | "the docked binding mode remained stable over 100 ns under a non-bonded zinc model" |
| "MD proves chlorthalidone inhibits CA7" | "the simulation tests the structural persistence of the predicted pose; it measures no inhibition" |
| "the binding free energy is …" | nothing — no free energy was calculated |
| "the Zn coordination is accurately modelled" | "Zn²⁺ was modelled as a non-bonded ion; the coordination geometry is an outcome of the simulation, not a constraint, and is subject to the limitations in §6" |
| "chlorthalidone is a novel CA7 inhibitor" | "chlorthalidone is a known carbonic-anhydrase inhibitor; recovering it is a coherence result, not a discovery" |
| "inhibiting CA7 treats colorectal cancer" | "CA7 is **down-regulated** in colorectal tumour; this work characterises the site as a biomarker / isoform-selectivity question" |

Carried forward from the docking stage and still true here:

- Chlorthalidone is the **selected docking candidate** — not a hit, not the best binder, not a
  drug.
- The J8I redocking validation was **partial**: the zinc-binding head group was reproduced
  (0.785 Å), the flexible tail was not (5.297 Å), and the conventional ≤ 2 Å whole-ligand
  criterion was **not met**. MD does not repair this. The starting pose is a prediction from a
  partially validated protocol, and the report must keep saying so.
- The docking score (−30.906) is a scoring-function value, not a binding affinity.
- The simulation is of **(R)**-chlorthalidone; the drug is a racemate (§5).

---

## 13. What CHARMM-GUI is actually doing — the short version

```
  your PDB                       coordinates: where every atom is.
      │                          No chemistry: no bonds, no charges, no force field.
      ▼
  protein + ligand recognised    CHARMM-GUI splits the file into things it knows
      │                          (amino acids, Zn²⁺) and things it doesn't (chlorthalidone).
      ▼
  CGenFF parameterises the       Every atom gets a TYPE and a CHARGE; every bond, angle
  ligand                         and dihedral gets a stiffness and a preferred value.
      │                          Assigned by analogy to known molecules — the PENALTY is
      │                          CGenFF telling you how good that analogy was (§9).
      ▼
  force fields combined          CHARMM36m (protein) + CGenFF (ligand) + ion parameters (Zn²⁺).
      │                          Now every atom has a mass, a charge and a rule for
      │                          interacting with every other atom. This is the physics.
      ▼
  add water                      A protein in vacuum is not a protein. Water screens charges,
      │                          drives the hydrophobic effect and holds the fold together.
      ▼
  add ions                       0.15 M NaCl ≈ physiological. Net charge must be zero, because
      │                          PME electrostatics on a charged periodic cell is unphysical.
      ▼
  periodic box                   The box tiles infinitely, so molecules at the edge see
      │                          neighbours instead of vacuum. No surface artefacts.
      ▼
  ENERGY MINIMISATION            Walk downhill in energy to remove bad contacts and clashes
      │                          created by placing waters geometrically. Temperature = 0;
      │                          nothing moves dynamically yet.
      ▼
  HEATING                        Assign velocities, warm 0 → 310 K. Structure restrained so
      │                          the added kinetic energy doesn't tear it apart.
      ▼
  NVT EQUILIBRATION              Fixed volume, fixed temperature. Solvent relaxes around the
      │                          restrained solute; the thermostat settles.
      ▼
  NPT EQUILIBRATION              Now pressure is controlled too, so the BOX can change size and
      │                          the system finds its correct density (~1.00 g/cm³).
      │                          Restraints released in steps. This is the last preparation step.
      ▼
  PRODUCTION MD                  Restraints off, nothing held. Integrate Newton's equations at
      │                          2 fs per step, 100 ns = 50 million steps. THIS is the data.
      ▼
  TRAJECTORY                     A film of the complex: every atom's position, thousands of
      │                          frames. Nothing has been concluded yet.
      ▼
  ANALYSIS                       RMSD (did it move?) · RMSF (which parts moved?) · Rg (did it
                                 stay folded?) · contacts (did the interactions persist?) ·
                                 Zn–N distance (did the coordination survive?)
```

**The one-line version:** CHARMM-GUI turns a picture of a molecule into a physical model of a
molecule, puts it in water, and hands you the instructions to let Newton's equations run.

---

## 14. Final paths

All relative to `03_Molecular_Dynamics\`.

```
MD STARTING STRUCTURE  CA7_chlorthalidone_MD_start.pdb                 ✅ built + verified
CHARMM-GUI UPLOAD      CA7_chlorthalidone_CHARMMGUI_upload.pdb         ✅ built + verified
LIGAND FOR CGenFF      chlorthalidone_docked_anionic.mol2              ✅ built + verified
LIGAND (SDF)           chlorthalidone_docked_anionic.sdf               ✅ built + verified
PYMOL SESSION          CA7_chlorthalidone_MD_start.pse                 ✅ built
VERIFICATION LOG       md_start_verification.csv                       ✅ 19/19 passed
CHECKLIST              MD_PREPARATION_CHECKLIST.md                     ✅ written

CHARMM-GUI LOG         CHARMMGUI_RECORD.md                             ✅ jobs, failures, fixes

LIGAND TOPOLOGY        charmm-gui/8701920721…/lig/lig.rtf, lig_g.rtf   ✅ generated in-run
LIGAND PARAMETERS      charmm-gui/8701920721…/lig/lig.prm              ✅ generated in-run
PSF                    charmm-gui/8701920721…/step1_pdbreader.psf      ✅ PDB reader passed
COORDINATE FILE        charmm-gui/8701920721…/step1_pdbreader.crd/.pdb ✅
CHARMM-GUI JOB ID      8701920721   Solution Builder — live            ✅
                       8701713951   Ligand Reader — SUPERSEDED

MINIMISATION INPUT     ⏳ pending — generated at the end of Solution Builder; spec in §10
EQUILIBRATION INPUTS   ⏳ pending — same
PRODUCTION INPUT       ⏳ pending — same
CGenFF PENALTIES       ⏳ still unrecorded — required by D-L17 (CHARMMGUI_RECORD.md §7)
```

> The ligand topology and parameters actually in use were generated **inside job 8701920721**.
> The `lig.rtf`/`lig.prm` downloaded from job 8701713951 were **not** used — an atom-naming
> mismatch between them and the coordinate file caused the first build to fail. They must not
> be cited as the parameters of this system. See `CHARMMGUI_RECORD.md` §§2–3.

**Upload first:** `chlorthalidone_docked_anionic.mol2` → **Ligand Reader & Modeler**.
**Upload second:** `CA7_chlorthalidone_CHARMMGUI_upload.pdb` → **Solution Builder**,
with the `.str` from the first step.
