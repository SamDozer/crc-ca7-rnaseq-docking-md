# CHARMM-GUI record — CA7 + Zn²⁺ + chlorthalidone

Running log of the CHARMM-GUI session: what was run, what failed, why it failed, and how it
was fixed. Same rule as `DOCKING_RECORD.md` — failed attempts stay in.

**Provenance note.** Everything in §§1–4 is reconstructed from the operator's account of the
web session. Items marked ⚠️ **unverified** have not been checked against downloaded files.
They become verified when the tarballs are placed in `charmm-gui/` and checked (§6).

| | |
|---|---|
| Date | 2026-08-18 |
| Operator | Hossam (CHARMM-GUI account holder) |
| Starting structures | `CA7_chlorthalidone_CHARMMGUI_upload.pdb`, `chlorthalidone_docked_anionic.mol2` |
| Ligand Reader job | **8701713951** — completed, then **superseded** (§3) |
| Solution Builder job (failed) | first attempt — no ID retained |
| Solution Builder job (current) | **8701920721** — built cleanly, but ⛔ **BLOCKED, see §9** |
| Engine inputs generated | GROMACS **and** OpenMM (both present in the download) |
| Status | ⛔ **do not run** — the ligand came back neutral. §9 |

---

## 1. Stage 1 — Ligand Reader & Modeler (job 8701713951)

Uploaded `chlorthalidone_docked_anionic.mol2`.

**Messages seen, and what they actually mean.** All three were expected, and none is an error:

| Message | What it means |
|---|---|
| "No exact residue in CHARMM forcefield." | CHARMM has no built-in topology for chlorthalidone. Correct — it is a custom ligand, which is the entire reason CGenFF exists. |
| "No isomer in CHARMM forcefield." | No stereoisomer of it either. |
| "No residue in CHARMM forcefield." (under other protonation states) | Not present in any protonation state. Also expected. |

Settings used:

- residue name **`LIG`**
- **"Guess bond orders from connectivity" left OFF** — correct as far as it goes. The mol2 does
  carry explicit bond orders.
  > **⚠️ But it does NOT carry the formal charge**, and that assumption is what broke this
  > build. MOL2 has no formal-charge field; its charge column is a *partial* charge. See §9.

Output: `download.tgz` containing `ligandrm.inp/.out/.pdb/.crd/.psf` and `lig.rtf`,
`lig_g.rtf`, `lig.prm`. Single-point CHARMM energy finite → parameterisation completed.

> **CGenFF penalties: now recorded** — param 45.0, charge 37.7, both on the carbinolamine
> centre. See §7. Limitation **D-L17** is answered.

---

## 2. Stage 2, first attempt — FAILED at the PDB reader

Uploaded `CA7_chlorthalidone_CHARMMGUI_upload.pdb`. Recognition was correct:

- Protein chain **A**
- Hetero **ZN**
- Hetero **LIG**

All three selected. Protonation set as in §5. The externally generated `lig.rtf` / `lig.prm`
from job 8701713951 were supplied as user topology/parameters.

**Result: `CHARMM was terminated abnormally.`**

```
Attempt to construct a hydrogen forming an angle with the unknown atom HETB 1 LIG S
4 COORDINATES ARE STILL UNDEFINED
```

### Diagnosis — an atom-naming mismatch, not a chemistry problem

Comparing the ligand atom names in the Solution Builder PDB against those in `ligandrm.pdb`:

| Solution Builder PDB (from our mol2) | `ligandrm.pdb` (Ligand Reader output) |
|---|---|
| `CL1`, `C1`, `N1`, `O1`, **`S1`**, `C2`, `N2`, `O2`, … | **`CL`**, `C1`, `N1`, `O1`, `C2`, `N2`, `O2`, …, **`LP1`**, **`S`**, `H1`…`H11` |

Ligand Reader & Modeler had **renamed and reordered** the atoms when it built the topology.
The topology therefore described an atom called `S`, while the coordinate file contained an
atom called `S1`. CHARMM matches topology to coordinates **by atom name**, so the sulfur had no
coordinates, and every hydrogen that depends on the sulfur's position could not be built either
— hence "4 coordinates are still undefined".

Two things worth noticing in that comparison:

- **`LP1` is a lone pair**, not a real atom. CGenFF places a massless virtual site on halogens
  to represent the chlorine σ-hole. Expect the ligand to appear with **more particles than 32**
  in the PSF. This is normal and is not an error. ⚠️ *unverified — confirm in the PSF (§6).*
- The mismatch was a **bookkeeping** failure. Nothing was wrong with the chemistry, the
  protonation state, the pose or the upload files.

**What was explicitly NOT done to fix it:** no atom was renamed by hand, no dummy atom was
added, no coordinate was invented. Any of those would have produced a system that builds
cleanly and means nothing.

---

## 3. The fix — let Solution Builder generate the topology itself

Solution Builder was restarted, and in the `LIG` section:

- ✅ **"Use CHARMM General Force Field to generate CHARMM top & par files"**
- ✅ **"MOL2 file uploaded from"** → the *same* `chlorthalidone_docked_anionic.mol2`

**Why this works.** When Solution Builder runs CGenFF itself, it generates the topology and the
coordinates in one pass, from one chemical representation, so the atom names in the RTF are by
construction the names in the PDB it is about to read. Uploading an externally generated RTF
asks two independent CHARMM-GUI modules to agree on a naming convention neither was told about.

**Consequence for the record:** the ligand parameters actually used are the ones generated
*inside job 8701920721*, **not** the files downloaded from job 8701713951. Job 8701713951 is
retained as history; its `lig.rtf`/`lig.prm` must not be cited as the parameters used.

---

## 4. Stage 2, successful run — job **8701920721** ✅

Output contained:

```
CA7_CHLORTHALIDONE_CHARMMGUI_UPLOAD.pdb          original upload
ca7_chlorthalidone_charmmgui_upload_proa.pdb     protein chain A
ca7_chlorthalidone_charmmgui_upload_heta.pdb     Zn²⁺
ca7_chlorthalidone_charmmgui_upload_hetb.pdb     chlorthalidone
step1_pdbreader.inp / .out / .pdb / .crd / .psf
lig/lig.rtf   lig/lig_g.rtf   lig/lig.prm        generated in-run by CGenFF
```

- no abnormal termination
- no undefined sulfur
- no hydrogen-building failure
- single-point CHARMM energy **584.14473**

> **On that energy being positive:** this is expected and is not a warning sign. It is a
> single-point evaluation of an unminimised structure with no solvent — internal strain from
> hydrogens placed at idealised geometry dominates. Minimisation is the next stage and exists
> precisely to remove it. What matters here is that the number is **finite**: a nonsensical
> geometry gives `NaN` or an enormous value.

---

## 5. Chemistry decisions locked in at the PDB reader stage

### Histidine tautomers — the one protonation choice that actually matters

CHARMM has no metal-coordinating histidine type, so the tautomer decides which nitrogen faces
the zinc. `HSD` = proton on ND1 (NE2 lone pair free). `HSE` = proton on NE2 (ND1 free).

| Residue | Coordinating atom, measured in the starting structure | Required tautomer | Set to | |
|---|---|---|---|---|
| His94 | **NE2**, 1.997 Å | H on ND1 → NE2 free | `HSD` | ✅ correct |
| His96 | **NE2**, 2.032 Å | H on ND1 → NE2 free | `HSD` | ✅ correct |
| His119 | **ND1**, 2.030 Å | H on NE2 → ND1 free | `HSE` | ✅ correct |

Each choice places the hydrogen on the nitrogen *not* pointing at the metal. Distances are from
`md_start_verification.csv`; PDB 8Q3U numbering (UniProt P43166: His96, His98, His121).

### Other protonation

- **`GLU106 → GLUP` and `ASP10 → ASPP` removed.** `GLUP`/`ASPP` are the neutral *protonated*
  forms. At pH 7 both residues are ionised, which is the standard choice and the CHARMM-GUI
  default. Glu106 is part of the conserved His94–Glu106–Thr199 network of the carbonic-anhydrase
  active site and is conventionally modelled ionised; that is an assumption, and it is recorded
  here as one.
- **The ligand was not put through generic pH-based (de)protonation.** It stays as supplied:
  deprotonated primary sulfonamide, net **−1**. This is the species the docking established as
  the binder (`DOCKING_RECORD.md` §12B) and the only one that can coordinate zinc.

### Zinc

Real Zn²⁺ retained, no TZ pseudo-atom, no AutoDock types or charges anywhere in the pipeline.
It will be modelled as a **non-bonded ion** — see `README_MD.md` §6 and limitation **D-L14**.
That limitation is unchanged by anything on this page and must still appear in the report.

---

## 6. Current position — Solvator and PBC

### Solvator settings

| Setting | Value |
|---|---|
| Waterbox type | Rectangular |
| Edge distance | 10.0 Å |
| Include ions | ON |
| Ion placing method | Monte-Carlo |
| Concentration | 0.15 M |
| Salt | CHARMM-GUI offered **KCl** by default → **must be NaCl** |

⚠️ **Unverified: whether the KCl → NaCl change was actually applied before solvating.** This is
the single most important thing to confirm, and it cannot be confirmed from the interface after
the fact — it has to be read out of the built files. **In CHARMM the ion residue names are
`SOD` (Na⁺), `CLA` (Cl⁻) and `POT` (K⁺).** So the check is:

```bash
grep -c POT step3_pbcsetup.pdb
```

`0` means NaCl was used. Anything else means the box was built with potassium and the solvation
step must be redone. There is no other reliable way to tell.

### PBC / PME

Operator has clicked through PBC setup with **"generate grid information for PME FFT
automatically"** enabled. This lets CHARMM-GUI pick FFT grid dimensions matched to the box —
the right choice; hand-picked grids are a common source of avoidable errors.

### Not yet done

- final input generation (force field, engine, temperature)
- minimisation
- heating
- NVT equilibration
- NPT equilibration
- production MD

---

## 7. Still outstanding

| # | Item | Why it matters |
|---|---|---|
| 1 | **CGenFF penalty scores not recorded** | Required by **D-L17**. The anionic sulfonamide is the group the whole binding mode rests on and the group most likely to be poorly parameterised. Find them with `grep -i penalty lig/lig.prm lig/lig.rtf` |
| 2 | ~~Salt identity~~ | ✅ **verified NaCl** — `POT 0`, `SOD 34`, `CLA 35` |
| 3 | ~~Ion near the active site~~ | ✅ **verified clear** — nearest ion 20.25 Å from Zn²⁺ |
| 4 | ~~Built system numbers~~ | ✅ **recorded** — see the table below |
| 5 | ~~Tarballs archived~~ | ✅ both unpacked under `03_Molecular_Dynamics/` |
| 6 | ⛔ **Ligand is neutral in the built system** | **§9 — this blocks everything** |

### Built system as actually delivered (job 8701920721)

| Quantity | Built | Pre-build estimate | |
|---|---|---|---|
| Box | **76.0 × 76.0 × 76.0 Å** (cubic) | 66 × 79 × 63 Å | +22 % volume — CHARMM-GUI squared it off; harmless, just slower |
| Waters (TIP3) | **12,379** | ≈ 9,900 | +25 % |
| Na⁺ / Cl⁻ | **34 / 35** | ≈ 26 / 26 | the unequal counts are the symptom in §9 |
| Total atoms | **41,273** | ≈ 33,854 | +22 % |
| Zn²⁺ | 1, residue `ZN2`, type `ZN`, charge **+2.0** | non-bonded ion, as expected (D-L14) | ✅ |
| Ligand | 33 real atoms + 1 `LP1` virtual site | 32 real + 1 LP | ⛔ one hydrogen too many |

The `LP1` lone pair is confirmed as expected: `LONEPAIR COLI LP1 CL C4 DIST 1.6400 SCAL 0.0` —
a massless site on the chlorine σ-hole. Not an error.

### CGenFF penalties — recorded, satisfying D-L17

`RESI LIG  ! param penalty= 45.000 ; charge penalty= 37.727`

| Penalty | Where | CGenFF's own reading |
|---|---|---|
| **45.0** (parameter) | angles/dihedrals around `CG3C50–NG2R53–OG311` — the **carbinolamine** carbon bearing both OH and the lactam N | 10–50 = "some basic validation is recommended" |
| **37.7** (charge) | **N1**, the lactam nitrogen | same band |
| **36.8** (charge) | **C7**, the carbinolamine carbon | same band |
| 28.0 | `SG3O2–CG2R61–CG2R61–CLGR1` — sulfonyl/chlorine ring torsion | |
| 23.5 | **O2**, the tertiary hydroxyl | |

**Nothing exceeds 50**, so no parameter is in CGenFF's "poor analogy, mandate extensive
optimisation" band. But the highest penalties cluster on the **carbinolamine centre**, which is
the unusual part of this molecule, and they sit squarely in the "validate before trusting"
band. This must appear in the report — it is limitation **D-L17**, and it is now answered with
numbers rather than left open.

---

## 8. Checks to run on the downloaded system, before any dynamics

Run these on the final Solution Builder tarball. Each one catches a real, known failure mode.

| Check | Command / method | Pass condition |
|---|---|---|
| Salt is sodium, not potassium | `grep -c POT step3_pbcsetup.pdb` | `0` |
| Ligand survived into the PSF | `grep -c LIG step1_pdbreader.psf` | non-zero |
| Zinc present | `grep ZN2 step1_pdbreader.psf` | one entry |
| Ligand net charge is −1 | sum the charge column of the LIG atoms in the PSF | −1.000 ± 0.001 |
| System is neutral | sum all PSF charges | ≈ 0 |
| **No ion parked in the active site** | min distance from Zn²⁺ to any `SOD`/`CLA` | **> 6 Å** |
| Zn–N(ligand) survived solvation | measure in `step3_pbcsetup.pdb` | ≈ 1.9–2.0 Å |
| Zn–His distances survived | measure the three | ≈ 2.0–2.1 Å |
| Ligand has an extra `LP` site | inspect the LIG block in the PSF | present = normal (§2) |

The active-site ion check is the least obvious and the most worth doing. Monte-Carlo ion
placement only avoids overlap; it does not know that a chloride sitting next to a catalytic
Zn²⁺ is chemically absurd. If one lands there, re-run the solvation step — do not delete the
ion by hand, which would leave the system charged.

---

## 9. ⛔ BLOCKER FOUND IN THE BUILT SYSTEM — the ligand came back NEUTRAL

Found by `scripts/04_verify_charmmgui_system.py` on the downloaded job 8701920721, before any
dynamics was run. **Do not run this system.**

### The finding

```
lig/lig.rtf:
    RESI LIG            0.000        ← should be -1.000
    ATOM N2     NG321  -0.814        ← NG321 = neutral sp3 amine
    BOND N2   H10
    BOND N2   H11                    ← a SECOND hydrogen on the sulfonamide N
```

CGenFF rebuilt the sulfonamide as the **neutral R–SO₂–NH₂**. Independent confirmation from
three directions:

| Evidence | Value | Should be |
|---|---|---|
| `RESI LIG` total charge | **0.000** | −1.000 |
| Ligand real atoms in the PSF | **33** (22 heavy + **11** H) | 32 (22 heavy + 10 H) |
| Solute charge (protein −1, Zn +2, ligand) | **+1.000** | 0.000 |
| Ions added | 34 Na⁺ / **35** Cl⁻ | equal counts |

The extra chloride is CHARMM-GUI faithfully neutralising a system that should not have needed
it — the clearest possible sign that the ligand charge is wrong.

**Reproducible, not a fluke:** job 8701713951 (Ligand Reader) produced exactly the same
`RESI lig 0.000` / `NG321` / two hydrogens. Both jobs were fed the same mol2.

### Root cause — the handoff format, and it is my error

**MOL2 cannot express a formal charge.** Its charge column is a *partial* charge (ours were
Gasteiger, and they did sum to −1.0000, which is what made the file look correct). There is no
field in the atom block that says "this nitrogen carries a −1 formal charge". What CGenFF saw
was a nitrogen bonded to one sulfur and one hydrogen — an under-valent neutral amine — so it
completed the valence with a second hydrogen.

`README_MD.md` §1 justified choosing mol2 as the handoff format because it "carries bonds,
hydrogens and charge". The first two are true; the third is not, and that sentence is the
origin of this failure.

**The SDF written alongside it does carry the charge:**

```
M  CHG  1  22  -1
```

That line is the formal-charge record MOL2 has no equivalent of. The right file was sitting in
the folder the whole time.

### What is NOT wrong

Worth stating, because it limits how much has to be redone:

- the docked geometry survived intact — Zn–N still **1.927 Å**, identical to the docked pose
- the three histidine tautomers are correct and coordinating (HSD94 1.998, HSD96 2.032,
  HSE119 2.030 Å)
- the salt is NaCl, not KCl (POT = 0) — that change did get applied
- no ion was parked near the zinc (nearest 20.25 Å) or the ligand (16.77 Å)
- the whole system is electroneutral and the PSF is internally consistent

Only the **ligand topology** is wrong. The coordinates, the protein setup and the solvation are
all sound, which is why this is a rebuild of one stage rather than of the project.

### Why it cannot be waved through

The neutral NH₂ is not the species that binds. The entire docking result rests on the
sulfonamidate anion coordinating Zn²⁺ — the 2 × 2 control experiment in `DOCKING_RECORD.md`
§12B showed the neutral ligand failing under **both** scoring functions. Running MD on the
neutral form would put a neutral amine next to an unshielded +2 point charge with none of the
electrostatic attraction that holds the real complex together. The ligand would very likely
drift, and "the pose was unstable" would then be an artefact of the protonation state rather
than a result — the most misleading possible outcome.

This is the same class of failure as the Dockey incident (`DOCKING_RECORD.md` §12A, run 5):
a tool silently re-preparing the anionic ligand as neutral, caught only by auditing the file
the program actually used rather than the file that was handed to it.

### Fix to try first

Re-run **Ligand Reader & Modeler** with the protonation state expressed in a format that can
carry it, and check the resulting `RESI LIG` line before doing anything else:

- **SMILES input** (unambiguous, always supported):
  ```
  [NH-]S(=O)(=O)c1cc([C@]2(O)NC(=O)c3ccccc32)ccc1Cl
  ```
- or **upload `chlorthalidone_docked_anionic.sdf`** if SDF is offered in the format list.

**Pass condition: `RESI LIG   -1.000`.** Anything else and CGenFF has neutralised it again.

If CGenFF will not produce an anionic sulfonamide — which is a real possibility, since CGenFF
has no dedicated atom type for a sulfonamidate nitrogen — then this becomes a documented
decision, not a workaround. The options and their costs are in §10.

---

## 10. If CGenFF refuses the anion — the options, and what each one costs

**Do not pick one silently.** Whichever is chosen goes in the report as a stated decision.

| | Option | Honest assessment |
|---|---|---|
| **A** | **Simulate the neutral ligand**, and reframe what the MD tests | Uses only standard, validated parameters; invents nothing. But it simulates a species the docking showed does not bind. The zinc contact will probably not survive, and that outcome would say nothing about chlorthalidone. Must be declared **before** the run, so a collapse cannot later be reported as a finding |
| **B** | **Hand-edit the topology** to the anion — delete H11, retype N2, redistribute charges to sum to −1 | This is inventing parameters, which this project has refused to do everywhere else (see the zinc, D-L14). CGenFF already reports a **charge penalty of 37.7 on N1 and a parameter penalty of 45** for this molecule; layering hand-made charges on top is not defensible without QM validation. Only acceptable if taken from a **citable published parameter set** for an anionic aryl sulfonamide |
| **C** | **Run both**, neutral and anionic, as a two-condition comparison | Scientifically the strongest — it turns the problem into the experiment. Costs twice the compute and still needs option B's parameters for the anionic arm |

**Recommendation for a project at this level: try the SMILES/SDF route first (§9). If it
works, nothing else is needed.** If it does not, take **option A** and state the limitation
plainly — an honest weaker result beats a stronger one built on parameters nobody can defend.

---

## 11. THE REBUILD — charge fixed, but a new and larger parameter problem

The blocker in §9 was fixed by rebuilding with a format that carries the formal charge.

| | |
|---|---|
| New Ligand Reader job | **8707215842** |
| New Solution Builder job | **8707261082** ← **this is now the live system** |
| Superseded | 8701713951, 8701920721 — data deleted, record kept |

### The charge is fixed — verified, 12/13 checks pass

```
RESI LIG           -1.000        ← was 0.000
ATOM N2     NG2D1  -0.576        ← was NG321
BOND N2   H10                    ← one hydrogen, was two
```

| Check | Old (neutral) | **New (anionic)** |
|---|---|---|
| `RESI LIG` charge | 0.000 ❌ | **−1.000** ✅ |
| Ligand real atoms | 33 ❌ | **32** (22 heavy + 10 H) ✅ |
| Solute charge | +1.000 ❌ | **0.000** ✅ |
| Na⁺ / Cl⁻ | 34 / **35** ❌ | **34 / 34** ✅ |
| Total atoms | 41,273 | 41,271 |
| Zn – ligand N | 1.927 Å | **1.927 Å** ✅ |
| Zn–His | 1.998 / 2.032 / 2.030 Å | **1.996 / 2.032 / 2.030 Å** ✅ |
| Nearest ion to Zn | 20.25 Å | **22.14 Å** ✅ |
| Salt | NaCl | **NaCl** (`POT 0`) ✅ |

The equal 34/34 ion counts are the confirmation that matters: with a correctly −1 ligand the
solute is neutral and CHARMM-GUI no longer needs a compensating chloride.

### ⚠️ But CGenFF now types the group as a SULFOXIMINE, and the penalties tripled

```
RESI lig  -1.000 ! param penalty= 156.500 ; charge penalty= 110.012
ATOM S   SG3O1  0.793 ! 109.308  ! typer WARNING: sulfoximine not explicitly supported
ATOM N2  NG2D1 -0.576 ! 110.012
```

| | Old build (neutral) | **New build (anionic)** | CGenFF's own scale |
|---|---|---|---|
| param penalty | 45.0 | **156.5** | >50 = *"poor analogy … mandate extensive validation/optimization"* |
| charge penalty | 37.7 | **110.0** | same |
| Sulfur type | `SG3O2` (sulfonyl) | **`SG3O1`** (sulfoxide-like) | |
| Sulfonamide N type | `NG321` (sp3 amine, 2 H) | **`NG2D1`** (**sp2, doubly bonded**) | |
| Typer warning | none | **"sulfoximine not explicitly supported"** | |

**What this means.** CGenFF has no atom type for a sulfonamidate anion (R–SO₂–NH⁻). Given
`[NH-]` bonded to a sulfonyl sulfur, its typer fell back on the nearest thing it knows — a
**sulfoximine**, R–S(=O)(=O)=NH, with an **S=N double bond and an sp2 nitrogen**. The worst
offenders are all in that group:

| Penalty | Term | Borrowed from |
|---|---|---|
| **156.5** | `HGP1–NG2D1–SG3O1–*` dihedrals (×11) | `CG2N2 NG2D1 SG3O2` — an **amidinium** analogy |
| **129.0** | `SG3O1–NG2D1–HGP1` angle | `CG2R61 NG2D1 HGP1` — an **aryl imine** analogy |
| **110.0** | charge on **N2**, the zinc-coordinating nitrogen | |
| 109.3 | charge on **S** | |

So the ligand's **internal geometry around the zinc-binding group is described by imine and
amidine analogies**: the S–N bond will be held short and stiff, and the nitrogen planar.

### This is a trade-off, not a clean win — stated plainly

Neither build is right. The old one had acceptable parameters for **the wrong molecule**; the
new one has the **right molecule** with poor parameters.

**Recommendation: use the anionic build (8707261082), and report the penalties prominently.**

Reasoning: the quantity that dominates the zinc interaction is the **net charge and the charge
on the coordinating nitrogen**, and those are now right — Zn²⁺ is a non-bonded ion (**D-L14**),
so its interaction with the ligand is electrostatics plus Lennard-Jones, nothing else. A poor
analogy for the *internal* S–N geometry is a smaller error than simulating a chemically
different species that the docking's own 2 × 2 control showed does not bind. But "smaller
error" is not "no error", and a penalty of 156.5 against a threshold of 50 is not something to
mention in a footnote.

**What this costs, and what must go in the report:** the ligand's internal conformation around
the sulfonamide is not trustworthy; any observable that depends on it — S–N geometry, the
orientation of the NH, the precise Zn–N–S angle — carries that uncertainty. The Zn–N *distance*
is comparatively better founded, since it is governed by the non-bonded terms. Recorded as
revised limitation **D-L17**.

**What was NOT done:** the parameters were not hand-edited to reduce the penalty. CGenFF's
assignment stands as generated, exactly as the zinc was left as a plain non-bonded ion rather
than given invented bonded terms. Inventing numbers to make a penalty look better would be the
same error this project has refused throughout.

---

## 12. What may be claimed so far

Nothing about binding. The system has been **built**, not simulated. Job 8701920721 shows that
a chemically consistent CHARMM36m + CGenFF model of the complex can be constructed — it says
nothing whatsoever about whether chlorthalidone binds CA7. All the wording rules in
`README_MD.md` §12 remain in force unchanged.
