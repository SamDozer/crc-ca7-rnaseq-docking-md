# Docking Record — CA7 (human carbonic anhydrase VII), PDB 8Q3U

Running factual log of the structure-based stage of the project. Same convention as the
RNA-seq `ANALYSIS_RECORD.md`: **only things actually observed or produced are recorded.**

Last updated: 2026-08-15 — Stage 1 (receptor preparation) complete and verified.

> **This file is independent of the RNA-seq project.** Nothing in
> `01_RNAseq\` (notebook, scripts, figures, `ANALYSIS_RECORD.md`)
> has been modified.

---

## 0. Where this target came from, and one caveat that must travel with it

CA7 was selected as the primary structural candidate at the end of the RNA-seq analysis. Its
supporting evidence, carried over unchanged:

| Evidence | Value |
|---|---|
| Discovery cohort (GSE50760) | log2FC **−5.06**, FDR **1.4 × 10⁻¹²**, consistent in **6/6** patients |
| Independent cohort (GSE292858) | log2FC **−5.04**, BH < 0.05, consistent in **32/34** patients |
| Structural resources | 11 PDB entries, **10 with drug-like inhibitors**, best **1.10 Å** |
| ChEMBL | recognised small-molecule target `CHEMBL2326` |

**⚠️ The direction caveat, restated because it governs how every docking result may be
written up.** CA7 is **DOWN-regulated in tumour** and is reported in the literature as
tumour-suppressive in colorectal tissue. Docking small molecules into CA7 therefore **cannot**
be presented as "inhibit this to treat colorectal cancer" — that is pharmacologically
backwards. The two defensible framings agreed earlier remain:

1. **Structural characterisation of a validated biomarker** — describing the active site of a
   protein now shown in two independent cohorts to be lost in tumour; or
2. **A carbonic-anhydrase isoform-selectivity study** — CA9 and CA12 are the tumour-associated,
   up-regulated CAs and are validated cancer targets, while CA7, CA4 and CA2 are off-targets
   whose inhibition drives side effects. Asking which compounds bind CA9/CA12 but **avoid**
   CA7 is a real and answerable question.

**A docking score is a hypothesis about a pose, never evidence of binding, potency or
therapeutic effect.**

---

## 1. Structure selected

| Item | Value | Source |
|---|---|---|
| PDB ID | **8Q3U** | RCSB |
| Title | Crystal structure of a fentanyl derivative in complex with human CA VII | RCSB |
| Method | X-ray diffraction | RCSB |
| Resolution | **1.10 Å** | RCSB |
| Deposited | 2023-04-08; released 2023-09-20 | RCSB |
| Polymer entities | 1 (chain A) | RCSB |
| Non-polymer entities | 3 — **ZN**, **J8I**, **GOL** | RCSB |
| Deposited non-H atoms | 2,358 | RCSB |
| Deposited H atoms | **2,101** | RCSB |
| Deposited solvent atoms | 171 | RCSB |
| Reference sequence | UniProt **P43166** (CA7), 264 aa | UniProt |

**Why 1.10 Å matters here:** at this resolution **hydrogens are experimentally modelled**
(2,101 of them). This is unusual and it explains two things seen later — the total atom count,
and why the zinc-neighbour list contains H atoms.

**Ligand J8I** = *N*-phenyl-*N*-[1-[2-(4-sulfamoylphenyl)ethyl]piperidin-4-yl]propanamide,
MW ≈ 415.5 Da — a benzenesulfonamide, i.e. the classic carbonic-anhydrase inhibitor
pharmacophore. It is retained in the untouched reference object and will be the redocking
control.

---

## 2. Software used at this stage

| Tool | Role | Status |
|---|---|---|
| **PyMOL 3.1.6.1** (Incentive) | structural cleanup, inspection, all 3D figures, PyMOL sessions | used throughout |
| **MGLTools / AutoDockTools 1.5.7** | manual PDBQT preparation of receptor and J8I (Workflow A, §2B) | used |
| **Dockey v1.0.5** (win64) | GUI workflow manager; ran the plain-Vina redocking attempts (runs 1–5) | used, then bypassed |
| **AutoDock Vina 1.2.7** | docking engine; also runs AD4 scoring via `--scoring ad4 --maps` | used |
| **AutoGrid 4.2.6** | builds the AD4Zn affinity maps | used |
| **AutoDock4Zn** (`AD4Zn.dat`, `zinc_pseudo.py`, `prepare_gpf4zn.py`) | zinc force field, TZ pseudo-atom, grid parameter file | used |
| **RDKit 2026.03.3** | SMILES → 3D, SMARTS classification (Workflow B, §2B) | used |
| **Meeko 0.7.1** | PDBQT preparation of the 20 screening ligands (Workflow B) | used |
| **PLIP** | intended for the 2D interaction diagram | **installed but FAILED** — its Open Babel build lacks InChI support |
| **matplotlib / numpy** | all 2D figures and analysis | used |

**Why Dockey was ultimately bypassed:** it re-prepares ligands from its own internal
project database, which silently discarded an edited input file (§12A, run 5). Every
subsequent docking was launched by calling Vina directly so the file supplied is
provably the file docked.

### ⚠️ Environment problem found: `python` does not point to Python 3

Checked on 2026-08-15. `python` on this machine currently resolves to:

```
1st on PATH   C:\Program Files (x86)\MGLTools-1.5.7\python.exe      -> Python 2.7.11
              AppData\Local\Programs\Python\Python311\python.exe -> 3.11.9
              AppData\Local\Microsoft\WindowsApps\python.exe
              AppData\Local\Programs\Python\Python313\python.exe -> 3.13.1
```

**MGLTools ships its own Python 2.7 and has placed it first on PATH**, so a bare `python` or
`pip` command runs Python 2.7.11. This was found the hard way: the verification script above
failed with `SyntaxError` on an f-string until it was run with an explicit interpreter path.

**Why this matters for the next stage.** Meeko is a modern Python 3 package. Running
`pip install meeko` with the current PATH would install into (or fail against) Python 2.7 and
produce confusing errors that look like Meeko being broken.

**Workarounds, in order of preference:**

1. Use the **`py` launcher**, which ignores PATH order: `py -3.11 -m pip install meeko`
2. Call the interpreter explicitly:
   `"AppData\Local\Programs\Python\Python311\python.exe" -m pip install meeko`
3. Only if needed, reorder PATH so Python 3.11 precedes MGLTools.

Do **not** uninstall MGLTools to fix this — Dockey may call it for receptor preparation. Two
Python installations coexisting is fine; the issue is only which one a bare `python` resolves
to. Python 3.11.9 and 3.13.1 are both present; **3.11 is the safer choice** for Meeko and
AutoDock tooling, as the newest release often lags in wheel availability for scientific
packages.

**Why preparation tooling is needed at all.** A PDB file carries coordinates and residue
identity. Docking additionally needs: hydrogens (and which are polar), partial charges,
AutoDock atom types, and — for the ligand — which bonds are rotatable. That extra chemistry is
what the `.pdbqt` format holds, and what Meeko generates.

```
PDB  ──(preparation)──►  PDBQT  ──(AutoDock Vina)──►  docked PDBQT
```

---

## 2B. TWO DISTINCT PREPARATION WORKFLOWS — documented separately

This project contains **two different preparation pipelines**, performed by different
people using different software. They must not be conflated in the methods section.

> **Structural preparation ≠ docking-format preparation.** Cleaning a PDB (removing
> ligand, solvent, glycerol) is a *structural* step. Adding hydrogens, assigning
> charges and atom types, and building a torsion tree is a *format* step that turns
> a PDB into a PDBQT. The two are separate, and the record below keeps them separate.

### Workflow A — manual, AutoDockTools GUI (used for the J8I redocking validation)

Performed by the project team in the MGLTools / AutoDockTools graphical interface.

**Receptor `CA7_docking_clean.pdb` → PDBQT**

| Step | Setting used |
|---|---|
| Hydrogens | **Polar hydrogens only** (*not* all hydrogens) |
| Charges | **Kollman charges** |
| Output | `CA7_docking_clean.pdbqt` |

**Verified against the file** (`scripts/26_verify_adt_preparation.py`):

```
source PDB atoms        4,219   (2,073 hydrogens)
PDBQT atoms             2,637
hydrogens retained         491  (type HD)
non-polar H merged       1,582   <- consistent with polar-only
summed partial charge   +15.087  (nearest integer 15, deviation 0.087)
                                 <- near-integer total, as united-atom Kollman gives
atom types              A 216, C 1140, HD 491, N 377, OA 404, SA 8, Zn 1
Zn partial charge        0.000   <- ADT assigns the metal no charge by default
```

**Ligand J8I (residue 302, chain A) → PDBQT**

| Step | Setting used |
|---|---|
| Hydrogens | **All hydrogens added** (*not* polar-only) |
| Torsion tree root | Automatically detected (`Ligand → Torsion Tree → Detect Root`) |
| Torsions | **8 rotatable of 32**, ADT default, **no manual override** |
| Special torsion options | none used (peptide backbone / amide / guanidinium / all-non-rotatable all left off) |
| Output | `J8I_crystal.pdbqt` |

**Reconciling "all hydrogens" with a 2-hydrogen file.** The PDBQT contains only
2 polar hydrogens, which looks contradictory but is not:

```
J8I in 8Q3U            57 atoms  (29 heavy + 28 H)
J8I_crystal.pdbqt      31 atoms  (29 heavy +  2 HD)
non-polar H merged     26
```

AutoDockTools adds all hydrogens first, then **merges non-polar hydrogens into their
parent carbons when writing the PDBQT** (the united-atom convention). Both statements
are true. `TORSDOF 8` and the header `8 active torsions` in the file confirm the
torsion count exactly as described.

**Glycerol check:** 8Q3U contains GOL residues **303 and 304**, 12 atoms total —
matching the description and the 12 atoms removed in PyMOL.

### Workflow B — scripted, RDKit + Meeko (used for the 20-compound screen)

Performed computationally for the screen, because 20 compounds had to be prepared
identically and reproducibly from SMILES.

| Step | Setting used |
|---|---|
| 3D generation | RDKit ETKDGv3, fixed seed `0xC0FFEE` |
| Geometry optimisation | MMFF94, 2000 iterations |
| PDBQT conversion | Meeko 0.7.1, `--rigid_macrocycles` |
| Hydrogens | Meeko default (polar retained, non-polar merged) |
| Charges | Meeko default (Gasteiger-type) |
| Protonation | primary sulfonamides deprotonated (anionic, N typed `NA`); all others neutral |

### The consequence that matters: the two pipelines assign charges differently

| Ligand | Pipeline | Net charge | Expected |
|---|---|---|---|
| J8I original | ADT | **+1.002** | 0 (neutral) |
| J8I anionic variant (used for AD4Zn validation) | ADT + our edit | **+0.457** | −1 |
| acetazolamide | Meeko | **−1.001** | −1 ✅ |
| caffeine | Meeko | **+0.002** | 0 ✅ |

**The ADT-prepared J8I carries a net charge of +1.002, which is not physically
correct for neutral J8I**, and our anionic edit therefore produced +0.457 rather than
−1. The Meeko-prepared screening ligands are correct.

**What this does and does not affect:**

- **Plain-Vina runs (Stage 2): unaffected.** AutoDock Vina has no electrostatic term
  and ignores partial charges entirely.
- **The AD4Zn zinc-anchoring result (Stage 3): unaffected in substance.** The term
  that produces the coordination is `nbp_r_eps 0.25 23.2135 12 6 NA TZ`, a pairwise
  potential keyed on **atom type**, not on charge. The qualitative conclusion — that
  AD4Zn reproduces the Zn–sulfonamide coordination — stands.
- **Absolute AD4 scores: affected.** AD4 scoring does include an electrostatic term.
  **The J8I validation score (−29.53) must therefore NOT be compared numerically with
  the 20 screening compound scores**, which came from a different preparation pipeline
  with correct charges. Recorded as limitation D-L11.

---

## 3. Receptor preparation — what was done

Working object `ca7_docking` was created as a **copy** of `8Q3U`, so the experimental reference
survives untouched. Three components were then removed:

| Step | Command | Atoms removed |
|---|---|---|
| Remove co-crystallised ligand | `remove ca7_docking and resn J8I` | **57** |
| Remove cryoprotectant glycerol | `remove ca7_docking and resn GOL` | **12** |
| Remove crystallographic waters | `remove solvent and ca7_docking` | **171** |

**Why each removal is correct:**
- **J8I** must go, or Vina would be docking into a pocket that already contains the answer.
- **GOL** is a cryoprotectant from the crystallisation buffer, not part of the biological
  receptor.
- **Waters** are removed for this baseline protocol. This is a defensible default, but it *is*
  a modelling choice — see Limitation **D4**.
- **Zn²⁺ was deliberately RETAINED.** It is the catalytic metal of the enzyme; removing it
  would destroy the active site.

### Independent arithmetic verification

The PyMOL counts were checked against the RCSB deposition record, not just taken at face value:

```
RCSB deposited non-H atoms      2,358
RCSB deposited H atoms        + 2,101
                              ───────
expected total                  4,459     ← PyMOL 'create' reported exactly 4,459 ✓

4,459 − 57 (J8I) − 12 (GOL) − 171 (waters) = 4,219
                                              ↑
PyMOL final ca7_docking                     4,219 ✓
```

**Every atom is accounted for.** The cleanup is arithmetically exact against the deposition.

---

## 4. Receptor verification checks — all passed

| Check | Command | Result | Expected | ✓ |
|---|---|---|---|---|
| Total atoms | `count_atoms ca7_docking` | **4,219** | 4,219 | ✓ |
| Chain A only | `count_atoms ca7_docking and chain A` | **4,219** | all | ✓ |
| Nothing outside chain A | `count_atoms ca7_docking and not chain A` | **0** | 0 | ✓ |
| Protein atoms | `count_atoms ... and polymer.protein` | **4,218** | — | ✓ |
| Ligand gone | `count_atoms ... and resn J8I` | **0** | 0 | ✓ |
| Glycerol gone | `count_atoms ... and resn GOL` | **0** | 0 | ✓ |
| Solvent gone | `count_atoms ... and solvent` | **0** | 0 | ✓ |
| **Zinc retained** | `count_atoms ... and elem Zn` | **1** | 1 | ✓ |
| Modelled residues | `count_atoms ... and polymer.protein and name CA` | **272** | — | — |

Internal consistency: 4,218 protein + 1 Zn = **4,219** total ✓

**Saved as `CA7_docking_clean.pdb`.** The file was re-saved after all verification checks, so
the copy on disk is the verified final state.

### Verification re-run directly on the saved file

The checks above come from the PyMOL session. They were then repeated **independently on the
saved `.pdb` file itself**, parsing ATOM/HETATM records without PyMOL
(`scripts/03_verify_clean_pdb.py`), so the record does not rest on a session transcript:

```
DOCKING RECEPTOR — CA7_docking_clean.pdb        ORIGINAL — 8Q3U.pdb
  total atom records     4,219                    total atom records     4,459
  hydrogens              2,073                    hydrogens              2,101
  non-hydrogen           2,146                    non-hydrogen           2,358
  chains                 {'A': 4219}              chains                 {'A': 4459}
  HETATM residues        {'ZN': 1}                HETATM residues        {ZN:1, J8I:57, GOL:12, HOH:171}
  ZN                     1  (resi 301, chain A)   ZN                     1  (resi 301, chain A)
  alpha carbons          272                      alpha carbons          272

  [PASS] total atoms == 4219        [PASS] exactly one Zn
  [PASS] J8I removed                [PASS] single chain A
  [PASS] GOL removed                [PASS] 272 modelled residues
  [PASS] waters removed
  [PASS] removal arithmetic is exact:  4,459 − 4,219 = 240 = 57 + 12 + 171
```

**OVERALL: ALL CHECKS PASSED.** Every atom removed is accounted for, and the receptor contains
exactly the intended content — CA7 chain A plus one catalytic Zn²⁺, nothing else. Note the
protein atom count is identical in both files (4,218), confirming no protein atom was lost
during cleanup.

### On the 272 Cα atoms — corrected 2026-08-18

> **Correction.** This section previously read "272 = the number of modelled protein residues".
> That is wrong, and the error was found while preparing the MD input. The receptor models
> **259 residues**, numbered **4–262 with no gaps**. The Cα count is 272 because 8Q3U — a
> 1.10 Å structure — models **13 side chains in two alternate conformations** (altloc A and B),
> and each alternative carries its own Cα. 259 + 13 = 272.
>
> The affected residues are Ser14, Arg27, Ser50, Met55, Thr60, Ser73, Thr80, Lys91, Ser129,
> Ser136, Pro215, Ser217 and Ser228. Occupancies are essentially tied (0.45–0.50 each), and
> **none is within 8 Å of the zinc**, so nothing in the docking is affected — the receptor was
> the same file throughout and AutoGrid treats the duplicated side chains as extra atoms far
> from the site. It matters for MD, where duplicate atoms inside one residue break topology
> building; the MD input resolves them to altloc A (`../03_Molecular_Dynamics/README_MD.md` §3).

**259** = the number of **modelled** protein residues, which is *not* the sequence length.
UniProt P43166 is 264 aa; the crystallised construct additionally carries an initiating Met, an
expression tag at the N-terminus and a C-terminal tag (§6), and the terminal residues outside
4–262 are disordered and unmodelled. Missing/disordered residues are normal in crystal
structures. **Do not attempt to "fill in" unmodelled residues** — what matters for docking is
that the active site is complete, and it is.

---

## 5. Zinc site — verified against UniProt, with the numbering resolved

`select zn_site, ca7_docking within 4 of elem Zn` → **21 atoms**, listed by
`iterate zn_site, print(resn, resi, name, elem)`:

| Residue (PDB numbering) | Atoms within 4 Å of Zn |
|---|---|
| **HIS 94** | CD2, CE1, **NE2**, HD2, HE1 |
| **HIS 96** | CD2, CE1, **NE2**, HD2, HE1 |
| GLU 106 | OE1 |
| **HIS 119** | CB, CG, **ND1**, CE1, HB2, HB3, HE1 |
| THR 199 | OG1, HG1 |
| ZN 301 | ZN |

### The numbering offset — established, not assumed

The `SEQADV` records give two independent anchor points:

| PDB | ↔ | UniProt P43166 |
|---|---|---|
| SER **183** | ↔ | CYS **185** |
| SER **217** | ↔ | CYS **219** |

Both give **UniProt = PDB + 2**. Applying that offset and checking against UniProt's own
functional annotation of P43166:

| PDB residue | → UniProt | UniProt annotation | Match |
|---|---|---|---|
| His 94 | His 96 | **Binding site — Zn(2+)** | ✓ |
| His 96 | His 98 | **Binding site — Zn(2+)** | ✓ |
| His 119 | His 121 | **Binding site — Zn(2+)** | ✓ |
| Thr 199 | Thr 201 | Binding site — **substrate** (201–202) | ✓ (substrate, *not* metal) |
| Glu 106 | Glu 108 | *no metal annotation* | — |
| (His 64) | His 66 | **Active site — proton donor/acceptor** | (not in the 4 Å shell) |

**All three UniProt-annotated Zn²⁺ ligands are present in the 4 Å shell, and no annotated
ligand is missing.** The zinc in the cleaned receptor is unambiguously in the true catalytic
site of CA7. This is stronger than a visual impression — it is a cross-database confirmation.

### ⚠️ What must NOT be written

> ❌ "Zn is coordinated by His94, His96, Glu106, His119 and Thr199."

A `within 4 of` selection reports **proximity, not coordination**. Glu106 and Thr199 are near
the metal but are not metal ligands — UniProt annotates Thr201 (= PDB Thr199) as a *substrate*
binding residue, and Glu108 (= PDB Glu106) not at all. In carbonic anhydrases this
Glu–Thr pair orients the catalytic water/hydroxide rather than binding the metal.

**Correct wording for the report:**

> The catalytic Zn²⁺ ion was retained in the docking receptor and lies in the expected CA7
> active site. The three histidine residues His94, His96 and His119 (PDB 8Q3U numbering;
> His96, His98 and His121 in UniProt P43166 numbering) fall within 4 Å of the metal and
> correspond exactly to the three zinc-binding residues annotated in UniProt. The conserved
> gatekeeper Thr199 (UniProt Thr201) and Glu106 (UniProt Glu108) also lie within 4 Å but are
> not metal ligands.

---

## 6. Engineered mutations and expression tags (from `SEQADV`)

```
SEQADV 8Q3U MET A   -3  UNP P43166            INITIATING METHIONINE
SEQADV 8Q3U GLY A   -2  UNP P43166            EXPRESSION TAG
SEQADV 8Q3U SER A  183  UNP P43166  CYS 185   ENGINEERED MUTATION
SEQADV 8Q3U SER A  217  UNP P43166  CYS 219   ENGINEERED MUTATION
SEQADV 8Q3U LEU A  263  UNP P43166            EXPRESSION TAG
SEQADV 8Q3U GLU A  264  UNP P43166            EXPRESSION TAG
SEQADV 8Q3U HIS A  265–270  UNP P43166        EXPRESSION TAG   (His6)
```

**Two engineered mutations: C185S and C219S** (UniProt numbering) = **Ser183 and Ser217** in
the PDB coordinates. Independently confirmed: UniProt P43166 positions 185 and 219 are both
Cys, exactly as `SEQADV` states.

These are **surface cysteine-to-serine substitutions**, a standard crystallisation strategy to
prevent non-native disulfide formation and aggregation. Neither position is in the 4 Å zinc
shell or the J8I pocket.

The C-terminal `LE` + His₆ is a purification tag. **Tags were not removed** — they are part of
the experimentally modelled construct, they sit far from the active site, and hand-editing the
sequence would introduce more risk than it removes.

**Reportable sentence:**

> The receptor was built from PDB 8Q3U, which carries two engineered surface mutations, C185S
> and C219S relative to UniProt P43166 (Ser183 and Ser217 in PDB numbering), together with an
> N-terminal Met/Gly and a C-terminal LE-His₆ purification tag. None of these lies within the
> active site, and all were retained as part of the crystallographically modelled construct.

---

## 7. Binding pocket (reference structure)

`select pocket, 8Q3U within 5 of resn J8I` → **212 atoms**.

This defines the experimentally observed binding site and is what the Vina search box will be
centred on. Using the crystal ligand's own position is far better than guessing coordinates: it
converts the first docking run into a **testable question** — *can the protocol reproduce a
known answer?* — instead of an open-ended search.

---

## 8. Problems encountered (recorded, not hidden)

**D-E1 — `iterate ... distance(...)` raised `NameError: name 'distance' is not defined`.**
`distance` is not available inside PyMOL's `iterate` expression namespace. Resolved by dropping
the distance term: `iterate zn_site, print(resn, resi, name, elem)`. No scientific impact — the
4 Å cutoff was already imposed by the selection itself.

**D-E2 — `label zn_site and name CA, ...` labelled 0 atoms.**
Not an error and **not** evidence of a problem with the zinc site. The atoms within 4 Å of Zn
are side-chain atoms (NE2, ND1, OE1, OG1) and hydrogens; no α-carbon lies that close. Resolved
by using `iterate` to list the atoms directly.

### Problems from the later stages — index

D-E1 and D-E2 above are from receptor preparation only. Everything that went wrong
afterwards is written up in full where it happened; this table exists so that no failure
has to be discovered by reading the whole document.

| # | Problem | Consequence if it had gone unnoticed | Written up in |
|---|---|---|---|
| D-E3 | Plain-Vina redocking of J8I failed at 10.07 Å | Would have invalidated the entire screen | §12A |
| D-E4 | **Dockey silently re-prepared the anionic ligand as neutral** (run 5) | Would have "excluded" protonation as a cause when it was never tested — the wrong root cause | §12A, run 5 |
| D-E5 | Column shift in the first hand-edited anionic PDBQT | `prepare_gpf4zn.py` read a phantom `0` ligand type; grids would have been silently wrong | §12B |
| D-E6 | My own `force_na_typing` rule was itself the bug | Was retyping unrelated nitrogens (sulfanilamide's aniline NH₂); Meeko already types sulfonamide N correctly as `NA` | §12D |
| D-E7 | Meeko treated the benzodiazepine ring of diazepam as a macrocycle, emitting `CG`/`G0` glue atoms | AutoGrid has no parameters for those types — the run would have failed or been mis-typed. Fixed with `--rigid_macrocycles` for all 20 | §12D |
| D-E8 | `python` on this machine resolves to MGLTools' Python 2.7 | Scripts silently run under the wrong interpreter | §2 |
| D-E9 | PLIP failed (its Open Babel build lacks InChI support) | No validated interaction fingerprint. **No diagram was hand-drawn** — Figure D4 reports measured distances only, with criteria printed | §12E |
| D-E10 | ZINC20 API returned an HTML shell; ChEMBL returned HTTP 500 throughout | No experimental Ki values could be retrieved. A CAPTCHA was encountered and **not bypassed** | §12C |

D-E4 is the one worth remembering: it was caught only by a composition audit of the file
Dockey actually docked (`06_check_ligand_used.py`), not by anything the interface reported.
Every subsequent docking was launched by calling Vina directly, so the file supplied is
provably the file docked.

---

## 9. Status — ALL STAGES COMPLETE (2026-08-18)

| Stage | Status |
|---|---|
| **Stage 1 — receptor preparation** | |
| Structure selection (8Q3U) | ✅ complete |
| Chain selection (A only) | ✅ verified |
| J8I / glycerol / solvent removed | ✅ verified (0 / 0 / 0 atoms) |
| Catalytic Zn²⁺ retained | ✅ verified (1 atom) |
| Atom arithmetic vs RCSB | ✅ exact (4,459 → 4,219) |
| Zn site identity vs UniProt | ✅ all 3 annotated ligands present |
| Engineered mutations identified | ✅ C185S, C219S |
| `CA7_docking_clean.pdb` saved | ✅ |
| **Stage 1b — PDBQT preparation (AutoDockTools GUI, manual)** | |
| Receptor → PDBQT (polar H, Kollman) | ✅ complete — verified §2B |
| J8I ligand → PDBQT (all H, 8 torsions) | ✅ complete — verified §2B |
| **Stage 2 — plain Vina redocking** | |
| Dockey runs 1–4, exhaustiveness → 100 | ✅ run — **FAILED** (10.41 Å) |
| Diagnosis: scoring not search | ✅ complete |
| Run 5 (anionic requested via Dockey) | ⚠️ **INVALID** — Dockey re-prepared the ligand |
| Controlled direct-Vina A/B test | ✅ complete — protonation excluded |
| **Stage 3 — AutoDock4Zn** | |
| AD4Zn toolchain obtained and built | ✅ complete |
| TZ pseudo-atom + maps | ✅ complete |
| J8I redocking validation | ⚠️ **PARTIAL PASS** — Zn–N 2.19 Å ✅ / RMSD 4.12 Å ❌ |
| **Stage 4 — compound set** | |
| 20-compound set designed and verified | ✅ complete (11 / 6 / 3 tiers) |
| Ligand preparation (RDKit + Meeko) | ✅ complete |
| Pre-docking QC on all 20 | ✅ **20/20 passed** |
| **Stage 5 — the screen** | |
| 20-compound AD4Zn screen | ✅ complete |
| Geometric separation | ✅ **11/11 vs 0/9, zero false positives** |
| Affinity ranking | ❌ **7/11 — no better than chance** |
| **Stage 6 — final package** | |
| Final candidate selected | ✅ chlorthalidone (ZINC000000057255) |
| Structures exported and verified | ✅ 0.0000 Å coordinate deviation |
| Figures D2–D9 | ✅ complete (300 dpi, PNG + PDF where required) |
| PyMOL sessions | ✅ both saved |
| Notebook-ready CSVs | ✅ complete |
| File manifest | ✅ `results/FINAL_OUTPUTS.md` |
| **Stage 7 — MD preparation (2026-08-18)** | |
| MD starting structure built and verified | ✅ 19/19 checks — `03_Molecular_Dynamics\` (§12F) |
| Ligand prepared for CGenFF (anionic, all H) | ✅ mol2 + sdf, net charge −1 |
| CHARMM-GUI Ligand Reader | ✅ job **8701713951** — completed, then **superseded** |
| CHARMM-GUI Solution Builder, 1st attempt | ❌ **FAILED** — ligand atom-naming mismatch |
| CHARMM-GUI Solution Builder, 2nd attempt | ✅ job **8701920721** — PDB reader passed |
| Solvation / PBC / input generation | ✅ complete (job 8707261082, anionic ligand) |
| Molecular dynamics production | ✅ **6 ns complete** — `../03_Molecular_Dynamics/MD_FINAL_REPORT.md` |

Live CHARMM-GUI log: `../03_Molecular_Dynamics/CHARMMGUI_RECORD.md`.

---

## 10. The route actually taken

The plan at the top of this project was a simple gate: redock J8I, and proceed only on
success. The gate did not open on the first attempt, and the record below is the honest
version of what happened rather than the tidy version.

```
CA7_docking_clean.pdb ──► receptor PDBQT (ADT, polar H + Kollman) ─┐
                                                                   ├─► box on J8I ─► Vina
J8I (from 8Q3U) ──────► ligand PDBQT (ADT, all H, 8 torsions) ─────┘        │
                                                                            ▼
                                                        RMSD vs crystal J8I = 10.07 Å
                                                                            │
                                                                        ✗ FAILED
                                                                            │
                        diagnosis: SCORING failure, not search failure ─────┤
                        (near-native poses generated, ranked 5th–6th)       │
                                                                            ▼
                              controlled 2 × 2:  {Vina | AD4Zn} × {neutral | anionic}
                                                                            │
                                    only AD4Zn + anionic worked ──► RMSD 4.12 Å
                                                                            │
                                                              ⚠ PARTIAL validation
                                        head group 0.785 Å ✓ | distal tail 5.297 Å ✗
                                                                            ▼
                              20 ZINC compounds, identical box and parameters
                                                                            │
                                                    ┌───────────────────────┴──────────┐
                                    geometry (Zn–N < 2.5 Å)              affinity ranking
                                    11/11 vs 0/9, no false +ve            7/11 ≈ chance
                                                    └───────────────────────┬──────────┘
                                                                            ▼
                                        selected candidate: chlorthalidone (ZINC000000057255)
                                              chosen on mechanism + geometry, not on score
```

**Why the screen proceeded on a partial validation.** The head group — the part that makes
contact with the zinc, and the part the whole screen is read out on — was reproduced to
0.785 Å. The unreproduced part is the solvent-exposed flexible tail, which is not what any
conclusion here depends on. The screen is therefore interpreted on **zinc-coordination
geometry**, which the protocol demonstrably reproduces, and **not** on score ranking, which
it demonstrably does not. This is stated wherever the results appear, and must not be
softened into "the protocol was validated".

**What was never done, and is not claimed:** no molecular dynamics, no free-energy
calculation, no experimental assay, no ADMET or selectivity profiling against other CA
isoforms, no receptor-flexibility sampling, and no retrieval of experimental Ki values
(ChEMBL was unavailable throughout — §12C).

---

## 11. Decisions — how each one was resolved

| # | Decision | Resolved as | Why |
|---|---|---|---|
| D1 | Receptor preparation route | **AutoDockTools GUI**, manually (Workflow A, §2B) | Receptor prepared once, by hand, and independently verified atom-by-atom (§4). The 20 ligands took the scripted Meeko route (Workflow B) — the resulting charge inconsistency is logged as **D-L11** |
| D2 | Zn²⁺ handling | **AutoDock4Zn required** | The plain-Vina baseline was run first, as planned, and failed (10.07 Å). The 2 × 2 experiment showed AD4Zn alone was also insufficient — it needed the anionic ligand as well |
| D3 | Protonation state | **explicitly assigned, not left to the tool** | Primary sulfonamides prepared anionic with `NA`-typed N; secondary sulfonamides and non-sulfonamides left neutral. Every PDBQT was inspected — which is how the Dockey substitution (§12A run 5) and the Meeko macrocycle bug were caught |
| D4 | Crystallographic waters | **all excluded** | Kept as a stated simplification (**D-L3**). The zinc-bound water/hydroxide is mechanistically central in carbonic anhydrases, so this is a real limitation, not a neutral choice |
| D5 | Box size | **58³ points at 0.375 Å (21.75 Å), centred on the J8I centroid** | Large enough to enclose the pocket, small enough not to degrade the search; fixed once and never re-centred or resized per compound |
| D6 | Which compound to carry forward | **chlorthalidone**, on mechanism and geometry | Selection deliberately did not use score alone. Sulfisoxazole — a secondary sulfonamide that *cannot* form the anionic zinc bond — scored second best overall, which is exactly why score alone was rejected as a criterion (§12E) |

---

## 12. Limitations

**D-L1 — A docking score is not a binding affinity.** Vina scores are approximate scoring-
function values in kcal/mol-like units. Ranking 20 compounds by score and calling the top one
"the best inhibitor" is not supportable. Poses and interactions must be inspected, not just
the number.

**D-L2 — CA7 is a metalloenzyme, which makes this harder than a standard docking problem.**
The Zn²⁺ affects electrostatics, coordination geometry and scoring. Standard scoring functions
handle metal centres imperfectly. This is precisely why the redocking control is a gate rather
than a formality.

**D-L3 — Waters were removed.** In carbonic anhydrases the zinc-bound water/hydroxide is
mechanistically central. Removing all waters is a common baseline but is a real simplification
(see D4).

**D-L4 — The receptor is a mutant construct.** C185S/C219S and the His₆ tag are not the native
sequence. Both mutations are surface-exposed and distant from the site, so the effect is
expected to be negligible — but it should be stated, not omitted.

**D-L5 — A single rigid receptor conformation.** Docking into one crystal structure ignores
receptor flexibility. The pocket is shaped partly by the bound fentanyl derivative, which can
bias results toward similar chemotypes.

**D-L6 — The direction caveat (§0) is unchanged by anything in this stage.** Confirming CA7 is
lost in tumour strengthens it as a biomarker; it does **not** make inhibiting it therapeutic.
No docking result can alter that.

---

## 12A. Stage 2 — J8I redocking: FAILED VALIDATION, diagnosed (2026-08-17)

### Setup

| Item | Value |
|---|---|
| Receptor | `CA7_docking_clean.pdb` → `CA7_docking_clean.pdbqt` |
| Ligand | `J8I_crystal.pdbqt` (extracted from 8Q3U) |
| Box centre | (19.409, 23.598, 3.367) Å — the crystal ligand centroid |
| Box size | 22 × 22 × 22 Å |
| Engine | AutoDock Vina via Dockey v1.0.5 |
| Reported affinity | **−8.005 kcal/mol** |

**Exact Dockey Run 4 parameters, as entered in the GUI:**

| Setting | Value |
|---|---|
| Scoring function | `vina` |
| Number of CPUs | 8 |
| Explicit random seed | **5678** |
| Exhaustiveness of the global search | **100** |
| Number of evaluations in each MC run | 0 *(= heuristic default)* |
| Maximum number of binding modes | 20 |
| Minimum RMSD between output poses | 1.00 Å |
| Maximum energy difference (energy range) | **4.00 kcal/mol** |

**Note on a small difference from the later direct-Vina control runs.** The
direct-Vina runs (§ runs A/B) used the same receptor, box, seed 5678, exhaustiveness
100, 20 modes and 8 CPUs, but did **not** set `--energy_range`, so Vina's default of
**3.00** applied rather than Dockey's 4.00. This is why Dockey reported 20 modes and
the direct runs reported 19 — the wider energy window admits one extra pose. It has
no bearing on the top pose or on any conclusion, but it is recorded so the two runs
are not mistaken for byte-identical repeats. The same applies to the AD4Zn screen
runs, which also used the default energy range of 3.00.

### Measured outcome — reproduced independently

Recomputed from the saved files by `scripts/04_diagnose_redocking.py` (29 heavy atoms matched
by atom name; Kabsch superposition), not taken from the GUI:

| Quantity | Value | Reading |
|---|---|---|
| In-place heavy-atom RMSD (`rms_cur`) | **10.411 Å** | ≫ 2 Å → **fails validation** |
| Fitted heavy-atom RMSD (Kabsch) | **0.803 Å** | internal conformation is **correct** |
| Crystal centroid | (19.654, 23.376, 3.105) | |
| Docked centroid | (19.226, 24.761, 3.742) | |
| **Centroid displacement** | **1.583 Å** | ligand is in the **right place** |
| **Rigid-body rotation to superpose** | **156.6°** | ligand is **turned end-for-end** |
| Zn–N1, crystal | **1.942 Å** | coordination bond |
| Zn–N1, docked | **17.607 Å** | interaction entirely absent |
| N1 displacement | 15.942 Å | |
| Ligand length (max interatomic) | 16.433 Å | |
| N1 distance from centroid | 8.621 Å | a 180° flip would move N1 ≈ 17.2 Å |

Per-atom displacement shows the molecule **pivoted about the piperidine end**:

```
sulfonamide end   O2 15.96 | N1 15.94 | S1 14.36 | O1 13.77   <- swung out of the site
piperidine end    C13 3.22 | C8 1.93 | C9 1.87 | N2 1.18      <- barely moved
```

### Diagnosis: scoring-function failure, not search failure

Fitted RMSD 0.803 Å proves the conformational search found the correct internal geometry, and
the centroid is 1.6 Å from truth, so the box and the search are both working. What is wrong is
the **orientation** — and orientation is decided by the scoring function.

**Root cause, confirmed in the files:**

1. **The ligand is prepared as the neutral sulfonamide.** In `J8I_crystal.pdbqt`, N1 carries
   **two polar hydrogens** (H14, H1) and is typed **`N`**, which in AutoDock typing is a
   nitrogen that does **not** accept hydrogen bonds:
   ```
   HETATM 18  N1 ... -0.324 N      <- neutral -SO2-NH2, non-acceptor
   HETATM 19 H14 ...  0.169 HD
   HETATM 20  H1 ...  0.169 HD
   ```
   Carbonic anhydrase inhibitors bind as the **anionic** R-SO₂-NH⁻, whose nitrogen coordinates
   Zn²⁺ — which is exactly the 1.942 Å bond seen in the crystal.

2. **AutoDock Vina has no electrostatic term.** Its scoring function is steric + hydrophobic +
   a directional-ish hydrogen-bond term. Its only available route to a metal–ligand interaction
   is that H-bond term, in which metal ions act as donors and pair with **acceptor** atoms.
   Typing N1 as a non-acceptor switches off the one term that could anchor it to the zinc.

3. **The receptor zinc carries no special treatment.** `CA7_docking_clean.pdbqt` contains
   `HETATM ... ZN ... 0.000 Zn` — **charge 0.000**, and **0 TZ pseudo-atoms**, confirming
   AutoDock4Zn was not used.

Net effect: **no term in the scoring function attracts the sulfonamide to the zinc.** Vina
therefore optimised shape and hydrophobic burial instead, which favours burying the
phenyl/piperidine end and pointing the polar sulfonamide toward solvent — precisely the pose
obtained. The −8.005 kcal/mol score is unremarkable-looking, which is exactly why a score must
never be accepted without checking the pose.

**Corollary: raising exhaustiveness cannot fix this and must stop.** Exhaustiveness controls
*search*, and the search is already succeeding. Runs 1→4 were finding the global optimum of the
scoring function more and more reliably — and that optimum is the wrong answer.

### Remediation plan — one variable at a time

| Order | Action | Status |
|---|---|---|
| **1. Check (no re-dock)** | audit ligand protonation, atom typing, TORSDOF; audit receptor Zn typing | ✅ **done** — cause found |
| **2. Change ONE thing** | re-dock with the **anionic sulfonamide** (`J8I_crystal_anionic.pdbqt`: one H removed from N1, N1 retyped `N`→`NA`). Receptor, box, seed, exhaustiveness all unchanged | ⏳ next |
| **3. Only if step 2 fails** | switch engine to **AutoDock4Zn** (adds TZ pseudo-atoms and a directional Zn potential; CA is a benchmark system for it) | ⏸ |
| **Do not touch** | **waters** — the sulfonamide *displaces* the Zn-bound water/hydroxide, so removing it was correct; restoring it would block the site | 🚫 |
| **Do not touch** | **box** — centroid error 1.583 Å proves it already contains and locates the correct region | 🚫 |
| **Do not touch** | **exhaustiveness** — already maximal and not the limiting factor | 🚫 |

`scripts/05_make_anionic_sulfonamide_ligand.py` produces the step-2 ligand, changing only those
three attributes of N1 and preserving coordinates, torsion tree and TORSDOF, so the re-dock
isolates a single variable. Original preserved as `J8I_crystal.pdbqt.orig`.

### Run 5 (Dockey, anionic ligand requested) — INVALID, variable never changed

Run 5 returned `rms_cur` 10.406 Å and Zn–N1 17.640 Å, i.e. indistinguishable from run 4. Before
accepting that as a failed hypothesis, the output composition was audited
(`scripts/06_check_ligand_used.py`):

| File | Atoms | Polar H | N1 type |
|---|---|---|---|
| `J8I_crystal.pdbqt` (neutral) | 31 | 2 | `N` |
| `J8I_crystal_anionic.pdbqt` (supplied) | **30** | **1** | **`NA`** |
| **Run 5 output** | **31** | **2** | **`N`** |

**Dockey re-prepared the ligand from its internal project database and discarded the supplied
PDBQT.** Run 5 docked the neutral sulfonamide — the same molecule as run 4. Confirmed by the
poses themselves: N1 at (26.356, 26.071, −1.232) in run 4 versus (26.384, 26.082, −1.250) in
run 5, **0.03 Å apart**.

Runs 4 and 5 are therefore the same experiment. **Run 5 carries no information about
protonation state** and must not be cited as evidence that the hypothesis failed.

**Process lesson for the report:** always verify that the docked output has the intended
composition. Atom and hydrogen counts take seconds to check and would have caught this at once.
This is the concrete cost of treating a GUI as a black box.

### Runs A/B — controlled test with AutoDock Vina called directly (2026-08-17)

To guarantee that the supplied ligand is the ligand docked, Vina 1.2.7 was invoked directly
(`scripts/07_controlled_redock.bat`), bypassing Dockey's preparation layer. Two runs, identical
in every parameter except the ligand: receptor `CA7_docking_clean.pdbqt`, box centre
(19.409, 23.598, 3.367), size 22³, seed 5678, exhaustiveness 100, 20 modes, 8 CPUs.

| | Top-pose RMSD | Top-pose Zn–N1 | Top affinity |
|---|---|---|---|
| **A — neutral** sulfonamide (control) | 10.068 Å | 15.745 Å | −7.932 |
| **B — anionic** sulfonamide (test) | 10.104 Å | 15.794 Å | −7.925 |
| **Effect of deprotonation** | **+0.035 Å** | **+0.049 Å** | +0.007 |

Run A reproduces the Dockey result (10.07 vs 10.41 Å), validating the direct-Vina route as
equivalent. **Deprotonating the sulfonamide changes the top pose not at all.** Ligand
protonation and atom typing are now genuinely excluded as the sole cause — this time on
evidence, from a properly executed controlled experiment.

### The decisive finding: the correct pose IS generated, but mis-ranked

Evaluating **all 19 output poses** rather than only the top one
(`scripts/08_score_all_poses.py`):

| | Best RMSD achieved | at rank | Best Zn–N1 achieved | at rank |
|---|---|---|---|---|
| A — neutral | **2.488 Å** | 5 (−7.444) | 3.031 Å | 8 (−7.373) |
| B — anionic | **2.678 Å** | 6 (−7.495) | **2.334 Å** | 9 (−7.341) |

Two things follow, and they settle the diagnosis:

1. **The search is not the problem — definitively.** Near-native poses (≈2.5 Å RMSD) are
   present in both outputs. Vina samples the crystallographic binding mode; it simply does not
   rank it first. No amount of extra exhaustiveness can help, because the pose is already being
   found.

2. **The mis-ranking margin is trivially small.** The incorrect top pose beats the near-native
   pose by **0.488 kcal/mol** (A) and **0.430 kcal/mol** (B). AutoDock Vina's own reported
   scoring RMSE is ≈2.85 kcal/mol, so this ordering is far inside the function's noise. The
   scoring function is not strongly preferring the wrong answer — it simply cannot resolve the
   two, because it has no term describing Zn–sulfonamide coordination.

**Deprotonation did have a real, measurable effect — just not on the ranking.** Counting poses
that place N1 within 3.5 Å of the zinc: **3 of 19 (neutral) → 7 of 19 (anionic)**, and the
closest approach improves from 3.031 Å to **2.334 Å**. Correcting the protonation state made
zinc-proximal poses substantially more accessible without being sufficient to reorder them.
The anionic ligand is chemically correct and should be retained going forward.

**Conclusion: this is a scoring-function limitation at a metal centre, exactly the case
AutoDock4Zn was developed for.** Escalation to AD4Zn is now justified by evidence rather than
by assumption.

---

## 12B. Stage 3 — AutoDock4Zn: PARTIAL VALIDATION ACHIEVED (2026-08-17)

### Software obtained and how

| Component | Source | Note |
|---|---|---|
| `AD4Zn.dat` (zinc force field) | [AutoDock-Vina repo](https://github.com/ccsb-scripps/AutoDock-Vina), `data/AD4Zn.dat` | 7.4 KB. **The copy under `example/.../data/` is a 23-byte pointer, not the file** — a trap worth recording |
| `zinc_pseudo.py` | same repo, `example/autodock_scripts/` | stdlib only → runs on Python 3.11 |
| `prepare_gpf4zn.py` | same repo, `example/autodock_scripts/` | imports MolKit/AutoDockTools → **must** run on MGLTools' Python 2.7 |
| `autogrid4.exe`, `autodock4.exe` | [autodock.scripps.edu](https://autodock.scripps.edu/download-autodock4/), `autodocksuite-4.2.6.i86Windows.exe` | NSIS installer, extracted silently to a user directory (`/S /D=`), no admin, nothing added to PATH |
| AutoDock Vina 1.2.7 | already present | supports `--scoring ad4 --maps`, so AD4 scoring runs through Vina's search |

SHA-256 of the installer: `306DC72A06E80A2DA6F3C410AC6ABA7EBDAEEF6B702ECA42DE44C7C6C9D48755`

### Pipeline executed

```
CA7_docking_clean.pdbqt
   │  zinc_pseudo.py                 (Python 3.11)
   ▼
CA7_TZ.pdbqt          + 1 TZ pseudo-atom at (14.714, 26.069, 9.713)
   │  prepare_gpf4zn.py              (MGLTools Python 2.7)
   ▼
CA7_TZ.gpf            ligand_types A C NA OA N S HD ; receptor_types … TZ ZN …
   │  autogrid4.exe                  (9 affinity maps, 58^3 pts, 0.375 A)
   ▼
CA7_TZ.*.map
   │  vina --scoring ad4 --maps      (exhaustiveness 100, seed 5678, 20 modes)
   ▼
docked poses
```

**The single TZ pseudo-atom lands 0.157 Å from the crystallographic sulfonamide nitrogen**
(TZ at 14.714, 26.069, 9.713; crystal N1 at 14.637, 26.074, 9.576). The method marks the open
tetrahedral coordination position, and that position is where the inhibitor's nitrogen actually
binds. Only one TZ is generated, which is correct: three histidines occupy three of the four
tetrahedral sites and one remains free.

The key term written into the GPF is:

```
nbp_r_eps 0.25 23.2135 12 6 NA TZ
```

a strong pairwise attraction between a ligand **NA** (acceptor nitrogen) and the receptor **TZ**.
This is precisely the term absent from the plain-Vina scoring function.

### Results — full 2 × 2 design

Every run used the identical receptor, box centre (19.409, 23.598, 3.367), 22 Å box (58³ grid
points × 0.375 Å = 21.75 Å for AD4Zn), seed 5678, exhaustiveness 100, 20 modes, 8 CPUs. **Only
the scoring function and the ligand protonation were varied.**

| Scoring | Ligand | Top-pose RMSD | Top-pose Zn–N1 | Best RMSD (any pose) |
|---|---|---|---|---|
| Vina | neutral | 10.068 Å | 15.745 Å | 2.488 Å (rank 5) |
| Vina | anionic | 10.104 Å | 15.794 Å | 2.678 Å (rank 6) |
| AD4Zn | neutral | 10.068 Å | 15.913 Å | 3.682 Å (rank 13) |
| **AD4Zn** | **anionic** | **4.120 Å** | **2.191 Å** | **2.900 Å (rank 17)** |

**Neither change works alone; both together transform the result.** This is a genuine
interaction effect, and it explains why the Stage-2 protonation test looked like a failure:
deprotonating the sulfonamide was *necessary but not sufficient*. The AD4Zn `NA–TZ` term only
fires if the ligand nitrogen is typed **NA**, which requires the deprotonated form — so AD4Zn
with the neutral ligand is no better than plain Vina (10.068 Å, Zn–N1 15.913 Å).

**The zinc anchor is now formed in all 20 poses**, spanning Zn–N1 = 2.09–2.21 Å against a
crystallographic 1.942 Å.

### Pose anatomy — where the residual 4.12 Å comes from

| Moiety | RMSD to crystal | Mean crystal B-factor |
|---|---|---|
| **Zinc-binding head** (sulfonamide + benzene ring) | **0.785 Å** | 9.8 |
| Linker (ethyl) | 2.137 Å | 13.7 |
| Tail (piperidine + N-phenyl + propanamide) | 5.297 Å | 23.5 |
| Whole molecule | 4.120 Å | — |

Per-atom, the entire pharmacophore is reproduced to sub-Ångström accuracy:
S1 0.27 Å, O1 0.20 Å, N1 0.32 Å, O2 0.38 Å, C1 0.59 Å.
Zn–S1 is 3.168 Å docked versus 3.026 Å crystal.

The error is confined to the distal tail (C16 10.64 Å, O3 8.99 Å, C15 7.95 Å). Two things make
this expected rather than alarming: the tail carries most of the ligand's 8 rotatable bonds, and
**its crystallographic B-factors are 2.4× those of the head** (23.5 vs 9.8), i.e. that part of
the molecule is genuinely mobile even in a 1.10 Å structure. A rigid-receptor docking calculation
cannot be expected to reproduce a poorly ordered solvent-exposed tail.

### Verdict against the pre-set criterion

The criterion was **RMSD ≤ 2.0 Å AND Zn–N1 < 2.5 Å**.

| Criterion | Result | |
|---|---|---|
| Zn–N1 < 2.5 Å | **2.191 Å** | ✅ **PASS** |
| Whole-molecule RMSD ≤ 2.0 Å | 4.120 Å | ❌ FAIL |

**Verdict: PARTIAL VALIDATION.** The binding mode — the zinc-coordinating sulfonamide anchor
that defines carbonic-anhydrase inhibition — is reproduced essentially exactly. The complete
pose is not, because of the flexible tail. This must be reported as a partial validation, not a
pass, and not a failure.

### Files

`results/ad4zn/` — TZ receptor, GPF, 9 maps, `J8I_anionic_AD4Zn_out.pdbqt`
`results/ad4zn_neutral/` — the neutral-ligand control
`figures/Figure_D1_redocking_validation.png` — 2 × 2 comparison and pose anatomy
`scripts/09_pose_anatomy.py`, `scripts/10_summary_figure.py`

### Acceptance criterion for the re-dock

Re-run `scripts/04_diagnose_redocking.py` on the new best pose. Validation passes if:

- in-place heavy-atom RMSD **≤ 2.0 Å**, and
- Zn–N1 distance **< 2.5 Å** (the pharmacophoric anchor is actually formed)

Both must hold. RMSD alone is insufficient here — a pose could drift under 2 Å without forming
the coordination bond, which would not be a mechanistically correct reproduction.

---

## 12C. Stage 4 — the 20-compound screening set (2026-08-17)

### Why not 20 arbitrary ZINC compounds

Carbonic-anhydrase inhibition requires a **zinc-binding group**, in practice almost always a
**primary sulfonamide** (R–SO₂–NH₂) that deprotonates to R–SO₂–NH⁻ and coordinates the catalytic
Zn²⁺. Random drug-like molecules essentially never carry one.

There is also a protocol-specific reason. The Stage-3 validation established exactly one thing:
that AD4Zn reproduces the **Zn–sulfonamide coordination** (§12B). Screening compounds incapable
of forming that interaction would mean operating in the regime where the protocol was never
validated. The compound set must therefore be chosen so the validated interaction is testable.

### Design (fixed before any docking)

| Tier | n | Zinc-binding group | Expectation |
|---|---|---|---|
| Positive controls | 5 | primary sulfonamide | **should** bind |
| Test compounds | 12 | mixed (see below) | unknown for CA7 |
| Decoys | 3 | none | should **not** bind |

The positive controls are not assumed to bind — several are present as **co-crystallised ligands
in carbonic-anhydrase structures catalogued earlier in this project**:

| Compound | ZINC20 ID | Crystallographic evidence |
|---|---|---|
| acetazolamide | ZINC000003813042 | CA7 **3ML5** (AZM); CA4 5JN8 |
| ethoxzolamide | ZINC000000056721 | CA7 **3MDZ** (EZL); CA4 5JN9 |
| methazolamide | ZINC000100019188 | CA4 5KU6 (MZM) |
| dorzolamide | ZINC000001530621 | CA4 3FW3 (ETS) |
| brinzolamide | ZINC000003953037 | — |

### The composition that actually matters

Classifying every compound by RDKit SMARTS rather than by its drug class produced a **three-tier
set**, which is more discriminating than the original design intent:

| Zinc-binding group | n | Compounds |
|---|---|---|
| **Primary sulfonamide** — should bind | **11** | acetazolamide, methazolamide, ethoxzolamide, dorzolamide, brinzolamide, sulfanilamide, hydrochlorothiazide, chlorthalidone, indapamide, celecoxib, furosemide |
| **Secondary sulfonamide** — should NOT bind | **6** | sulfamethoxazole, sulfadiazine, sulfathiazole, sulfapyridine, sulfamerazine, sulfisoxazole |
| **No zinc-binding group** — should NOT bind | **3** | caffeine, propranolol, diazepam |

**The six sulfa antibacterials turned out to be *secondary* sulfonamides** (R–SO₂–NH–R′). Their
sulfonamide nitrogen is substituted, so it cannot form the anionic zinc coordination, and they
are not expected to inhibit CA — despite passing a naive "contains a sulfonamide" filter.

This was not the original intent; it emerged from checking the structures instead of trusting
the drug-class labels. It makes the set **more** useful: the secondary sulfonamides are a much
harder negative class than caffeine or diazepam, because rejecting them requires the protocol to
be sensitive to the precise chemistry of the zinc-binding group rather than to gross shape or
size. SMARTS used:

```
primary   [SX4](=[OX1])(=[OX1])[NX3;H2]
any       [SX4](=[OX1])(=[OX1])[NX3]
```

### The hypothesis this set tests

> A validated AD4Zn protocol should rank the 11 primary sulfonamides above the 9 compounds that
> cannot coordinate zinc, and should place the sulfonamide nitrogen of the former within
> coordination distance (< 2.5 Å) of the Zn²⁺.

That is a falsifiable prediction with a built-in benchmark, rather than an uninterpretable list
of 20 scores.

### Provenance and a blocker worth recording

- **ZINC20 IDs**: retrieved from the ZINC20 web interface. **The ZINC20 programmatic API no
  longer serves data** — `zinc20.docking.org/substances.json` returns HTTP 200 with the HTML
  application shell, and the pages are JavaScript-rendered, so plain HTTP fetches yield nothing.
  IDs were obtained by loading the site in a browser. The site also presents a bot-detection
  challenge on first contact; **no attempt was made to bypass it**, and it cleared on its own
  before any data were retrieved.
- **SMILES and molecular properties**: PubChem REST (reliable throughout).
- **ChEMBL was unavailable** during this work (HTTP 500 on every endpoint, including plain
  target records — a server-side outage, not a query error). ChEMBL would have supplied
  **experimental Ki values for CA7**, allowing docking scores to be compared against measured
  affinities. **This comparison is therefore missing and should be added if ChEMBL recovers.**

Files: `results/screen/compound_manifest.csv` (ZINC ID, role, SMILES, MW, XLogP, HBD/HBA,
rotatable bonds, zinc-binding group, expectation, crystallographic evidence),
`scripts/11_build_compound_manifest.py`.

---

## 12D. Stage 5 — the 20-compound screen: COMPLETE (2026-08-18)

### Ligand preparation — one pipeline, one justified exception

`SMILES → RDKit ETKDGv3 (seed 0xC0FFEE) → MMFF94 → Meeko → PDBQT`, identical for all 20.
`--rigid_macrocycles` applied uniformly. The only difference between compounds is protonation:

| Tier | n | Prepared as | Sulfonamide N type | Net charge (measured) |
|---|---|---|---|---|
| Primary sulfonamide | 11 | **anionic** R–SO₂–NH⁻ | **NA** (acceptor) | −1.000 ± 0.003 |
| Secondary sulfonamide | 6 | neutral | N (non-acceptor) | 0.000 ± 0.001 |
| No zinc-binding group | 3 | neutral | — | 0.001 ± 0.001 |

**This is not an advantage given to the positives.** The anionic sulfonamide is the species that
actually binds carbonic anhydrase — the crystallographic Zn–N distance in 8Q3U is 1.942 Å — and
Stage 3 showed AD4Zn only functions when that nitrogen is typed NA. A secondary sulfonamide
cannot adopt that state, so deprotonating it would be chemically wrong. Each compound is
prepared in the state it would actually occupy at the zinc site.

### Two preparation errors caught by verification (§12D-E)

**E1 — my own "fix" was the bug.** Script 12 originally forced any N with charge < −0.35 to type
NA. Inspection showed **Meeko already types the deprotonated sulfonamide N as NA** (charge
−0.56); the rule was silently retyping unrelated nitrogens, e.g. sulfanilamide's aniline NH₂,
which Meeko had deliberately typed N. Removed — the script now only inspects.

**E2 — diazepam carried `CG`/`G0` glue atoms.** Meeko was treating its 7-membered benzodiazepine
ring as a macrocycle and breaking it. **AutoGrid has no parameters for those atom types**, so the
shared maps could not have covered that compound. Fixed with `--rigid_macrocycles` for all 20.

Both are the Stage-2 lesson repeating: the ligand that enters docking is not necessarily the one
you believe you prepared. The sulfonamide nitrogen is identified **geometrically** (N within
1.75 Å of an S carrying two O at < 1.55 Å), so verification survives any atom reordering.

Pre-docking verification: **20/20 passed** (`results/screen/ligand_verification.csv`).

### Docking — held constant across all 20

Receptor `CA7_TZ.pdbqt` · one shared map set (11 maps, union of ligand types
`A C Cl F HD N NA OA S`) · box centre **(19.409, 23.598, 3.367)** · 58³ points × 0.375 Å ·
`--scoring ad4` · exhaustiveness **100** · 20 modes · seed **5678** · 8 CPUs.
Box not re-centred per compound; no pose hand-selected.

### Results

| Compound | Class | Best affinity | Min Zn–N (Å) | Coordinates? |
|---|---|---|---|---|
| chlorthalidone | primary | −30.91 | **1.93** | ✅ |
| dorzolamide | primary | −30.26 | **1.84** | ✅ |
| indapamide | primary | −30.00 | **1.87** | ✅ |
| brinzolamide | primary | −29.84 | **2.05** | ✅ |
| celecoxib | primary | −29.60 | **2.07** | ✅ |
| hydrochlorothiazide | primary | −29.52 | **1.82** | ✅ |
| furosemide | primary | −29.39 | **1.89** | ✅ |
| ethoxzolamide | primary | −28.44 | **2.03** | ✅ |
| acetazolamide | primary | −28.44 | **2.10** | ✅ |
| methazolamide | primary | −28.33 | **1.99** | ✅ |
| sulfanilamide | primary | −27.73 | **1.98** | ✅ |
| sulfisoxazole | secondary | **−29.76** | 4.33 | ❌ |
| sulfamerazine | secondary | −29.14 | 3.25 | ❌ |
| sulfamethoxazole | secondary | −29.13 | 3.34 | ❌ |
| sulfapyridine | secondary | −28.95 | 3.09 | ❌ |
| sulfadiazine | secondary | −28.88 | 3.24 | ❌ |
| sulfathiazole | secondary | −28.42 | 3.32 | ❌ |
| propranolol | none | −29.33 | — | n/a |
| caffeine | none | −27.67 | — | n/a |
| diazepam | none | −17.29 | — | n/a |

### THE CENTRAL RESULT

**The mechanistic criterion separates the classes perfectly. The docking score does not
separate them at all.**

| Criterion | Result |
|---|---|
| **Zn–N coordination (< 2.5 Å)** | **11/11 primary, 0/6 secondary, 0/3 none — perfect, zero false positives** |
| **Affinity ranking** (primary in top 11) | **7/11** — chance is ≈ 6/11 |
| Mean best affinity, primary | −29.31 |
| Mean best affinity, secondary | −29.05 |

The primary sulfonamides place their nitrogen at **1.82–2.10 Å** from the zinc, bracketing the
crystallographic 1.942 Å. The secondary sulfonamides never get closer than 3.09 Å.

**Ranking on score alone would have failed.** Compounds that cannot coordinate zinc yet
out-score true binders:

| Compound | Class | Affinity | Out-scores |
|---|---|---|---|
| **sulfisoxazole** | secondary | **−29.76** | **7 of 11 true binders** |
| propranolol | none | −29.33 | 4 of 11 |
| sulfamerazine | secondary | −29.14 | 4 of 11 |
| sulfamethoxazole | secondary | −29.13 | 4 of 11 |

Sulfisoxazole would have been the **second-ranked hit** of the entire screen on score. It cannot
bind CA7. Only diazepam (−17.29) is clearly rejected by score.

**Even within a compound the top-scored pose is not always correct**: for dorzolamide and
acetazolamide the top pose does not coordinate (6.56 Å and 5.08 Å) while a lower-ranked pose does
(1.84 Å, 2.10 Å). Same failure mode as J8I in Stage 2 — the search finds the right pose, the
score does not rank it first. 9/11 top poses coordinate; 2/11 require a lower-ranked pose.

This is the same limitation identified in Stage 3, now measured across 20 independent molecules:
**the AD4Zn scoring function cannot resolve whether a zinc-binding group is chemically capable of
coordinating the metal; the geometry of the resulting pose can.**

### Interpretation, with the standing caveat

The 11 primary sulfonamides are predicted to bind the CA7 active site through the canonical
zinc-coordination mechanism. Under this project's **isoform-selectivity framing** (§0), these
are compounds that would engage CA7 as an **off-target** — CA7 is lost in colorectal tumour and
is not itself a therapeutic target. Five are approved drugs (hydrochlorothiazide, chlorthalidone,
indapamide, furosemide, celecoxib) whose carbonic-anhydrase off-target activity is already
documented in the literature; recovering them here is a coherence check on the protocol, not a
discovery.

**Nothing here is evidence of potency, efficacy or therapeutic value.** These are predicted poses.

### Limitations specific to this stage

**D-L7 — the score is not usable for ranking on this target.** Demonstrated, not assumed:
7/11 enrichment against ≈6/11 chance. Any ranked list of these 20 by affinity would be
misleading. Hit-calling must use the Zn–N geometric criterion.

**D-L8 — the two classes are not matched on properties.** Primary and secondary sulfonamides
differ in more than the N-substituent (MW, logP, rotatable bonds), so the perfect geometric
separation cannot be attributed to the N-substitution alone with full rigour, although the
mechanism makes that the obvious explanation.

**D-L9 — no experimental affinities were available for comparison.** ChEMBL was down throughout
(HTTP 500), so measured Ki values for CA7 could not be retrieved. Without them the screen cannot
be calibrated against experiment; it can only be judged against the chemical prediction.

**D-L10 — single rigid receptor, no explicit waters, one conformer per ligand.** As in §12.

**D-L11 — the validation ligand and the screening ligands came from different
preparation pipelines, with different charge models.** J8I was prepared manually in
AutoDockTools (all hydrogens added, non-polar merged on write, ADT charges); the 20
screening compounds were prepared computationally with RDKit + Meeko. Measured net
charges: J8I **+1.002** (should be 0) and its anionic variant **+0.457** (should be
−1), versus Meeko ligands at −1.001 and +0.002 as expected. Consequences: the
plain-Vina results are unaffected (Vina has no electrostatic term); the AD4Zn
zinc-anchoring conclusion is unaffected in substance (the `NA–TZ` term is keyed on
atom type, not charge); but **the absolute AD4 score for J8I (−29.53) must not be
compared numerically with the screening-compound scores.** Full detail in §2B.

**D-L12 — the receptor PDBQT assigns the catalytic Zn²⁺ a partial charge of 0.000.**
This is the AutoDockTools default and was not overridden. It is one more reason the
zinc interaction in this project rests on the AD4Zn `TZ` pseudo-atom term rather than
on electrostatics.

**D-L13 — energy_range differed between the Dockey runs (4.00) and the scripted runs
(3.00, the Vina default).** This changes only how many low-ranked poses are reported
(20 vs 19) and affects no conclusion, but the runs are therefore not byte-identical
repeats of one another.

Files: `results/screen/screen_results.csv`, `results/screen/docked/` (20 × 20 poses),
`results/screen/ligand_verification.csv`, `figures/Figure_D2_screen_results.png`,
`scripts/12`–`16`.

---

## 12E. Stage 6 — final candidate selection and evidence package (2026-08-18)

No further docking was run. Everything below is derived from the saved poses.

### Selection logic (affinity was NOT the primary criterion)

Applied in order to the 11 zinc-coordinating compounds:

| # | Criterion | Outcome |
|---|---|---|
| 1 | Mechanistically plausible zinc binding | 11 compounds qualify (primary sulfonamides) |
| 2 | Zn–N clearly inside the validated < 2.5 Å range | **chlorthalidone 1.93 Å — closest of all 20 to the crystallographic 1.94 Å** |
| 3 | Coordinating pose is the **top-ranked** pose | chlorthalidone yes; dorzolamide and acetazolamide no (needed rank 2) |
| 4 | Pose reproduces the canonical CA binding mode | Thr199 H-bonds + Trp5/Val121/Leu198 wall — yes |
| 5 | Affinity, secondary only | −30.906, best in the screen |

**SELECTED DOCKING CANDIDATE: chlorthalidone (ZINC000000057255)**

It is the only compound that is simultaneously best on geometry, best on
affinity, and free of the pose-ranking caveat.

### Status — control or exploratory candidate?

Chlorthalidone sat in the **test** tier, not among the five designated positive
controls. **However it is a known carbonic-anhydrase inhibitor** (thiazide-like
diuretic; CA activity documented in the literature). This selection is therefore a
**coherence / validation result, not a novel discovery**, and is described that way
throughout. Wording used: *selected docking candidate* / *top-ranked mechanistically
plausible candidate* — never "best binder", "hit", or "drug".

### Measured active-site contacts (distances from the saved pose)

| Interaction | Detail |
|---|---|
| Zn coordination | sulfonamide N at **1.93 Å** |
| H-bond candidates (7) | **Thr199** (2.65 / 2.78 / 2.96 Å), Asn62, Gln67, Gln92, His94 |
| Hydrophobic (9 residues) | Trp5, Val121, Leu198, His64, His94, Gln92, Thr200, Asn62, Ser65 |

Thr199 is the conserved gatekeeper threonine that hydrogen-bonds the sulfonamide in
essentially every CA–sulfonamide crystal structure. Recovering it independently is a
coherence check on the pose.

**PLIP could not be used**: its bundled Open Babel build lacks InChI support
(`inchikey is not a recognised Open Babel format`). Rather than hand-draw an
interaction diagram — which would mean asserting interaction types no tool had
verified — Figure D4 reports **measured distances only**, with the criteria printed
on the figure. It is not a validated interaction fingerprint.

### Pose-ranking check across the screen

The J8I failure mode recurs, though rarely: **9 of 11** zinc-coordinating compounds
had the coordinating pose at rank 1; **dorzolamide** (top pose 6.56 Å) and
**acetazolamide** (5.08 Å) required rank 2. Reported as Figure D8. This is further
evidence that pose inspection, not score ranking, must drive hit-calling.

### Results text for the report

**What worked.** AutoDock4Zn recovered the expected zinc-coordination geometry in the
J8I validation (Zn–N 2.19 Å against 1.94 Å experimental; sulfonamide head RMSD
0.785 Å). In the 20-compound screen the geometric criterion separated the chemical
classes perfectly: **11/11 primary sulfonamides**, **0/6 secondary sulfonamides** and
**0/3 non-sulfonamides** placed a sulfonamide nitrogen within 2.5 Å of the zinc.

**What did not work.** Docking affinity did not rank the classes reliably — only
7 of 11 primary sulfonamides fell in the top 11 by score, against ≈6 expected by
chance, and mean scores were indistinguishable (−29.31 vs −29.05). Sulfisoxazole, a
secondary sulfonamide that cannot coordinate zinc, scored second-best overall. The
whole-ligand J8I RMSD remained 4.12 Å, concentrated in the flexible distal tail
(tail RMSD 5.30 Å; crystallographic B-factors there are 2.4× those of the head).

**What that means.** The protocol is defensible as a **mechanistic zinc-site geometry
screen**, not as an affinity-ranking method. Affinity should be treated as a weak
secondary signal only. Candidate selection used both the score and the mechanistic
plausibility of the pose. The correct statement of the outcome is that **11 compounds
adopted predicted zinc-coordinating poses under the AD4Zn model** — not that 11
compounds bind CA7.

### Exported evidence package

All exports were verified to carry the original docked coordinates
(`scripts/18_verify_exports.py`: max deviation **0.0000 Å**; Zn–N reproduced at
1.927 Å; J8I RMSD reproduced at 4.120 Å). No superposition or fitting was applied to
any exported complex.

See `results/FINAL_OUTPUTS.md` for the complete file manifest.

---

## 12F. Stage 7 — MD input preparation (2026-08-18)

**The MD stage lives in its own project: `03_Molecular_Dynamics\`.** Its scripts read
from this project and write only into their own; nothing here is modified by the MD work.
Full write-up: **`../03_Molecular_Dynamics/README_MD.md`**. Summary of what changed and what is claimed.

**No docking was re-run.** The MD starting structure was built from the already-selected pose
in `results/final_candidate/CA7_ZINC000000057255_docked_complex.pdb`.

### What crosses from docking into MD, and what must not

| Must cross | Must NOT cross |
|---|---|
| CA7 chain A coordinates | the `TZ` zinc pseudo-atom (a docking construct) |
| the real catalytic Zn²⁺ | AutoDock atom types (`A`, `NA`, `OA`, `HD`) |
| the docked chlorthalidone pose | AutoDock/Meeko partial charges |
| the anionic sulfonamide **chemistry** | AutoDock grid maps, any `.pdbqt` |

The last row is the one worth understanding. The `NA` atom type and the Meeko charges are
parameters of a docking scoring function; they mean nothing in CHARMM and mixing them in would
be combining two force fields. What transfers is *which nitrogen is deprotonated and where every
atom is*. CGenFF re-derives types and charges from scratch.

### Three changes made, none of them a coordinate

1. **Bond orders and the −1 formal charge restored** from an anionic SMILES template — PDB
   cannot express either.
2. **Seven non-polar hydrogens added** (AutoDock is united-atom; CHARMM36m is all-atom). The
   three *polar* hydrogens that docking placed were **restored to their docked positions** after
   the rebuild, which RDKit would otherwise have overwritten with idealised ones 0.28–0.81 Å away.
3. **Alternate conformations resolved to altloc A** — see the correction in §4. 13 side chains,
   none within 8 Å of the zinc, occupancies tied.

### Verification — 19/19 passed (`03_Molecular_Dynamics/scripts/02_verify_md_start.py`)

Independent re-derivation from the written files, not a re-print of the builder's own output.

| | |
|---|---|
| ligand coordinates vs the docked pose | **0.000000 Å**, 25/25 atoms |
| protein and Zn coordinates | **0.000000 Å** deviation |
| Zn – sulfonamide N | **1.927 Å** |
| Zn coordination number | **4** — His94 NE2 1.997 Å, His96 NE2 2.032 Å, His119 ND1 2.030 Å, ligand N⁻ 1.927 Å |
| TZ / J8I / glycerol / water / AutoDock types | **all absent** |

### The zinc problem, stated before any simulation is run

CHARMM36m via CHARMM-GUI models Zn²⁺ as a **non-bonded ion**: a +2 point charge with
Lennard-Jones parameters and **no bonded terms** to His94/96/119 or to the ligand nitrogen.
Nothing in the force field enforces tetrahedral geometry or a coordination number of four. A
bonded model (MCPB.py / ZAFF / cationic dummy atoms) would reproduce the geometry better but is
not generated automatically, requires QM work, and — decisively — would *impose* the
coordination that the simulation is supposed to *test*.

**Consequence that must appear in the report:** a −1 ligand sitting next to an unshielded +2
point charge is strongly attracted for electrostatic reasons alone. If chlorthalidone stays
bound, part of that stability is an artefact of the charge model, not evidence for the pose.
The Zn–N distance is therefore reported as a **measured observable**, never as a constraint.

### CHARMM-GUI — run by the operator, logged separately

CHARMM-GUI and CGenFF are web services requiring the user's own account; I cannot run them or
read their output, so every number from them is transcribed from the operator's session and
must be re-verified against the downloaded files. Full log, including the failed first build:
**`../03_Molecular_Dynamics/CHARMMGUI_RECORD.md`**.

Summary: Ligand Reader job **8701713951** completed but its topology was **superseded** — its
atom names (`S`, `CL`, plus an `LP1` lone pair) did not match the coordinate file (`S1`, `CL1`),
so the first Solution Builder attempt died with *"4 COORDINATES ARE STILL UNDEFINED"*. Fixed by
letting Solution Builder run CGenFF itself on the same mol2, so topology and coordinates are
generated in one pass. Job **8701920721** passed the PDB reader (single-point energy 584.14473,
finite). Histidine tautomers were set manually — His94 `HSD`, His96 `HSD`, His119 `HSE` — which
matches the measured coordination (NE2, NE2, ND1 respectively) and is correct.

**Still outstanding: the CGenFF penalty scores have not been recorded** (D-L17), and it has not
yet been verified that the salt was switched from CHARMM-GUI's default KCl to NaCl.

### New limitations

**D-L14 — the catalytic zinc will be modelled as a non-bonded ion.** As above. This is the
dominant limitation of the MD stage.

**D-L15 — the MD starting pose comes from a partially validated protocol.** The J8I redocking
reproduced the zinc-binding head group (0.785 Å) but not the flexible tail (4.12 Å whole-ligand,
against a ≤ 2 Å criterion). MD does not repair this. A stable trajectory shows that *this pose*
is stable under *this force field* — not that it is the correct pose.

**D-L16 — the simulation is of (R)-chlorthalidone; the drug is a racemate.** Chlorthalidone has
one stereocentre (the carbinol carbon) and the docked pose is the R enantiomer. Simulating a
single enantiomer is normal, but the result speaks for that enantiomer only.

**D-L17 — the CGenFF parameters for the anionic sulfonamide are poor by CGenFF's own
standard.** The final ligand (job 8707261082) has the correct net charge of **−1**, but CGenFF
has no atom type for a sulfonamidate anion and typed the group as a **sulfoximine**
(`typer WARNING: sulfoximine not explicitly supported`): sulfur `SG3O1`, nitrogen `NG2D1` —
**sp2 and doubly bonded**. Reported penalties are **param 156.5 / charge 110.0**, against
CGenFF's own threshold of 50 for *"poor analogy … mandate extensive validation/optimization"*.
The worst terms are the `HGP1–NG2D1–SG3O1` dihedrals (156.5, from an amidinium analogy), the
`SG3O1–NG2D1–HGP1` angle (129.0, from an aryl-imine analogy) and the charge on the
zinc-coordinating nitrogen itself (110.0).

Consequence: the ligand's **internal geometry around the zinc-binding group is not
trustworthy** — the S–N bond is held short and stiff and the nitrogen planar. The Zn–N
*distance* is better founded, being governed by non-bonded terms rather than by these
parameters, but any observable that depends on the S–N geometry or the NH orientation carries
this uncertainty. The parameters were **not** hand-edited to reduce the penalty.

*(For contrast: the earlier neutral build had acceptable penalties of 45.0 / 37.7 — but for the
wrong chemical species. Neither build is right; the anionic one was chosen because net charge
dominates the zinc interaction under a non-bonded metal model. See
`../03_Molecular_Dynamics/CHARMMGUI_RECORD.md` §11.)*

**D-L18 — the ligand protonation state was wrong in the first build and was corrected.**
CGenFF initially rebuilt chlorthalidone as the **neutral** sulfonamide (`RESI LIG 0.000`, two
hydrogens on N). Root cause: **MOL2 cannot express a formal charge** — its charge column is a
*partial* charge — so CGenFF saw an under-valent neutral amine and completed the valence. The
error originated in this project's own preparation advice, which recommended MOL2 on the false
grounds that it carries formal charge; the SDF written alongside it carried `M  CHG  1  22  -1`
correctly throughout. Caught by auditing the built PSF and RTF rather than the web interface —
the same audit that caught the Dockey substitution in §12A.

**Corrected**: rebuilt from SMILES/SDF as jobs 8707215842 and 8707261082, giving
`RESI LIG −1.000`, 32 real ligand atoms, neutral solute and equal 34 Na⁺ / 34 Cl⁻. Only one
energy minimisation was ever run on the neutral system, and its data was deleted. The written
record is retained at `../03_Molecular_Dynamics/LIGAND_PROTONATION_HISTORY.md`, because the report has
to account for four CHARMM-GUI job IDs and because the lesson generalises: **never hand a
charged ligand to a parameteriser as MOL2.**

**D-L19 — a single trajectory of 6 ns.** Length chosen by the project owner, who stopped the run after production chunk 6 of a planned 10; chunks 7–10 were not run. Every chunk is a full 1 ns segment at identical settings, so the trajectory is 6 ns of valid production, simply shorter. Sufficient to
show the built system is numerically stable — energy, temperature, density and box volume
settle and the structure does not blow up. Insufficient for any statement about binding,
affinity or residence time, for observing unbinding or concluding it does not occur, for
converged RMSF or any equilibrium property, or for distinguishing a genuinely stable pose from
one that would fail at 100 ns. With one replica there is also no way to separate real behaviour
from a single trajectory's luck.
---

## 13. Ready-to-use text for the report

Drop-in wording for the Methods section. Every number here is verified above.

### Receptor preparation

> The crystal structure of human carbonic anhydrase VII in complex with a fentanyl derivative
> (PDB **8Q3U**, X-ray, **1.10 Å**) was used as the receptor. The structure contains a single
> protein chain (A), one catalytic Zn²⁺ ion, the co-crystallised inhibitor **J8I**
> (*N*-phenyl-*N*-[1-[2-(4-sulfamoylphenyl)ethyl]piperidin-4-yl]propanamide, a
> benzenesulfonamide, MW ≈ 415 Da), one glycerol molecule and 171 ordered water molecules.
> Because the structure was refined at 1.10 Å, hydrogen atoms are experimentally modelled.
>
> A working copy was created in PyMOL 3.1.6.1, leaving the deposited structure untouched as the
> experimental reference. The co-crystallised ligand J8I (57 atoms), the glycerol cryoprotectant
> (12 atoms) and all crystallographic waters (171 atoms) were removed, while the catalytic Zn²⁺
> was retained. The resulting receptor contains **4,219 atoms** (4,218 protein + 1 Zn), all in
> chain A, and was saved as `CA7_docking_clean.pdb`. Atom accounting is exact: the deposition
> contains 4,459 atoms, and 4,459 − 57 − 12 − 171 = 4,219.

### Active-site verification

> Retention of the catalytic metal in its native environment was confirmed by selecting all
> atoms within 4 Å of the Zn²⁺ (21 atoms). The three histidine residues **His94, His96 and
> His119** (PDB 8Q3U numbering) lie within this shell. Applying the +2 numbering offset
> established from the structure's own `SEQADV` records, these correspond to **His96, His98 and
> His121** of UniProt P43166 — precisely the three residues annotated in UniProt as Zn²⁺-binding
> sites. The conserved gatekeeper **Thr199** (UniProt Thr201, annotated as a substrate-binding
> residue) and **Glu106** (UniProt Glu108) also lie within 4 Å but are not metal ligands.

### Construct differences

> PDB 8Q3U carries two engineered surface mutations, **C185S and C219S** relative to UniProt
> P43166 (Ser183 and Ser217 in PDB coordinate numbering), together with an N-terminal Met/Gly
> and a C-terminal LE-His₆ purification tag. None lies within the active site, and all were
> retained as part of the crystallographically modelled construct. The receptor comprises **259
> modelled residues (numbered 4–262, no gaps)** of a 264-residue canonical sequence plus
> construct-derived residues; disordered terminal residues were not rebuilt. At 1.10 Å the
> deposition models 13 side chains in two alternate conformations, none of them in the active
> site; these were retained in full for docking and resolved to altloc A for molecular dynamics.

### PDBQT preparation — the two workflows, worded for the report

> **Receptor.** The cleaned receptor `CA7_docking_clean.pdb` was loaded into
> AutoDockTools (MGLTools 1.5.7). **Polar hydrogens were added** and **Kollman
> charges assigned**, and the structure was written as `CA7_docking_clean.pdbqt`.
> The resulting file contains 2,637 atoms including 491 polar hydrogens; the 1,582
> non-polar hydrogens present in the input were merged into their parent heavy atoms
> under the united-atom convention. The summed partial charge is +15.09. The
> catalytic Zn²⁺ was retained and carries the AutoDockTools default partial charge
> of 0.000.
>
> **Crystallographic ligand (validation).** J8I (residue 302, chain A) was extracted
> and prepared separately in AutoDockTools. **All hydrogens were added**, after which
> non-polar hydrogens were merged on PDBQT output, leaving 29 heavy atoms and 2 polar
> hydrogens. The torsion-tree root was assigned automatically (`Detect Root`) and
> AutoDockTools identified **8 rotatable bonds of 32**; these were accepted without
> manual modification and no special torsion options were applied.
>
> **Screening ligands.** The 20 screening compounds were prepared by a separate,
> scripted route: 3D coordinates generated with RDKit (ETKDGv3, fixed seed) and
> optimised with MMFF94, then converted to PDBQT with Meeko 0.7.1 using
> `--rigid_macrocycles`. Primary sulfonamides were prepared in the anionic
> zinc-binding form with the sulfonamide nitrogen typed as an acceptor (`NA`);
> secondary sulfonamides and non-sulfonamide compounds were prepared in their neutral
> forms. Because the validation ligand and the screening ligands were prepared by
> different routes with different charge models, their absolute AD4 scores are not
> directly comparable.

### Docking-site definition, search parameters and validation

> **Search box.** The search box was centred on the crystallographic centroid of J8I at
> (**19.409, 23.598, 3.367**) and measured **58 × 58 × 58 grid points at 0.375 Å spacing
> (21.75 Å per side)**. The experimental binding site comprises **212 receptor atoms
> within 5 Å of the ligand**. The box was defined once, from the crystallographic ligand,
> and was **not re-centred or resized for any compound**.
>
> **Search parameters.** All production runs used AutoDock Vina 1.2.7 with
> **exhaustiveness 100**, **20 binding modes**, **explicit random seed 5678** and 8 CPU
> threads, with minimum inter-pose RMSD 1.00 Å. Runs performed through the Dockey v1.0.5
> interface additionally set the energy range to 4.00 kcal/mol; runs launched by calling
> Vina directly used the program default of 3.00 kcal/mol, which changes only how many
> low-ranked poses are written out. Zinc-aware runs used the **AutoDock4Zn** force field
> (`--scoring ad4` with AutoGrid 4.2.6 maps built by `prepare_gpf4zn.py`), which adds a
> tetrahedral `TZ` pseudo-atom above the Zn²⁺ and an `NA–TZ` interaction term; plain-Vina
> runs used the default Vina scoring function.
>
> **Protocol validation.** The protocol was validated by redocking J8I into the
> ligand-free receptor and comparing the top-ranked pose with the crystallographic pose.
> Under the default Vina scoring function the redocking **failed** (RMSD 10.07 Å), and
> diagnosis attributed this to the scoring function rather than to the conformational
> search: near-native conformations were generated but ranked 5th–6th. A controlled 2 × 2
> experiment (default Vina vs AutoDock4Zn × neutral vs anionic sulfonamide) showed that
> **only the combination** of the AutoDock4Zn force field and the anionic, `NA`-typed
> sulfonamide recovered the binding mode, giving whole-ligand RMSD **4.12 Å**. This is a
> **partial validation**: the zinc-binding head group is reproduced (head-group RMSD
> 0.785 Å; predicted Zn–N 2.19 Å against 1.94 Å experimentally) while the flexible distal
> tail is not (tail RMSD 5.297 Å). The conventional ≤ 2 Å whole-ligand criterion set
> before the run was therefore **not met**, and the screen that follows is interpreted on
> zinc-coordination geometry rather than on score ranking.

### Sentences to avoid

| ❌ Do not write | ✅ Instead |
|---|---|
| "Zn is coordinated by His94, His96, Glu106, His119 and Thr199" | "Three histidines (His94/96/119) within 4 Å correspond to the UniProt-annotated Zn ligands; Glu106 and Thr199 are nearby but are not metal ligands" |
| "CA7 has 272 residues" | "259 residues are modelled (4–262); the canonical sequence is 264 aa. The 272 Cα atoms include 13 duplicated alternate side-chain conformations" |
| "Compound X scored −10.2, so it is the best inhibitor" | "Compound X received the most favourable Vina score; this is a computational prediction requiring experimental testing" |
| "Docking shows compound X inhibits CA7" | "Docking predicts a binding pose for compound X in the CA7 active site" |
| "Inhibiting CA7 is a therapeutic strategy for CRC" | "CA7 is lost in colorectal tumours; this work characterises its active site as a validated biomarker / addresses CA isoform selectivity" |

---

## 14. Files

| File | Contents |
|---|---|
| `DOCKING_RECORD.md` | this record |
| `README.md` | folder orientation |
| `scripts/01_receptor_preparation.pml` | reproducible PyMOL script for the whole cleanup |
| `scripts/02_verify_receptor.pml` | PyMOL verification checks, re-runnable |
| `scripts/03_verify_clean_pdb.py` | **independent** file-level verification (no PyMOL needed) |
| `logs/pymol_transcript_2026-08-15.txt` | raw session transcript + SEQADV records |
| `structures/8Q3U.pdb` | original deposition, 4,459 atoms (reference — do not edit) |
| `structures/8Q3U.cif` | same deposition in mmCIF format |
| `structures/CA7_docking_clean.pdb` | **docking receptor**, 4,219 atoms (verified) |
| `scripts/04_…` – `scripts/26_…` | the full numbered pipeline — diagnosis, preparation, screen, export, figures |
| `scripts/26_verify_adt_preparation.py` | checks the manual AutoDockTools preparation against the actual files (§2B) |
| `results/FINAL_OUTPUTS.md` | **complete manifest of every deliverable** — start there |
| `results/final_candidate/` | selected candidate: complex PDB, ligand PDB, pose PDBQT, PyMOL session, summary, contacts |
| `results/redocking_validation/` | crystal vs docked J8I (chains C and D, untransformed), all poses, PyMOL session |
| `results/screen/` | the 20 compounds: manifest, verification, ligands, docked poses, logs, `final_screen_results.csv` |
| `results/figures/Figure_D2` – `D9` | the docking figures, 300 dpi |
| `results/ad4zn/`, `results/ad4zn_neutral/` | AD4Zn grids and the 2 × 2 control runs |
| `tools/` | AD4Zn.dat, zinc_pseudo.py, prepare_gpf4zn.py, autogrid4/autodock4 |

`results/FINAL_OUTPUTS.md` is the file-by-file manifest, including which files are
superseded drafts and which are the versions to use.

To re-verify at any time:

```bash
py -3.11 scripts/03_verify_clean_pdb.py
```

```bash
py -3.11 scripts/26_verify_adt_preparation.py
```

### Sources consulted
RCSB PDB (entry 8Q3U + `SEQADV` records), UniProtKB P43166, ZINC20, AutoDock Vina 1.2.7,
AutoDock4Zn (Santos-Martins *et al.*), Meeko/RDKit and Dockey documentation.
Retrieved 2026-08-15 to 2026-08-18.
