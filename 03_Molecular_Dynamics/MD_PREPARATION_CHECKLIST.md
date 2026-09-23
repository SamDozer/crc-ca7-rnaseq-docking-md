# MD preparation checklist

Work top to bottom. Do not skip a box because it "must be fine" — most of the errors this
project has already caught were of exactly that kind. Details for every step are in
`README_MD.md`; the section number is given.

---

## A. Before you touch CHARMM-GUI — already done, but re-check if anything moved

- [ ] `py -3.11 scripts/02_verify_md_start.py` runs and reports **19/19 PASSED**
- [ ] `CA7_chlorthalidone_MD_start.pdb` opens in PyMOL and shows **protein + one
      grey Zn sphere + one ligand**, nothing else
- [ ] Zn–N(sulfonamide) measures **1.93 Å** in the session
- [ ] No `.pdbqt` file is anywhere in your CHARMM-GUI workflow *(§1)*

---

## B. Ligand parameterisation — Ligand Reader & Modeler

### B1. Job 8701713951 (MOL2 input) — ❌ SUPERSEDED

- [x] Uploaded `chlorthalidone_docked_anionic.mol2`
- [x] Residue name `LIG`; "guess bond orders" left OFF
- [x] ❌ **Produced `RESI lig 0.000` — the NEUTRAL sulfonamide.** MOL2 has no formal-charge
      field, so CGenFF completed the nitrogen's valence with a second hydrogen
- [x] Root cause and full diagnosis: `CHARMMGUI_RECORD.md` §9

### B2. Job 8707215842 (SMILES/SDF input) — ✅ LIVE

- [x] Re-run with the charge expressed in a format that carries it
- [x] ✅ **`RESI lig  −1.000`** — the anionic sulfonamide
- [x] `BOND N2 H10` only — one hydrogen, not two
- [x] CGenFF penalties recorded: **param 156.500 / charge 110.012**
- [x] ⚠️ **`typer WARNING: sulfoximine not explicitly supported`** — S typed `SG3O1`,
      N2 typed `NG2D1` (sp2, doubly bonded). Both penalties are **above CGenFF's own
      threshold of 50** for "poor analogy … mandate extensive validation/optimization"
- [x] Parameters **not** hand-edited to reduce the penalty
- [ ] **Penalty figures written into the report as limitation D-L17** ← still to do

---

## C. System building — Solution Builder

### C1. Failed and superseded builds

- [x] Attempt 1 — uploaded the external `lig.rtf`/`lig.prm` → `CHARMM was terminated
      abnormally`, *"4 COORDINATES ARE STILL UNDEFINED"*. Cause: Ligand Reader renames and
      reorders the ligand atoms (`S` vs `S1`), so topology and coordinates disagreed
- [x] Attempt 2 — job **8701920721**, built cleanly but with the **neutral** ligand.
      One minimisation run; data deleted. Record: `LIGAND_PROTONATION_HISTORY.md`

### C2. Job 8707261082 — ✅ THE LIVE SYSTEM

- [x] Uploaded `CA7_chlorthalidone_CHARMMGUI_upload.pdb`
- [x] LIG section: **built-in CGenFF**, fed the anionic ligand (not an external `.str`)
- [x] Chain A protein, **ZN** kept as `ZN2`, **LIG** kept
- [x] **His94 `HSD` · His96 `HSD` · His119 `HSE`** — verified against the measured
      coordination (NE2, NE2, ND1)
- [x] `GLU106 → GLUP` and `ASP10 → ASPP` removed; both ionised at pH 7
- [x] Waterbox rectangular, 10 Å edge; ions **NaCl** 0.15 M, Monte-Carlo
- [x] PBC + automatic PME grid
- [x] CHARMM36m, TIP3P, 310 K, NVT equilibration / NPT dynamics
- [x] GROMACS inputs generated and downloaded

### C3. Verified from the built files — `04_verify_charmmgui_system.py`, 12/13 pass

- [x] `RESI LIG` charge **−1.000**
- [x] ligand **32 real atoms** (22 heavy + 10 H) + 1 `LP1` σ-hole virtual site
- [x] solute charge **0.000**; whole system electroneutral
- [x] ions **34 Na⁺ / 34 Cl⁻** — equal, as they should be for a neutral solute
- [x] salt is NaCl (`POT 0`)
- [x] Zn–ligand N **1.927 Å**, unchanged from the docked pose
- [x] Zn–His **1.996 / 2.032 / 2.030 Å**, all three coordinating, coordination number 4
- [x] nearest ion to Zn **22.14 Å** — nothing parked in the active site
- [x] box 76 × 76 × 76 Å, 12,379 TIP3P waters, **41,271 atoms**
- [ ] ❌ **CGenFF penalty ceiling exceeded** — the one failing check, and it is the known
      limitation (B2), not a build error

---
## D. Sanity-check what CHARMM-GUI built *(§7)*

Compare against the estimates. A few per cent off is fine; a large gap means stop and look.

| Quantity | Expected | Actual |
|---|---|---|
| Box dimensions | ≈ 66 × 79 × 63 Å | ________ |
| Water molecules | ≈ 9,900 | ________ |
| Na⁺ | ≈ 26 | ________ |
| Cl⁻ | ≈ 26 | ________ |
| Total atoms | ≈ 34,000 | ________ |
| Charge before neutralisation | 0 | ________ |
| Charge after neutralisation | 0 | ________ |

- [ ] Numbers agree with the estimates
- [ ] **Salt is sodium, not potassium:** `grep -c POT step3_pbcsetup.pdb` → **0**
- [ ] **No missing-parameter warning involving the zinc.** If there is one, copy it out and
      stop — do not invent a parameter *(§6)*
- [ ] PSF loads and the ligand is present in it (`grep -c LIG step1_pdbreader.psf` → non-zero)
- [ ] Zinc present in the PSF as `ZN2`
- [ ] Ligand net charge sums to **−1.000 ± 0.001** in the PSF
- [ ] Whole-system charge sums to ≈ **0**
- [ ] **No ion parked in the active site:** min distance Zn²⁺ → any `SOD`/`CLA` is **> 6 Å**.
      Monte-Carlo placement only avoids overlap; it does not know a chloride beside a catalytic
      zinc is absurd. If one landed there, **re-run solvation** — never delete the ion by hand,
      which leaves the system charged
- [ ] Ligand still at the docked pose: Zn–N still ≈ 1.9–2.0 Å in the built coordinates
- [ ] Zn–His distances survived solvation: all three ≈ 2.0–2.1 Å
- [ ] An extra `LP` site on the ligand chlorine is **expected**, not an error — CGenFF places a
      massless virtual site for the halogen σ-hole, so the LIG block has more than 32 particles

---

## E. Before launching production *(§10)*

- [ ] Minimisation converged, no crash
- [ ] Heating ramp 0 → 310 K completed
- [ ] NVT equilibration completed with restraints on
- [ ] NPT equilibration completed; restraints released in steps to zero
- [ ] Density plateaued at ≈ 1.00 g/cm³
- [ ] Potential energy flat over the last few hundred ps
- [ ] Temperature 310 ± 2 K
- [ ] Backbone RMSD plateaued
- [ ] Zn–N distance not drifting monotonically
- [ ] Understood that **production data starts here** — equilibration frames are never analysed

---

## F. Production *(§11)*

- [ ] Length chosen and justified: ______ ns × ______ replicas *(target: 3 × 100 ns; minimum
      defensible: 3 × 50 ns; single run only if unavoidable, and stated as a weakness)*
- [ ] Replicas differ **only** by the initial-velocity random seed
- [ ] Seeds recorded: ________________
- [ ] Trajectory writing frequency set (10 ps/frame is ample)
- [ ] Enough disk space
- [ ] MD engine and version recorded: ________________
- [ ] Hardware recorded (GPU model, ns/day): ________________

---

## G. Analysis *(§11)*

- [ ] Zn–N(sulfonamide) distance vs time — **the primary observable**
- [ ] Zn–His NE2/ND1 distances (×3) vs time
- [ ] Ligand heavy-atom RMSD after fitting on the protein
- [ ] Protein backbone RMSD
- [ ] Per-residue RMSF
- [ ] Radius of gyration
- [ ] Thr199 hydrogen-bond occupancy
- [ ] Contact frequency for Trp5, Asn62, His64, Ser65, Gln67, Gln92, Val121, Leu198, Thr200
- [ ] All replicas plotted together, **including any that misbehave** — no cherry-picking

---

## H. Before writing a single sentence of the report *(§12)*

- [ ] The work is described as *"molecular-dynamics evaluation of the structural stability of
      the docked CA7–chlorthalidone complex"*
- [ ] Zn²⁺ stated as a **non-bonded ion model**, with the limitation spelled out *(§6)*
- [ ] Stated that a stable −1 ligand next to a +2 point charge is **partly an electrostatic
      artefact**, not purely evidence of a good pose *(§6)*
- [ ] The **partial** J8I redocking validation is restated, not quietly dropped
- [ ] Chlorthalidone called the **selected docking candidate**, and its status as a **known**
      CA inhibitor stated plainly
- [ ] Stated that the simulation is of **(R)**-chlorthalidone while the drug is a racemate
- [ ] No binding-affinity or free-energy claim anywhere
- [ ] CA7 stated as **down-regulated** in colorectal tumour; no therapeutic framing
- [ ] CGenFF penalties reported, including any high ones
- [ ] CHARMM-GUI job ID cited so the build is reproducible
