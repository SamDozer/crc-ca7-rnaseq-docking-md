# History — the ligand protonation problem, and how it was resolved

> ## ✅ RESOLVED — this decision was REVERSED and the system rebuilt
>
> The neutral-ligand system was **never simulated beyond a single energy minimisation**, and
> all of its data has been deleted. The live system is CHARMM-GUI job **8707261082**, in which
> the ligand is correctly **anionic (`RESI LIG −1.000`)**, the solute is neutral, and the ions
> came out 34 Na⁺ / 34 Cl⁻.
>
> **Nothing in this project rests on the neutral ligand.** This file is kept as history for
> three reasons: the report has to explain why there are four CHARMM-GUI job IDs; the root
> cause — *MOL2 cannot carry a formal charge* — is a reusable lesson worth more than the
> episode itself; and this project's standing rule is that failed attempts stay in the record
> rather than being tidied away.
>
> **What replaced it is not perfect either.** The rebuild fixed the charge, but CGenFF typed
> the anion as a **sulfoximine**, tripling the parameter penalty to 156.5 against a threshold
> of 50. See `CHARMMGUI_RECORD.md` §11 — that is now the dominant ligand limitation, and
> §4 below (written for the neutral case) does **not** describe it.

---

## Original decision record — superseded 2026-08-18

| | |
|---|---|
| Date | 2026-08-18 |
| Decision | Proceed to MD using the **neutral** chlorthalidone produced by CGenFF, rather than rebuild with the anionic form |
| Decided by | Hossam (project owner), after the problem was raised and the alternatives given |
| Status | **REVERSED the same day** — the project owner rebuilt the ligand and re-ran Solution Builder |
| What was run under it | one energy minimisation; data since deleted |

---

## 1. What the problem is

CGenFF rebuilt chlorthalidone's primary sulfonamide as the **neutral** form:

```
lig/lig.rtf
    RESI LIG            0.000        ← should be −1.000
    ATOM N2     NG321  -0.814        ← NG321 = neutral sp3 amine
    BOND N2   H10
    BOND N2   H11                    ← a SECOND hydrogen on the sulfonamide N
```

```
     what the docking established binds          what is being simulated
          R–SO₂–NH⁻   (anion, −1)                  R–SO₂–NH₂   (neutral, 0)
```

Four independent confirmations, all from the built files rather than from a web page:

| Evidence | Found | Should be |
|---|---|---|
| `RESI LIG` total charge | **0.000** | −1.000 |
| Ligand real atoms in the PSF | **33** (22 heavy + **11** H) | 32 (22 heavy + 10 H) |
| Solute charge (protein −1, Zn +2, ligand) | **+1.000** | 0.000 |
| Ions added by CHARMM-GUI | 34 Na⁺ / **35** Cl⁻ | equal counts |

The unequal ion counts are CHARMM-GUI correctly neutralising a system that should not have
needed neutralising — the clearest single symptom.

Reproducible, not a one-off: Ligand Reader job **8701713951** and Solution Builder job
**8701920721** both produced `RESI LIG 0.000` / `NG321` / two hydrogens from the same input.

## 2. Why it happened

**MOL2 cannot express a formal charge.** Its charge column is a *partial* charge — ours were
Gasteiger and did sum to −1.0000, which is exactly why the file looked correct. The format has
no field that says "this nitrogen carries a −1 formal charge". CGenFF therefore saw a nitrogen
bonded to one sulfur and one hydrogen — an under-valent neutral amine — and completed the
valence with a second hydrogen.

**This originated in the preparation advice given in this project, not in anything the operator
did.** `README_MD.md` §1 recommended MOL2 as the handoff format on the grounds that it "carries
bonds, hydrogens and charge". The first two are true; the third is false. That sentence is the
root cause and has been corrected in place.

The SDF written alongside it carried the charge correctly the whole time:

```
M  CHG  1  22  -1
```

## 3. What was offered, and what was chosen

The problem was raised **before any dynamics was run**, together with the fix and the
alternatives:

| Option | Cost | Chosen |
|---|---|---|
| Re-run Ligand Reader with SMILES `[NH-]S(=O)(=O)c1cc([C@]2(O)NC(=O)c3ccccc32)ccc1Cl` or the SDF, then rebuild Solution Builder | ~20 minutes, two web jobs | ❌ declined |
| Hand-edit the topology to the anion | invents parameters; refused elsewhere in this project (see the zinc, D-L14) | ❌ not offered as viable |
| Run both forms as a two-condition comparison | double compute | ❌ declined |
| **Run the system as built, neutral, and document it** | none | ✅ **chosen** |

The operator's instruction was explicit: *"start the minimization but document everything and
document the neutral ligand … and that it was a problem when preparing"*. That is what this
file is.

**This is a legitimate choice.** It uses only standard, validated CGenFF parameters and invents
nothing — which is more than could be said for the hand-edited alternative. What it costs is
stated below, in full, rather than discovered later.

## 4. What this simulation can and cannot be used to say

### The central consequence

In the real enzyme the bound species is the **sulfonamidate anion**; the deprotonated nitrogen
displaces the zinc-bound hydroxide and coordinates Zn²⁺ directly. The docking established the
same thing empirically: in the 2 × 2 control experiment (`DOCKING_RECORD.md` §12B) the neutral
ligand **failed under both scoring functions** (10.07 Å and 10.07 Å); only AutoDock4Zn with the
anionic ligand recovered the binding mode.

The MD therefore starts from a pose that was generated for one chemical species and is being
simulated as a different one. A neutral NH₂ beside an unshielded +2 point charge has none of
the charge–charge attraction that holds the real complex together.

### The trap this creates, stated in advance

| If the trajectory shows… | It does **NOT** mean | It means |
|---|---|---|
| the ligand drifts off the zinc | chlorthalidone does not bind CA7 | the neutral species is not held by this force field — an expected artefact of the protonation state |
| the ligand stays put | chlorthalidone binds CA7 | the pose was sterically compatible over 10 ns; nothing about affinity |

**Both outcomes are uninformative about binding.** Writing this down before the run is the only
thing that stops a drift being reported as a negative result, or a non-drift as a positive one.

### Compounded by the 10 ns length

10 ns is the CHARMM-GUI default (10 × 1 ns chunks) and was chosen by the operator. It is enough
to show that the built system is **numerically stable** — that energy, temperature, density and
box volume settle, and that the structure does not blow up. It is **not** enough for:

- any statement about binding, affinity or residence time
- observing unbinding, or concluding that unbinding does not occur
- converged RMSF, converged side-chain sampling, or any equilibrium property
- distinguishing a stable pose from one that would fail at 100 ns

With a single 10 ns replica there is also no way to tell a real behaviour from one trajectory's
luck.

### The wording to use

> A 10 ns molecular-dynamics run was performed on the docked CA7–chlorthalidone complex to
> check that the CHARMM36m/CGenFF model of the system is numerically stable. **The ligand could
> not be parameterised in its zinc-binding anionic form with standard CGenFF and was simulated
> as the neutral sulfonamide**, which is not the species the docking identified as the binder.
> The run is therefore a technical stability check of the assembled system and is **not**
> evidence about binding. Combined with the non-bonded zinc model and the single short
> trajectory, no conclusion about the persistence of the binding mode is drawn.

### The wording that would be false

- ❌ "MD confirms chlorthalidone binds CA7"
- ❌ "the complex was stable over 10 ns, supporting the docking result"
- ❌ "the Zn coordination was maintained" — the coordination being simulated is not the
  coordination that was docked
- ❌ "MD shows chlorthalidone does not bind" — if it drifts, that is the protonation artefact

## 5. What is NOT affected

Worth recording, because the failure is narrower than it first looks. Verified in
`charmmgui_system_verification.csv` (19 checks):

- docked geometry intact — **Zn–N 1.927 Å**, identical to the docking output
- histidine tautomers correct and coordinating — HSD94 NE2 1.998 Å, HSD96 NE2 2.032 Å,
  HSE119 ND1 2.030 Å
- salt is **NaCl** (`POT 0`), 0.15 M, Monte-Carlo placed
- no ion parked in the active site — nearest 20.25 Å from Zn²⁺, 16.77 Å from the ligand
- box 76 × 76 × 76 Å, 12,379 TIP3P waters, 41,273 atoms, system electroneutral
- Zn²⁺ present as `ZN2`, charge +2, non-bonded — as expected and as limited by **D-L14**
- CGenFF penalties recorded: param 45.0, charge 37.7, both on the carbinolamine centre; nothing
  above 50 (**D-L17** answered)

Only the ligand protonation state is wrong. Everything else in the build is sound, which is why
this is recoverable in ~20 minutes if the decision is ever revisited.

## 6. How to reverse this decision later

1. CHARMM-GUI → Ligand Reader & Modeler → input **SMILES**:
   `[NH-]S(=O)(=O)c1cc([C@]2(O)NC(=O)c3ccccc32)ccc1Cl`
   *(or upload `chlorthalidone_docked_anionic.sdf`, which carries `M  CHG  1  22  -1`)*
2. **Check one line before doing anything else: `RESI LIG   -1.000`.**
3. If it is −1, re-run Solution Builder exactly as job 8701920721 was run — built-in CGenFF,
   same upload PDB, NaCl 0.15 M, 10 Å rectangular box, His94 `HSD` / His96 `HSD` / His119 `HSE`.
   Expect 34 Na⁺ / **34** Cl⁻ this time.
4. If CGenFF neutralises it again, CGenFF has no atom type for a sulfonamidate nitrogen, and
   this decision stands as the only option that does not invent parameters.

## 7. New limitations

**D-L18 — the MD ligand is the neutral sulfonamide, not the anionic species that binds zinc.**
The dominant limitation of the MD stage, ahead of even the non-bonded zinc model (D-L14). The
simulation is a technical stability check, not a test of the binding mode.

**D-L19 — a single trajectory of ≤ 10 ns.** No replicas, no convergence, no equilibrium
property. Sufficient to show the assembled system is numerically stable; sufficient for nothing
else.
