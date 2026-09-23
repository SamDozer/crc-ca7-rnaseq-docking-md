# -*- coding: utf-8 -*-
"""
09_add_structural_sections_to_notebook.py

Append two reproducibility sections to the final notebook:

  17. Docking      - the exact AutoDock4Zn invocation (executable, seed,
                     exhaustiveness, box) and each PyMOL figure shown NEXT TO the
                     script that produced it.
  18. Molecular dynamics - the MD figures, each next to its PyMOL code.

The existing "Session Information" section is renumbered 17 -> 19 and stays last.
No other cell is touched.

WHY THE PAIRS ARE MARKDOWN, NOT CODE CELLS
  The notebook runs an R kernel. PyMOL and AutoDock Vina are external programs -
  their code cannot execute here, and presenting it as a runnable cell would be a
  lie about how the figures were made. Each pair is therefore a markdown cell with
  the figure embedded as a data URI beside the verbatim script, so the notebook is
  self-contained and nothing is passed off as computed output. Full-resolution PNGs
  remain in each project's results/ folder.

Run:  py -3.11 scripts/09_add_structural_sections_to_notebook.py
"""
import base64
import html
import io
import json
import os
import shutil
from datetime import date

from PIL import Image

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

RNA = os.path.join(REPO_ROOT, "01_RNAseq")
DOCK = os.path.join(REPO_ROOT, "02_Docking")
MDP = os.path.join(REPO_ROOT, "03_Molecular_Dynamics")
NB = os.path.join(RNA, "CRC_RNAseq_GSE50760_analysis.ipynb")

EMBED_WIDTH = 1150          # px; full-resolution originals stay in results/


def embed(path, width=EMBED_WIDTH):
    im = Image.open(path).convert("RGB")
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, "JPEG", quality=90, optimize=True)
    return base64.b64encode(buf.getvalue()).decode()


def code_of(path, first=None, last=None, header=None):
    lines = open(path, encoding="utf-8").read().splitlines()
    if first is not None:
        lines = lines[first:last]
    txt = "\n".join(lines).strip("\n")
    if header:
        txt = header + "\n" + txt
    return txt


def pair(title, img_path, code_text, source_note, caption, img_pct=56):
    """One markdown cell: figure on the left, the code that made it on the right."""
    b64 = embed(img_path)
    esc = html.escape(code_text)
    return {
        "cell_type": "markdown", "metadata": {},
        "source": [
            f'<div style="display:flex;gap:14px;align-items:flex-start;'
            f'margin:6px 0 10px 0;">\n',
            f'  <div style="flex:0 0 {img_pct}%;">\n',
            f'    <img src="data:image/jpeg;base64,{b64}" '
            f'style="width:100%;border:1px solid #d9d9d9;border-radius:4px;">\n',
            f'  </div>\n',
            f'  <div style="flex:1;min-width:0;">\n',
            f'    <div style="font:600 12px/1.4 system-ui,sans-serif;color:#444;'
            f'margin-bottom:4px;">{html.escape(source_note)}</div>\n',
            f'    <pre style="margin:0;max-height:560px;overflow:auto;'
            f'background:#f7f7f8;border:1px solid #e3e3e6;border-radius:4px;'
            f'padding:9px 11px;font:11px/1.45 Consolas,\'Courier New\',monospace;'
            f'white-space:pre;">{esc}</pre>\n',
            f'  </div>\n',
            f'</div>\n\n',
            f'{caption}\n',
        ],
    }


def md(*lines):
    return {"cell_type": "markdown", "metadata": {},
            "source": [l + "\n" for l in lines]}


def code(src):
    return {"cell_type": "code", "metadata": {}, "execution_count": None,
            "outputs": [], "source": [l + "\n" for l in src.splitlines()]}


# =====================================================================  build
cells = []

# ---------------------------------------------------------------- section 17
cells.append(md(
    "## **17. Docking — the Exact Run, and Every Figure Beside Its Code**",
    "",
    "Sections 1–16 end at target selection. The two structure-based stages that",
    "followed are recorded here for reproducibility: what was actually executed, and",
    "which script drew each figure.",
    "",
    "**These commands are not runnable from this notebook.** AutoDock Vina, AutoGrid",
    "and PyMOL are external programs; this is an R kernel. Every block below is a",
    "verbatim copy of a file in `02_Docking/`, shown so the run can be",
    "repeated exactly — not so it can be re-executed here.",
    "",
    "Full records: `02_Docking/DOCKING_RECORD.md` and",
    "`03_Molecular_Dynamics/MD_FINAL_REPORT.md`.",
))

cells.append(md(
    "### 17.1 The AutoDock4Zn invocation",
    "",
    "Every one of the 20 screening compounds was docked with **identical** settings —",
    "same receptor, same shared grid maps, same box, same seed. The box was defined",
    "once from the crystallographic ligand centroid and never re-centred per compound.",
    "",
    "| | |",
    "|---|---|",
    "| Docking engine | **AutoDock Vina 1.2.7** (win64) — `vina_1.2.7_win.exe` |",
    "| Scoring function | **`--scoring ad4`** (AutoDock4 scoring on precomputed maps) |",
    "| Grid engine | **AutoGrid 4.2.6** — `autogrid4.exe` |",
    "| Zinc force field | **AutoDock4Zn** — `AD4Zn.dat`, `zinc_pseudo.py`, `prepare_gpf4zn.py` |",
    "| Receptor | `CA7_TZ.pdbqt` — CA7 chain A + Zn²⁺ + **1 TZ pseudo-atom** |",
    "| **Random seed** | **`5678`** (explicit — not left to the clock) |",
    "| **Exhaustiveness** | **`100`** |",
    "| Binding modes | `20` |",
    "| CPU threads | `8` |",
    "| Box centre | **19.409, 23.598, 3.367 Å** (crystallographic J8I centroid) |",
    "| Box size | **58 × 58 × 58 points at 0.375 Å = 21.75 Å per side** |",
    "",
    "> **On the TZ pseudo-atom.** It is an AutoDock4Zn construct that biases the",
    "> geometry above the zinc; it exists only inside the docking model. It was",
    "> **excluded** from everything downstream — the MD system contains the real Zn²⁺",
    "> and no pseudo-atom.",
))

bat = code_of(os.path.join(DOCK, "scripts", "14_dock_20_compounds.bat"))
cells.append(md(
    "The screen, exactly as run — `02_Docking/scripts/14_dock_20_compounds.bat`:",
    "",
    "```bat",
    *bat.splitlines(),
    "```",
))

cells.append(md(
    "The zinc-aware grids that `--maps` reads, built once before the screen:",
    "",
    "```bat",
    ":: 1. add the TZ zinc pseudo-atom to the receptor",
    "python zinc_pseudo.py -r CA7_docking_clean.pdbqt -o CA7_TZ.pdbqt",
    "",
    ":: 2. grid parameter file covering the union of all 20 ligands' atom types",
    "::    (runs under MGLTools' own Python 2.7, not Python 3)",
    "\"C:\\Program Files (x86)\\MGLTools-1.5.7\\python.exe\" prepare_gpf4zn.py ^",
    "    -r CA7_TZ.pdbqt -l ligands/acetazolamide.pdbqt -o CA7_screen.gpf ^",
    "    -p npts=58,58,58 -p gridcenter=19.409,23.598,3.367 ^",
    "    --zinc_ff AD4Zn.dat",
    "",
    ":: 3. compute the affinity maps",
    "autogrid4.exe -p CA7_screen.gpf -l CA7_screen.glg",
    "```",
    "",
    "**Why AutoDock4Zn at all.** Plain Vina failed the redocking control at 10.07 Å.",
    "A 2 × 2 experiment (scoring function × ligand protonation) showed that neither",
    "change alone was enough: only AD4Zn **with** the anionic sulfonamide recovered the",
    "binding mode, at 4.12 Å. That is a **partial** validation — the zinc-binding head",
    "group reproduced to 0.785 Å, the flexible tail did not — and the ≤ 2 Å criterion",
    "set beforehand was **not met**.",
))

# ---- Figure D2 ----
cells.append(md("### 17.2 Figure D2 — redocking validation, and the script that drew it"))
cells.append(pair(
    "Figure D2",
    os.path.join(DOCK, "results", "figures", "Figure_D2_J8I_redocking_validation.png"),
    code_of(os.path.join(DOCK, "scripts", "21_pymol_D2_redocking.pml")),
    "02_Docking/scripts/21_pymol_D2_redocking.pml",
    "**Figure D2.** Crystallographic J8I (teal) and the AD4Zn-docked pose (pink) in "
    "the CA7 site. Both are drawn in their **actual coordinate frames** — the script "
    "performs no alignment or superposition, so the separation on screen is the real "
    "docking error rather than a rendering choice. Whole-ligand RMSD 4.12 Å; the "
    "zinc-binding head group 0.785 Å. Annotations were added by "
    "`22_annotate_3d_figures.py`.",
))

# ---- Figure D3 ----
cells.append(md("### 17.3 Figure D3 — the selected candidate, and the script that drew it"))
cells.append(pair(
    "Figure D3",
    os.path.join(DOCK, "results", "figures", "Figure_D3_final_candidate_binding_mode.png"),
    code_of(os.path.join(DOCK, "scripts", "23_pymol_D3_candidate.pml")),
    "02_Docking/scripts/23_pymol_D3_candidate.pml",
    "**Figure D3.** Chlorthalidone (orange) at AD4Zn pose rank 1, in its actual docked "
    "coordinates. Zn–N 1.93 Å against the 1.94 Å crystallographic reference. Note the "
    "comment in the script about labelling: Meeko names ligand atoms by element alone, "
    "so there is no `S1` to hang a label on and a pseudoatom is used instead — the kind "
    "of detail that makes a figure reproducible rather than re-derivable.",
))

# ---------------------------------------------------------------- section 18
cells.append(md(
    "## **18. Molecular Dynamics — the Figures and Their PyMOL Code**",
    "",
    "The selected docked pose was carried into a **6 ns explicit-solvent simulation**",
    "to test whether it holds. The pose was transferred **unchanged**: every heavy-atom",
    "and polar-hydrogen coordinate identical to the AutoDock4Zn output, verified to",
    "**0.000000 Å**.",
    "",
    "| | |",
    "|---|---|",
    "| System | CA7 + real Zn²⁺ + chlorthalidone + 12,379 TIP3P waters + 0.15 M NaCl = **41,271 atoms** |",
    "| Force fields | **CHARMM36m** (protein) + **CGenFF** (ligand) + TIP3P |",
    "| Built with | CHARMM-GUI jobs **8707215842** (ligand) and **8707261082** (system) |",
    "| Engine | **GROMACS 2026.3** (CUDA), NVIDIA GTX 1650 |",
    "| Protocol | minimisation → 125 ps NVT → 250 ps NPT → **6 × 1 ns unrestrained NPT**, 310 K / 1 bar, 2 fs |",
    "| Zinc | real Zn²⁺, **non-bonded ion** — no bonded terms to the histidines or the ligand |",
    "",
    "**Result:** the complex stayed intact. Zn–sulfonamide N **2.214 ± 0.065 Å**,",
    "four-coordinate in **100 % of frames**; backbone RMSD **0.94 Å**; ligand **1.55 Å**;",
    "**87.9 %** of the ligand surface buried; all ten active-site contacts held throughout.",
    "",
    "> **What that does and does not mean.** It shows the assembled model is",
    "> numerically stable. It is **not** evidence that chlorthalidone binds or inhibits",
    "> CA7. With a non-bonded zinc, a −1 ligand beside a +2 point charge is strongly",
    "> attracted for electrostatic reasons alone, so part of that perfect coordination",
    "> is the charge model rather than the chemistry. See limitations **L26–L33**.",
))

PML8 = os.path.join(MDP, "scripts", "08_pymol_md_final.pml")
head = code_of(PML8, 0, 127)          # setup + objects + measurements + labels

cells.append(md(
    "### 18.1 The shared PyMOL setup",
    "",
    "One script draws all three MD figures. Everything up to the first `png` command",
    "is shared — the objects, the measured distances and the labels — so each figure",
    "below shows only the block that differs.",
    "",
    "```python",
    *head.splitlines(),
    "```",
))

cells.append(md("### 18.2 Figure M6 — the final pose at 6 ns"))
cells.append(pair(
    "Figure M6",
    os.path.join(MDP, "results", "Figure_M6_final_pose.png"),
    code_of(PML8, 127, 136,
            header="# (after the shared setup in 18.1)"),
    "03_Molecular_Dynamics/scripts/08_pymol_md_final.pml — Figure M6 block",
    "**Figure M6.** The **last** frame of the trajectory — not a frame chosen for "
    "looking good — with the zinc coordination shell and Thr199. Zn–N 2.302 Å at 6 ns. "
    "Histidines are labelled *His*, though CHARMM names them `HSD`/`HSE` by tautomer: "
    "His94 `HSD`, His96 `HSD`, His119 `HSE`, each chosen so the hydrogen sits on the "
    "nitrogen **not** facing the metal.",
))

cells.append(md("### 18.3 Figure M7 — start versus end, same view"))
cells.append(pair(
    "Figure M7",
    os.path.join(MDP, "results", "Figure_M7_pose_overlay.png"),
    code_of(PML8, 136, 145,
            header="# (after the shared setup in 18.1)"),
    "03_Molecular_Dynamics/scripts/08_pymol_md_final.pml — Figure M7 block",
    "**Figure M7.** Production frame 0 (grey) against 6 ns (blue). Both frames are "
    "rigid-body aligned on the protein Cα, because the whole system tumbles freely in "
    "the periodic box — without that the ligand would appear to have moved a "
    "box-length. The ligand's 1.59 Å RMSD is almost entirely the distal ring: the "
    "sulfonamide head stays anchored on the zinc.",
))

cells.append(md("### 18.4 Figure M8 — how enclosed the ligand is"))
cells.append(pair(
    "Figure M8",
    os.path.join(MDP, "results", "Figure_M8_pocket_surface.png"),
    code_of(PML8, 145, 158,
            header="# (after the shared setup in 18.1)"),
    "03_Molecular_Dynamics/scripts/08_pymol_md_final.pml — Figure M8 block",
    "**Figure M8.** The pocket as a molecular surface. Shrake–Rupley on the "
    "PBC-corrected trajectory gives **87.9 ± 1.6 %** of the ligand surface buried and a "
    "**320.4 ± 6.4 Å²** interface, flat across the run (trend −0.8 Å²/ns). Buried "
    "surface area is a **geometric** measure — it is not an affinity, and a "
    "well-enclosed pose is not evidence of binding.",
))

cells.append(md(
    "### 18.5 What is reproducible from this notebook, and what is not",
    "",
    "| Stage | Reproducible from | Runnable here |",
    "|---|---|---|",
    "| RNA-seq, sections 1–16 | this notebook | ✅ yes |",
    "| Docking | `02_Docking/scripts/` 01–25 | ❌ needs Vina / AutoGrid / MGLTools |",
    "| MD build | CHARMM-GUI jobs 8707215842 · 8707261082 | ❌ web service, needs an account |",
    "| MD production | `03_Molecular_Dynamics/md_run/run_md.sh` | ❌ needs GROMACS + a GPU |",
    "| MD analysis | `03_Molecular_Dynamics/scripts/` 05–07 | ❌ Python, not R — but self-contained |",
    "| Figures above | the `.pml` scripts shown beside each one | ❌ needs PyMOL |",
    "",
    "Seeds, box definitions and job IDs are recorded above precisely because the runs",
    "cannot be repeated from inside this notebook — reproducing them means re-running",
    "the external tools with these settings.",
))

# ============================================================ insert into nb
nb = json.load(open(NB, encoding="utf-8"))
before = len(nb["cells"])

idx = next(i for i, c in enumerate(nb["cells"])
           if c["cell_type"] == "markdown"
           and "".join(c["source"]).lstrip().startswith("## **17. Session Information**"))

# renumber the trailing section 17 -> 19
nb["cells"][idx]["source"] = [s.replace("## **17. Session Information**",
                                        "## **19. Session Information**")
                              for s in nb["cells"][idx]["source"]]

nb["cells"][idx:idx] = cells

shutil.copy2(NB, NB + ".bak")
json.dump(nb, open(NB, "w", encoding="utf-8"), ensure_ascii=False, indent=1)

print(f"inserted {len(cells)} cells at index {idx}")
print(f"cells: {before} -> {len(nb['cells'])}")
print(f"size : {os.path.getsize(NB)/1024/1024:.2f} MB   (backup: {os.path.basename(NB)}.bak)")
