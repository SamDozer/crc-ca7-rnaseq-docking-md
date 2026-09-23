# -*- coding: utf-8 -*-
"""render.py — assemble content.py + the project figures into an A4 HTML for Chrome."""
import base64
import io
import os
import re
import sys

from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import content as C
from figures_and_check import FIGS, SUPP   # reuses the verified figure mapping

# repository root - every path below is resolved from here, so the script
# runs from any working directory
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

OUT = os.path.join(REPO_ROOT, "04_Report")
FIGMAP = {n: (t, p, s) for n, t, p, s in FIGS}

CAPTIONS = {
    1: "Overview of the project. RNA-seq identifies the biological context, functional "
       "enrichment interprets it, a ten-gene panel is locked and independently validated, "
       "and CA7 is carried into structure-based work. The right-hand panels show how the "
       "ten candidates compare across the evidence axes used for selection.",
    2: "Principal component analysis of the twelve samples on the 500 most variable genes. "
       "PC1 separates tumour from normal. One sample labelled tumour (GSM1228186) clusters "
       "with the normal group; it was flagged and retained, not removed.",
    3: "Volcano plot of the differential-expression result. Of 19,089 genes tested, 5,038 "
       "reach FDR &lt; 0.05 and 2,854 also pass |log&#8322;FC| &#8805; 1 — 894 up and "
       "1,960 down in tumour.",
    4: "Expression heatmap of the most strongly differentially expressed genes across all "
       "twelve samples, after variance-stabilising transformation.",
    5: "Gene Ontology Biological Process terms over-represented among up-regulated genes. "
       "Cell-cycle and division processes dominate.",
    6: "Gene Ontology Biological Process terms over-represented among down-regulated genes, "
       "showing loss of transport and differentiated epithelial function.",
    7: "The locked ten-gene candidate panel, five up- and five down-regulated. All ten were "
       "confirmed protein-coding before structural assessment.",
    8: "Independent validation in a separate 34-patient cohort. All ten candidates "
       "reproduced in direction and significance.",
    9: "J8I redocking under AutoDock4Zn with the anionic sulfonamide. Crystallographic and "
       "docked poses are shown in their true coordinate frames with no superposition, so "
       "the separation is the real docking error. The zinc-binding head group is reproduced "
       "(0.785 &#197;); the flexible tail is not (whole-ligand RMSD 4.12 &#197;). This is a "
       "partial validation.",
    10: "Docking score across the twenty screened compounds, coloured by chemical class. "
        "Score does not separate the classes: mean &#8722;29.31 for primary sulfonamides "
        "against &#8722;27.62 for the rest, and sulfisoxazole — a secondary sulfonamide — "
        "scores second best overall.",
    11: "Zinc–nitrogen distance for the same twenty compounds. All eleven primary "
        "sulfonamides fall below the 2.5 &#197; criterion; none of the six secondary "
        "sulfonamides does. The three compounds without a zinc-binding group have no "
        "sulfonamide nitrogen to measure.",
    12: "Docking score plotted against zinc coordination distance. The classes separate "
        "along the geometry axis and not along the score axis. This dissociation is the "
        "central structural result of the project.",
    13: "Chlorthalidone in the CA7 active site at AutoDock4Zn pose rank 1, in its actual "
        "docked coordinates. Zn&#8211;N 1.93 &#197; against 1.94 &#197; crystallographic, "
        "with hydrogen bonding to the conserved gatekeeper Thr199.",
    14: "Zinc coordination over the 6 ns trajectory. The Zn&#8211;N distance averages "
        "2.214 &#177; 0.065 &#197; and the site is four-coordinate in all 61 analysed "
        "frames. The offset from the crystallographic 1.94 &#197; appears during "
        "minimisation and is a property of the non-bonded metal model.",
    15: "Protein backbone and ligand RMSD relative to the start of production. Backbone "
        "0.94 &#197; mean; ligand 1.55 &#197;, dominated by the distal ring rather than "
        "the anchoring head group.",
    16: "Per-residue C&alpha; fluctuation. Flexibility is low and concentrated at the chain "
        "termini. RMSF is not converged at 6 ns and is shown as indicative only.",
    17: "Solvent-accessible surface area. The ligand is 87.9 &#177; 1.6 % buried, with an "
        "interface of 320.4 &#177; 6.4 &#197;<sup>2</sup> that is flat across the run.",
    18: "The pocket rendered as a molecular surface at 6 ns, showing the enclosure behind "
        "the burial figure.",
    19: "Production frame 0 (grey) against the 6 ns frame (blue), aligned on the protein "
        "C&alpha;. The head group superimposes on the zinc while the distal ring tilts.",
}

MAXW = 1500


def embed(path, maxw=MAXW, q=88):
    im = Image.open(path).convert("RGB")
    if im.width > maxw:
        im = im.resize((maxw, round(im.height * maxw / im.width)), Image.LANCZOS)
    b = io.BytesIO()
    im.save(b, "JPEG", quality=q, optimize=True)
    return base64.b64encode(b.getvalue()).decode(), im.width, im.height


def figure_block(n, width_pct=80):
    title, path, _ = FIGMAP[n]
    b64, w, h = embed(path)
    tall = h / w > 0.95
    pct = 58 if tall else width_pct
    return (f'<figure class="fig">\n'
            f'  <img src="data:image/jpeg;base64,{b64}" style="width:{pct}%">\n'
            f'  <figcaption><strong>Figure {n}.</strong> {CAPTIONS[n]}</figcaption>\n'
            f'</figure>\n')


def paras(text):
    out = []
    for chunk in re.split(r"\n\s*\n", text.strip()):
        chunk = " ".join(l.strip() for l in chunk.splitlines()).strip()
        if chunk:
            out.append(f"<p>{chunk}</p>")
    return "\n".join(out)


H = []
A = H.append

# ------------------------------------------------------------------ title page
A(f"""<section class="titlepage">
  <div class="tp-kicker">{C.COURSE}</div>
  <h1 class="tp-title">{C.TITLE}</h1>
  <p class="tp-sub">{C.SUBTITLE}</p>
  <div class="tp-rule"></div>
  <p class="tp-authors">{C.AUTHORS}</p>
  <table class="tp-meta">
    <tr><td>Supervisors</td><td>{C.SUPERVISORS}</td></tr>
    <tr><td>Teaching assistants</td><td>{C.TAS}</td></tr>
    <tr><td>Date</td><td>{C.DATE}</td></tr>
  </table>
  <p class="tp-foot">Dataset GSE50760 &middot; Structure PDB 8Q3U &middot;
     All figures and numbers in this report were generated by the author from the
     analyses described herein.</p>
</section>""")

# --------------------------------------------------------------------- abstract
A('<section class="abstractpage">')
A("<h2 class='nonum'>Abstract</h2>")
A(paras(C.ABSTRACT))
A(f"<p class='kw'><strong>Keywords</strong> &nbsp; {C.KEYWORDS}</p>")
A("</section>")

# ----------------------------------------------------------------- introduction
A("<h2>1 &nbsp; Introduction</h2>")
for head, body in C.INTRO:
    A(f"<h3>{head}</h3>")
    A(paras(body))
A(figure_block(1))

# ---------------------------------------------------------------------- methods
A("<h2>2 &nbsp; Materials and Methods</h2>")
for head, body in C.METHODS:
    A(f"<h3>{head}</h3>")
    A(paras(body))

# ---------------------------------------------------------------------- results
A("<h2>3 &nbsp; Results</h2>")
A(paras(C.RESULTS_INTRO))
A("<p class='fignote'><strong>A note on figure numbering.</strong> Several figures were "
  "generated by the analysis scripts with their own title bars, which retain the numbering "
  "used inside those scripts (for example a panel titled &ldquo;Figure 9&rdquo; appears here "
  "as Figure 4). The numbering in this report is authoritative; the mapping from each report "
  "figure to its source image and the script that produced it is given in "
  "<code>FIGURE_LIST.md</code>. The images themselves are unmodified.</p>")
for head, figs, body, _ in C.RESULTS:
    A(f"<h3>{head}</h3>")
    A(paras(body))
    for n in figs:
        A(figure_block(n))

# ------------------------------------------------------------------- discussion
A("<h2>4 &nbsp; Discussion</h2>")
for head, body in C.DISCUSSION:
    A(f"<h3>{head}</h3>")
    A(paras(body))

# ------------------------------------------------------------------- conclusion
A("<h2>5 &nbsp; Conclusion</h2>")
A(paras(C.CONCLUSION))

A("<h2>6 &nbsp; Critical appraisal and proposed improvements</h2>")
A(paras(C.CRITICAL))

# --------------------------------------------------------------- reproducibility
A("<h2>7 &nbsp; Reproducibility summary</h2>")
A("""<div class="repro">
<table>
<tr><th>Stage</th><th>Settings as run</th></tr>
<tr><td>RNA-seq</td><td>DESeq2 (R 4.6.1 / Bioconductor 3.23); filter &#8805;10 counts in
  &#8805;6 samples &#8594; 19,089 genes; design <code>~ patient + condition</code>;
  Wald test, Benjamini&#8211;Hochberg, apeglm shrinkage; thresholds FDR &lt; 0.05 and
  |log&#8322;FC| &#8805; 1</td></tr>
<tr><td>Enrichment</td><td>clusterProfiler; GO BP and KEGG over-representation against the
  19,089-gene background; GSEA ranked on the Wald statistic</td></tr>
<tr><td>Receptor</td><td>PDB 8Q3U (1.10 &#197;), chain A + Zn<sup>2+</sup>, ligand /
  glycerol / 171 waters removed &#8594; 4,219 atoms</td></tr>
<tr><td>Docking</td><td>AutoDock Vina 1.2.7 with <code>--scoring ad4</code>; AutoDock4Zn
  force field; AutoGrid 4.2.6 maps, 58&sup3; points at 0.375 &#197; (21.75 &#197;);
  centre (19.409, 23.598, 3.367) &#197;; exhaustiveness 100; 20 modes; seed 5678;
  8 threads. Plain-Vina redocking used a 22 &#197; box in Dockey v1.0.5</td></tr>
<tr><td>Ligands</td><td>ZINC20; RDKit ETKDGv3 + MMFF94; Meeko 0.7.1 with rigid
  macrocycles; primary sulfonamides prepared anionic, others neutral</td></tr>
<tr><td>MD system</td><td>CHARMM-GUI; CHARMM36m + CGenFF + TIP3P; cubic box, 10 &#197;
  edge distance; 0.15 M NaCl (34 Na<sup>+</sup> / 34 Cl<sup>&#8722;</sup>); 41,271 atoms;
  ligand net charge &#8722;1</td></tr>
<tr><td>MD protocol</td><td>Minimisation; 125 ps NVT and 250 ps NPT with restraints;
  6 ns unrestrained NPT at 310 K / 1 bar, 2 fs, PME, 1.2 nm cut-offs, LINCS;
  GROMACS 2026.3 (CUDA)</td></tr>
<tr><td>Analysis</td><td>MDAnalysis 2.10, mdtraj 1.11, PyMOL 3.1.6; Shrake&#8211;Rupley
  SASA with a 1.4 &#197; probe</td></tr>
</table>
<p class="reprofoot">Analysis code, decision records and limitation logs are archived in
<code>01_RNAseq</code>, <code>02_Docking</code> and
<code>03_Molecular_Dynamics</code>. Every number quoted in this report is listed with its source
file in <code>REPORT_DATA_CHECK.md</code>; every figure is mapped to the script that made
it in <code>FIGURE_LIST.md</code>.</p>
</div>""")

# ------------------------------------------------------------------- references
A("<h2>8 &nbsp; References</h2>")
A('<ol class="refs">')
for r in C.REFERENCES:
    A(f"<li>{r}</li>")
A("</ol>")

# ---------------------------------------------------------------- supplementary
A('<section class="supp">')
A("<h2 class='nonum'>Supplementary material</h2>")
A("<p>Material referred to in the main text but not reproduced there. Supplementary "
  "tables are the analysis output files themselves, cited by path so the values can be "
  "read directly rather than re-typed.</p>")
A("""<table class="supptab">
<tr><th>Item</th><th>Contents</th><th>File</th></tr>
<tr><td>Table S1</td><td>Full DESeq2 result, all 19,089 genes</td>
    <td><code>01_RNAseq/results/DEG/DESeq2_all_results.csv</code></td></tr>
<tr><td>Table S2</td><td>Significant DEGs, and the up / down splits</td>
    <td><code>results/DEG/DESeq2_significant_DEGs.csv</code> and <code>_up/_downregulated</code></td></tr>
<tr><td>Table S3</td><td>GO, KEGG and GSEA enrichment output</td>
    <td><code>01_RNAseq/results/enrichment/</code></td></tr>
<tr><td>Table S4</td><td>Ten-candidate evidence matrix and biotype verification</td>
    <td><code>results/target/candidate_evidence_matrix.csv</code></td></tr>
<tr><td>Table S5</td><td>Twenty screened compounds: class, score, Zn&#8211;N, pose rank</td>
    <td><code>02_Docking/results/screen/final_screen_results.csv</code></td></tr>
<tr><td>Table S6</td><td>Per-frame MD distances, RMSD, RMSF and SASA</td>
    <td><code>03_Molecular_Dynamics/results/md_*.csv</code></td></tr>
<tr><td>Table S7</td><td>Pre-simulation verification of the built MD system</td>
    <td><code>03_Molecular_Dynamics/charmmgui_system_verification.csv</code></td></tr>
</table>""")

for tag, title, paths in SUPP:
    A(f'<h3 class="suppfig">Figure {tag}. {title}</h3>')
    for p in paths:
        b64, w, h = embed(p, maxw=1200, q=85)
        pct = 55 if h / w > 0.95 else 76
        A(f'<figure class="fig sfig"><img src="data:image/jpeg;base64,{b64}" '
          f'style="width:{pct}%"></figure>')

A("</section>")

# --------------------------------------------------------------- contributions
A('<section class="contrib">')
A("<h2 class='nonum'>Author contributions and acknowledgements</h2>")
A("<p>Hossam Mahmoud El-Basiouny carried out every stage of this work: RNA-seq processing and differential-expression analysis, quality control and principal component analysis, functional enrichment (GO, KEGG and GSEA) and its interpretation, selection and independent validation of the candidate panel, target selection, receptor and ligand preparation, docking-protocol development and validation, the twenty-compound AutoDock4Zn screen and candidate selection, molecular-dynamics system preparation, simulation and trajectory analysis, and preparation of all figures, analysis records, the notebook and this report.</p>")
A("<p>The work was carried out under the supervision of Prof. Abdo El-Fiky and Prof. Ahmed Adel, with the support of the teaching assistants Dr. Omnia Gaafer and Dr. Ibrahim M. Ibrahim.</p>")
A("</section>")

# =============================================================== page assembly
CSS = """
@page { size: A4; margin: 25mm 25mm 20mm 25mm;
        @bottom-center { content: counter(page); } }
* { box-sizing: border-box; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font: 10.5pt/1.62 "Cambria","Georgia",serif; color:#1a1a1e; margin:0;
       counter-reset: figcount; }
p { margin: 0 0 3.2mm 0; text-align: justify; hyphens: auto; }
h2 { font: 700 15pt/1.25 "Calibri","Arial",sans-serif; color:#15294a;
     margin: 9mm 0 3mm 0; break-after: avoid; page-break-after: avoid; }
h2.nonum { border-bottom: 1pt solid #15294a; padding-bottom: 1.5mm; }
h3 { font: 600 11pt/1.3 "Calibri","Arial",sans-serif; 
     color:#28405f; margin: 6mm 0 2mm 0; break-after: avoid; page-break-after: avoid; }
code { font: 9pt "Consolas","Courier New",monospace; background:#f2f3f6;
       padding: 0.3mm 0.8mm; border-radius: 1mm; }

/* ---- title page ---- */
.titlepage { height: 247mm; display:flex; flex-direction:column;
             justify-content:center; break-after: page; page-break-after: always; }
.tp-kicker { font: 600 10pt/1 "Calibri",sans-serif; letter-spacing:1.4pt;
             text-transform:uppercase; color:#5d6470; margin-bottom:9mm; }
.tp-title { font: 700 25pt/1.22 "Calibri","Arial",sans-serif; color:#15294a;
            margin:0 0 4mm 0; letter-spacing:-0.3pt; }
.tp-sub { font: 400 13pt/1.4 "Cambria",serif; color:#4a5162; margin:0 0 8mm 0; }
.tp-rule { width:44mm; height:1.6pt; background:#15294a; margin-bottom:8mm; }
.tp-authors { font: 11.5pt/1.7 "Cambria",serif; margin:0 0 9mm 0; text-align:left; }
.tp-meta { border-collapse:collapse; font-size:10pt; margin-bottom:14mm; }
.tp-meta td { padding:1.3mm 0; vertical-align:top; }
.tp-meta td:first-child { width:42mm; color:#5d6470;
                          font:600 9pt "Calibri",sans-serif;
                          text-transform:uppercase; letter-spacing:0.5pt;
                          padding-top:2mm; }
.tp-foot { font-size:8.6pt; color:#6b7280; text-align:left; margin:0; }

/* ---- abstract ---- */
.abstractpage { break-after: page; page-break-after: always; }
.abstractpage p { text-align: justify; }
.kw { font-size:9.3pt; color:#3d4657; margin-top:5mm;
      border-top:0.4pt solid #ccd0d8; padding-top:2.5mm; }

/* ---- figures ---- */
figure.fig { margin: 5mm 0 6mm 0; text-align:center;
             break-inside: avoid; page-break-inside: avoid; }
figure.fig img { border:0.4pt solid #d5d8de; border-radius:1mm; }
figcaption { font: 9pt/1.45 "Calibri","Arial",sans-serif; color:#33383f;
             text-align:justify; margin: 2.5mm auto 0 auto; max-width: 96%; }
figure.sfig { margin: 3mm 0 5mm 0; }
h3.suppfig { margin-top: 7mm; }

/* ---- tables ---- */
.repro table, .supptab, .contribtab { width:100%; border-collapse:collapse;
                                      margin: 2mm 0 3mm 0; font-size:9.2pt; }
.repro th, .supptab th, .contribtab th {
  font:600 8.8pt "Calibri",sans-serif; text-transform:uppercase; letter-spacing:0.4pt;
  color:#15294a; text-align:left; border-bottom:1pt solid #15294a; padding:1.8mm 2mm; }
.repro td, .supptab td, .contribtab td {
  padding:2.2mm 2mm; vertical-align:top; border-bottom:0.4pt solid #dcdfe5;
  line-height:1.5; }
.repro td:first-child, .contribtab td:first-child { width:32mm; font-weight:600; }
.supptab td:first-child { width:22mm; font-weight:600; }
tr { break-inside: avoid; page-break-inside: avoid; }
.fignote { font-size:9pt; color:#3d4657; background:#f4f5f8;
          border:0.4pt solid #dcdfe5; border-radius:1.5mm; padding:2.6mm 3mm;
          margin: 0 0 4mm 0; }
.reprofoot { font-size:8.8pt; color:#4a5162; margin-top:2.5mm; }

/* ---- references ---- */
ol.refs { font-size:9.3pt; line-height:1.5; padding-left:6mm; margin:2mm 0 0 0; }
ol.refs li { margin-bottom:1.8mm; text-align:left; break-inside:avoid; }

/* ---- back matter ---- */
.supp, .contrib { break-before: page; page-break-before: always; }
"""

html = ("<!doctype html>\n<meta charset='utf-8'>\n"
        f"<title>{C.TITLE}</title>\n<style>{CSS}</style>\n" + "\n".join(H))

path = os.path.join(OUT, "build", "report.html")
open(path, "w", encoding="utf-8").write(html)
print(f"wrote {path}  ({len(html)/1024/1024:.2f} MB)")
print(f"  main figures embedded: {len(FIGMAP)}")
print(f"  supplementary figures: {sum(len(p) for _, _, p in SUPP)}")
