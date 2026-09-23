# -*- coding: utf-8 -*-
"""content.py — the manuscript text. Prose only; the renderer handles layout."""

TITLE = ("Integrated RNA-seq and Structural Biology Analysis of Colorectal Cancer "
         "with CA7 Target Characterisation and Ligand Docking")
SUBTITLE = "From differential gene expression to zinc-site docking and molecular dynamics"

AUTHORS = "Hossam Mahmoud El-Basiouny"
SUPERVISORS = "Prof. Abdo El-Fiky · Prof. Ahmed Adel"
TAS = "Dr. Omnia Gaafer · Dr. Ibrahim M. Ibrahim"
COURSE = "Biotechnology Summer Project"
DATE = "August 2026"

KEYWORDS = ("colorectal cancer · RNA-seq · DESeq2 · functional enrichment · carbonic "
            "anhydrase VII · molecular docking · AutoDock4Zn · zinc coordination · "
            "molecular dynamics · CHARMM36m")

ABSTRACT = """
Transcriptomic studies of colorectal cancer routinely produce lists of differentially
expressed genes, but such lists say little about whether any individual protein is
structurally tractable. We combined a paired RNA-seq analysis with structure-based
modelling to follow one gene from an expression signal through to a simulated
protein–ligand complex. Paired tumour and normal RNA-seq from six patients (twelve
samples, GSE50760) was analysed with DESeq2 using a patient-blocked design. Of 19,089
genes tested, 5,038 were significant at FDR &lt; 0.05, and 2,854 also passed a
|log&#8322;FC| &#8805; 1 effect-size threshold, comprising 894 up-regulated and 1,960
down-regulated genes. Gene Ontology and KEGG over-representation, together with gene set
enrichment analysis, separated a proliferative programme in the up-regulated genes from
a loss of differentiated colonic epithelial and transport functions in the
down-regulated genes. From a locked ten-gene panel, carbonic anhydrase VII (CA7;
log&#8322;FC &#8722;5.06, adjusted <em>p</em> = 1.4 &times; 10<sup>&#8722;12</sup>) was
selected for structural work on the combination of strong differential expression and
the availability of high-resolution ligand-bound crystal structures. Docking used PDB
8Q3U (1.10 &#197;). Standard AutoDock Vina failed to reproduce the crystallographic pose
of the co-crystallised inhibitor J8I, placing it 10.07 &#197; away even at maximal
exhaustiveness; diagnosis attributed this to scoring rather than to search, since
near-native conformations were generated but ranked below incorrect ones. A controlled
2 &times; 2 experiment showed that only the combination of the AutoDock4Zn force field
with an anionic sulfonamide representation recovered the zinc-binding head group
(head-group RMSD 0.785 &#197;; whole-ligand RMSD 4.12 &#197;), which we report as a
partial rather than complete validation. Screening twenty ZINC20 compounds under this
protocol, all eleven primary sulfonamides adopted zinc-coordinating poses
(Zn&#8211;N &lt; 2.5 &#197;) while none of the six secondary sulfonamides and none of the
three compounds lacking a zinc-binding group did; docking score, by contrast, did not
separate the classes. Chlorthalidone was selected as the most mechanistically plausible
candidate. A 6 ns explicit-solvent molecular-dynamics simulation of the complex remained
structurally stable. These are computational structural results and are not evidence of
binding or inhibition.
"""

# ---------------------------------------------------------------- INTRODUCTION
INTRO = [
    ("1.1 Colorectal cancer and transcriptomic dysregulation", """
Colorectal cancer is among the most common malignancies worldwide and remains
molecularly heterogeneous, which is part of why treatment response varies so widely
between patients. RNA sequencing has become the standard way of describing that
heterogeneity, because it measures the whole transcriptome at once and can be applied to
the small tissue quantities available from surgical resection. Comparing tumour tissue
with matched normal mucosa from the same patient is a particularly clean design: it
removes inter-individual variation in genetic background, diet and microbiome, all of
which otherwise inflate the apparent noise in an expression comparison.
"""),
    ("1.2 Why differential expression alone is not enough", """
A differential-expression analysis produces a ranked list of genes, and it is tempting to
read the top of that list as a list of interesting targets. This is misleading for two
reasons. First, statistical significance depends heavily on expression level: a modestly
changed but highly expressed gene can reach a smaller adjusted <em>p</em>-value than a
dramatically changed but lowly expressed one. Second, and more importantly for this
project, significance says nothing about whether a protein is structurally tractable. A
gene may be the most significant in the dataset and still have no solved structure, no
defined binding pocket, and no realistic route to computational modelling. Any project
that intends to continue from transcriptomics into structural work therefore needs an
explicit second filter that asks structural rather than statistical questions.
"""),
    ("1.3 Functional enrichment as biological interpretation", """
Enrichment analysis is the standard bridge between a gene list and a biological
statement. Over-representation analysis asks whether a defined set of genes — here the
up- and down-regulated sets separately — contains more members of a given pathway than
chance would predict. Gene set enrichment analysis instead uses the whole ranked list, so
it can detect coordinated but individually modest shifts that over-representation misses
entirely. Running both is worthwhile because they fail in different ways. We treated
enrichment as interpretation rather than as evidence: it tells us what kind of biology
the expression changes describe, which in turn tells us whether a candidate protein sits
in a coherent context.
"""),
    ("1.4 Carbonic anhydrases and CA7", """
The carbonic anhydrases are a family of zinc metalloenzymes that catalyse the reversible
hydration of carbon dioxide to bicarbonate and a proton. The catalytic zinc sits at the
base of a conical active site, held by three histidine residues, with the fourth
coordination position occupied by a water molecule or hydroxide ion in the resting
enzyme. This fourth position is what makes the family so amenable to inhibitor design:
aromatic sulfonamides displace the zinc-bound water and coordinate the metal directly
through a deprotonated nitrogen, an interaction that has been characterised in a large
number of crystal structures. CA7 is a cytosolic isoform with high catalytic activity,
expressed in brain and in the gastrointestinal tract.
"""),
    ("1.5 Why CA7 was selected, and how that framing is constrained", """
CA7 was chosen from the locked ten-gene panel not because it had the largest fold change
but because it combined a strong, reproducible expression signal with unusually good
structural resources: eleven solved crystal structures, ten of them with a drug-like
ligand bound, the best at 1.10 &#197; resolution. That combination makes it a realistic
subject for an undergraduate structural exercise in a way that most differentially
expressed genes are not.

It is important to be precise about what this does and does not license. In our data CA7
is strongly <em>down</em>-regulated in tumour tissue. Loss of a gene in cancer does not
make its protein a therapeutic target, and nothing in this project supports the idea that
inhibiting CA7 would treat colorectal cancer. We therefore treat CA7 in three narrower
ways: as a CRC-associated marker whose structure is worth characterising, as a
well-behaved system for studying how zinc-site recognition is modelled computationally,
and as an entry point to the isoform-selectivity problem that runs through the whole
carbonic anhydrase family. Every structural statement in this report should be read
against that framing.
"""),
    ("1.6 Why docking to a zinc site is difficult", """
Most docking scoring functions were parameterised on protein–ligand complexes dominated
by hydrophobic contact, hydrogen bonding and shape complementarity. A catalytic zinc site
breaks several of the assumptions behind that parameterisation. Coordination to a metal
is partly covalent and strongly directional, and it depends on the ligand's protonation
state in a way that ordinary hydrogen bonding does not: a neutral sulfonamide and its
deprotonated anion are chemically different species with different affinities for a
metal. AutoDock Vina, in particular, has no explicit electrostatic term at all. A method
that works well on a hydrophobic pocket can therefore fail on a metalloenzyme for reasons
that have nothing to do with how thoroughly it searches. Recognising this distinction —
between failing to find a pose and failing to rank it correctly — turned out to be the
central methodological problem of this project.
"""),
    ("1.7 Objective", """
The objective was to carry a single transcriptomic observation through to a structural
hypothesis with every step documented, and to report honestly where the standard
methodology broke down. Concretely, we asked whether a chemically appropriate treatment
of the zinc site could reproduce a known crystallographic binding mode, whether a small
compound screen with built-in negative controls would separate compounds by the correct
mechanism, and whether the resulting complex remained structurally stable in explicit
solvent.
"""),
]

# ---------------------------------------------------------------- METHODS
METHODS = [
    ("2.1 Dataset and design", """
Raw counts for GSE50760 were obtained for twelve samples: primary tumour and matched
normal colon tissue from six patients. The supplied metadata contained only a condition
label, so the patient pairing was recovered from the GEO sample titles and added
explicitly. This mattered, because it allowed a blocked design that removes each
patient's baseline before testing the tumour effect.
"""),
    ("2.2 Filtering and differential expression", """
Genes were retained if they had at least 10 counts in at least six samples, the size of
the smaller group, leaving 19,089 of 39,376 features. Differential expression used DESeq2
with the design <code>~ patient + condition</code>, with normal as the reference level, so
a positive log&#8322;fold change means higher expression in tumour. Significance was
assessed by Wald test with independent filtering and Benjamini–Hochberg correction, and
fold-change estimates were stabilised with apeglm shrinkage.

Two thresholds are reported throughout. The statistical threshold alone (FDR &lt; 0.05)
gives 5,038 genes. Adding an effect-size requirement of |log&#8322;FC| &#8805; 1 reduces
this to 2,854. The second threshold is a convention rather than a biological boundary; it
was applied because a two-fold change is a reasonable floor for a gene to be worth
following up individually, and because the unfiltered list is too large to interpret. We
report both numbers so the effect of that choice is visible.
"""),
    ("2.3 Functional enrichment", """
Enrichment was run separately on the up- and down-regulated sets rather than on the
combined list, since opposing programmes would otherwise cancel. Gene Ontology Biological
Process and KEGG over-representation used clusterProfiler against a background of all
19,089 tested genes, with Benjamini–Hochberg adjustment and redundancy reduction applied
to the GO terms. Gene set enrichment analysis was run over the full ranked list using the
Wald statistic rather than raw fold change, so that both significance and direction
inform the ranking. All reported terms come from the analysis outputs; none were added
from prior expectation.
"""),
    ("2.4 Candidate panel and target selection", """
A ten-gene panel was locked from the differential-expression result and not revised
afterwards. All ten were confirmed protein-coding against NCBI Gene and Ensembl; this
check was added after an earlier screening step, based on the absence of a UniProt
cross-reference, proved unreliable as evidence of non-coding status. Candidates were then
assessed on structural criteria — whether an experimental structure exists, whether
ligand-bound structures exist, the resolution of the best structure, the presence of a
defined and enclosed binding pocket, and whether the pocket is tractable for docking.
CA7 and CDH3 led on combined transcriptional and structural evidence, and CA7 was carried
forward. The panel was reproduced in an independent cohort before the structural work
began (Section 3.4).
"""),
    ("2.5 Receptor preparation", """
PDB entry 8Q3U (X-ray, 1.10 &#197;) was used. The deposited structure contains one protein
chain, the catalytic Zn<sup>2+</sup>, the co-crystallised benzenesulfonamide inhibitor
J8I, one glycerol cryoprotectant and 171 ordered waters. The ligand, glycerol and all
waters were removed and the zinc retained, giving a receptor of 4,219 atoms — 4,218
protein atoms and one zinc. The atom count is exact: 4,459 deposited atoms minus 57
(J8I), 12 (glycerol) and 171 (water). The original deposition was kept untouched as the
experimental reference throughout.

Retention of the metal site was confirmed by selecting all atoms within 4 &#197; of the
zinc and checking them against the UniProt annotation for P43166. The three histidines
His94, His96 and His119 in PDB numbering correspond to His96, His98 and His121 in UniProt
numbering, a +2 offset established from the structure's own SEQADV records rather than
assumed.
"""),
    ("2.6 Docking site and the two box definitions", """
The search box was centred on the centroid of the crystallographic J8I ligand at
(19.409, 23.598, 3.367) &#197;. Two box specifications appear in this report because two
engines were used, and they are not identical. The plain-Vina redocking runs used a
22 &times; 22 &times; 22 &#197; box specified directly in &#197;ngstr&ouml;m. The
AutoDock4Zn runs used AutoGrid maps of 58 &times; 58 &times; 58 points at 0.375 &#197;
spacing, which is 21.75 &#197; per side. The difference is immaterial to any conclusion,
but both values are stated where they apply rather than rounded together.
"""),
    ("2.7 Redocking validation and the failure that followed", """
Before screening anything new, the crystallographic ligand was removed, prepared
independently and re-docked into the empty receptor. The conventional acceptance
criterion, fixed in advance, was a whole-ligand RMSD of 2 &#197; or better against the
crystal pose.

Standard AutoDock Vina failed this test. Exhaustiveness was raised across successive runs
to a maximum of 100, with an explicit seed, and the incorrect orientation persisted. The
final run in this series is fully logged: exhaustiveness 100, seed 5678, twenty binding
modes, eight CPU threads. The intermediate exhaustiveness values were not recorded in the
project log and are therefore not quoted here.

The diagnosis rested on separating two quantities that are easy to confuse. When the
docked pose was superimposed onto the crystal pose by least-squares fitting, the RMSD was
low, meaning the conformation was essentially correct. Measured in place, without
superposition, the RMSD was 10.07 &#197;, and the ligand centroid was only 1.58 &#197;
from the crystallographic centroid while the molecule was rotated by roughly 157°. In
other words, the correct conformation had been generated, in the correct location, facing
the wrong way. Examining all twenty output poses confirmed the point: near-native poses
were present at ranks 5 and 6, mis-ranked by less than 0.5 kcal/mol against a scoring
function whose own error is several times larger. Raising exhaustiveness further could not
have helped, because the search was not what had failed.
"""),
    ("2.8 The 2 × 2 experiment", """
Two candidate explanations remained: the zinc was not being modelled, and the ligand was
in the wrong protonation state. Rather than change both, we ran the full factorial —
standard Vina against AutoDock4Zn, each with the neutral and the anionic sulfonamide —
holding receptor, box, seed and exhaustiveness constant. AutoDock4Zn adds a tetrahedral
pseudo-atom above the metal and a specific interaction term for acceptor nitrogens. This
pseudo-atom is a feature of the docking representation only; it is not an atom of the
protein and was excluded from everything downstream.

Three of the four cells failed at approximately 10 &#197;. Only AutoDock4Zn combined with
the anionic ligand recovered the binding mode, giving a whole-ligand RMSD of 4.12 &#197;
with the zinc-binding head group reproduced to 0.785 &#197; and a predicted Zn&#8211;N
distance of 2.19 &#197; against 1.94 &#197; experimentally. Since the pre-registered
2 &#197; criterion was not met for the whole ligand, this is reported as a
<strong>partial validation</strong> and the screen that follows is interpreted on
coordination geometry rather than on score ranking.
"""),
    ("2.9 Compound set and ligand preparation", """
Twenty compounds were drawn from ZINC20 with the composition fixed before any docking:
eleven primary sulfonamides, which can form the anionic zinc coordination; six secondary
sulfonamides, which carry the same functional group but cannot deprotonate to the same
anion; and three compounds with no zinc-binding group at all. The secondary sulfonamides
are the informative negative control, because they are chemically similar to the
positives and differ specifically in the feature the mechanism requires.

Ligands were built from SMILES with RDKit and converted with Meeko. Primary sulfonamides
were prepared in the anionic, zinc-binding form with the sulfonamide nitrogen typed as an
acceptor; secondary sulfonamides and the non-sulfonamide compounds were left neutral.
This is not an advantage granted to the positives — it is the chemistry the 2 × 2
experiment had just demonstrated. Every prepared file was inspected before docking, and
that inspection caught two preparation errors that would otherwise have propagated
silently.
"""),
    ("2.10 Docking the twenty compounds", """
All twenty were docked under identical conditions: the same receptor with its zinc
pseudo-atom, one shared set of AutoDock4Zn grid maps covering the union of all ligand atom
types, the same box, AD4 scoring through AutoDock Vina 1.2.7, exhaustiveness 100, twenty
binding modes, explicit seed 5678 and eight CPU threads. The box was not re-centred for
any compound, and no pose was selected by hand before the complete screen existed.
"""),
    ("2.11 Candidate selection", """
Selection was hierarchical and deliberately did not lead with score. Compounds were first
required to be mechanistically capable of the interaction, which restricts the field to
the primary sulfonamides. Among those, zinc geometry was assessed against the
crystallographic reference, then pose quality — whether the coordinating pose was also the
top-ranked pose — then whether the pose reproduced the canonical carbonic anhydrase
contact pattern. Docking score was consulted last, as supporting rather than deciding
evidence.
"""),
    ("2.12 Molecular-dynamics system preparation", """
The selected pose was carried into molecular dynamics without alteration: every heavy-atom
and polar-hydrogen coordinate identical to the docking output, verified to 0.000000 &#197;.
Bond orders and the formal charge were restored from a template, the non-polar hydrogens
absent from the united-atom docking file were added at standard geometry, and thirteen
side chains modelled in two alternate conformations in the crystal structure were resolved
to a single conformer; none of those thirteen lies within 8 &#197; of the zinc.

The system was built with CHARMM-GUI. The first attempt failed: ligand topology generated
in a separate module used different atom names from the coordinate file, and the PDB
reader stopped with undefined coordinates around the ligand sulfur. Letting the system
builder generate the ligand parameters itself, from the same input, resolved this by
producing topology and coordinates in one pass.

A second and more consequential problem followed. The ligand was rebuilt as the
<em>neutral</em> sulfonamide rather than the anion, because the MOL2 format supplied to
the parameteriser cannot express a formal charge — its charge column holds partial
charges. This was detected by auditing the generated topology rather than by any warning,
and was corrected by rebuilding from a format that carries the charge explicitly. The
final system contains the intended anionic ligand at a net charge of &#8722;1, confirmed
in the built topology file.
"""),
    ("2.13 Simulation protocol", """
The final system comprises CA7, the catalytic zinc, chlorthalidone, 12,379 TIP3P waters
and 0.15 M NaCl (34 Na<sup>+</sup>, 34 Cl<sup>&#8722;</sup>) in a cubic box, totalling
41,271 atoms. The protein used CHARMM36m and the ligand CGenFF. Histidine tautomers at
the metal site were set to match the crystallographic coordination: His94 and His96 as
HSD, His119 as HSE, in each case placing the hydrogen on the nitrogen not facing the
zinc.

Energy minimisation was followed by 125 ps of NVT and 250 ps of NPT equilibration, both
with positional restraints on protein and ligand heavy atoms, then 6 ns of unrestrained
NPT production at 310 K and 1 bar with a 2 fs timestep, particle-mesh Ewald
electrostatics, 1.2 nm cut-offs and constrained bonds to hydrogen. Simulations ran in
GROMACS 2026.3 with GPU acceleration.

The NPT equilibration stage is not part of the standard generated protocol and was added
because the NVT stage finished at &#8722;1094 bar, indicating the initial box was under
tension. Without it the opening of the production run would have been box relaxation
rather than sampling.
"""),
    ("2.14 Analysis", """
Trajectory analysis used MDAnalysis and mdtraj. Distances from the zinc to the ligand
nitrogen and to the three coordinating histidines were measured per frame, as were
minimum heavy-atom distances to the residues forming the docking contact shell. RMSD was
computed after fitting on the protein backbone; RMSF was computed on C&alpha; atoms after
alignment to the average structure. Solvent-accessible surface area used the
Shrake–Rupley algorithm with a 1.4 &#197; probe on periodicity-corrected coordinates.
"""),
]

# ---------------------------------------------------------------- RESULTS
RESULTS_INTRO = """
The results follow the order in which the work was done, because each stage constrained
the next. Figure 1 summarises the whole pipeline.
"""

RESULTS = [
    ("3.1 Sample structure and quality", [1, 2], """
Principal component analysis separated tumour from normal along the first component,
which accounts for just over half of the variance in the 500 most variable genes
(Figure 2). One sample labelled as tumour, GSM1228186, clusters with the normal samples
instead. Its correlation with its own matched normal is 0.997, higher than any
normal-to-normal correlation between different patients. We flagged this sample but did
not remove it. The paired design limits the damage: because the model tests tumour against
normal within each patient, a patient whose two samples resemble each other contributes a
near-null contrast, which costs statistical power rather than creating false positives.
Removing a sample on the basis of it not showing the expected result would have been the
less defensible choice.
""", "figure"),

    ("3.2 Differential expression", [3, 4], """
Of the 19,089 genes tested, 5,038 reached FDR &lt; 0.05. Requiring in addition a two-fold
change reduced this to 2,854 genes: 894 up-regulated and 1,960 down-regulated in tumour
(Figure 3). The asymmetry is itself informative — roughly twice as many genes lose
expression as gain it, which is consistent with tumour tissue losing the specialised
programme of differentiated colonic epithelium rather than simply switching on a
proliferative one. The expression heatmap (Figure 4) shows the corresponding sample
structure, with the flagged sample again sitting with the normals.
""", "figure"),

    ("3.3 What the enrichment analysis showed", [5, 6], """
The two directions gave clearly different biology. The up-regulated genes were enriched
for cell-cycle and cell-division processes — chromosome segregation, mitotic nuclear
division, DNA replication — the expected signature of proliferating tissue (Figure 5).
The down-regulated genes were enriched for transport and differentiated epithelial
functions, including ion transport and digestive processes, together with immune terms
(Figure 6).

The immune signal deserves care in interpretation. Bulk RNA-seq measures a mixture of
cell types, so a change in an immune-related term can reflect a change in the proportion
of immune cells present in the tissue rather than a change in expression within any one
cell type. We report these terms as they came out of the analysis and note that
distinguishing the two explanations would require deconvolution or single-cell data that
this dataset does not provide.

Gene set enrichment analysis over the full ranked list recovered themes that
over-representation missed, notably ribosome biogenesis and rRNA processing, where
individual genes shift by less than two-fold but do so coherently. That is exactly the
regime over-representation is blind to, and it is the reason both analyses were run.
""", "figure"),

    ("3.4 Candidate panel and independent validation", [7, 8], """
The locked panel comprised KRT80, ETV4, CDH3, STC2 and CGREF1 among the up-regulated
genes, and CA4, MS4A12, CLCA4, TMIGD1 and CA7 among the down-regulated (Figure 7). All
ten were confirmed protein-coding.

Before committing to structural work we tested whether the panel was reproducible. In an
independent cohort of 34 patients from a different country, platform and study purpose,
all ten candidates reproduced in direction and significance, with 97.8 % agreement on the
broader signature (Figure 8). CA7 in particular moved from log&#8322;FC &#8722;5.06 in
the discovery data to &#8722;5.04 in validation. This does not make CA7 a therapeutic
target, but it does establish that the expression change being used to justify the
structural work is not an artefact of one small dataset.
""", "figure"),

    ("3.5 The redocking failure and what it revealed", [9], """
Standard Vina placed the crystallographic ligand 10.07 &#197; from its known position,
and additional search effort did not help. As described in Section 2.7, the failure was
one of scoring rather than search: correct conformations were generated in the correct
part of the site but ranked below incorrect orientations.

The 2 × 2 experiment isolated the cause. Neither treating the zinc explicitly nor
deprotonating the ligand was sufficient alone — both failed at approximately 10 &#197; —
but together they recovered the binding mode (Figure 9). The zinc-binding head group was
reproduced to 0.785 &#197;, with a predicted Zn&#8211;N distance of 2.19 &#197; against
1.94 &#197; in the crystal. The flexible distal tail was not reproduced, and the
whole-ligand RMSD of 4.12 &#197; does not meet the 2 &#197; criterion set in advance.

We report this as a partial validation and mean it literally. The part of the molecule
that the rest of the project depends on — the group that contacts the metal — is
reproduced well. The part that is not reproduced is a solvent-exposed flexible tail. That
distinction is what makes it reasonable to continue, but it is also why the screen is
interpreted on geometry rather than on score.
""", "figure"),

    ("3.6 The twenty-compound screen", [10, 11, 12], """
This is the central structural result of the project, and it is a result about method as
much as about chemistry.

Ranking the twenty compounds by docking score does not separate them by class
(Figure 10). The mean score for the eleven primary sulfonamides is &#8722;29.31 against
&#8722;27.62 for the other nine, a difference far smaller than the spread within either
group. Only seven of the eleven primary sulfonamides fall within the eleven best-scoring
compounds, which is close to what chance would give. Most tellingly, sulfisoxazole — a
secondary sulfonamide that cannot form the anionic coordination at all — scores second
best overall. A screen ranked on score would have promoted a compound that is
mechanistically incapable of the interaction being screened for.

Measuring the zinc coordination geometry instead separates the classes completely
(Figure 11). All eleven primary sulfonamides adopt poses with a Zn&#8211;N distance below
2.5 &#197;. None of the six secondary sulfonamides does. The three compounds without a
zinc-binding group have no sulfonamide nitrogen at all, so no such distance exists to
measure; they are counted as non-coordinating, which is a stronger negative than a long
distance would have been. The 2.5 &#197; criterion was fixed before the screen ran, not
fitted afterwards.

Plotting the two quantities against each other makes the dissociation explicit
(Figure 12): the compounds separate cleanly along the geometry axis and not at all along
the score axis. In a metal-coordinating system, and with a scoring function whose own
error is comparable to the differences being ranked, a mechanistic geometric criterion
carried more information than the score did. We would not generalise this beyond
metalloenzymes on the strength of one screen, but within this system the conclusion is
unambiguous.
""", "figure"),

    ("3.7 The selected candidate", [13], """
Chlorthalidone (ZINC000000057255) was selected. Its zinc coordination is the closest of
all twenty compounds to the crystallographic reference at 1.93 &#197; against 1.94
&#197;; its coordinating pose is also its top-ranked pose, which is not true of every
positive — dorzolamide and acetazolamide both required a lower-ranked pose; and the pose
reproduces the canonical contact pattern, including hydrogen bonding to the conserved
gatekeeper Thr199 (Figure 13). It also carries the best docking score in the screen at
&#8722;30.906 on the AD4 map scale, but that was the last criterion consulted rather than
the first, and on the evidence of Figure 10 the score alone would not have distinguished
it from compounds incapable of the interaction. The score is a scoring-function value on
that map scale; it is not a binding affinity, and it is not comparable to Vina scores or
to the value obtained for the J8I validation ligand, which was prepared by a different
route.

Chlorthalidone is a thiazide-like diuretic and a known carbonic anhydrase inhibitor. Its
selection is therefore a coherence result: a protocol built to identify zinc-coordinating
compounds recovered a compound already known to engage this enzyme family. That is what a
working method should do, and it is emphatically not a discovery.
""", "figure"),

    ("3.8 Molecular dynamics of the selected complex", [14, 15, 16], """
The complex was simulated for 6 ns in explicit solvent. The zinc coordination shell held
throughout: the Zn&#8211;N distance averaged 2.214 &#177; 0.065 &#197; and never exceeded
2.424 &#197;, and the site was four-coordinate in every one of the 61 analysed frames
(Figure 14). The distance sits about 0.28 &#197; longer than the crystallographic value
and stays there, which is a systematic offset of the non-bonded metal model rather than a
drift; it appeared during minimisation, before any dynamics.

Globally the system was stable. Protein backbone RMSD averaged 0.94 &#197; with a maximum
of 1.27 &#197;, and the ligand, fitted on the protein, averaged 1.55 &#197; (Figure 15).
The ligand's displacement is dominated by its distal ring rather than by the anchoring
head group. Per-residue flexibility was low and concentrated at the chain termini, with a
mean C&alpha; RMSF of 0.63 &#197; and a maximum of 1.89 &#197; at the C-terminus
(Figure 16). Radius of gyration was constant at 17.77 &#177; 0.05 &#197;.
""", "figure"),

    ("3.9 Burial and contacts", [17, 18, 19], """
Surface-area analysis shows the ligand deeply enclosed: 87.9 &#177; 1.6 % of its surface
is buried, leaving roughly 61 &#197;<sup>2</sup> of 502 &#197;<sup>2</sup> exposed, with a
buried interface of 320.4 &#177; 6.4 &#197;<sup>2</sup> that is flat across the run
(Figure 17, Figure 18). All ten residues of the docking contact shell were maintained in
every frame, including the Thr199 contact at 2.85 &#177; 0.10 &#197;.

Comparing the first and last frames of the production run, the active site moved less
than the protein as a whole — the zinc shifted 0.54 &#197; and its histidines 0.68 &#197;
against 1.11 &#197; for the backbone (Figure 19).

These numbers describe stability, not affinity. Their interpretation is constrained by
the model in a specific and important way, discussed in Section 4.9.
""", "figure"),
]

# ---------------------------------------------------------------- DISCUSSION
DISCUSSION = [
    ("4.1 What the transcriptomic result describes", """
The dominant feature of the expression data is not the gain of a proliferative programme
but the loss of a differentiated one. Twice as many genes fall as rise, and the
down-regulated set is enriched for the transport and digestive functions that define
mature colonic epithelium. Several members of the locked panel — CA4, MS4A12, CLCA4,
TMIGD1 and CA7 — are markers of that differentiated state. Read this way, the panel is
less a list of candidate drug targets than a description of what the tissue has stopped
doing, which is a coherent and well-supported picture but a different one from how
top-gene lists are often presented.
"""),
    ("4.2 CA7 as a structural subject", """
CA7 was a reasonable choice for structural work for reasons that are largely
methodological. It has a small, well-defined, enclosed active site; it has high-resolution
structures with drug-like ligands already bound, which provides a built-in test of any
docking protocol; and its chemistry is well enough understood that a wrong answer is
recognisable as wrong. For a project whose aim was to learn whether a pipeline can be
made to work honestly, having a ground truth available mattered more than novelty.
"""),
    ("4.3 Why the standard method failed, and what that tells us", """
The most useful result in the structural half of this project is a negative one. Standard
Vina failed on a system where a correct answer was known, and the manner of its failure
was diagnostic. Because the near-native pose was generated but mis-ranked by less than
0.5 kcal/mol, the problem could be localised to the scoring function rather than the
conformational search — and that localisation is what made the fix findable. Had we
responded to the failure by increasing exhaustiveness, which is the reflexive move, we
would have spent a great deal of compute confirming that the search was never the
limitation.

Two features of Vina's scoring explain the failure. It has no explicit electrostatic
term, so a formally charged coordinating nitrogen is not treated differently from a
neutral one; and with the zinc untreated, the metal contributes almost nothing to
discriminating orientations. The ligand was therefore free to satisfy shape and
hydrophobic terms in an orientation that placed the wrong end of the molecule at the
metal.
"""),
    ("4.4 Why the combined fix worked", """
AutoDock4Zn adds a directional interaction term keyed to acceptor nitrogens near the
metal, which supplies the orientational information Vina lacked. But the term is keyed on
atom type, and a neutral sulfonamide nitrogen is not typed as an acceptor — which is why
the force field alone did not help. Deprotonating the ligand alone did not help either,
because plain Vina has no electrostatic term to notice the change. Only the combination
made the metal contribution both present and applicable. The 2 × 2 design is what made
this legible; changing both variables at once would have produced the right answer with
no understanding of why.
"""),
    ("4.5 Why the score remained unreliable", """
Recovering the geometry did not make the score trustworthy, and the screen makes this
plain. Docking scores are approximate values whose reported error is comparable to the
differences being used to rank compounds, and the AD4 score used here is a scoring-function
value on a map scale rather than a measured affinity. The specific failure — sulfisoxazole
scoring second while being mechanistically incapable of the interaction — illustrates the
general point that a scoring function rewards shape and contact complementarity, which a
close chemical analogue of a true binder will have in abundance.
"""),
    ("4.6 What the negative controls bought", """
The value of the screen came almost entirely from its design. Six secondary sulfonamides
are a much harder negative control than six unrelated molecules would have been: they
share the functional group, the aromatic scaffold and most of the shape, and differ
specifically in the feature the mechanism requires. That they all failed the geometric
criterion while all eleven positives passed is a far stronger statement than the same
result against caffeine and diazepam alone. Building the controls into the set before
docking, rather than assembling twenty arbitrary compounds, is what turned the screen from
a ranking exercise into a testable prediction.
"""),
    ("4.7 What selecting chlorthalidone does and does not mean", """
Chlorthalidone was selected as the most mechanistically plausible candidate, and it is
already a known carbonic anhydrase inhibitor. This coincidence is the point: it is a
coherence check on the protocol, not a discovery. Recovering a compound whose activity
against this enzyme family is already established is what a functioning method should do,
and it would have been more worrying had the protocol promoted something with no
precedent.

One chemical caveat is worth stating. Chlorthalidone has a single stereocentre and is used
clinically as a racemate; the docked and simulated molecule is one enantiomer. Simulating
a single enantiomer is standard practice, but the results speak for that enantiomer only.
"""),
    ("4.8 Reading the molecular-dynamics result", """
The simulation shows that a chemically consistent model of the complex can be built,
solvated and integrated for 6 ns without the protein unfolding, the box misbehaving or
the pose dissociating. Every stability measure was well behaved, and the active site was
in fact more rigid than the protein as a whole.

The interpretation is limited by the zinc model in a way that must not be glossed. The
metal is represented as a non-bonded ion: a +2 point charge with Lennard-Jones parameters
and no bonded terms to the histidines or the ligand. Nothing in the force field enforces
tetrahedral geometry or a coordination number of four. This has two consequences. First,
the coordination distances are an outcome of the simulation rather than a constraint, which
is what makes them worth reporting at all. Second, and cutting the other way, a formally
negative ligand sitting beside an unshielded +2 point charge is strongly attracted for
electrostatic reasons alone. Part of the perfect four-coordination and part of the 87.9 %
burial are therefore attributable to the charge model rather than to the chemistry of the
complex. A bonded or dummy-atom metal model would reproduce the geometry better, but it
would <em>impose</em> the coordination the simulation is meant to test, and we judged that
a worse trade for this purpose.

A second limitation concerns the ligand parameters. The zinc-binding group is unusual, and
the general force field has no atom type for a deprotonated sulfonamide. It assigned the
group by analogy to a sulfoximine, reporting parameter and charge penalties of 156.5 and
110.0 against its own guidance that values above 50 indicate a poor analogy requiring
extensive validation. The internal geometry of the ligand around the sulfonamide is
therefore not trustworthy. The zinc–nitrogen distance is on firmer ground, being governed
by non-bonded terms, but anything depending on the S&#8211;N geometry inherits this
uncertainty. We did not hand-edit the parameters to reduce the penalty.
"""),
    ("4.9 Limitations", """
Several limitations constrain what the structural half of this project can support, and
they compound rather than sit independently.

The redocking validation was partial rather than complete, so every downstream pose is a
prediction from a protocol that reproduces the zinc anchor but not full ligand placement.
The receptor was a single rigid crystal conformation, so induced fit is absent and the
pocket shape carries the imprint of the ligand originally co-crystallised in it. All
crystallographic waters were removed, which in carbonic anhydrases is a real
simplification because the zinc-bound water is mechanistically central. The compound set
was small and deliberately unbalanced towards positives. No experimental affinity data was
obtained for any compound against CA7, so nothing here is calibrated against measurement.
The molecular dynamics used a non-bonded metal model, ligand parameters carrying high
analogy penalties, and a single 6 ns trajectory with no replicates, which is enough to
demonstrate numerical stability and not enough for any equilibrium property, for residence
time, or for distinguishing genuine behaviour from one trajectory's luck.

Finally and most importantly, all of this is computational. Docking scores are not
affinities, a stable simulation is not evidence of binding, and none of it substitutes for
a biochemical assay.
"""),
]

# ------------------------------------------------------------- CONCLUSION
CONCLUSION = """
The paired RNA-seq analysis identified extensive tumour-associated transcriptional change
in colorectal tissue, dominated by loss of differentiated epithelial function rather than
by gain of proliferative signalling. From a locked and independently reproduced ten-gene
panel, CA7 was selected as a structurally tractable CRC-associated protein — on the
strength of its structural resources, not as a therapeutic proposition, since it is
down-regulated in tumour.

Standard AutoDock Vina failed to reproduce the crystallographic zinc-binding orientation
of the co-crystallised ligand, and the failure was localised to the scoring function
rather than to conformational search. AutoDock4Zn combined with an anionic sulfonamide
representation recovered the zinc-binding head group, giving a partial validation in which
the metal anchor is reproduced and the flexible tail is not. Under that protocol, a
twenty-compound screen with built-in negative controls separated the chemical classes
perfectly on zinc coordination geometry and not at all on docking score. Chlorthalidone
was selected as the most mechanistically plausible candidate; it is a known carbonic
anhydrase inhibitor, so its recovery is a coherence result rather than a discovery. A 6 ns
molecular-dynamics simulation showed the predicted complex to be structurally stable, with
the caveat that a non-bonded metal model and a formally charged ligand together make that
stability partly a property of the model.

The project's most transferable outcome is methodological. On a metalloenzyme, a
mechanistic geometric criterion fixed in advance was more informative than the scoring
function it was meant to support, and the failures encountered along the way were more
instructive than the successes. What is presented here is computational structural
evidence and a documented protocol — not experimental proof of binding or inhibition, and
not a therapeutic claim of any kind.
"""

CRITICAL = """
Several improvements would strengthen a future version of this work, and it is worth
separating those that would have been reasonable here from those that belong to a larger
project.

Two things were within reach and would have improved this study directly. Running three
independent molecular-dynamics replicas rather than one would have cost only compute time
and would have distinguished reproducible behaviour from a single trajectory's luck.
Extending the production run beyond 6 ns would have tested whether the pose survives on a
timescale where a genuinely poor pose has a chance to fail.

Other improvements are real but belong to a better-resourced study. An experimental
inhibition assay against recombinant CA7 would convert a structural hypothesis into a
measurement, and is the single most valuable addition possible; without it, no
computational result here can be calibrated. Docking against a panel of carbonic anhydrase
isoforms — CA2, CA4, CA9 and CA12 alongside CA7 — would address the selectivity question
that the family raises and that a single-isoform study cannot. Ensemble docking against
multiple receptor conformations, or explicit treatment of the conserved active-site waters,
would relax two of the assumptions identified in Section 4.9. A bonded or dummy-atom zinc
model, parameterised from quantum calculations, would represent the metal site far better
than the non-bonded model used here, though it would also impose the coordination rather
than test it, so it answers a different question. Re-deriving the ligand parameters for the
deprotonated sulfonamide from quantum calculations would address the high analogy
penalties.

Free-energy calculations are frequently proposed at this point, and we would specifically
<em>not</em> recommend them as a next step. They are only meaningful on a system whose
force field and binding mode have been validated more thoroughly than ours have, and
running them on the present model would produce precise numbers resting on parameters we
have already flagged as unreliable.
"""

REFERENCES = [
    "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for "
    "RNA-seq data with DESeq2. <em>Genome Biology</em>. 2014;15(12):550.",

    "Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: "
    "removing the noise and preserving large differences. <em>Bioinformatics</em>. "
    "2019;35(12):2084–2092.",

    "Wu T, Hu E, Xu S, et al. clusterProfiler 4.0: A universal enrichment tool for "
    "interpreting omics data. <em>The Innovation</em>. 2021;2(3):100141.",

    "Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a "
    "knowledge-based approach for interpreting genome-wide expression profiles. "
    "<em>PNAS</em>. 2005;102(43):15545–15550.",

    "Kim SK, Kim SY, Kim JH, et al. A nineteen gene-based risk score classifier predicts "
    "prognosis of colorectal cancer patients. <em>Molecular Oncology</em>. "
    "2014;8(8):1653–1666. [Source publication for GSE50760.]",

    "Berman HM, Westbrook J, Feng Z, et al. The Protein Data Bank. "
    "<em>Nucleic Acids Research</em>. 2000;28(1):235–242.",

    "The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. "
    "<em>Nucleic Acids Research</em>. 2023;51(D1):D523–D531.",

    "Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a "
    "new scoring function, efficient optimization, and multithreading. "
    "<em>Journal of Computational Chemistry</em>. 2010;31(2):455–461.",

    "Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0: New Docking "
    "Methods, Expanded Force Field, and Python Bindings. <em>Journal of Chemical "
    "Information and Modeling</em>. 2021;61(8):3891–3898.",

    "Santos-Martins D, Forli S, Ramos MJ, Olson AJ. AutoDock4<sub>Zn</sub>: an improved "
    "AutoDock force field for small-molecule docking to zinc metalloproteins. "
    "<em>Journal of Chemical Information and Modeling</em>. 2014;54(8):2371–2379.",

    "Irwin JJ, Tang KG, Young J, et al. ZINC20 — A Free Ultralarge-Scale Chemical Database "
    "for Ligand Discovery. <em>Journal of Chemical Information and Modeling</em>. "
    "2020;60(12):6065–6073.",

    "Landrum G. RDKit: Open-source cheminformatics. https://www.rdkit.org",

    "Huang J, Rauscher S, Nawrocki G, et al. CHARMM36m: an improved force field for folded "
    "and intrinsically disordered proteins. <em>Nature Methods</em>. 2017;14(1):71–73.",

    "Vanommeslaeghe K, Hatcher E, Acharya C, et al. CHARMM General Force Field: A force "
    "field for drug-like molecules compatible with the CHARMM all-atom additive biological "
    "force fields. <em>Journal of Computational Chemistry</em>. 2010;31(4):671–690.",

    "Jo S, Kim T, Iyer VG, Im W. CHARMM-GUI: A web-based graphical user interface for "
    "CHARMM. <em>Journal of Computational Chemistry</em>. 2008;29(11):1859–1865.",

    "Abraham MJ, Murtola T, Schulz R, et al. GROMACS: High performance molecular "
    "simulations through multi-level parallelism from laptops to supercomputers. "
    "<em>SoftwareX</em>. 2015;1–2:19–25.",

    "Michaud-Agrawal N, Denning EJ, Woolf TB, Beckstein O. MDAnalysis: A toolkit for the "
    "analysis of molecular dynamics simulations. <em>Journal of Computational "
    "Chemistry</em>. 2011;32(10):2319–2327.",

    "McGibbon RT, Beauchamp KA, Harrigan MP, et al. MDTraj: A Modern Open Library for the "
    "Analysis of Molecular Dynamics Trajectories. <em>Biophysical Journal</em>. "
    "2015;109(8):1528–1532.",

    "Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme "
    "and insulin. <em>Journal of Molecular Biology</em>. 1973;79(2):351–371.",

    "Supuran CT. Carbonic anhydrases: novel therapeutic applications for inhibitors and "
    "activators. <em>Nature Reviews Drug Discovery</em>. 2008;7(2):168–181.",

    "Schrödinger LLC. The PyMOL Molecular Graphics System, Version 3.1.",
]
