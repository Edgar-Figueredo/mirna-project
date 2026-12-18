# Scientific Methodology Audit

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md). This document evaluates analytical validity
layer by layer, per the Phase I brief: genomic annotation, pri/pre-miRNA coordinates, mature
arms/seeds, structural regions, variant coordinates, RNA secondary structure, conservation, HGMD
integration, SNV saturation, functional/structural metrics, and prioritization — and explicitly
checks for the things the brief and the project's own rules forbid: arbitrary binary
classifications, unsupported pathogenicity thresholds, and blurred predicted-vs-curated
evidence.

Overall verdict first, detail after: **the methodology is sound and unusually disciplined for a
single-author MSc project**, with one clear, isolated violation of the project's own "no binary
thresholds" rule (§7) and a small number of lower-severity threshold/heuristic issues (§8). The
project's own running decision log (`Master/Claude outputs/DECISIONES_fase1.md`) already performs
much of the self-critical review a methodology audit would normally have to do from scratch —
e.g., it caught and corrected a KL-divergence pseudocount artifact, a phyloP-scale-by-nucleotide
confound, a pairing-vs-conservation baseline artifact (via an internal human-specific-locus
negative control), and an annotation offset between miRBase's stated mature sequence and its GFF
coordinates. Those corrections are taken at face value below rather than re-derived.

## 1. Genomic annotation and confidence tiering

`scripts/mirna_super_pipeline.py` cross-references GENCODE v49, miRBase (`mature.fa`/`hsa.gff`)
and MirGeneDB 3.0 (`hsa.gff`/`mirgenedb.bed`) to assign each locus to Tier1 (agreement across all
three), Tier2 (GENCODE+miRBase only) or Tier3 (miRBase only). This is a defensible, standard
practice in the field (MirGeneDB was built specifically to supply a high-confidence subset
lacking from miRBase alone), and it is used consistently downstream as a *stratification
variable*, never as a pathogenicity or quality score. One circularity is correctly identified and
handled by the project itself: **MirGeneDB's own curation criteria include conservation**, so
"Tier1 is more conserved than Tier2" is not an independent finding — the decision log explicitly
calls this out (2026-12-07 "Circularidad de Tier1") and routes around it by using **within-locus**
contrasts (pre vs. its own flanks, paired vs. unpaired) wherever a tier-level claim would be
circular, and by stratifying by MirGeneDB's own age-of-origin node as a second, non-circular axis.
This is the right fix, and it is applied throughout the conservation layer (§5 below), not just
noted and ignored.

## 2. pri-miRNA / pre-miRNA coordinates and Drosha anchoring

The coordinate design (`scripts/build_pri_mirna_loci.py`, `scripts/mirna_coords.py`) is the single
best-engineered part of the project. Two findings from the project's own proposal document
(`Master/propuesta_motivos/PROPUESTA_motivos_pri-miRNA_Peng.md`) were real, non-obvious
annotation bugs the project found and fixed before this audit even started:

- The GENCODE locus is **not** the Drosha pre-miRNA — it has variable-length flanks baked in, so
  folding "the GENCODE sequence" (an earlier, pre-decision-log approach — `scripts/analyze_rnafold.py`
  / `scripts/analyze_ensemble_metrics.py` still operate on it) mixes the hairpin with
  flank fragments of inconsistent length across loci. The project's fix — anchor every
  structural/variant/conservation analysis to the curated Drosha cut (MirGeneDB `_pre`, or
  miRBase 5p+3p arm boundaries as a fallback), and fold a *window extracted from the genome
  relative to that anchor* (`pri30`/`pri60`), never the GENCODE span — is correct and is applied
  consistently from `build_pri_mirna_loci.py` through the conservation layer.
- miRBase's GFF3 `miRNA_primary_transcript` feature is the **stem-loop**, not the pri-miRNA — a
  naming trap the project explicitly documents and avoids.

The anchor hierarchy (L1 MirGeneDB curated cut > L2 miRBase 5p+3p arms > "no curated anchor,
stem-loop only") is reported per-locus (`anchor_source`), and — this is the important discipline
— **unanchored loci get `NaN`/"not evaluable" for every regional/motif feature, never a zero and
never an imputed value.** This is exactly right: a zero would silently claim "no basal
reorganization" for a locus where the basal region was never even defined, which would corrupt
every downstream percentile and figure. The project enforces this rule in every layer audited
(structure, conservation, non-structural annotation) and it was verified directly in
`mirscope_structure.py`'s header and in the conservation-layer dry-run logs (1879 loci inventoried
into anchored/unanchored/GENCODE-only buckets, never merged).

Antisense pairs and same-strand overlaps (variant inside two loci) are each given their own
output row rather than arbitrarily assigned to one locus — correct, since Drosha processing is a
per-transcript, per-strand event and the two loci genuinely are two different molecular contexts
for the same genomic position.

## 3. Mature arms, seeds, 5p/3p

Handled correctly, with one real limitation **found and corrected by the project's own QC**:
`annotate_nonstructural.py` discovered that in 10 mature miRNAs, miRBase's annotated mature
*sequence* does not align to the same offset as its GFF *coordinates* in hg38 (off by −7 to +2 nt;
worst case miR-3622b-3p). The non-structural layer locates the seed by sequence match (robust to
this drift); the **structural** layer's `seed5`/`seed3` regions still derive from the geometric
anchor (MirGeneDB arms or miRBase GFF) and do **not** correct for this drift. This is documented
as a known, open inconsistency between the two layers in the decision log (2026-10-30) and in
§10 of the author's own audit brief, not something this audit discovered fresh — but it remains
unresolved as of 2026-12-14 and is worth closing before any publication-facing seed-region claim.
Recommendation for Phase II/III: pick one annotation source (see `RESUMEN...pendientes`, item
"fuente única de anotación de maduros") before building a GUI feature on top of seed-region
coordinates.

## 4. RNA secondary structure and thermodynamics

Folding is done with ViennaRNA 2.7.2 at 37 °C, pinned (`env/mirscope_conda.yml`: `pip:
ViennaRNA==2.7.2`), and the same fold procedure is reused for reference and variant via a single
function (`mirscope_structure.compare_alleles`) — correct practice; nothing refolds with
different parameters for WT vs. mutant. The metric set (ΔMFE, Δensemble free energy, Jensen–Shannon
divergence of the per-position pairing-partner marginal, base-pair-probability Euclidean/Pearson
distance, MFE base-pair distance, ΔP(unpaired) with its position, Δensemble defect against a
declared *predicted* reference structure) is a reasonable, literature-grounded set (RNAsnp/
remuRNA-style), and the project correctly chose **Jensen–Shannon** over the initial KL-divergence
implementation specifically because KL's pseudocount made the metric dominated by numerical
artifact (median of the null ≈ 45, driven entirely by near-certainly-lost pairs) — a good,
documented self-correction (v2, 2026-10-04).

One predecessor script, `scripts/compare_variant_structure.py`, still implements the superseded
KL-divergence ("rel_entropy") version and is not deleted; it is not called by anything live
(confirmed: no script or test imports or shells out to it; it survives only as a docstring
cross-reference from `build_pri_mirna_loci.py`). It should be retired, not maintained — see
MISSING_COMPONENTS.md.

The **ensemble_defect** metric's target is explicitly declared as "the reference's *predicted*
MFE structure, not ground truth" in every place it is computed — correct framing, since there is
no experimental structure to compare against for the vast majority of loci.

A second, independent check the project ran on its own initiative
(`scripts/compare_reference_folds.py`, 2026-12-11) compared the old "fold the bare miRBase
stem-loop" reference against the new "fold the anchored pri30 window" reference, across 1157
loci: pairing inside the pre-miRNA proper is identical in 85% of loci (94% Tier1), confirming the
anchoring change mainly affects the basal stem/flank region as intended, not the biologically
central part of the hairpin. This is good internal validation practice, done without being asked.

## 5. Evolutionary conservation (phyloP/phastCons, 17-/30-/100-way, covariation)

This is the newest, most actively worked layer (`scripts/conservation_*.py`,
`scripts/covariation_orthologs.py`, `scripts/fold_anchored_reference.py`), built through early-to
mid December 2026, and it shows the same self-correcting discipline as the structure layer:

- **Scale artifact found and fixed**: phyloP 17-way (primates only) was found to be *discrete*
  and to depend on the nucleotide identity itself, not just on conservation — a fully conserved
  G/C column scores systematically lower than a fully conserved A/T column. The project correctly
  concluded that any cross-position comparison that mixes base composition (e.g. GC-rich stem vs.
  AT-rich loop) is confounded unless stratified by nucleotide, and it re-ran every structural
  contrast "per-nucleotide" (`pct_rank_nt`) once this was found — this is exactly the right fix and
  it changed a real conclusion (GC pairs had looked "less conserved" than AU pairs under the raw
  scale; under the 100-way, same-nucleotide-stratified version, that apparent effect disappeared).
- **Pairing-vs-conservation baseline artifact found and fixed**: the project discovered that even
  among 43 loci with *no possible shared ancestry* (MirGeneDB node = "H. sapiens", a genuine
  negative control), paired positions still showed higher phyloP than unpaired ones — meaning part
  of the "paired positions are more conserved" signal is not natural selection on pairing at all,
  but some other property of hairpin sequence (candidate explanations offered, correctly, as
  unproven: alignment artifacts in bulges/loops, or differential local mutability). The project's
  response — report the human-specific-locus baseline explicitly alongside every such contrast,
  and stop treating the raw contrast as evidence of selection — is the correct response to finding
  a confound, and it is applied to the actual published figures (Fig. 2/3 were regenerated with
  the baseline band after this was found).
- **Appropriate caution about MirGeneDB circularity** is maintained throughout (§1 above).
- **Covariation via orthologs + R-scape** is used, correctly, as a different and independent line
  of evidence for pair conservation (sequence conservation and pair covariation are not the same
  claim, and the project is careful never to conflate them). It is also correctly reported as
  "largely uninformative for the pre-miRNA itself" because the pre is too conserved across
  mammals to carry enough substitutions to detect compensatory covariation — a real limitation,
  honestly reported rather than papered over with a lenient test.
- **Young (primate-specific) loci cannot be assessed by any of the three alignments** (17-/30-/100-way
  all converge to the same ~0.2 percentile against CDS controls for primate-origin loci, and a
  scale-normalization experiment on 2026-12-13 confirmed this is a real biological ceiling, not an
  artifact of picking the wrong alignment). The project's own proposed next step — a population
  (gnomAD) null — is the correct direction and is still unimplemented as of 2026-12-14 (see
  MISSING_COMPONENTS.md and PROJECT_AUDIT.md §5, item 2).

No binary conservation threshold is used anywhere in this layer; every reported value is either a
raw phyloP/phastCons score, a percentile against an explicit, documented control set (10
composition-matched CDS or intergenic controls per locus, both reported), or a within-locus
contrast with a bootstrap confidence interval. This fully satisfies the "nothing binary, always a
null" requirement.

## 6. HGMD integration, SNV saturation, and prioritization

- **HGMD data governance**: the licensed curation spreadsheet
  (`HGMD_miRNA_variants_evidence_E1_E10 (1).xlsx`) lives outside the git repository entirely, in a
  sibling folder (`~/Desktop/Maestria/HGMD review/`), consistent with HGMD's license. Six alleles
  with a REF mismatching the reference genome (likely GRCh37 coordinates, or indels/CNVs without a
  single coordinate) and alleles on non-miRNA genes misannotated with a "miRNA" biotype in HGMD
  (DGCR8, PKD1, COL17A1, RPS11) are **excluded by explicit, documented decision and kept visible in
  the record**, not silently dropped — correct practice.
- **"not reviewed" evidence status**: the project initially mis-stated what HGMD's "not reviewed"
  status means (first logged as "absence of curation", later corrected by the project author to
  "the article *was* reviewed but did not report a functional assay or wasn't flagged as notable")
  — and crucially, **the decision log is append-only and the earlier, incorrect entries were not
  rewritten**, with a clear correction note instead. This is good provenance practice (a reader can
  reconstruct what was believed when), but it means a reader must also read to the end of the log to
  get the final, corrected interpretation — worth flattening into a single current-truth summary
  for Phase II documentation (not for the log itself, which should stay append-only).
- **SNV saturation null** (fold every possible SNV in the window, report the observed variant's
  rank-percentile against that null) is a legitimate, standard mutagenesis-null design, and the
  stratification work (`stratify_saturation_null.py`) is a genuinely good piece of statistics: it
  quantifies, with η² and a family-level permutation null, that most of the variance in where a
  variant's percentile lands is explained by its structural *consequence* on the reference pairing
  (broken / preserved WC / preserved G·U / unpaired), much more than by its *region*, and reports
  **both** the global and the within-consequence-stratum percentile side by side rather than
  replacing one with the other. This is the "level, don't threshold" approach the brief asks for.
- **Retrospective analysis is honest about a negative result**: `hgmd_retrospective.py`'s
  permutation test (R3, 2026-12-11) found that curated disease-associated alleles are, if
  anything, *less* structurally disruptive than a random possible SNV at the same position class —
  the opposite of the naive hypothesis ("disease variants should be the most disruptive ones").
  The project reports this plainly, offers unproven competing explanations (ascertainment bias,
  seed/target mechanisms outside the structural model, model limitations), and does **not** force
  a fit or discard the result. This is exactly the right way to handle a result that complicates
  the story.
- **Prioritization**: there is, correctly, **no integrated score**. The PCA/clustering step
  (`variant_space_pca.py`) is explicitly documented, in its own code comments and in the decision
  log, as descriptive only ("NOT a damage score or a MIS substitute"), and its main finding — that
  curated variants are distinguished by *which locus* they are in (old, protected loci) rather than
  *where within the locus* — is a genuinely useful, non-binary, structure-aware observation for
  future prioritization design, not a prioritization rule in itself.
- **MIS is, correctly, still undefined.** No script anywhere creates a feature or proxy named MIS
  or anything that would silently function as one. This matches the explicit instruction in both
  `RESUMEN_predictor_variantes_miRNA_para_auditoria.md` and every phase-boundary note in the
  decision log.

## 7. Confirmed violation of the project's own "no binary thresholds" rule

✅ **Fixed 2026-12-18** (IMPLEMENTATION_ROADMAP.md Step 1, Edgar's explicit go-ahead). The
recommendation below was implemented as the "replace, don't just drop" option:
`analyze_variant_regions.py` now ranks each SNV's |ddG| against a per-locus saturation null
(every possible substitution at that precursor) via `mirscope_structure.empirical_percentile`,
reported as a new continuous column `pct_delta_mfe` (0–1, no cutoff). `DDG_STABILIZING`/
`DDG_DESTABILIZING`/`impact_class`/`IMPACT_ORDER`/`IMPACT_PALETTE` are all removed from the
script, and the DB column, `build_database.py`, `data.py` and `variants.py` were updated to match
(`impact_class` → `ddg_percentile`) so nothing downstream is left reading a column that no longer
exists. The findings below are kept as the historical record of what was wrong and why.

`scripts/analyze_variant_regions.py` (lines ~161–162 and ~906–908, per direct code read)
hardcodes:

```
DDG_STABILIZING   = -2.0   # kcal/mol
DDG_DESTABILIZING = +2.0   # kcal/mol
```

and uses these two fixed cutoffs to assign every variant a persisted, plotted **categorical**
label — `impact_class` ∈ {"stabilizing", "neutral", "destabilizing"} — based on raw ΔΔG alone,
with no saturation null, no percentile, and no per-locus context. This is precisely the practice
the project's own rules and the user's brief forbid ("no umbrales binarios... ni ±2 kcal/mol" is
even the exact example given in `Master/propuesta2_variantes/DECISIONES_fase1.md`, §"Umbrales").
It also predates and contradicts the much more careful `run_variant_pairs.py`/
`mirscope_structure.py` design that replaced raw ΔΔG thresholds with saturation-null percentiles
specifically because a fixed ΔG cutoff does not account for locus-specific context (length, GC,
baseline stability).

**This `impact_class` label is not cosmetic — it is live in the product.** The Streamlit app's
`variants.py` page reads an `impact_class` DB column (built by `scripts/build_database.py` from
this script's output, per the companion app audit) and displays "destabilizing" as a labeled
category to the end user in the Variants view, with no caveat text next to it comparable to the
careful evidence-level language used elsewhere in the app (e.g. the Targets module's explicit
"not a probability of interaction" disclaimers). This is the one place in the whole project this
audit found where a fixed, uncontextualized threshold reaches an end-user screen as a bare label.

**Recommendation**: before Phase III integrates `analyze_variant_regions.py`'s output into the
production engine, replace `impact_class` with the same style of report `run_variant_pairs.py`
already uses elsewhere (raw ΔΔG plus its saturation-null percentile, reported continuously, no
categorical label), or drop the categorical column from the database schema and the app entirely
until a principled replacement exists. This is a design/engineering decision, not a biology
decision, so it does not need to wait for Peng's input on MIS.

## 8. Lower-severity threshold/heuristic issues (worth a decision, not urgent)

- `analyze_ensemble_length_controlled.py` uses a fixed `THRESH = 0.4` to call a seed region
  "exposed" for a Fisher's-exact-test robustness check (an internal statistical control, not a
  variant-level label reaching the UI) — acceptable as a sensitivity-analysis device, but should be
  labeled as such wherever it is reported, the same way the project already labels pri30/pri60 as
  "primary/sensitivity".
- `build_functional_table.py` silently filters miRDB target predictions pipeline-wide at
  `MIRDB_SCORE_THRESH = 80` with no citation for the cutoff. miRDB does publish a recommended score
  threshold, so this may simply need its provenance documented, not changed — flag for
  confirmation with whoever set it.
- `visualize_rnafold.py` locates the seed by a positional heuristic (precursor positions 1–8),
  while `analyze_ensemble_metrics.py` already has a correct sequence-matched `locate_seed()` in the
  same codebase. This is a correctness bug in a figure-generation script, not a scientific-design
  issue, but any seed-region annotation drawn from `visualize_rnafold.py` should be treated as
  unreliable until this is fixed to call the shared, correct locator.

## 9. The web app's demo-mode motif annotation contradicts the project's foundational motif design

`miRScope/mirscope/services/structural_analysis.py: annotate_motifs()` searches for UG, UGU and
CNNC **anywhere** in the input sequence (no anchoring to the Drosha cut sites at all) and
classifies each SNV's effect on a motif window as a **binary** "created" / "destroyed" /
"preserved" label. This is, point for point, the exact design the project's own foundational
document — `Master/propuesta_motivos/PROPUESTA_motivos_pri-miRNA_Peng.md` §2 ("Parcial o
metodológicamente problemático") and §7 ("Errores metodológicos que se evitan explícitamente") —
identifies as the wrong way to do this and explicitly commits to avoiding: motifs must be
evaluated positionally (anchored to the Drosha cut, with a Gaussian-weighted distance score, as
`mirscope_structure.py`'s `MOTIFS` dict actually implements), never as presence/absence, and CNNC
in particular must never be searched inside the hairpin at all (it is a single-stranded,
downstream-flank motif by definition).

This function is currently reachable from the live app (`mirscope/components.py`, wired into the
"Comparative analysis → WT vs variant (demo)" tab) but, as of this audit, it is fed **only** by
`mirscope/mock_data.py`'s synthetic demo data, and the UI explicitly labels that tab as synthetic.
So no real conclusion drawn by a real user is currently affected. The risk is prospective: this
exact function is an obvious candidate to be "wired up to real data" during Phase II/III without
anyone re-reading the original motif proposal, at which point it would silently reintroduce the
binary, unanchored motif logic the project spent real effort moving away from in
`mirscope_structure.py`. **Recommendation**: do not connect real fold data to this function as it
stands. Either delete it and route the Comparative-analysis motif panel through
`mirscope_structure.MOTIFS`/`annotate_nonstructural.py`'s continuous, anchored scores instead, or
keep it demo-only and say so in code comments, not just in the UI string.

## 10. Summary table

| Layer | Validity | Binary-threshold policy | Predicted vs. curated separation |
|---|---|---|---|
| Annotation / tiering | Sound; circularity identified and handled | N/A | N/A |
| Coordinates / Drosha anchoring | Sound; two real annotation traps found and fixed | N/A | N/A |
| Mature arm / seed | Sound, with one open, documented inconsistency (GFF-vs-sequence offset) | N/A | N/A |
| Structure / thermodynamics (core: `mirscope_structure.py`, `run_variant_pairs.py`) | Sound; one metric self-corrected (KL→JS) | Followed | Followed (ensemble_defect target explicitly declared "predicted") |
| Structure / thermodynamics (legacy: `analyze_variant_regions.py`) | Pre-dates the saturation-null design | **Violated** (ΔG binary class) | N/A |
| Conservation (phyloP/phastCons/covariation) | Sound; two real statistical artifacts found and fixed by the project itself | Followed | Followed |
| HGMD integration | Sound; licensing and exclusions handled correctly | Followed | Followed (curated vs. not-curated explicit) |
| SNV saturation / stratification | Sound, genuinely rigorous | Followed | Followed |
| Prioritization / PCA | Sound; explicitly descriptive, not a score | Followed | Followed |
| Web app — Targets/Expression/Structure views | Sound; read-only consumption of upstream output | Followed | Followed (evidence levels explicit) |
| Web app — Variants view `impact_class` | Inherits the §7 violation from upstream | **Violated** (inherited) | Mixed — needs a caveat |
| Web app — Comparative "WT vs variant (demo)" motif panel | Demo-only today; logic contradicts project's own motif design | **Violated** (dormant, demo-only) | N/A (synthetic data, clearly labeled) |
