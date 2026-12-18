# Existing Pipeline Map

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md). Every script in `scripts/` and every
analytical surface of the `miRScope/` web app, grouped by analytical layer, with objective,
inputs, outputs, dependencies and implementation status. Status categories follow the brief:
**Fully implemented**, **Partially implemented**, **Not implemented**, **Needs validation**,
**Needs optimization**. Redundant/legacy files and concrete issues are flagged inline; a
consolidated issue list is in [MISSING_COMPONENTS.md](MISSING_COMPONENTS.md).

Orchestration reality check first: `scripts/run_all.py` only drives 13 stages
(`crossref, rnafold, dg, ensemble, lengthctrl, zscore, zscore_gc_controlled, structfig,
structhtml, targetscan, targets, expression, donut`) — Layers 0–1 and part of Layer 2/6 below. Its
`targets` stage previously named a script, `integrate_targets.py`, that did not exist — resolved
2026-12-14: that stage now calls `build_functional_table.py`, the script it was actually folded
into (see MISSING_COMPONENTS.md §1 and IMPLEMENTATION_ROADMAP.md Step 0.4). Everything from Layer
3 onward (variant pairing, conservation, HGMD integration, PCA) is run by hand or by the two shell
drivers `run_steps2_3.sh` / `run_30way_chain.sh`, as recorded stage-by-stage in
`Master/Claude outputs/DECISIONES_fase1.md`.

## Layer 0 — Raw-database acquisition and cross-reference ("Etapa 0")

| Script | Objective | Inputs | Outputs | Status |
|---|---|---|---|---|
| `mirna_super_pipeline.py` (82 KB) | End-to-end: download GENCODE v49 / miRBase / MirGeneDB, normalize names, cross-reference by MIMAT ID, assign Tier1/2/3, emit master tables + QC figures | Downloads from EBI FTP / miRBase / MirGeneDB URLs; local `genome.fa`; `bedtools` on PATH | `data/processed/{gencode_mirna.txt, mirna_coordinates_{chr,unique}.bed, mirna_sequences.fa, gencode_norm.txt, mirbase_norm.txt, mirbase_seeds.tsv, seed_families.tsv, mirgenedb_norm.txt, mimat_crossref.tsv, overlap_*.txt, high_confidence_mirnas*.txt, master_table_{arm,gene}_level.tsv, qc_report.txt}` + 6 PNGs | **Fully implemented**, runs end to end, but auto-installs pip packages at runtime, downloads unpinned/unchecksummed reference files from hardcoded URLs with a hardcoded version string (`v49`), and is written as a narrated demo script (`print`+`sleep` throughout) rather than a batch tool. `master_table_gene_level.tsv`'s `gene_root` is locus-level, not family-level, despite its docstring claim — **needs correction**, see §Issues below. |
| `fix_bed_offbyone.py` | One-off patch for a GTF→BED off-by-one bug; now superseded (the fix is incorporated into `mirna_super_pipeline.py`, commented "Fixed 2026-09") | GENCODE GTF, genome.fa, miRBase GFF3 (validation) | Overwrites BED/FASTA with timestamped backups | **Legacy / superseded**, kept only for re-validation; auto-installs `pyfaidx` at runtime |
| `regenerate_crossref.py` | Fast standalone re-run of the crossref + master-table step without the full download cascade | `hsa.gff`, `mature.fa`, `gencode_norm.txt`, `mirna_coordinates_unique.bed`, `seed_families.tsv` | `mimat_crossref.tsv`, both master tables (overwrite) | **Fully implemented** but duplicates `find_gencode()`/tiering logic verbatim with `mirna_super_pipeline.py` — a DRY violation; the two must be kept manually in sync |

## Layer 1 — Coordinate / Drosha-anchor infrastructure ("Etapa 1")

| Script | Objective | Inputs | Outputs | Status |
|---|---|---|---|---|
| `build_pri_mirna_loci.py` | Builds Drosha-anchored reference windows (pre/pri30/pri60) per locus; classifies every HGMD/variant row into 8 `analysis_group`s by distance to the curated cut | `mirgenedb.bed`, `hsa_mirbase.gff3`, `genome.fa(+.fai)`, `mirna_coordinates_chr.bed`, `rnafold_summary.tsv`, `variant_region_impact.tsv` | `data/processed/pri/{pri_anchors.tsv, pre.fa, pri30.fa, pri60.fa, stemloop.fa, variant_scope.tsv, build_summary.txt}` | **Fully implemented**, stdlib-only, unit-tested (`tests/test_build_pri_mirna_loci.py`). Best-engineered script in the project. |
| `mirna_coords.py` | Shared coordinate library: 6 numbering systems, inter-conversion, `MirnaIndex` locus resolver | Same raw/processed files as above | Library only (no files) | **Fully implemented**, tested. Minor architectural smell: imports `FaiGenome`/`revcomp` from `build_pri_mirna_loci.py` (a pipeline *stage*), rather than the reverse. |
| `mirna_lookup.py` | Interactive/CLI terminal lookup + variant-notation validator | `MirnaIndex` data + `variant_region_impact.tsv` | Stdout / optional TSV | **Fully implemented**, no file writes, degrades gracefully without ViennaRNA |
| `screen_variant_table.py` | External QC: screens a third-party variant table (e.g. LitRegVar export) against the project's own classification | User-supplied xlsx/tsv/csv | `data/processed/screen/<input>_screen.tsv` (+ optional color-coded xlsx) | **Fully implemented**; the free-text paper-notation parser is heuristic/best-effort by its own documentation and has no dedicated unit test |

## Layer 2 — RNA secondary structure & thermodynamics (reference-only, not variant-paired)

| Script | Objective | Inputs | Outputs | Status |
|---|---|---|---|---|
| `run_rnafold.py` | Folds all precursors (RNAfold MFE) | `mirna_sequences.fa` | `rnafold/mirna_rnafold.tsv` | Fully implemented (`run_all.py` stage `rnafold`) |
| `analyze_rnafold.py` | ΔG analysis + Tier merge, 6 figures | `mirna_rnafold.tsv`, `mimat_crossref.tsv` | `rnafold_summary.tsv` + figures | Fully implemented (stage `dg`). Note: folds the GENCODE-span sequence, **not** the Drosha-anchored pri30 window — superseded in spirit by Layer 3/Layer 1, kept as the original/baseline metric. |
| `analyze_ensemble_metrics.py` | Boltzmann-ensemble metrics (MFE frequency, diversity, entropy, ensemble defect, seed/loop accessibility) | `rnafold_summary.tsv` | `ensemble_metrics.tsv` | Fully implemented (stage `ensemble`, marked slow). Contains the one *correct* sequence-matched `locate_seed()` in the project. |
| `analyze_ensemble_length_controlled.py` | Re-analyzes ensemble metrics controlling for length artifact | `ensemble_metrics.tsv` | `ensemble_length_controlled.tsv` | Fully implemented (stage `lengthctrl`). Uses an internal `THRESH=0.4` "exposed seed" cutoff for a sensitivity Fisher's-exact check — acceptable as a labeled robustness device, not a biology claim. |
| `analyze_shuffle_zscore.py` | Dinucleotide-shuffle z-score, negative control | `rnafold_summary.tsv` | `shuffle_zscore.tsv` | Fully implemented (stage `zscore`, slow). `dinuc_shuffle()` duplicated verbatim in `analyze_genomic_control.py`. |
| `analyze_gc_controlled_zscore.py` | — | — | — | **Not redundant with the next entry**: confirmed by source read to be a 20-line compatibility shim (`runpy.run_path`) that delegates to `analyze_zscore_gc_controlled.py`, which holds the real implementation. Keep both only if the shim is still an external entry point someone calls; otherwise collapse. |
| `analyze_zscore_gc_controlled.py` | GC-controlled z-score adjustment (real implementation) | `shuffle_zscore.tsv` | `zscore_gc_controlled.tsv` | Fully implemented (stage `zscore_gc_controlled`) |
| `analyze_genomic_control.py` | Genomic-background control for stability metrics | — | — | Fully implemented; duplicates `dinuc_shuffle()` with `analyze_shuffle_zscore.py` |
| `visualize_rnafold.py` | 2D structure showcase + feature figures | `rnafold_summary.tsv` | `fig_structure_showcase.png` + others | Fully implemented (stage `structfig`). **Bug**: locates the seed by a positional heuristic (precursor nt 1–8) instead of calling the correct `locate_seed()` already present in `analyze_ensemble_metrics.py` — any seed annotation from this script's figures should be treated as unreliable until fixed. |
| `rna_structure_report.py` | Interactive HTML structure report | `rnafold_summary.tsv` | `mirna_structures.html` | Fully implemented (stage `structhtml`). Downloads `d3.min.js`/`forna.js` from external CDNs on every run but never actually uses them (the HTML it builds is pure SVG) — dead network call, should be removed. |
| `build_structure_layouts.py` | Builds the stored 2D layout coordinates the web app renders (no live folding at app runtime) | `rnafold_summary.tsv` + structure outputs | `structure_layout` table (SQLite, via transactional migration) | Fully implemented; flagged by the sub-audit as the **best-engineered script in the project**: transactional SQLite migration with rollback rehearsal and SHA-256 provenance verification |
| `plot_style.py` / `update_plot_colors.py` | Shared palette definitions / batch-patch tool that retrofits the shared palette into scripts that hardcoded their own colors | All figure-producing scripts | In-place `.py` edits (with `.bak`) | `update_plot_colors.py`'s existence is itself evidence that most figure scripts do **not** import `plot_style.py` and instead hardcode tier-color dicts — a real DRY gap this tool patches after the fact rather than preventing |
| `analyze_variant_regions.py` | Classifies HGMD variants by region (seed/mature/precursor/flanking/distal) and computes ΔΔG + its per-locus saturation-null percentile | `variant_region_impact.tsv` inputs | `data/processed/hgmd/variant_region_impact.tsv` (consumed by Layer 1 and `build_database.py`) | Fully implemented. ✅ 2026-12-18: the former hardcoded `DDG_STABILIZING=-2.0` / `DDG_DESTABILIZING=+2.0` categorical `impact_class` is replaced by continuous `pct_delta_mfe` (empirical percentile of \|ddG\| vs. every possible SNV at that precursor, no fixed cut-off). See SCIENTIFIC_METHODOLOGY_AUDIT.md §7. |
| `build_functional_table.py` | Builds `mirna_target_functional.tsv` / `mirna_gene_functional.tsv` (CLIP flag, TargetScan context++, GO/KEGG/Reactome) | TargetScan/miRDB/CLIP raw files | functional tables | Fully implemented. Silently filters miRDB predictions at an uncited `MIRDB_SCORE_THRESH=80`; makes live, uncached MyGene.info network calls at runtime. |
| `annotate_nonstructural.py` | Descriptive, non-folding layer: seed/family, loop protein motifs (Treiber 2017), expression, cut-distance — explicitly no thresholds | `pri_*` outputs, `seed_families.tsv`, DASHR table, optional Treiber RBP table | `<run-dir>/nonstructural/*.tsv` | **Fully implemented**, exemplary — explicit no-threshold policy compliance, unit-tested helpers; one of the two best-engineered scripts alongside `build_structure_layouts.py` |

## Layer 3 — Variant × structure pairing and SNV saturation ("Etapa 2+")

(Narrative detail in SCIENTIFIC_METHODOLOGY_AUDIT.md §4/§6 and the decision log; this table is
the inventory.)

| Script | Objective | Status |
|---|---|---|
| `mirscope_structure.py` | Canonical, reusable WT-vs-variant structural comparison library (fold, global/paired/regional metrics, continuous UG/UGU motif scores, saturation, percentiles). The project's single source of truth; `MOTIFS`/`REGIONS` dicts are explicitly commented "edit here, nowhere else" | **Fully implemented**, exemplary |
| `run_variant_pairs.py` | Batch Etapa-2 driver: folds REF/ALT for every variant in `variant_scope.tsv`, computes the saturation null, global + consequence-stratified percentiles, run summary; `--dry-run` | **Fully implemented**, extensively cross-validated manually (against `stratify_saturation_null.py`, across HGMD/LitRegVar runs) but has **no dedicated unit test file** — a regression-safety gap for the single most important script in the project |
| `compare_variant_structure.py` | **Legacy/superseded** predecessor to `run_variant_pairs.py`; uses the KL-divergence ("rel_entropy") metric the project explicitly replaced with Jensen–Shannon because of a pseudocount artifact | **Superseded, should be retired** — confirmed not imported/called by anything live, survives only as a docstring cross-reference |
| `stratify_saturation_null.py` | Diagnoses whether the saturation null should be stratified (by pairing consequence / region / cut proximity); η² + family-bootstrap CI | **Fully implemented**, genuinely rigorous statistics |
| `fold_anchored_reference.py` | Reference-only (no variant) fold of every anchored locus's pri30/pri60, same geometry as `run_variant_pairs.py`; feeds the conservation × structure join | **Fully implemented** |
| `compare_reference_folds.py` | Validates that switching the folding reference (bare miRBase stem-loop → anchored pri30 window) doesn't change pairing inside the pre itself | **Fully implemented**, a self-initiated validation step, not requested by anyone |
| `variant_space_pca.py` | Descriptive PCA + k-means over the background of all pri30 positions (141,184), with curated variants overlaid (not used to fit anything) | **Fully implemented**; explicitly documented as non-scoring |
| `prepare_vcf_variants.py` | Adapter: cohort/patient VCF → miRScope variant-table schema, restricted to miRNA-proximal variants | **Fully implemented**, standard-library only, the most carefully engineered of the "prepare" scripts (explicit `--dry-run`, opt-in/gated `--carriers-out` for patient-sensitive genotype data) |
| `prepare_litregvar_variants.py` | Adapter: deduplicates LitRegVar's paper-level export into one row per distinct genomic variant with evidence-tier provenance | **Fully implemented**; tightly coupled to `screen_variant_table.py`/`build_pri_mirna_loci.py` via `sys.path.insert` rather than a shared library |
| `make_gnomad_request_bed.py` | Builds BED files + README to hand to a partner lab for gnomAD variant extraction (the still-unimplemented population null) | **Fully implemented** as a *request-generation* tool; does not itself fetch or integrate gnomAD data — the population null itself remains **not implemented** |
| `make_igv_beds.py` | Converts master tables into IGV BED tracks | **Broken outside its original authoring session** — hardcodes an absolute sandbox path (`/sessions/beautiful-busy-gauss/mnt/...`); will raise `FileNotFoundError` on any other checkout. Needs a one-line fix to a `__file__`-relative path. |
| `make_hgmd_full_variant_input.py` | Generates the full (unfiltered-by-evidence) HGMD SNV input for a complete saturation run | **Fully implemented** |

## Layer 4 — Evolutionary conservation

(Narrative detail in SCIENTIFIC_METHODOLOGY_AUDIT.md §5.)

| Script | Objective | Status |
|---|---|---|
| `conservation_layer.py` | Remote phyloP/phastCons extraction (17-/30-/100-way, UCSC bigWig via pyBigWig, cached to SQLite), composition-matched CDS/intergenic controls | **Fully implemented** for all three alignments; edited once (TRACKS dict, authorized) to add 30-way |
| `conservation_profiles.py` | Per-nucleotide conservation profiles from cache only (no network), both region vocabularies, cut-aligned | **Fully implemented** |
| `conservation_structure.py` (+ v12.1 `pct_rank_nt`) | Within-locus contrasts (region, arm, seed, paired/unpaired, pair type) with family-bootstrap CIs | **Fully implemented**, self-corrected for the nucleotide-scale confound |
| `conservation_controls_context.py` (+ v13.1/13.2) | Locus-vs-control percentiles, composition-standardized, cut-aligned, heterogeneity/autocorrelation | **Fully implemented** |
| `conservation_structure_ensemble.py` | Joins conservation + pri30/60 fold + covariation by position; repeats B1c/B2c/C1b with CpG control | **Fully implemented** |
| `conservation_excess_context.py` | Locus-minus-control "excess" conservation, by region/family/seed/genomic context | **Fully implemented** |
| `conservation_age.py` | miRNA age-of-origin stratification from MirGeneDB node table | **Fully implemented**; Tier2 has no age (documented limitation) |
| `conservation_pairing_baseline.py` | Human-specific-locus baseline correction for the paired-vs-unpaired contrast | **Fully implemented** — the project's own negative-control catch (§5 of methodology audit) |
| `conservation_scale_normalisation.py` | Cross-alignment percentile comparison (why raw phyloP can't be subtracted across alignments) | **Fully implemented** |
| `conservation_expression.py` | DASHR-expression-stratified conservation signal (tier-independent axis) | **Fully implemented** |
| `covariation_orthologs.py` | MirGeneDB-ortholog MAFFT alignment + R-scape covariation (MFE-human and RNAalifold structures, mammal/vertebrate/all species sets) | **Fully implemented**; correctly reported as low-power for the pre itself |
| `fig_conservation_layer.py` (99 KB) / `fig8_conservation_vs_structure.py` | All conservation figures (Figs. 1–8 + S1), from finished result tables only, no new analysis | **Fully implemented**, actively iterated (8+ documented figure revisions) |

## Layer 5 — HGMD integration

| Script | Objective | Status |
|---|---|---|
| `hgmd_variant_annotation.py` | Annotates the 113-allele curated HGMD corpus against anchored loci, MirGeneDB passenger-arm flag, region class | **Fully implemented**; fixed one real bug during development (`float_format="%.6g"` silently rounding large genomic positions and PMIDs) |
| `hgmd_integrative_table.py` | Joins HGMD annotation + age + conservation excess + saturation percentiles into one evidence table, no classification | **Fully implemented** |
| `hgmd_retrospective.py` | Permutation-based retrospective analysis (R1–R6: where, conservation, structural rarity, conservation-vs-structure correlation, by evidence class, discordant cases) | **Fully implemented**, statistically careful (family-stratified permutation null, FDR q-values) |
| `make_hgmd_full_variant_input.py` | (listed under Layer 3 above; HGMD-specific input prep) | Fully implemented |

## Layer 6 — Targets & expression (independent, earlier layers)

| Script | Objective | Status |
|---|---|---|
| ~~`analyze_targetscan_tiers.py`~~ | Tested TargetScan conservation class vs. Tier1/2 | **Archived 2026-12-18** (see Layer 6 note below) — superseded by `build_functional_table.py`'s own STEP 2, which does the identical analysis |
| `fetch_target_annotations.py` | Extends gene/RefSeq→symbol annotation coverage via MyGene.info | Fully implemented, has an explicit `--dry-run` gate; this is the real completion path for the "provisional" annotation the app's Targets module flags |
| `analyze_dashr_expression.py` | Integrates DASHR2 tissue expression with the master table; this *is* the data lineage source for the app's `expression` DB table | Fully implemented; coordinate-fallback matching heuristic has no dedicated unit test |
| `fig_validated_donut.py` | Single donut figure (18/22 validated miRNAs are Tier1) | Implemented but **not reproducible from a data file** — the 18/4 split is a literal baked into the script |
| `find_il12_ifng_mirnas.py` | Cross-references target tables against a curated IL-12/IFN-γ/MSMD gene list | **Broken outside its original authoring session** — hardcodes `Path.home()/"mnt"/"MSc_Project_miRNA"`, same class of bug as `make_igv_beds.py` |

**Resolved 2026-12-14**: `run_all.py`'s stage `targets` named `integrate_targets.py`, which no
longer exists — it was merged into `build_functional_table.py` (see that script's own docstring:
"combines `integrate_targets` · `analyze_targetscan_tiers` · functional annotation into a single
script"); `run_all.py`'s stage definition was simply never updated after the merge, and has now
been fixed to call `build_functional_table.py` directly. `master_table_arm_with_targets.tsv` in
`data/processed/` is confirmed to be that script's real, current output — `build_database.py`
reads it straight into the `target`/`ts_conservation` DB tables.

A separate finding surfaced while resolving this, and is now also resolved: `analyze_targetscan_tiers.py`
(row above) and `build_functional_table.py`'s own internal TargetScan-conservation step were two
independent implementations that both wrote `data/processed/targetscan/ts_tier_match.tsv` —
confirmed identical in method on direct comparison. **Resolved 2026-12-18**: Edgar chose
`build_functional_table.py`'s STEP 2 as the single canonical implementation (already
pipeline-integrated, already guards for a missing input file); `analyze_targetscan_tiers.py` was
archived to `archive/`, and `run_all.py`'s separate `targetscan` stage was removed — see
MISSING_COMPONENTS.md §1 for the full write-up.

## Layer 7 — Database & GUI prototype

| Component | Objective | Status |
|---|---|---|
| `schema.sql` + `build_database.py` | Normalized SQLite schema (9 tables, 4 views) specifically designed to avoid flattening multi-locus miRNA genes (e.g. MIR9-1/9-2/9-3); loads from miRBase GFF3 + 9 optional processed TSVs | **Fully implemented**, with a self-test built into the script (re-verifies the MIR9 case after every build). **Gap**: the schema's `variant.region` vocabulary (`seed/mature/precursor/flanking/distal/...`) and `build_pri_mirna_loci.py`'s Drosha-anchored `analysis_group` vocabulary (`primary_pri30/sensitivity_pri60/...`) are two parallel, undeclared variant-classification systems; only the former reaches the database, so the Etapa-2 Drosha-anchored scoping is invisible to the app and to `data/mirscope.db` entirely. |
| `miRScope/` Streamlit app | Read-only browsing/exploration GUI prototype over `data/mirscope.db` + a few TSVs | **Partially implemented** as an exploration tool; **not implemented** as an execution engine — it cannot run any analysis, only display one already computed. Page-by-page real-vs-mock-data status: |

| App page | Data source |
|---|---|
| `landing.py`, `about.py`, `documentation.py` | Static |
| `dashboard.py`, `browse.py`, `annotation.py`, `structure.py`, `expression.py`, `targets.py`, `variants.py`, `downloads.py` | **Real** — `data/mirscope.db` and/or processed TSVs |
| `comparative.py` → "Compare precursors" tab | Real |
| `comparative.py` → "WT vs variant (demo)" tab | **Mock** (`mirscope/mock_data.py`), explicitly labeled synthetic in the UI; backed by `mirscope/services/structural_analysis.py:annotate_motifs()`, whose binary/unanchored motif logic contradicts the project's own motif design — see SCIENTIFIC_METHODOLOGY_AUDIT.md §9 |

Test coverage inside the app: 48 explicit `test_`-prefixed functions across 6 of 7 test files
(Targets 11, Expression 10, structure-layout/rendering 24, data-loader 3); `test_structural_analysis.py`
has zero functions matching that naming convention (not confirmed why — out of this pass's scope).

## Cross-cutting issues carried into MISSING_COMPONENTS.md

1. Two scripts are non-portable due to hardcoded absolute sandbox paths (`make_igv_beds.py`,
   `find_il12_ifng_mirnas.py`).
2. Core "Etapa 0" cross-reference/tiering logic is triplicated across `mirna_super_pipeline.py`,
   `regenerate_crossref.py`, and (independently re-derived) `build_database.py`.
3. ~~`run_all.py` references a non-existent script (`integrate_targets.py`)~~ — fixed 2026-12-14
   (see Layer 6 above). `run_all.py` still only orchestrates 13 of the ~45 meaningful stages that
   now exist.
4. A superseded script (`compare_variant_structure.py`) and a reproducibility bug in a one-off
   production script (`analyze_variant_regions.py`'s binary ΔΔG threshold) remain live in the
   repository without being retired or fixed.
5. `data/mirscope.db`'s variant data model does not carry the Drosha-anchored variant scoping that
   is the actual scientific core of Layer 3.
