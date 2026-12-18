# Implementation Roadmap (proposed — not yet started)

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md) and [PROPOSED_ARCHITECTURE.md](PROPOSED_ARCHITECTURE.md).
Sequencing for Phases II–VI, assuming Edgar approves the Phase I audit. Every step below is a
proposal for discussion, not a commitment — per the brief's own rule, nothing here starts until
explicitly approved, and several steps are gated on specific decisions only Edgar (or Peng) can
make, flagged as such.

## Step 0 — Before any Phase II code is written (housekeeping, low-risk, high-value)

**Status: items 1, 2, 3, 4, 5 and 6 done on 2026-12-14, item 4b done on 2026-12-18, all with
Edgar's explicit approval.** Step 0 is now complete.

1. ✅ **Done.** Fixed the two hardcoded-sandbox-path scripts (`scripts/make_igv_beds.py`,
   `scripts/find_il12_ifng_mirnas.py`) to use `Path(__file__).resolve().parents[1]`, matching the
   convention every other script already uses.
2. ✅ **Done.** Added a root-level `requirements.txt` with the real pip-installable dependency
   set (numpy, pandas, scipy, matplotlib, matplotlib-venn, seaborn, statsmodels, openpyxl,
   plotly, requests, pytest, pyfaidx, pyBigWig, `ViennaRNA==2.7.2`), and pointed
   `setup.sh`/`setup.bat`/`setup.ps1` at it (setup.bat/.ps1 already expected a root
   `requirements.txt` that simply didn't exist before; setup.sh previously installed only
   `env/requirements.txt`'s two packages). All three now also print a note that bedtools/
   R-scape/MAFFT are not pip-installable and point to `env/mirscope_conda.yml` for the complete
   environment. `env/requirements.txt` itself was left untouched (still just
   matplotlib/matplotlib-venn) since nothing but the old `setup.sh` referenced it and it's no
   longer wired to anything — safe to delete later if confirmed unused elsewhere.
3. ✅ **Done.** Moved `scripts/compare_variant_structure.py` (+ its `.bak_20261001`) to a new
   `archive/` folder with a README explaining why, rather than deleting — consistent with the
   brief's "never delete without authorization" rule. `scripts/build_pri_mirna_loci.py`'s
   docstring cross-reference to it was left unchanged (historical note, not a live dependency).
4. ✅ **Done.** `integrate_targets.py` was never lost — it was folded into
   `scripts/build_functional_table.py` (its own docstring says as much: "combines
   `integrate_targets` · `analyze_targetscan_tiers` · functional annotation into a single
   script"), and `run_all.py`'s `targets` stage definition was simply never updated after that
   merge. `build_database.py` already reads that script's real output
   (`master_table_arm_with_targets.tsv`) into the `target`/`ts_conservation` tables, so the data
   itself was never missing. Fixed: `run_all.py`'s `targets` stage now points at
   `build_functional_table.py` with the correct `produces` list (`master_table_arm_with_targets.tsv`,
   `mirna_gene_functional.tsv`, `mirna_target_functional.tsv`, `target_integration_summary.tsv`),
   marked `slow: True` (it makes MyGene.info network calls); its `produces` list also now
   includes `targetscan/ts_tier_match.tsv` (see item 4b). One new, separate finding surfaced
   while resolving this — see item 4b below.
4b. ✅ **Done, 2026-12-18.** `analyze_targetscan_tiers.py` and `build_functional_table.py`'s own
   internal STEP 2 were two independent implementations of the same "TargetScan conservation vs.
   confidence tier" analysis, both writing `targetscan/ts_tier_match.tsv` (see
   MISSING_COMPONENTS.md §1 for the full write-up, including a side finding that the two most
   recent runs on disk had used different versions of `mimat_crossref.tsv`). Edgar decided to
   keep `build_functional_table.py`'s STEP 2 as the single canonical implementation — it already
   runs inside the pipeline that shares its input data, and already guards gracefully if the
   TargetScan file is missing. `analyze_targetscan_tiers.py` archived to `archive/`; `run_all.py`'s
   separate `targetscan` stage removed.
5. ✅ **Done.** Removed the confirmed-disposable duplicate environments: `miRNA_env.roto` (1.3 GB),
   `scripts/.venv` (218 MB), the nested `env/miRNA_env` (12 MB), and `miRScope/.venv` /
   `miRScope/.venv-313` (451 MB) — roughly 2 GB freed. Kept the two environments everything
   actually references: root `miRNA_env/` and `miRScope/.venv-1/`. `env/mirscope_conda.yml` and
   `env/requirements.txt` (the files, not a venv) were preserved.
6. ✅ **Done.** Added a root `LICENSE` file: MIT, matching the license Edgar already used for his
   own `miRNA3D_pipeline/` side project (same copyright holder, same year). A note at the bottom
   of the file clarifies this covers the miRScope source code only — it does not grant any right
   to redistribute HGMD-derived data (licensed, kept outside the repo) or MirGeneDB 3.0-derived
   data (license pending), per SOFTWARE_DEPENDENCIES.md §7.

## Step 1 — Close the one live scientific-policy violation before building on top of it

✅ **Done (2026-12-18), Edgar's explicit go-ahead ("Sí, Step 1").** `analyze_variant_regions.py`'s
binary `DDG_STABILIZING`/`DDG_DESTABILIZING` → `impact_class` (SCIENTIFIC_METHODOLOGY_AUDIT.md §7)
is fixed: the categorical label is replaced by `pct_delta_mfe`, a continuous, per-locus
saturation-null percentile — every possible single-base substitution in the same precursor is
folded once (cached per locus) and the observed ddG is reported as its empirical percentile of
|ddG| against that null (1.0 = larger than every other possible SNV at that locus), the same
no-threshold style `run_variant_pairs.py`/`mirscope_structure.py` already use elsewhere. `wt_dg`,
`mut_dg` and `delta_delta_G` themselves are unchanged (still plain RNAfold MFE, WT vs MUT).
Propagated through the whole chain so nothing is left reading a column that no longer exists:
`scripts/schema.sql` (`impact_class` → `ddg_percentile`), `scripts/build_database.py` STEP 10,
`miRScope/mirscope/data.py`'s `variants()` query, and `miRScope/app_pages/variants.py` (table
column + a reframed summary metric, "ddG >= 95th pct", explicitly described as a per-locus rank,
not a pathogenicity call). `DDG_STABILIZING`/`DDG_DESTABILIZING`/`IMPACT_ORDER`/`IMPACT_PALETTE`
removed; the two figures that used them (`fig_variant_impact.png`, `fig_impact_by_region.png`)
now plot the continuous percentile instead of a fixed band / categorical stacked bars. Verified:
`ast.parse` on every edited `.py` file, and a standalone test (same RNA.fold-based null + `ms.
empirical_percentile` logic, synthetic 29-nt sequence) matching a manual percentile calculation
exactly. Not yet re-run end-to-end against the real HGMD workbook in this session (pyfaidx is not
installed in either local venv); the next real `analyze_variant_regions.py --force` run should be
checked once that dependency is available.

## Step 2 — Engine: stage graph and config layer (Phase II core)

1. Enumerate every current stage from EXISTING_PIPELINE_MAP.md Layers 0–6 into one current stage
   table (extending, not replacing, `run_all.py`'s existing format).
2. Build the run-configuration object (YAML/TOML) and the structured run-manifest/logging format.
3. Wrap the existing scripts as Engine stages behind this config, preserving each stage's current
   CLI flags as the underlying call signature.
4. Add `mirscope validate`/`mirscope audit` (dependency + reference-data checks) early — this
   pays for itself immediately, since the audit found the installed-dependency story is currently
   broken (SOFTWARE_DEPENDENCIES.md §4).

This step can proceed without any open scientific question being resolved, since it only
reorganizes *how* existing, approved stages are run, not *what* they compute.

## Step 3 — CLI, as a thin layer over Step 2

Natural next step once the config object exists; low risk, mostly plumbing
(`argparse`/`click`/`typer` over the same config + stage graph).

## Step 4 — Desktop: decide the GUI question, then build the Run page

**Gated on Edgar's decision** (PROPOSED_ARCHITECTURE.md §3): keep Streamlit and build the
execution-monitoring surface on top of it, or introduce a different toolkit for that surface.
Either way, the existing exploration/reporting pages need comparatively little rework (they
already read from a database/TSVs cleanly) — the real new work is project creation, input
selection, and live run monitoring.

In the same step: fix the `mirscope/services/structural_analysis.py` motif-logic issue
(SCIENTIFIC_METHODOLOGY_AUDIT.md §9) before connecting the Comparative-analysis WT-vs-variant tab
to real fold data — route it through `mirscope_structure.py`/`annotate_nonstructural.py` instead.

## Step 5 — Modules the project has already fully designed, just needs wired into the Engine

Lowest-risk Phase III content, since the science is done and documented: structure/thermodynamics
(Module 6), conservation (Module 7), HGMD integration (Module 8), SNV saturation (Module 9),
functional/structural evidence (Module 10). These become Engine stages via Step 2's wrapping, not
new analytical work.

## Step 6 — Modules requiring a scoping decision before any engineering starts

1. **gnomAD population null** (Modules 9/10): the project's own next priority. Needs the
   gnomAD extract back from the partner lab (`make_gnomad_request_bed.py`'s output already sent,
   per the decision log) before an ingestion script can be written.
2. **~~FASTQ entry point~~ — resolved 2026-12-14** (SCOPE_DECISIONS.md §1, from discussion with
   Peng Zhang): the initial release is VCF-only; FASTQ/alignment/calling are explicitly out of
   scope, architecture stays extensible for later. What replaces this item: (a) ✅ **done** —
   indexed-VCF (`.tbi`/`.csi`) reading was added to `prepare_vcf_variants.py` the same day, via
   `pysam.TabixFile.fetch()`, optional dependency, validated byte-identical to the sequential
   scan against the real file `VCF/AGLM.vcf.gz`+`.tbi` (see MISSING_COMPONENTS.md §1 for the
   write-up, including a design note on why `TabixFile` and not `VariantFile`); (b) **slim-VCF,
   specifically, stays an open question** — Edgar does have real VCF/`.vcf.gz` data after all
   (he'd misremembered earlier), and plain/`.vcf.gz`/indexed ingestion are now all validated
   end-to-end against it, but nothing labeled "slim" exists yet. Get the definition, generation
   method, and an example from Edgar/Peng before writing any slim-VCF-specific code — do not
   guess.
3. **MIS definition** (cross-cutting, blocks nothing structurally — every script already handles
   its absence correctly by leaving it undefined): wait for Peng; do not implement a placeholder.
4. **miRNA3D_pipeline integration** (possible Module 6b): scope with Edgar — is this in miRScope's
   remit for this rewrite, or does it stay a separate tool for now?
5. **Target/expression integration polish** (Module 6 brief's "TargetScan + miRDB"): done (Layer
   6) — `integrate_targets.py`'s fate was resolved at Step 0.4, and the
   `analyze_targetscan_tiers.py` vs. `build_functional_table.py` duplication was resolved at
   Step 0.4b. Nothing left open here.

## Step 7 — Phase V, done early and incrementally, not deferred to the end

Given 35 of 58 scripts have no dedicated test, and the two most important ones
(`run_variant_pairs.py`, `mirna_super_pipeline.py`) are among them, **propose doing Phase V's test
scaffolding in parallel with Step 2's Engine wrapping**, not after Phases II–IV are "done": wrap a
script as an Engine stage, and write (or extend) its regression test in the same change. This is
specifically recommended because the brief requires the new software to "reproduce existing
validated results within documented tolerances," and the only way to know that honestly is to
have a test *before* refactoring these two scripts into the Engine, not after. A small,
representative test dataset (a handful of loci spanning Tier1/Tier2, anchored/unanchored,
different age groups) should be built jointly with Edgar from real project data he trusts, not
invented independently — per the brief's own instruction that this is Phase V work requiring
validation against existing results, which only Edgar can authoritatively confirm.

## Step 8 — Phase IV packaging, last, and dependent on earlier decisions

Distribution strategy depends on: the GUI-framework decision (Step 4, confirmed 2026-12-14 to
stay deferred until this stage) and confirmation of MirGeneDB's redistribution terms
(SOFTWARE_DEPENDENCIES.md §5). The license (Step 0.6, MIT) is already settled.
Proposed order once those are settled: (1) a correct, single-source-of-truth conda environment
users can actually install from (building directly on the already-written
`env/mirscope_conda.yml`); (2) a CLI/HPC conda or container package; (3) desktop packaging
(format depends on the Step 4 decision); (4) a reference-data fetch/version-check tool
(`mirscope validate`'s data-side responsibility from Step 2.4), explicit that HGMD is never
bundled and always a user-supplied, separately licensed input.

## Summary ordering

```
Step 0 (housekeeping)  →  Step 1 (fix the threshold violation)  →  Step 2 (Engine core)
                                                                         │
                              ┌──────────────────────────────────────────┤
                              ▼                                          ▼
                     Step 3 (CLI)                              Step 4 (Desktop Run page)
                              │                                          │
                              └──────────────────┬───────────────────────┘
                                                  ▼
                                   Step 5 (wire up already-designed modules)
                                                  │
                         ┌────────────────────────┼─────────────────────────┐
                         ▼                        ▼                         ▼
              Step 6 (scoped modules:   Step 7 (tests, in parallel   Step 8 (packaging,
              gnomAD / slim-VCF / 3D,   with Step 2 onward,          last, after the
              each needs a decision)    not deferred to the end)     GUI decision lands)
```
