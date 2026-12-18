# Missing Components

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md). What a production-quality, distributable
bioinformatics application needs that is not here yet, plus concrete bugs/gaps found while
reading the existing code. Organized by the categories the brief asks for; severity noted for
each. "Severity" here means impact on building the software described in Phases II–VI, not a
judgment on the underlying science (which is addressed separately and is largely sound — see
SCIENTIFIC_METHODOLOGY_AUDIT.md).

## 1. Missing analytical steps

| Gap | Status | Severity |
|---|---|---|
| **Population (gnomAD) null** | Decided as the right next step as far back as 2026-10-01, repeatedly re-raised through 2026-12-14 (most recently as the proposed answer to "young, primate-specific loci are not evaluable by any conservation alignment"), **still not implemented**. `make_gnomad_request_bed.py` only generates the *request* to send to a partner lab; nothing ingests a returned gnomAD extract yet. | High — this is the project's own identified next scientific milestone, not an audit invention |
| **Indels** | Explicitly excluded from the variant-pairing/saturation pipeline by Phase-1 decision; registered for "a separate extension" that hasn't started | Medium — acceptable as a documented scope boundary for now, but Module 4's brief (variant identification) implies broader allele support eventually |
| **isomiR / cut-site shift detection** | Repeatedly flagged as "only measurable with small RNA-seq", never attempted; relevant to at least 5 variants near a Drosha/Dicer cut (#97 MIR934, #50 MIR218-2, #88 MIR605, MIR205, MIR16-1) | Low-medium — correctly scoped out given no small-RNA-seq data in hand |
| **`integrate_targets.py`** | ✅ **Resolved, 2026-12-14.** It was superseded, not lost: `scripts/build_functional_table.py`'s own docstring states it "combines `integrate_targets` · `analyze_targetscan_tiers` · functional annotation into a single script." `run_all.py`'s `targets` stage was simply never updated after that merge. Confirmed via grep that `build_functional_table.py` is the live script actually producing `master_table_arm_with_targets.tsv`, `mirna_gene_functional.tsv`, `mirna_target_functional.tsv`, and `target_integration_summary.tsv` (all dated 2026-08-01), and that `build_database.py` reads `master_table_arm_with_targets.tsv` straight into the `target`/`ts_conservation` tables — so the targets data in the DB and app is real and current. Fixed: `run_all.py`'s `targets` stage now calls `build_functional_table.py` with the correct `produces` list. | Fixed — no further action needed. |
| **MIS (mismatch/structural-instability score)** | Deliberately undefined project-wide, pending the co-advisor | Not a gap to fix — a decision to respect, see PROJECT_AUDIT.md §5 |
| **FASTQ-based entry point** (QC, trimming, alignment, variant calling — Modules 1–4 of the brief) | **Resolved as out of scope, 2026-12-14** (see SCOPE_DECISIONS.md §1, from discussion with Peng Zhang): the initial release is VCF-only; FASTQ/alignment/calling are explicitly not built now, though the architecture must stay extensible for a future upstream stage. | Not a gap to close for the initial release. |
| **Indexed VCF (`.tbi`/`.csi`) support** | ✅ **Done, 2026-12-14.** `prepare_vcf_variants.py` now uses `pysam.TabixFile.fetch()` for indexed, region-restricted reading when `--region` is given, the VCF is bgzipped, a sibling `.tbi`/`.csi` exists, and `pysam` is installed; otherwise it falls back unchanged to the original plain sequential scan (same code path as before this feature existed). `pysam` is an optional dependency (`requirements.txt`/`env/mirscope_conda.yml`, both marked optional) — the script works with or without it. Validated against the real file found the same day (`VCF/AGLM.vcf.gz`+`.tbi`, 529,935 records): indexed and sequential paths produce byte-identical `vcf_variants.tsv`/`vcf_cohort_counts.tsv` output for the same region. Two new unit tests added (`tests/test_prepare_vcf_variants.py::TestIndexedAccess`, skipped automatically if `pysam` is absent); all 9 tests in that file and all 134 project tests pass. **Design note**: tried `pysam.VariantFile` first and rejected it — reconstructing the VCF line from its parsed record silently reformats QUAL (`"186.90"` → `"186.9"`), which this project's reproducibility rules do not allow; `TabixFile` returns the original line text unchanged, with no VCF-level reparsing. | Done. |
| **"Slim" VCF support** | Term is undefined anywhere in this codebase or its documentation. **Corrected 2026-12-14**: Edgar does have real VCF/`.vcf.gz` data after all (`VCF/AGLM.vcf.gz`+`.tbi`, `VCF/DOGA.vcf`, `VCF/DOGA.vcf.gz` — single-patient immunodeficiency-cohort calls); both plain-VCF and `.vcf.gz` ingestion were validated end-to-end against them via `prepare_vcf_variants.py --dry-run`, and indexed-VCF support (row above) is now built and tested against the same data. What remains undefined is specifically the "slim" variant of the format. | **Open question, scoped down to just this.** VCF/`.vcf.gz`/indexed-VCF support is done (see the row above). Only the "slim"-specific definition, generation method, and an example file are still needed from Edgar/Peng before any slim-VCF-specific code is written. |
| **Two independent scripts wrote to the same output path** | ✅ **Resolved, 2026-12-18.** `scripts/analyze_targetscan_tiers.py` (standalone, last run 2026-09-24) and `scripts/build_functional_table.py`'s internal STEP 2 (last run 2026-08-01) both computed "TargetScan conservation vs. confidence tier" and both wrote `data/processed/targetscan/ts_tier_match.tsv` — confirmed by direct code comparison to be identical in method (same input columns, same tier-derivation formula, same chi-square test, same three figure types; only the shared `.tsv`, not the differently-named figure PNGs, was actually clobbered between the two). A side finding while comparing them: the two most recent runs on disk used different versions of `data/processed/mimat_crossref.tsv` (one from before, one from after its 2026-08-03 update), so they weren't even reproducing the same numbers at the time — purely from staleness, not a methodology difference. Edgar decided (2026-12-18) to keep `build_functional_table.py`'s STEP 2 as the single canonical implementation, since it already runs inside the pipeline that shares its input data and already guards gracefully if the TargetScan file is missing (the standalone script did not). `analyze_targetscan_tiers.py` archived to `archive/` (see `archive/README.md`); `run_all.py`'s separate `targetscan` stage removed, folded into `targets`. | Fixed — no further action needed. |

## 2. Missing reference datasets / data infrastructure

- No bundled or versioned "reference data package" — a new installation must re-run Layer 0
  (download GENCODE/miRBase/MirGeneDB live) or receive a hand-copied `data/mirscope.db` plus raw
  files (per `COMANDOS.md`'s explicit two-machine instructions: "copy the data by hand, USB or
  Drive, or regenerate by running the pipeline"). There is no reference-data version manifest a
  user could check against ("mechanism for checking ... reference database compatibility",
  per the brief's Phase IV requirement) — this does not exist in any form today.
- Conservation bigWig files (6–10 GB each, four of them) are read remotely at analysis time with
  a local per-query SQLite cache; there is no bundled/offline mode, which is a problem for HPC
  nodes without outbound internet access (a common HPC restriction the brief explicitly asks to
  plan for: "Do not assume that Docker is available on HPC systems" extends naturally to "do not
  assume outbound internet is available on HPC compute nodes").
- gnomAD data: not yet integrated in any form (see §1).

## 3. Software dependency / packaging gaps (detail in SOFTWARE_DEPENDENCIES.md)

- ✅ **Fixed 2026-12-14.** `setup.sh`/`setup.bat`/`setup.ps1` previously installed essentially
  none of the real dependency set (2 of ~13 packages via `env/requirements.txt`, or nothing at
  all via setup.bat/.ps1, which pointed at a root `requirements.txt` that didn't exist). A
  complete root-level `requirements.txt` now exists and all three scripts install from it, with a
  printed note that bedtools/R-scape/MAFFT still need a separate install (not pip-installable) —
  see `env/mirscope_conda.yml` for the complete environment including those.
- ✅ **Fixed 2026-12-14.** Removed the confirmed-disposable duplicate Python environments
  (`miRNA_env.roto`, `scripts/.venv`, nested `env/miRNA_env`, `miRScope/.venv`,
  `miRScope/.venv-313` — ~2 GB total). Kept `miRNA_env/` and `miRScope/.venv-1/`, which everything
  actually references. The underlying cross-machine-sync risk the decision log documents (a venv
  breaking after being synced via iCloud between two Macs) is a process risk, not a one-time
  cleanup — still worth a standing rule in developer documentation (never let a venv live inside
  a synced folder), not fully addressed by this cleanup alone.
- No `requirements.txt`/`pyproject.toml`/lockfile reflects the pipeline's actual, full dependency
  set in one place; `env/mirscope_conda.yml` comes closest but is incomplete (missing `requests`,
  `statsmodels`, `seaborn`, `pyfaidx`) and is not wired into the setup scripts.
- Several scripts `pip install` missing packages at import time (`mirna_super_pipeline.py`,
  `fix_bed_offbyone.py`) — convenient for a single-author workflow, a reproducibility and
  (in a packaged product) a security/supply-chain problem for anyone else.
- No CI (`.github/workflows` or equivalent) exists; nothing runs the 155 existing unit tests
  automatically on push/PR.
- No `LICENSE` file at the project root.

## 4. HPC compatibility

Essentially **not implemented**. Specifically missing, versus the brief's explicit asks:

- No SLURM job-submission templates or wrapper.
- No notion of "resource configuration" (threads, memory, walltime) anywhere except informal
  `--jobs N` flags on a few scripts (`run_variant_pairs.py`) and ad hoc `caffeinate`/environment
  workarounds recorded in the decision log for keeping a Mac awake during long folds — those are
  single-machine conveniences, not HPC scheduling.
- No batch/multi-sample mode: every pipeline stage processes one locus-table or one run at a
  time; there's no "iterate over N patient VCFs" driver.
- Memory/parallelization: `run_variant_pairs.py` supports `--jobs`; most other scripts are
  single-threaded with no documented memory footprint, which matters once real whole-exome/genome
  cohort VCFs (the stated ~2,500-sample target cohort) are run through Layer 3 at scale.

## 5. Reproducibility and error handling

- ✅ **Fixed 2026-12-14.** Two scripts were non-portable by construction (hardcoded absolute
  sandbox paths): `scripts/make_igv_beds.py` (`/sessions/beautiful-busy-gauss/mnt/
  MSc_Project_miRNA/...`) and `scripts/find_il12_ifng_mirnas.py`
  (`Path.home()/"mnt"/"MSc_Project_miRNA"`). Both would have raised `FileNotFoundError`
  immediately on the actual project machine or any other checkout. Both now use
  `Path(__file__).resolve().parents[1]`, matching every other script's convention.
- Network calls at analysis time with weak or no integrity checking: `mirna_super_pipeline.py`
  downloads GENCODE/miRBase/MirGeneDB with no checksum verification and swallows download
  exceptions (prints `[ERROR]`, relies on a later existence check rather than failing fast);
  `build_functional_table.py` and `fetch_target_annotations.py` call MyGene.info live with
  minimal retry/backoff.
- `run_all.py`'s stage list is stale (13 of ~45 stages; one dangling reference) — not itself a bug
  in any one script, but it means "the pipeline" has no single current command that reflects what
  the project actually does today.
- Logic triplication in Layer 0: the GENCODE-matching/tiering logic exists, separately maintained,
  in `mirna_super_pipeline.py`, `regenerate_crossref.py`, and (independently re-derived)
  `build_database.py`. Nothing enforces they stay in sync.
- ✅ **Fixed 2026-12-14.** The superseded script (`compare_variant_structure.py`, using the
  since-abandoned KL-divergence metric) was moved to `archive/` with a README explaining why,
  rather than left in `scripts/` unflagged.
- `fig_validated_donut.py` bakes a `[18, 4]` validated-miRNA split directly into source code with
  no traceable input file — not reproducible from data as written.
- ✅ Fixed 2026-12-18: `analyze_variant_regions.py`'s `DDG_STABILIZING`/`DDG_DESTABILIZING` →
  categorical `impact_class` (which also reached the Streamlit app's Variants page) is replaced
  by a continuous per-locus saturation-null percentile (`pct_delta_mfe` / DB `ddg_percentile`) —
  see SCIENTIFIC_METHODOLOGY_AUDIT.md §7 and IMPLEMENTATION_ROADMAP.md Step 1.
- One dormant methodological hazard: the web app's demo-only `annotate_motifs()` implements
  exactly the unanchored/binary motif logic the project's own foundational proposal document
  says to avoid — currently harmless (mock data only) but a trap for whoever wires it to real
  data next (SCIENTIFIC_METHODOLOGY_AUDIT.md §9).

## 6. Testing

- 155 unit tests exist, well-targeted at coordinate math, percentile/statistics logic, and the
  app's layout/rendering/targets/expression modules — genuinely good coverage where it exists.
- **35 of 58 pipeline scripts have no dedicated test file**, including the two most consequential
  ones in the entire project: `run_variant_pairs.py` (Etapa 2 — the core variant/structure
  pipeline) and `mirna_super_pipeline.py` (Etapa 0 — the foundational annotation build). Their
  correctness today rests on extensive **manual** verification recorded in the decision log
  (cross-checks between independent scripts, reproducibility checks across HGMD/LitRegVar runs,
  documented floating-point tolerances) — real evidence for the runs it covers, but not a
  regression safety net for future edits, and nothing currently re-runs those checks
  automatically.
- No integration/workflow-level test exists that runs even a small end-to-end slice of the
  pipeline (e.g. "one locus, through Layers 0→3→5, producing a known-good output") — this is
  exactly the "test dataset + compare against existing validated results" that the brief's
  Phase V requires, and it does not exist today in any form.
- No reproducibility test harness (e.g. "does the same input produce the same output on a clean
  checkout") exists; the decision log documents reproducibility checks done *manually, once*, not
  as a repeatable test.
- miRScope app: 48 explicit tests across 6 of 7 test files; `test_structural_analysis.py` has no
  functions matching the standard `test_` naming convention found by this audit — worth a direct
  look (not pursued in this pass, which excluded `structural_analysis.py` from that sub-audit by
  design) to confirm whether it's empty, uses pytest classes, or something else.

## 7. Documentation

Strong in places, absent in others:

- **Excellent**: `README_etapa2.md`, `COMANDOS.md`, `miRScope/README.md` and `miRScope/docs/*.md`
  (expression, targets, structure-visualization) — written to a genuinely high standard, with
  explicit caveats and lineage.
- **Excellent but not a substitute for user documentation**: `Master/Claude outputs/
  DECISIONES_fase1.md` is an outstanding scientific lab notebook, append-only by design — exactly
  right for provenance, but it is 954 lines of chronological narrative and cannot serve as
  reference documentation for a new developer or user. A distilled "current state" document
  (what each script does *today*, not how it got there) does not exist and this audit's own
  EXISTING_PIPELINE_MAP.md is a first attempt at one.
- **Missing entirely**: developer-onboarding documentation for `scripts/` as a whole (there is
  no top-level `scripts/README.md`); a single current list of CLI commands/flags across all
  scripts; API documentation for `mirscope_structure.py`'s public functions beyond its docstring;
  any documentation of the database schema beyond `schema.sql`'s own comments; any documentation
  explaining the relationship between `scripts/`'s variant vocabulary and `build_database.py`'s
  variant vocabulary (see EXISTING_PIPELINE_MAP.md Layer 7 — they're different and undocumented
  as such).

## 8. HGMD / licensed-data handling (already correct; stays correct only if explicitly preserved)

The project already does the right thing: the licensed `HGMD_miRNA_variants_evidence_E1_E10
(1).xlsx` and the rest of `../HGMD review/` live outside the git repository, in a sibling folder.
**This must be made an explicit, enforced rule in Phase IV, not an accident of where the folder
happens to sit today.** Concretely: any packaging/installer work must (a) never bundle anything
derived from that folder, (b) document that HGMD integration is opt-in and requires the end user's
own HGMD license, and (c) make sure no future script writes HGMD-derived content into a path that
could later be mistaken for shareable project data (e.g. `data/processed/hgmd/` currently holds
only `fig_validated_donut.png` and `data/processed/hgmd_integrative_analysis/` holds derived
TSVs with no verbatim HGMD text — this boundary is intact today and should be a documented, not
implicit, design rule going forward). MirGeneDB 3.0's redistribution terms should also be checked
before any derived-data distribution, since its license has not been reviewed in this audit.

## 9. Side projects not yet integrated

- `miRNA3D_pipeline/` — a separate, well-packaged Snakemake + Rosetta FARFAR2 pipeline for 3D
  pre-miRNA hairpin structure, on an unmerged branch (`add-mirna3d-pipeline`). Represents real,
  substantial, already-built work (own `LICENSE`, `pyproject.toml`, `environment.yml`,
  `Snakefile`, tests, docs) that is a strong candidate for a future Module 6b (3D structural
  characterization) but requires an explicit scoping decision before Phase III — it is not
  mentioned anywhere in the brief's Module list and should not be assumed in scope without
  confirming with Edgar.
- `pyideogram/` — a vendored, unmodified third-party package, currently unused by anything in the
  repository. Either adopt it formally as a pinned dependency (if a chromosome-ideogram figure is
  wanted somewhere in the app) or remove it; keeping an unused vendored copy around is dead weight
  and a latent license-attribution gap (it has its own `LICENSE`, implying it's a clone of
  someone else's package, not original project code — attribution should be checked).
