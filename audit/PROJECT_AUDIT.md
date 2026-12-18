# miRScope — Phase I Technical & Scientific Audit

Date: 2026-12-14
Scope: `~/Desktop/Maestria/MSc_Project_miRNA` (branch `feature/targets-analysis`), plus the sibling
`~/Desktop/Maestria/HGMD review/` folder (licensed curation data, outside the repo by design).
Auditor: Claude Code, acting as requested senior bioinformatics software architect.
Nature of this document: read-only reconnaissance. No production file was modified, no
dependency was installed, no pipeline stage was executed, during this audit.

This is the entry point to the Phase I audit. Companion documents:

- [EXISTING_PIPELINE_MAP.md](EXISTING_PIPELINE_MAP.md) — every analytical component, script by
  script, with inputs/outputs/status.
- [SCIENTIFIC_METHODOLOGY_AUDIT.md](SCIENTIFIC_METHODOLOGY_AUDIT.md) — validity review of the
  annotation, structural, conservation, HGMD and prioritization methodology.
- [SOFTWARE_DEPENDENCIES.md](SOFTWARE_DEPENDENCIES.md) — languages, libraries, external tools,
  reference databases, environments, versioning.
- [MISSING_COMPONENTS.md](MISSING_COMPONENTS.md) — what a production/distributable application
  needs that is not here yet.
- [PROPOSED_ARCHITECTURE.md](PROPOSED_ARCHITECTURE.md) — the three-component design requested for
  Phase II, grounded in what already exists.
- [IMPLEMENTATION_ROADMAP.md](IMPLEMENTATION_ROADMAP.md) — sequencing for Phases II–VI.
- [SCOPE_DECISIONS.md](SCOPE_DECISIONS.md) — **2026-12-14 update**: scientific-scope decisions
  from discussion with Peng Zhang (VCF-first input, independence from VEP filtering, single-cell
  expression deferred) that supersede the FASTQ-scope question originally raised in §5 below and
  in IMPLEMENTATION_ROADMAP.md Step 6.2. Read this document alongside this one.

## 0. How this audit was done

The project is unusually well self-documented for a research codebase. Before reading any
analysis script, this audit read the project's own running decision log and methodology
summaries, which turned out to be the single most reliable source of truth:

- `Master/Claude outputs/DECISIONES_fase1.md` (954 lines, 2026-10-01 → 2026-12-14, append-only):
  a dated lab notebook of every methodological decision, script version, dry-run, full run and
  its numeric results, for the variant-structure and conservation layers.
- `Master/Claude outputs/RESUMEN_predictor_variantes_miRNA_para_auditoria.md`: the project
  author's own November 2026 audit brief for the variant predictor, including explicit
  constraints ("nothing binary", "MIS is undefined", "separate prediction from functional
  evidence") that this audit treats as binding project decisions, not open questions.
  **Note the date: this document is six weeks old. Its §11 "pendientes" (gnomAD null, conservation
  layer, chr19 pilot) are described below as already addressed as of 2026-12-14** — this audit
  reports the current state, not that snapshot.
- `Master/propuesta_motivos/PROPUESTA_motivos_pri-miRNA_Peng.md`: the original proposal that
  established the UG-basal / UGU-apical / CNNC motif design later implemented in
  `scripts/mirscope_structure.py`.
- `README.md`, `README_etapa2.md`, `COMANDOS.md`, `miRScope/README.md`: environment, pipeline
  invocation, and web-app architecture docs.

Every script referenced below was then read directly (fully, for the central ones) to verify
that the code matches what the decision log claims, and to inventory everything the decision log
does not mention (the annotation/coordinate/database layer, the thermodynamics/figures layer, the
targets/expression layer, and the Streamlit app). Discrepancies between documentation and code are
flagged explicitly where found (there are a few, all minor and listed in
MISSING_COMPONENTS.md).

No production file was edited. No script was run. No package was installed.

## 1. What miRScope currently is

Not a single pipeline — three loosely-coupled layers, built in this order, each with its own
entry points and its own degree of polish:

1. **A research pipeline** (`scripts/`, 58 Python scripts + 4 shell drivers + a SQL schema),
   orchestrated partially by `scripts/run_all.py` and partially by ad hoc shell scripts
   (`run_steps2_3.sh`, `run_30way_chain.sh`) and direct manual invocation recorded in the decision
   log. This is where almost all the scientific work lives: miRNA annotation harmonization
   (GENCODE/miRBase/MirGeneDB → Tier1/Tier2/Tier3), RNA secondary-structure and thermodynamic
   characterization, a full variant-effect-on-structure pipeline with a saturation-mutagenesis
   null and stratified percentiles, an evolutionary-conservation layer (17-way/30-way/100-way
   phyloP/phastCons plus covariation via MirGeneDB orthologs and R-scape), an HGMD integrative
   table, and exploratory target/expression integration.
2. **A read-only Streamlit dashboard** (`miRScope/`), a *separate* codebase by explicit design
   (its own README states "none of it is a copy of a file in `../scripts/`; no research script is
   imported by the app"). It reads a SQLite database (`data/mirscope.db`) built from the
   pipeline's processed tables by `scripts/build_database.py`, and renders browsing, structure,
   expression and (partially) targets views. It is a genuine prototype for "miRScope Desktop",
   but today it is a browsing/exploration UI with no execution engine behind it — it cannot run
   an analysis, only display one that was already run.
3. **A handful of side projects** that are part of the same MSc effort but not wired into either
   of the above: `miRNA3D_pipeline/` (a separate Snakemake + Rosetta FARFAR2 3D-structure
   pipeline, on its own unmerged git branch `add-mirna3d-pipeline`) and `pyideogram/` (a vendored
   third-party plotting package, currently unused by anything in the repo).

The user-facing variant-prioritization question this whole project serves — "for a SNV in a
miRNA locus, how disruptive is it, and should it be flagged in a patient cohort?" — is answered
today only by hand, by reading TSV outputs and the decision log, never by a single command or a
single screen. That is the central gap Phase II–III need to close, and it is a gap in
*integration*, not in *science*: the individual analytical layers are, with specific caveats below,
solid.

## 2. Top-level directory map

| Path | What it is | In scope for the "software" |
|---|---|---|
| `scripts/` | The analysis pipeline (58 .py, 4 .sh, schema.sql, migrations/) | Yes — core engine |
| `data/` | raw/processed/expression/3UTR inputs and outputs, `mirscope.db` (4.0 GB; gitignored) | Yes, as the engine's working data; needs a versioned/reference-data strategy for distribution |
| `results/` | Figures and tables from the conservation/HGMD/variant-space analyses (358 MB) | Partly — these are *outputs*, i.e. report content, not pipeline code |
| `tests/` | Top-level unit tests for the analysis scripts (23 files, 155 test functions) | Yes |
| `logs/` | Timestamped run logs from shell-driven stages | Yes, informs "logging" requirement |
| `miRScope/` | The Streamlit web app (own tests, own venvs, own requirements) | Yes — GUI prototype |
| `Master/` | Decision log, proposals, presentations — **not code**, the project's lab notebook | Reference only; do not package |
| `miRNA3D_pipeline/` | Separate Snakemake/Rosetta 3D-structure pipeline, unmerged branch | Future module candidate, not current scope |
| `pyideogram/` | Vendored third-party ideogram-plotting package, unused | Drop or formally adopt as a dependency; currently dead weight |
| `miRNA_env/`, `miRNA_env.roto/`, `env/`, `miRNA_env.roto/miRNA_env/` (nested) | Multiple stale/duplicated virtualenvs (810 MB–1.3 GB each) | Not code; housekeeping only |
| `COMANDOS.md`, `README_etapa2.md`, `README.md` | Operational runbooks | Fold into user/developer documentation |
| `../HGMD review/` (sibling, outside repo) | Licensed manual curation of HGMD miRNA variants (xlsx) | **Must stay outside any distributed package** — see §8 of MISSING_COMPONENTS.md |

## 3. Headline findings (detail in the companion documents)

1. **The science is more mature than the software engineering.** Every analytical layer the
   prompt asks about (annotation, structure, conservation, HGMD, SNV saturation, functional
   evidence, prioritization) exists and is implemented with real care for the project's own
   stated constraints (no binary thresholds, continuous reporting against an explicit null,
   predicted vs. curated clearly separated, MIS deliberately left undefined pending the
   co-advisor). See SCIENTIFIC_METHODOLOGY_AUDIT.md for the one place this discipline is **not**
   followed: a motif-annotation function inside the web app.
2. **There is no single orchestrator.** `run_all.py` only knows about 13 of the ~45 meaningful
   analytical stages (crossref → rnafold → ensemble → … → donut); everything built since late
   October 2026 (the entire variant-pairs/conservation/HGMD-integration program — arguably the
   thesis's main contribution) is run by hand or by two project-specific shell scripts
   (`run_steps2_3.sh`, `run_30way_chain.sh`) that are not CLI tools and have no `--help`, no
   config file, and no resumability beyond `set -e`. `run_all.py` also referenced a script,
   `integrate_targets.py`, that no longer existed — resolved 2026-12-14: it had been folded into
   `build_functional_table.py`, and the stage definition was fixed to match (see
   IMPLEMENTATION_ROADMAP.md Step 0.4).
3. **Reproducibility of the *environment* was weaker than reproducibility of the *results* —
   fixed as Step 0 housekeeping on 2026-12-14, with Edgar's approval.** Every number in the decision
   log is traceable to a script version, a date, and (usually) a log file — that discipline is
   excellent. But the official `setup.sh`/`setup.bat`/`setup.ps1` previously installed either
   `env/requirements.txt` (exactly two packages: `matplotlib`, `matplotlib-venn`) or a root
   `requirements.txt` that did not exist at all — nowhere near what the pipeline actually needs.
   A complete root-level `requirements.txt` now exists and all three setup scripts install from
   it (external binaries — R-scape, MAFFT, bedtools — still need a separate install; the scripts
   now say so and point to `env/mirscope_conda.yml`). Three overlapping virtualenvs that
   accumulated during two-machine development (`miRNA_env.roto`, `scripts/.venv`, a nested
   `env/miRNA_env`, `miRScope/.venv`, `.venv-313`) were removed, keeping only `miRNA_env/` and
   `miRScope/.venv-1/`, the two anything actually references. The decision log's own record of an
   environment breaking from being synced between two Macs via iCloud is a process risk that
   housekeeping alone doesn't close — worth a standing rule in developer documentation going
   forward, not just a one-time cleanup.
4. **No CI, no automated regression testing of the pipeline as a whole.** 155 unit tests exist
   across 23 of 58 scripts, and they are well-targeted (coordinate math, percentile logic,
   motif-position logic). But 35 scripts — including `run_variant_pairs.py` (the core Etapa-2
   script) and `mirna_super_pipeline.py` (Etapa 0) — have no dedicated test file. Their
   correctness is instead argued *manually and extensively* in the decision log (cross-checks
   against `stratify_saturation_null.py`, reproducibility checks between HGMD/LitRegVar runs,
   float-tolerance notes). That manual rigor is real evidence of correctness for the specific
   runs it covers, but it is not a regression safety net for future changes, and there is no CI
   to catch a future break.
5. **HGMD data governance is already handled correctly and must be preserved.** The licensed
   curation spreadsheet lives in a sibling folder outside the git repository and outside
   `data/raw/`. Any packaging/distribution work must keep HGMD-derived content (and MirGeneDB 3.0
   downloads, whose license has not yet been checked) out of anything that leaves the author's
   machines, and must document that an end user needs their own HGMD license to reproduce that
   part of the pipeline.
6. **The two user-facing surfaces (research scripts vs. Streamlit app) are correctly kept
   independent today, but that independence is also why the app cannot yet do anything the
   prompt describes as core to "miRScope Desktop"**: there is no adapter from the app to
   `mirscope_structure.py`/`run_variant_pairs.py`, so the app cannot fold a variant, cannot run
   the saturation null, and its one WT-vs-variant comparison view runs on `mock_data.py`, not on
   a real fold — and the function behind that view (`annotate_motifs` in
   `mirscope/services/structural_analysis.py`) implements exactly the unanchored,
   presence/absence, created/destroyed motif logic that the project's own
   `PROPUESTA_motivos_pri-miRNA_Peng.md` explicitly says must be avoided. See
   SCIENTIFIC_METHODOLOGY_AUDIT.md §X.
7. **No packaging/installer work, no HPC/SLURM integration exists yet** — all of Phase IV is
   still to be designed. The project does already have the right instinct here (data vs. code
   separation via `.gitignore`, a documented data-vs-script sync strategy across two machines) to
   build on. (A root `LICENSE` file — MIT, matching the one already used in `miRNA3D_pipeline/`
   — was added 2026-12-14, with a note excluding HGMD/MirGeneDB data from it.)

## 4. What this audit deliberately did not do

Per the brief: no code was written, no script was run, no dependency was installed, no existing
file was modified, and no new analytical conclusion is proposed. Where this audit says a metric
or an implementation "looks correct", that is a code-reading judgment, not a re-execution of the
pipeline against the audit's own ground truth. Phase V (validation and testing) is the place a
systematic re-execution against a small, trusted test dataset should happen, and
IMPLEMENTATION_ROADMAP.md proposes that as an early Phase II/III task, done jointly with Edgar
rather than unilaterally by the implementing agent.

## 5. Unresolved questions for Edgar / Peng before Phase II starts

These are listed in full, with their origin, in the closing message of this audit; the short
version:

1. Final decision on MIS (acknowledged in every layer as "pending Peng") — Phase II should not
   invent a definition.
2. Whether the gnomAD population null (repeatedly flagged as the right next step, not yet
   implemented) is in scope for the software rewrite or stays a research task done ad hoc.
3. Whether `miRNA3D_pipeline/` (3D structure, Rosetta FARFAR2) should be folded into miRScope
   Engine as Module 6b, or stays a separate tool.
4. ~~License for distribution~~ — **resolved 2026-12-14**: MIT (matching `miRNA3D_pipeline/`),
   with HGMD/MirGeneDB data explicitly excluded from it. MirGeneDB 3.0's own redistribution terms
   still need confirming separately (SOFTWARE_DEPENDENCIES.md §5).
5. GUI technology (Streamlit vs. PySide6/Tauri/Electron) — **comparison added in
   PROPOSED_ARCHITECTURE.md §3 on 2026-12-14**; decision itself confirmed still deferred, to be
   made last, per Edgar's instruction.
6. ~~FASTQ vs. VCF-only scope~~ — **resolved 2026-12-14, see SCOPE_DECISIONS.md §1**: VCF-only
   for the initial release (raw, slim, `.vcf.gz`, indexed), FASTQ out of scope but the
   architecture stays extensible. Real VCF/`.vcf.gz` patient data was located the same day
   (`VCF/AGLM.vcf.gz`+`.tbi`, `VCF/DOGA.vcf`/`.vcf.gz`); plain, `.vcf.gz`, and indexed VCF
   ingestion were all validated end-to-end against it the same day (indexed-VCF support was
   built, using `pysam.TabixFile`, confirmed byte-identical to the sequential path). **Only the
   "slim" VCF variant specifically is still undefined** — needs its definition, generation
   method, and an example from Edgar/Peng before any slim-VCF-specific code is written.
7. ~~`analyze_targetscan_tiers.py` vs. `build_functional_table.py`'s internal TargetScan-conservation
   step both write `data/processed/targetscan/ts_tier_match.tsv` independently~~ — **resolved
   2026-12-18**: the two were confirmed identical in method; Edgar chose `build_functional_table.py`'s
   STEP 2 as canonical (already pipeline-integrated, already guards for a missing input file);
   `analyze_targetscan_tiers.py` archived, `run_all.py`'s separate `targetscan` stage removed.
   See MISSING_COMPONENTS.md §1.
