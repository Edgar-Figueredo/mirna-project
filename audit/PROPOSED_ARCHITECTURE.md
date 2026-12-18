# Proposed Architecture (for Phase II — not yet approved, not yet started)

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md). This sketches the three-component design the
brief asks for (miRScope Engine / miRScope Desktop / miRScope CLI), grounded in what already
exists per EXISTING_PIPELINE_MAP.md, so that Phase II is a refactor-and-extend of real, working
code wherever possible, not a rewrite from a blank page. **Nothing in this document authorizes
building anything — per the brief's own rule, Phase II starts only after Edgar approves Phase I.**
This is a proposal to react to, not a plan already in motion.

## 1. Guiding constraint from the audit

The single biggest asymmetry found in Phase I is: the *science* is implemented as ~45
independent, well-designed analytical stages with no common runner, while the *brief* asks for
one engine that supports "individual analytical modules and complete end-to-end workflows,"
driven by both a GUI and a CLI. The honest starting point for Phase II is therefore **not** "write
a GUI and a CLI," but **"write the one thing neither currently exists: an orchestration/workflow
layer that both the existing Streamlit app and a future CLI can sit on top of."** Everything below
follows from that.

## 2. miRScope Engine

**Proposal: build the Engine as a thin orchestration layer around the existing `scripts/`
modules, not a rewrite of their internals.** The scientific code in `mirscope_structure.py`,
`mirna_coords.py`, `build_pri_mirna_loci.py`, the `conservation_*.py` family, and
`annotate_nonstructural.py` is sound (SCIENTIFIC_METHODOLOGY_AUDIT.md) and already factored as
importable libraries in several cases (`mirscope_structure`, `mirna_coords`) — that part should
be *wrapped*, not replaced. What's missing is the layer around it:

- **A real stage graph**, replacing `run_all.py`'s stale 13-stage list, that declares all ~45
  current stages (Layers 0–6 of EXISTING_PIPELINE_MAP.md) with their actual `requires`/`produces`
  file dependencies — `run_all.py`'s existing dependency-checking *design* (compare mtimes, skip
  up-to-date stages) is good and worth keeping; it just needs its stage table brought current and
  extended to cover variant-pairing, conservation, and HGMD-integration stages that exist today
  only as manual shell invocations.
- **A configuration object** (likely a single YAML/TOML per analysis run) that replaces the
  dozens of individual CLI flags currently scattered per-script (`--alignment`, `--jobs`,
  `--overwrite`, `--cache-dir`, `--pri-dir`, `--outdir`, ...) with one declarative run
  specification: input (VCF or variant table), which modules to run, which reference datasets/
  alignments to use, resource limits. Each script's own flags can stay as the underlying
  mechanism the Engine calls with; the config file is a layer above them, not a replacement.
- **Structured logging and run manifests.** The project already writes per-stage log files
  (`logs/*.log`) and the decision log is a de facto run history — formalize this into a
  machine-readable run manifest per analysis (what ran, when, with which script/version/
  parameters, consistent with the brief's "software and reference-database version" requirement
  for Module 12 reporting) rather than relying on prose logs and the hand-maintained decision log.
- **Checkpointing/resumability**: largely inherited for free from `run_all.py`'s mtime-comparison
  design, provided the stage table is kept current; the shell drivers
  (`run_steps2_3.sh`/`run_30way_chain.sh`) already demonstrate the right instinct (dry-run first,
  explicit `--overwrite` gate, blocker checks for missing upstream files) and that pattern should
  become the Engine's general contract for every stage, not just the conservation layer's.
- **Parallelization**: `run_variant_pairs.py`'s `--jobs` flag is the only place this exists today;
  the Engine should expose it as a first-class run parameter, and the folding-heavy stages
  (`analyze_ensemble_metrics.py`, `analyze_shuffle_zscore.py`, the saturation null in
  `run_variant_pairs.py`) are the ones that actually benefit from it.
- **Module boundary fixes before wrapping**: retire `compare_variant_structure.py` (done — see
  IMPLEMENTATION_ROADMAP.md Step 0.3); fix `analyze_variant_regions.py`'s binary ΔΔG threshold
  (SCIENTIFIC_METHODOLOGY_AUDIT.md §7) or exclude it from the Engine's variant-region module until
  fixed; fix the two hardcoded-path scripts (done — Step 0.1); the `integrate_targets.py` gap is
  resolved (Step 0.4, `run_all.py`'s `targets` stage now calls `build_functional_table.py`), and
  so is the `analyze_targetscan_tiers.py` duplication (Step 0.4b, retired to `archive/` — the
  Engine only needs to wrap `targets`, there is no separate `targetscan` stage anymore).
- **FASTQ-based entry point (Modules 1–4 of the brief)**: this does not exist today in any form.
  Proposal: treat this as an explicitly separate, later sub-phase, not bundled into the initial
  Engine build, since it requires tool choices (aligner, caller) the project has not made and
  that are genuinely independent of the project's actual scientific contribution (the VCF-based
  variant→structure→conservation pipeline). See the open questions in IMPLEMENTATION_ROADMAP.md
  and the recommendation to confirm scope with Edgar before committing engineering time to it.
- **Population null (gnomAD)**: belongs in the Engine as a real module once the data-exchange
  with the partner lab (started via `make_gnomad_request_bed.py`) completes — this is squarely a
  Phase III (Module 9/10) task, already scoped by the project itself, not a Phase II architecture
  decision.

## 3. miRScope Desktop

**Proposal: evolve the existing Streamlit app into the Engine's GUI, rather than starting a new
GUI framework** — with eyes open about what that choice costs and buys.

What the current app already gets right and should be preserved: strict separation from the
research code (its own README's rule, "no research script is imported by the app," is exactly the
GUI/Engine boundary the brief asks for — it is just pointed at mock data and the database instead
of a running Engine); a real design system (`mirscope/theme/`); a genuinely good read-only data
layer (`mirscope/data.py`, cached, mtime-aware); solid page-level architecture
(`app_pages/*.py` as thin wiring over computation modules with no Streamlit imports, which the
sub-audit found to be unusually clean and independently testable).

What it does not have today, and what the brief requires for "miRScope Desktop": project
creation/management, input selection (FASTQ/VCF), analysis configuration, and — the big one — an
**execution interface** showing live stage status, logs, and resource usage. Streamlit is a
server-rendered page-refresh framework; it was not designed for "launch and monitor a long-running
background job with a live log tail," though it is not impossible (Streamlit's
`st.status`/background-thread patterns, or a lightweight job queue backing the UI, can get there).
**Decision deferred to Phase II detailed design, per Edgar (2026-12-14)**, with the explicit,
non-negotiable constraint that **the bioinformatics Engine must remain completely independent of
whatever GUI technology is chosen** — nothing in §2 above depends on this choice, and the Engine
must be fully usable from the CLI (§4) with no GUI installed at all. The comparison below is
input to that later decision, not the decision itself.

### 3.1 Streamlit vs. PySide6 vs. Tauri vs. Electron

| Criterion | Streamlit (current) | PySide6 (Qt) | Tauri | Electron |
|---|---|---|---|---|
| **Cross-platform packaging** | Not natively a packaged desktop app — ships as a local web server + browser tab. Can be wrapped (`pywebview`, PyInstaller) but that's an added layer, not Streamlit's design center. | True native app per OS via PyInstaller/Briefcase/Nuitka (macOS `.app`, Windows `.exe`, Linux AppImage/deb); mature, widely used for scientific desktop apps (Spyder, Orange, PyMOL-family tools). Nontrivial: code-signing on macOS/Windows, per-OS build pipeline. | Native installers (`.dmg`/`.msi`/AppImage) are a Tauri core feature; smaller binaries than Electron because it uses the OS's own webview instead of bundling Chromium. | Mature, most-trodden path to signed, auto-updating cross-platform installers (electron-builder/forge) — but every app bundles its own Chromium + Node runtime (large installs, well-known resource overhead). |
| **HPC compatibility** | Can run as a lightweight web server on a login/compute node and be reached via SSH port-forward — a real, sometimes-used pattern for monitoring dashboards. | Not naturally remote-viewable (needs X11 forwarding/VNC); not really the HPC-facing surface regardless, since the CLI (§4) is what's meant to run on HPC. | Same as PySide6 — a packaged desktop app isn't the HPC story; irrelevant to this axis. | Same as Tauri/PySide6 — irrelevant to this axis. |
| **Process management** (launching/monitoring the Engine as a subprocess) | Possible via `subprocess` + background thread + `st.session_state` polling, but Streamlit's rerun-on-interaction model makes a long-running job with a live log tail genuinely awkward — this is the one real weak spot the audit already flagged. | Native fit: `QProcess` + Qt's signal/slot system gives clean, idiomatic live stdout/stderr streaming and progress reporting — this is what Qt-based scientific tools use for exactly this job. | Can spawn the Python Engine as a "sidecar" process and stream its output to the JS frontend over Tauri's IPC bridge — a common, well-documented pattern. | Same sidecar pattern as Tauri, slightly more mature/older ecosystem for it. |
| **Terminal/log integration** | No native terminal widget; a log tail has to be a styled text/code component, refreshed by polling. | Can embed a real styled log console, or a genuine terminal widget via Qt terminal bindings. | Frontend is web tech — a scrolling styled div is trivial; a literal terminal emulator needs a JS library (e.g. `xterm.js`). | Same as Tauri, and `xterm.js` (the literal terminal emulator VS Code's own integrated terminal uses) is a natural fit here — probably the strongest "real terminal panel" option of the four. |
| **Execution monitoring** (stage status, progress, resource use) | Workable via polling the Engine's run manifest (PROPOSED_ARCHITECTURE.md §2); not push-based without extra plumbing. | Strong: native threading, progress bars, OS-level notifications. | Strong: event-driven IPC is Tauri's normal mode of operation. | Strong, same as Tauri. |
| **Scientific visualization** | Excellent and already proven in this exact codebase — Plotly/Altair/matplotlib all drop in directly; this is the app's current, working strength (`mirscope/targets/charts.py`, `expression_charts.py`). | Matplotlib embeds via `FigureCanvasQTAgg`; Plotly/Altair figures can be embedded too via `QWebEngineView` (an embedded Chromium view) — a middle path that could reuse almost all of the existing Python chart-generation code with comparatively little rework. | Needs a JS charting library (Plotly.js, D3, Observable Plot) — effectively a port/rewrite of every existing chart module (`mirscope/targets/charts.py`, `expression_charts.py`, `structure/render_svg.py`) into JavaScript. | Same porting cost as Tauri; Plotly.js is at least the same library family as the Python Plotly already in use, which may ease (not eliminate) the port. |
| **Maintainability for this team** | Single language (Python) end to end; the sub-audit already found `app_pages/*.py` are thin wiring over Streamlit-independent compute/chart modules — i.e. most of the existing app's *logic* is already GUI-framework-agnostic and portable regardless of this decision. | Still all-Python; different programming model (signals/slots, event loop) than Streamlit's rerun model, so the UI *wiring* layer needs rewriting, but the already-decoupled compute/chart modules carry over directly. | Introduces a second stack (Rust + JS/TS) alongside an otherwise all-Python project — the largest skills/maintenance cost of the four for a single-author or small bioinformatics team with no stated Rust/JS experience. | Same two-stack cost as Tauri (JS/TS, no Rust), plus the bundle-size/resource overhead noted above. |
| **Installation complexity (for the end user)** | Lowest: `pip install` + run, or a thin wrapper; true one-click desktop packaging requires an added layer (`pywebview`/PyInstaller) that isn't Streamlit's native mode. | Moderate–high: real per-OS packaging and signing work, but the result is a genuine double-click app, which is literally what the brief's "miRScope Desktop" asks for. | Lower than Electron, higher than Streamlit; needs the Rust toolchain for *building* (not for end users). | Highest install footprint (bundled Chromium+Node) but the most mature tooling for getting a signed, auto-updating installer out the door. |

### 3.2 Non-binding recommendation (for Phase II discussion, not a decision)

Given the Engine/GUI independence requirement, the fact that this is presently a single-author,
all-Python codebase with no stated Rust/JS expertise, and that the existing app's computation and
chart modules are already decoupled from Streamlit specifically (so most of today's work is not
thrown away under any of these four options): **PySide6, with Plotly/Altair figures embedded via
`QWebEngineView` rather than fully ported to JS, is the strongest fit if a genuinely native,
double-click "miRScope Desktop" is a hard requirement** — it keeps the whole stack in Python,
reuses the existing chart-generation code nearly as-is, and gives the execution-monitoring surface
(the one thing Streamlit is weakest at) a natural, idiomatic implementation via `QProcess`.
**Streamlit remains the lowest-friction option if "a local web app the user opens in a browser"
is an acceptable reading of "Desktop"** (a common pattern in bioinformatics tooling) and is the
fastest path to an MVP execution interface, since it requires zero rewrite of anything that
already works. Tauri and Electron are weaker fits specifically for this team and this codebase:
both require porting every existing chart module to JavaScript and introduce a second language
stack with no current project expertise in it; Tauri's lighter resource footprint doesn't offset
that cost advantage over Electron for this particular decision. This recommendation is explicitly
offered for Edgar's Phase II review, not adopted here.

Concretely, if Streamlit is kept: add a "Run" page that (a) lets the user pick VCF/FASTQ input,
(b) builds an Engine config object, (c) launches the Engine as a subprocess/background task, (d)
polls/tails the Engine's structured run manifest and per-stage logs to render the status/progress
UI the brief asks for, and (e) on completion, points the existing read-only pages at the new run's
outputs (today they only ever point at one fixed `data/mirscope.db`).

One adapter gap must be closed regardless of GUI choice: `mirscope/services/structural_analysis.py`
currently implements its own (methodologically wrong — see SCIENTIFIC_METHODOLOGY_AUDIT.md §9)
motif logic rather than calling `mirscope_structure.py`. Any Phase II work that connects the app
to real fold data must route through the real library, not this file.

## 4. miRScope CLI

**Proposal: thin wrapper over the same Engine config object the GUI builds**, so the CLI and GUI
never diverge in what they can express. Concretely:

```
mirscope init                          # scaffold a new project/config
mirscope run --input variants.vcf      # run with a VCF, using a config file or flags
mirscope run --input sample_R1.fastq.gz --input-r2 sample_R2.fastq.gz   # once FASTQ entry exists
mirscope run --config my_run.yaml --only structure conservation
mirscope status --run <run-id>
mirscope report --run <run-id> --format html,tsv,xlsx
mirscope validate                      # env/dependency/reference-data checks (see below)
```

`run_all.py`'s existing flag vocabulary (`--dry-run`, `--force`, `--fast`, `--only`, `--skip`,
`--from`, `--keep-going`, `--list`) is a good starting point for `mirscope run`'s own flags — it
should be extended, not replaced, once the stage table is current.

`mirscope validate` is new and important: it should check the real dependency set
(SOFTWARE_DEPENDENCIES.md), not the current `env/requirements.txt`, and should check reference
database presence/version against whatever manifest format Phase II settles on (there is none
today — see MISSING_COMPONENTS.md §2). `mirscope audit` (named in the brief) is proposed to be
this same validate command, or a superset of it that also reports which optional external tools
(R-scape, MAFFT, bedtools) are present, since several Engine modules degrade gracefully without
them today (conservation/covariation modules specifically) and the CLI should say so explicitly
rather than failing deep inside a stage.

SLURM/HPC batch support is proposed as a thin templating layer on top of `mirscope run` (emit a
job script per sample/cohort-chunk, using the Engine's existing `--jobs` parallelism inside each
job) — this is new work with no existing code to build on, and should be scoped with Edgar
against the actual target HPC environment (which scheduler, what module system) before design,
not guessed at here.

## 5. Data model consequence

`data/mirscope.db`'s schema (`schema.sql`) is a good foundation for the *browsing* use case it was
built for, but EXISTING_PIPELINE_MAP.md's Layer 7 gap — the database's `variant.region` vocabulary
and `build_pri_mirna_loci.py`'s Drosha-anchored `analysis_group` vocabulary are two undeclared,
parallel systems, and only the former reaches the database — needs resolving before the Engine
can write one coherent variant record per analysis run. Proposal: extend the schema (new columns
or a new linked table) to carry the Drosha-anchored scoping and the saturation-null percentiles
as first-class columns, rather than leaving them reachable only via raw TSVs in
`data/processed/variant_pairs*/`. This is a schema-migration task (the project already has a
working pattern for this — `scripts/migrations/20261031_structure_layouts.{up,down}.sql`) rather
than a redesign.

## 6. What this document deliberately leaves open

Per the brief's own Phase I/II boundary, this document stops at "where the pieces go and why,"
not "exact file layout, exact class names, exact config schema." Those are Phase II detailed-design
work, to happen after Edgar approves this direction — including, explicitly, the Streamlit-vs-other-
GUI-framework decision in §3, which has real enough consequences (Phase IV packaging approach)
that it should not be decided unilaterally.
