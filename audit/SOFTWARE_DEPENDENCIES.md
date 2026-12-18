# Software Dependencies, Environments & Reference Data

Companion to [PROJECT_AUDIT.md](PROJECT_AUDIT.md).

## 1. Languages

- **Python** is the only language used for analysis and the app (scripts/, miRScope/). No R
  script is part of the live pipeline, with one exception: `data/processed/expression/
  heatmap_mirna_tissue_expression.R` — a single orphaned R script, not invoked by anything in
  `scripts/` or `miRScope/` (confirmed by search). Likely a one-off exploratory figure. The
  brief's assumption that R scripts might exist is correct but the footprint is negligible.
- **SQL** (SQLite dialect): `scripts/schema.sql` + two migration files
  (`scripts/migrations/20261031_structure_layouts.{up,down}.sql`).
- **Shell** (bash/zsh): `setup.sh`/`setup.bat`/`setup.ps1` (environment bootstrap, currently
  incomplete — see §4), `scripts/run_steps2_3.sh`, `scripts/run_30way_chain.sh`,
  `scripts/HGMD.sh` (a disposable one-off query, not a reusable tool), `miRScope/run.sh`.

## 2. Python package dependencies actually in use (observed from imports, not from any single
   manifest — no single file lists all of them today)

| Package | Where used | Version pin found? |
|---|---|---|
| `numpy` | Throughout `scripts/` and the app | Pinned only in `miRScope/requirements.txt` (`numpy==2.5.2`); unpinned for the pipeline |
| `pandas` | Throughout | Pinned only in `miRScope/requirements.txt` (`pandas==3.0.5`) |
| `scipy` | Statistics in conservation/variant-space scripts | Unpinned everywhere; listed (unpinned) in `env/mirscope_conda.yml` |
| `ViennaRNA` (Python binding, `import RNA`) | All folding (`mirscope_structure.py`, `run_rnafold.py`, etc.) | **Pinned to 2.7.2** in `env/mirscope_conda.yml` — the one dependency the project is careful about, because a version change would change fold results |
| `pyBigWig` | `conservation_layer.py` (remote UCSC bigWig access) | Unpinned; installed via bioconda in the conda env; the pip wheel needed a `DYLD_LIBRARY_PATH` workaround on macOS (documented friction in the decision log) |
| `matplotlib`, `matplotlib-venn`, `seaborn` | Figures throughout | **Auto-installed at runtime via `pip install` inside `mirna_super_pipeline.py`** and `env/requirements.txt` (which lists only these two packages — see §4) |
| `openpyxl` | Excel I/O (`screen_variant_table.py`, HGMD xlsx reads, app Excel export) | Pinned in `miRScope/requirements.txt`; unpinned in the pipeline |
| `statsmodels` | Mentioned in `COMANDOS.md`'s manual recovery instructions | Not in any committed manifest at all |
| `requests` | Mentioned in `COMANDOS.md`; used for MyGene.info / download calls | Not in any committed manifest |
| `plotly` | App charts (`mirscope/targets/charts.py`, `expression_charts.py` uses Altair — check), conservation/variant-space figures | Pinned in `miRScope/requirements.txt` (`plotly==7.0.0`); unpinned in the pipeline |
| `streamlit` | The web app | Pinned (`streamlit==1.62.0`) |
| `pytest` | Both test suites | Pinned in `miRScope/requirements.txt` (`pytest==9.1.1`); unpinned at the top level (`COMANDOS.md` just says `pip install ... pytest`) |
| `pyfaidx` | Auto-installed at runtime by `fix_bed_offbyone.py` if missing | Unpinned, installed on demand |
| MyGene.info client (via raw HTTP, not a dedicated package per the sub-audit) | `build_functional_table.py`, `fetch_target_annotations.py` | N/A (live network calls) |

**No single requirements file reflects the real pipeline dependency set.** `env/requirements.txt`
(two packages) is what `setup.sh`/`setup.bat`/`setup.ps1` actually install; `env/
mirscope_conda.yml` is the real, more complete list (numpy, pandas, scipy, openpyxl, matplotlib,
matplotlib-venn, plotly, pybigwig, rscape, mafft, pytest, pip→ViennaRNA==2.7.2) but nothing in the
repo calls it automatically, and it is missing `requests`/`statsmodels`/`seaborn`/`pyfaidx`, which
are used somewhere in the pipeline per direct code reads and `COMANDOS.md`.

## 3. External (non-Python) tools and services

| Tool | Role | How it's obtained today |
|---|---|---|
| **ViennaRNA 2.7.2** (C library + Python binding) | All RNA folding | pip (`ViennaRNA==2.7.2`) in the conda env; version pinned for reproducibility |
| **bedtools** | Sequence extraction (`getfasta`, `slop`) in `mirna_super_pipeline.py`/`build_pri_mirna_loci.py` fallback paths | Must be on `PATH`; no version pin, no bundling |
| **R-scape** | Covariation significance testing (`covariation_orthologs.py`) | conda-forge/bioconda (`rscape` in `mirscope_conda.yml`); no version pin recorded |
| **MAFFT** (L-INS-i) | Multiple sequence alignment of MirGeneDB orthologs | conda-forge/bioconda; no version pin recorded |
| **pyBigWig** → UCSC remote bigWig files | Conservation scores (phyloP/phastCons 17-/30-/100-way) | Read by HTTP range request at analysis time, **not downloaded or vendored** (files are 6–10 GB each); results cached locally per-query in SQLite (`data/raw/conservation/cache/*.sqlite`) |
| **SQLite** | `data/mirscope.db` (app), conservation cache, structure-layout migration | Python stdlib `sqlite3`; no server process |
| Google Sheets / local Excel (`openpyxl`) | HGMD and LitRegVar curation inputs | Manually exported `.xlsx` files, read directly |
| **MyGene.info** (web API) | Gene/RefSeq symbol lookups | Live, uncached HTTP calls at runtime in `build_functional_table.py` and `fetch_target_annotations.py` |

**HPC/SLURM, Docker, Apptainer/Singularity, Conda/Mamba packaging**: none exist yet.
`env/mirscope_conda.yml` is a per-machine conda environment definition, not a packaged
distribution artifact, and nothing orchestrates multi-sample or queued HPC execution — the whole
pipeline today is single-machine, single-sample-at-a-time, manually invoked per stage.

## 4. Environments actually present on disk (and their problems)

| Path | What it is | Size | Problem |
|---|---|---|---|
| `miRNA_env/` | The "real" pip venv used for most of the pipeline | 810 MB | The decision log documents this venv breaking after being synced between two Macs via iCloud (binary wheels compiled for one macOS/arch failing on the other) — **a venv should never be inside a synced folder**, and the project's own `COMANDOS.md` already says so in its recovery runbook |
| `miRNA_env.roto/` | A renamed, abandoned copy of the above, kept "just in case" per `COMANDOS.md` | 1.3 GB | Dead weight; `COMANDOS.md` already gives the `rm -rf` command for this, just not yet run |
| `env/miRNA_env/` (nested inside `env/`) | Another venv copy | — | Further duplication |
| `env/mirscope_conda.yml` | The *intended* real environment, one per machine, outside the synced folder | — | Correct design, but not referenced by `setup.sh`, so a new user following the README's own installation instructions gets `env/requirements.txt` (2 packages) instead |
| `miRScope/.venv`, `.venv-1`, `.venv-313` | Three separate app venvs, accumulated over time | — | `README.md` and `run.sh` consistently point at `.venv-1`, so this isn't a broken reference, just accumulated clutter; `.venv` and `.venv-313` should be removed if unused |

**Setup-script gap (confirmed by direct read)**: `setup.sh` runs `pip install -r
env/requirements.txt`, and that file contains exactly:

```
matplotlib
matplotlib-venn
```

A user who clones the repository and follows the top-level `README.md`'s own instructions cannot
run almost anything beyond the Venn-diagram step of Layer 0 — not ViennaRNA, not pandas, not
numpy. This is the single highest-priority reproducibility fix before any distribution work
begins (Phase IV), and arguably before Phase II, since a new engineer or GUI developer joining
the project would hit this wall immediately.

## 5. Reference databases and their versioning

| Database | Version pinned? | Where recorded | Licensing note |
|---|---|---|---|
| GENCODE | v49, hardcoded in URL/filename in `mirna_super_pipeline.py` | Only in the script itself, not in a separate manifest | Open |
| miRBase | Latest at download time (`mature.fa` from `mirbase.org/download/`), no version string captured | Not recorded anywhere observed | Open |
| MirGeneDB | 3.0, explicitly verified by SHA-256 against `data/raw/mirgenedb.bed` on 2026-12-07 | `data/raw/mirgenedb_orthologs/SHA256SUMS.txt` + decision log | **License not yet confirmed by this audit** — MirGeneDB's terms for redistribution of derived data should be checked before any public distribution of processed outputs built from it |
| UCSC phyloP/phastCons (17-way, 30-way, 100-way) | Explicit `Last-Modified` header + access-date recorded per track | `data/raw/conservation/README.md` | Open (UCSC public) |
| DASHR2 | Not version-stamped in the repo beyond the filename `dashr_loci_hg38.csv` | — | Check DASHR's own terms before redistribution |
| TargetScan / miRDB v6.0 / CLIP overlap files | miRDB version is in the filename (`v6.0`); TargetScan version not stated | — | Check both tools' redistribution terms |
| LitRegVar | A collaborator-supplied export (LLM-extracted from literature), not independently versioned | — | Provenance is per-paper (PMIDs retained); no redistribution terms assessed |
| **HGMD** (`HGMD_miRNA_variants_evidence_E1_E10 (1).xlsx` and the rest of `../HGMD review/`) | Manually curated, stored **outside the git repository** in a sibling folder | `Master/Claude outputs/DECISIONES_fase1.md` §"Fase de conservación integrativa" | **Commercial/academic-licensed; correctly excluded from the repo.** Any distributed software must treat HGMD integration as "bring your own license" — a hard requirement for Phase IV packaging and documentation, not a nice-to-have. |
| 1000 Genomes GRCh38 (high coverage) | Used only for a one-off VCF-adapter verification (`prepare_vcf_variants.py` test), not a pipeline dependency | — | Open |

## 6. Version control

Git repository, feature-branch workflow (`main`, plus `add-mirna3d-pipeline`,
`feature/expression-visualization`, `feature/mirna-structure-visualization`,
`feature/mirnascope-web-organization`, `feature/targets-analysis` — current branch). 63 commits
total across all branches. `data/raw/` and `data/processed/` are gitignored (only `.gitkeep`
tracked) — correct, since this is 3.8 GB of regenerable/licensed data; the consequence is that
`data/` must be rebuilt from raw sources (or copied by hand, per `COMANDOS.md`'s two-machine
workflow) on any new checkout. No `.github/` directory — **no CI exists**.

## 7. License

**No `LICENSE` file exists at the repository root.** `pyideogram/` (vendored, unused) and
`miRNA3D_pipeline/` (the user's own separate project) each carry their own `LICENSE` file, but
the top-level miRScope project does not declare one. This must be decided before any Phase IV
public distribution, and the decision has to account for: (a) HGMD-derived content, which cannot
be redistributed regardless of the chosen license, (b) MirGeneDB 3.0 derived data, pending
license confirmation, (c) UCSC/GENCODE/miRBase content, which is open and redistributable with
attribution.
