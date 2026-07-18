# miRNA3D_pipeline

A reproducible, production-grade pipeline for predicting, modeling, and
visualizing the 3D structure of human pre-miRNA hairpins with **Rosetta
FARFAR2**, starting directly from **RNAfold** secondary-structure
predictions.

Given a table of precursor sequences and their MFE dot-bracket structures,
the pipeline automatically:

1. validates and prepares Rosetta inputs for every precursor,
2. launches FARFAR2 (`rna_denovo`) jobs in parallel across CPU cores,
3. selects the best-scoring 3D model per precursor,
4. generates publication-quality PyMOL renders (PNG + TIFF, 300 dpi),
5. aggregates everything into summary tables, QC statistics, and per-precursor
   HTML/PDF reports.

Built for a MSc thesis / peer-reviewed publication: every stage is scripted,
logged, configurable, and testable — no manual steps, no notebooks.

---

## Table of contents

- [Quick start](#quick-start)
- [Installation](#installation)
  - [1. Conda environment](#1-conda-environment)
  - [2. Rosetta FARFAR2](#2-rosetta-farfar2)
  - [3. PyMOL](#3-pymol)
- [Input format](#input-format)
- [Running the pipeline](#running-the-pipeline)
- [Configuration](#configuration)
- [Directory structure](#directory-structure)
- [Outputs](#outputs)
- [Development](#development)
- [FAQ](#faq)

---

## Quick start

```bash
conda env create -f environment.yml
conda activate mirna3d
# ... install Rosetta and point config.yaml at it (see below) ...
./run_pipeline.sh --cores all
```

Results land in `results/` (`summary.csv`, `summary.xlsx`,
`statistics.json`, per-precursor HTML/PDF reports, contact maps) and
`data/png/` (ray-traced structure renders).

---

## Installation

### 1. Conda environment

```bash
conda env create -f environment.yml
conda activate mirna3d
```

This installs Python 3.12, Snakemake, Biopython, pandas, NumPy, PyYAML,
matplotlib, rich, tqdm, openpyxl, Pillow, PyMOL (open-source build), and the
dev tooling (black, ruff, pytest).

### 2. Rosetta FARFAR2

Rosetta is **not** distributed via conda/PyPI and requires a (free,
academic) license from the [Rosetta Commons](https://www.rosettacommons.org/software/license-and-download).

1. Download and extract the Rosetta source/binary release.
2. Locate the `rna_denovo` and `extract_pdbs` binaries, typically under
   `rosetta/main/source/bin/`, named e.g.:
   - `rna_denovo.default.macosclangrelease` (Apple Silicon / Intel macOS)
   - `rna_denovo.default.linuxgccrelease` (Linux)
3. Point the pipeline at your install using **one** of:
   - Set `paths.rosetta_bin_dir` in `config.yaml` to that `bin/` directory, or
   - `export ROSETTA3_BIN=/path/to/rosetta/main/source/bin`, or
   - Add the `bin/` directory to your `$PATH`.

The pipeline auto-detects your platform (macOS arm64/x86_64 vs. Linux) and
selects the matching binary suffix — you never need to hardcode it.

If Rosetta cannot be found, stage 02 automatically falls back to
**dry-run mode**: it still generates every command line and a standalone,
reproducible `run_<name>.sh` script per precursor (useful for review, or for
copying onto a cluster), it just doesn't execute them.

**Cluster execution**: set `rosetta.execution_mode: cluster` in
`config.yaml` to have stage 02 render a Slurm submission script
(`resources/templates/slurm_submit.sh.template`) per precursor instead of
running locally.

### 3. PyMOL

Installed by `environment.yml` via `pymol-open-source`. To install manually:

```bash
conda install -c conda-forge -c schrodinger pymol-open-source
```

Verify with `pymol -cq -d "print('ok')"`.

---

## Input format

`data/processed/rnafold/mirna_rnafold.tsv` — tab-separated, one row per
precursor:

| column      | description                                   |
|-------------|------------------------------------------------|
| `name`      | precursor identifier (e.g. `MIR29A`)           |
| `length`    | sequence length in nt                          |
| `sequence`  | precursor sequence (DNA or RNA; auto-converted)|
| `structure` | MFE dot-bracket secondary structure             |
| `delta_G`   | minimum free energy, kcal/mol                  |

Example:

```
name    length  sequence    structure   delta_G
MIR1-1  70  GGGAAACATACTTCTTTATATGCCCATATGGACCTGCTAAGCTATGGAATGTAAAGAAGTATGTATCTCA  ((((.((((((((((((((((..((((((((.....)))...))))).)))))))))))))))).)))).  -29.2
```

Stage 01 validates every record before anything else runs:

- **alphabet**: only unambiguous RNA bases after DNA→RNA conversion
- **dot-bracket consistency**: matching length, balanced brackets
- **duplicates**: identical duplicate rows are silently collapsed;
  duplicate names with *conflicting* data raise an error
- **missing values**: any `NaN`/empty required field raises an error

## Running the pipeline

### Full pipeline (Snakemake)

```bash
./run_pipeline.sh --cores all           # run everything
./run_pipeline.sh --dry-run             # show the DAG, run nothing
./run_pipeline.sh --cores 8             # cap parallelism
./run_pipeline.sh --target results/summary.csv
snakemake --cores all --forceall        # force a full rebuild
```

### Individual stages

Each stage is a standalone, independently testable CLI script:

```bash
python3 scripts/01_prepare_inputs.py --config config.yaml
python3 scripts/02_run_farfar2.py --config config.yaml --workers 8
python3 scripts/03_parse_rosetta_results.py --config config.yaml
python3 scripts/04_generate_pymol.py --config config.yaml
python3 scripts/05_render_png.py --config config.yaml
python3 scripts/06_generate_report.py --config config.yaml
```

Useful flags for iterating on a subset while developing:

```bash
python3 scripts/01_prepare_inputs.py --limit 5
python3 scripts/02_run_farfar2.py --precursor MIR29A --dry-run
python3 scripts/03_parse_rosetta_results.py --precursor MIR29A
```

## Configuration

Everything is controlled by [`config.yaml`](config.yaml) — no hardcoded
paths or parameters in the scripts:

```yaml
paths:
  input_tsv: data/processed/rnafold/mirna_rnafold.tsv
  rosetta_bin_dir: null        # or /opt/rosetta/main/source/bin
  pymol_executable: pymol

rosetta:
  n_decoys: 500                # FARFAR2 decoys per precursor
  cycles: 20000
  threads: auto                # or an explicit integer
  execution_mode: local        # or "cluster"

render:
  dpi: 300
  export_formats: [png, tiff]

colors:
  base_a: forest
  base_u: firebrick
  base_g: skyblue
  base_c: yellow
  five_prime_arm: orange
  three_prime_arm: purple
  terminal_loop: grey60
  stem: teal
  seed_region: magenta

seed_region: {start: 2, end: 8}
```

## Directory structure

```
miRNA3D_pipeline/
├── README.md
├── LICENSE
├── .gitignore
├── environment.yml
├── config.yaml
├── Snakefile
├── run_pipeline.sh
├── docs/
├── scripts/
│   ├── 01_prepare_inputs.py
│   ├── 02_run_farfar2.py
│   ├── 03_parse_rosetta_results.py
│   ├── 04_generate_pymol.py
│   ├── 05_render_png.py
│   ├── 06_generate_report.py
│   ├── utils.py
│   ├── logger.py
│   └── config.py
├── resources/
│   └── templates/
│       ├── pymol_template.pml
│       └── slurm_submit.sh.template
├── data/
│   ├── raw/
│   ├── processed/
│   │   ├── rnafold/mirna_rnafold.tsv    # pipeline input
│   │   └── structures/                  # stage 01 output
│   ├── rosetta/                         # stage 02 output (silent files, scores, logs)
│   ├── pdb/                             # stage 03 output (best models) + stage 04 .pml scripts
│   ├── png/                             # stage 05 output (rendered images)
│   └── logs/
├── results/
│   ├── summary.csv / summary.xlsx / statistics.json
│   ├── contact_maps/
│   └── reports/                         # per-precursor HTML + PDF
└── tests/
```

## Outputs

| File | Produced by | Contents |
|---|---|---|
| `data/processed/structures/<name>/*` | stage 01 | FASTA, `.secstruct`, `.flags`, structural-feature JSON |
| `data/rosetta/<name>/*` | stage 02 | silent file, score table, per-job log, reproducible shell script |
| `results/model_selection.json` | stage 03 | best decoy tag/score per precursor |
| `data/pdb/<name>.pdb` | stage 03 | best 3D model |
| `data/pdb/<name>.pml` | stage 04 | generated PyMOL script |
| `data/png/<name>.png` / `.tiff` | stage 05 | 300 dpi ray-traced renders |
| `results/summary.csv`, `.xlsx` | stage 06 | one row per precursor: length, ΔG, GC%, base pairs, Rosetta score, runtime, status, best model |
| `results/statistics.json` | stage 06 | run-level QC statistics |
| `results/contact_maps/<name>_contactmap.png` | stage 06 | residue-residue contact map |
| `results/reports/<name>.html`, `.pdf` | stage 06 | per-precursor report with embedded image + geometry |

## Development

```bash
black scripts tests
ruff check scripts tests
pytest -v
```

CI (`.github/workflows/ci.yml`) runs formatting checks, linting, and the
test suite on every push/PR.

## FAQ

**Do I need Rosetta installed to explore this repository?**
No. Every script degrades gracefully without Rosetta/PyMOL: stage 02 falls
back to dry-run (commands + scripts are still generated), stage 03 still
parses whatever score files exist, and stage 06 produces reports with
whatever data is available. This makes the pipeline reviewable and testable
without a Rosetta license.

**How long does FARFAR2 take?**
Each decoy takes roughly seconds-to-minutes depending on precursor length
and `rosetta.cycles`; `n_decoys` (default 500) independent decoys are
generated per precursor. For a first run, set `n_decoys: 20-50` to sanity
check timing before scaling up to production decoy counts (5,000-10,000 is
typical for FARFAR2 publications).

**Why is the "stem" color sometimes unused in a rendered structure?**
`stem` is a fallback used only when no single terminal loop can be
identified (e.g. a multi-loop structure). Normal single-hairpin precursors
are colored by explicit 5'-arm / 3'-arm / terminal-loop regions instead,
which is a strict refinement of "stem."

**Can I run this on a SLURM cluster?**
Yes — set `rosetta.execution_mode: cluster` in `config.yaml`. Stage 02 will
render a `.slurm` submission script per precursor from
`resources/templates/slurm_submit.sh.template` instead of executing locally.

**What if my RNAfold TSV has duplicate rows?**
Fully identical duplicate rows (same name, sequence, structure, and ΔG —
e.g. a locus annotated at two positions) are silently collapsed. A
duplicate *name* with conflicting data raises a hard validation error,
since that indicates a genuine data problem that needs manual review.

**How is the seed region defined?**
Nucleotides 2-8 (1-indexed, 5'→3') of the precursor, following the
canonical mature-miRNA seed convention. Configurable via `seed_region` in
`config.yaml`.
