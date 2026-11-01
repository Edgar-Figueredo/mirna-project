# miRScope — web app

Streamlit dashboard for the miRNA project. This folder holds **only** the web
application; the research pipeline lives in `../scripts/` and is never
imported or modified from here.

## Run

```bash
cd miRScope
./run.sh                             # uses .venv-1, no activation needed
# or:
source .venv-1/bin/activate          # or: ./.venv-1/bin/python -m streamlit ...
streamlit run app.py                 # http://localhost:8501
```

Tests:

```bash
./.venv-1/bin/python -m pytest       # config in pytest.ini (pythonpath=., testpaths=tests)
```

Fresh environment: `python3.13 -m venv .venv && .venv/bin/pip install -r requirements.txt`.

## Layout

```
miRScope/
├── app.py                      entry point: page config, st.navigation, sidebar miRNA selector
├── app_pages/                  one script per section (dashboard, browse, annotation, structure,
│                               expression, targets, variants, comparative, downloads, about, docs)
├── mirscope/                   application package
│   ├── components.py           UI components, CSS injection, Plotly figures
│   ├── data.py                 cached read-only queries on ../data/mirscope.db + selected-miRNA state
│   ├── mock_data.py            demo data used by app.py
│   ├── services/
│   │   └── structural_analysis.py   matrix subtraction, accessibility, motif annotation
│   ├── structure/              2D precursor-structure viewer (used by Dashboard, Structure, Comparative)
│   │   ├── data_loader.py      reads ../data/processed TSVs (cached)
│   │   ├── structure_calculator.py
│   │   ├── structure_renderer.py
│   │   └── structure_components.py
│   └── theme/                  design system: tokens.css, theme.css, inject_theme()
├── tests/                      app tests
├── assets/                     logo and reference images
├── docs/design-tokens.md       design-system reference
├── .streamlit/config.toml      native Streamlit theme (mirrors tokens.css)
├── pytest.ini
└── requirements.txt
```

Import everything through the package, e.g.
`from mirscope.services.structural_analysis import annotate_motifs`.

## Data

The app reads `../data/mirscope.db` (SQLite, opened read-only), built by
`../scripts/build_database.py`. Rebuild it from the repo root with:

```bash
python3 scripts/build_database.py --force
```

The query cache is keyed on the file's modification time, so a rebuilt
database is picked up without restarting the app.

Two inputs still come from TSV files in `../data/processed`:

- `mirna_target_functional.tsv` and `master_table_gene_level.tsv`: per-pair
  CLIP flag, TargetScan context++ and gene annotation (GO, KEGG, Reactome).
  The database stores score and CLIP once per mature arm, not per target.
- `litregvar/litregvar_variants.tsv`: literature evidence for variants.

`mock_data.py` feeds only the WT-vs-variant demo tab in Comparative analysis.
Without ViennaRNA (`import RNA`) the structure viewer falls back to a synthetic layout.

## Relationship to the research scripts

All code here is web-app code; none of it is a copy of a file in `../scripts/`.
No research script is imported by the app.

| Research script (`../scripts/`) | Status in the web app |
|---|---|
| `mirscope_structure.py` (canonical WT-vs-variant structural layer, ViennaRNA) | Not used. Natural candidate for a future adapter in `mirscope/services/`; copy or wrap it then, and record the source commit here. |
| `visualize_rnafold.py`, `rna_structure_report.py` | Not used. |

When a script is integrated, add a row above with: original path, copy/adapter
path, source commit, and what was changed for the web.
