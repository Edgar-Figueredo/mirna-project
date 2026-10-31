# miRNAScope — web app

Streamlit dashboard for the miRNA project. This folder holds **only** the web
application; the research pipeline lives in `../scripts/` and is never
imported or modified from here.

## Run

```bash
cd miRNAScope
source .venv-1/bin/activate          # or: ./.venv-1/bin/python -m streamlit ...
streamlit run app.py                 # http://localhost:8501
```

Tests:

```bash
./.venv-1/bin/python -m pytest       # config in pytest.ini (pythonpath=., testpaths=tests)
```

Fresh environment: `python3.13 -m venv .venv && .venv/bin/pip install -r requirements.txt`.

> `../miRScope` is a git-ignored symlink to this folder. `.venv-1` was created
> when the folder was called `miRScope/`, and its `activate` script and console
> commands (`streamlit`, `pytest`) still use that absolute path. Keep the
> symlink until the venv is recreated.

## Layout

```
miRNAScope/
├── app.py                      entry point (st.set_page_config + page layout)
├── mirnascope/                 application package
│   ├── components.py           UI components, CSS injection, Plotly figures
│   ├── mock_data.py            demo data used by app.py
│   ├── services/
│   │   └── structural_analysis.py   matrix subtraction, accessibility, motif annotation
│   ├── structure/              2D precursor-structure viewer (prototype, not wired into app.py)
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
`from mirnascope.services.structural_analysis import annotate_motifs`.

## Data

The app does not copy datasets. `mirnascope/structure/data_loader.py`
resolves `<repo>/data/processed` from its own location (`DEFAULT_DATA_ROOT`)
and reads:

- `rnafold/rnafold_summary.tsv`
- `master_table_arm_level.tsv`
- `expression/dashr_mirna_expression.tsv`

The main dashboard (`app.py`) currently uses only `mock_data.py`.

## Relationship to the research scripts

All code here is web-app code; none of it is a copy of a file in `../scripts/`.
No research script is imported by the app.

| Research script (`../scripts/`) | Status in the web app |
|---|---|
| `mirscope_structure.py` (canonical WT-vs-variant structural layer, ViennaRNA) | Not used. Natural candidate for a future adapter in `mirnascope/services/`; copy or wrap it then, and record the source commit here. |
| `visualize_rnafold.py`, `rna_structure_report.py` | Not used. |

When a script is integrated, add a row above with: original path, copy/adapter
path, source commit, and what was changed for the web.
