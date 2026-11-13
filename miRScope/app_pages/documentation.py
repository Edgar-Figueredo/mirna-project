"""How to use the app."""

import streamlit as st

st.title("Documentation")
st.markdown(
    """
### Choosing a miRNA
Pick a precursor in the sidebar selector, or select a row in **Browse miRNAs** and press a
section button. The choice is kept while you move between sections.

### Sections
| Section | Shows |
|---|---|
| Landing | Full-screen introduction. **Explore miRNAScope** enters the platform; **Back to introduction** in the sidebar returns |
| Dashboard | Catalogue totals and a snapshot of the selected precursor |
| Browse miRNAs | Searchable table of all precursors with tier and chromosome filters |
| Annotation | Locus coordinates, mature arms, seeds and family |
| Structure | Interactive RNAfold 2D structure, coloured by nucleotide, region or pair type |
| Expression | DASHR 2.0 tissue expression: profile, heatmap, 5p vs 3p, relative expression, distribution, miRNA and tissue comparison, clustering, downloads with metadata (see docs/expression.md) |
| Targets | Complete TargetScan + miRDB predictions: overview, source comparison (UpSet), convergence, enrichment, pathways, network, prioritization, evidence levels, seed-variant preparation, export (see docs/targets.md) |
| Variants | Curated disease variants with ΔΔG and impact class |
| Comparative analysis | Several precursors side by side, plus the WT-vs-variant demo |
| Downloads | The SQLite database, each of its tables, and per-miRNA subsets |

### Identifiers
Precursors use GENCODE gene symbols such as `MIR21`. Mature arms use miRBase names such as `hsa-miR-21-5p`.

### Data
Everything comes from `data/mirscope.db`. After rebuilding it, the app picks up the new file automatically:
```bash
python3 scripts/build_database.py --force
```

### Running locally
```bash
cd miRScope
./.venv-1/bin/python -m streamlit run app.py
```
"""
)
