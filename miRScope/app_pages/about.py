"""About the project."""

import streamlit as st

st.title("About miRNAScope")
st.markdown(
    """
miRNAScope is the web front end of an MSc project on human miRNA loci. It brings together
annotation, RNA secondary structure, tissue expression, predicted targets and disease
variants for each precursor.

**Data sources**

- miRBase, MirGeneDB and GENCODE for annotation and confidence tiers.
- ViennaRNA RNAfold for minimum-free-energy structures.
- DASHR for small-RNA tissue expression.
- miRDB v6 and TargetScan (MANE) for targets, with CLIP support flags.
- HGMD and LitRegVar for curated disease variants.

The app reads the SQLite database `data/mirscope.db`, built by `scripts/build_database.py`, in read-only mode.
Per-pair target annotation and LitRegVar evidence still come from TSV files in `data/processed`.
"""
)
