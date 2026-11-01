"""Interactive 2D secondary structure of the selected precursor."""

import streamlit as st

from mirscope import data
from mirscope.structure.structure_components import render_structure_view

name = data.selected()
st.title(f"Structure: {name}")
st.caption("RNAfold minimum-free-energy structure. Hover a nucleotide for details.")

color_mode = st.segmented_control(
    "Color by",
    options=["nucleotide", "region", "pair_type"],
    format_func=lambda v: {"nucleotide": "Nucleotide", "region": "Region", "pair_type": "Pair type"}[v],
    default="nucleotide",
    key="structure_color",
) or "nucleotide"

with st.container(border=True):
    render_structure_view(name, color_mode=color_mode, height=520)
