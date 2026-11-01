"""Secondary structure of the selected precursor, drawn from its stored layout."""

import streamlit as st

from mirscope import data
from mirscope.structure.structure_components import get_record, render_structure_view, variant_annotations

name = data.selected()
st.title(f"Structure: {name}")
st.caption(
    "RNAfold minimum-free-energy structure as stored in the database. Only the drawing layout is computed; "
    "pairs, sequence and numbering are unchanged. Hover a nucleotide to see its partner."
)

with st.container(horizontal=True, vertical_alignment="bottom"):
    color_mode = st.segmented_control(
        "Color by",
        options=["region", "nucleotide", "pair_type"],
        format_func=lambda v: {"region": "Region", "nucleotide": "Nucleotide", "pair_type": "Pair type"}[v],
        default="region",
        key="structure_color",
    ) or "region"
    show_variants = st.toggle("Show curated variants", value=True, key="structure_variants")

rec = get_record(name)
annotations = variant_annotations(rec) if (rec is not None and show_variants) else ()

with st.container(border=True):
    render_structure_view(name, color_mode=color_mode, height=560, annotations=annotations)
