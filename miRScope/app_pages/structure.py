"""Secondary structure of the selected precursor, drawn from its stored layout."""

import streamlit as st

from mirscope import data
from mirscope.structure.structure_components import get_record, render_structure_view, variant_annotations

name = data.selected()
st.title(f"Structure: {name}")
st.caption(
    "RNAfold minimum-free-energy structure as stored in the database. Only the drawing layout is computed; "
    "pairs, sequence and numbering are unchanged."
)

with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
    color_mode = st.segmented_control(
        "Color by",
        options=["region", "nucleotide", "pair_type"],
        format_func=lambda v: {"region": "Region", "nucleotide": "Nucleotide", "pair_type": "Pair type"}[v],
        default="region",
        key="structure_color",
        help="Region: fill shows the structural element (stem, loops, bulges), ribbons mark the 5p/3p mature arms "
             "and amber marks the seed. Nucleotide: A/C/G/U. Pair type: G–C, A–U, G·U wobble.",
    ) or "region"
    show_variants = st.toggle(
        "Show curated variants", value=True, key="structure_variants",
        help="Curated disease variants of this locus, drawn as red rings with alleles in RNA orientation.",
    )
    st.caption("Drag to pan · Ctrl/⌘ + wheel to zoom · click a nucleotide to select its element", width="stretch")

rec = get_record(name)
annotations = variant_annotations(rec) if (rec is not None and show_variants) else ()
render_structure_view(name, color_mode=color_mode, height=560, annotations=annotations)
