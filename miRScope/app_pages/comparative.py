"""Compare precursors side by side, plus the WT-vs-variant structural demo."""

import altair as alt
import streamlit as st

from mirscope import data
from mirscope.components import annotation_panel, contact_map, motif_track, unpaired_plot
from mirscope.mock_data import structural_demo
from mirscope.structure.structure_components import render_structure_view

st.title("Comparative analysis")

tab_cmp, tab_demo = st.tabs(["Compare precursors", "WT vs variant (demo)"])

with tab_cmp:
    names = data.precursor_names()
    default = [n for n in [data.selected(), "MIR155", "MIRLET7A1"] if n in names]
    chosen = st.multiselect("Precursors", names, default=list(dict.fromkeys(default)), max_selections=6, key="cmp_names")
    if not chosen:
        st.info("Pick at least one precursor.")
    else:
        pre = data.precursors()
        sub = pre[pre["name"].isin(chosen)]
        st.dataframe(sub[["name", "chrom", "length", "delta_G", "mfe_density", "confidence_tier", "seed_2_8"]], hide_index=True)

        background = pre.assign(group="All precursors")
        st.markdown("**MFE density versus the whole catalogue**")
        base = alt.Chart(background).mark_bar(opacity=0.5).encode(
            x=alt.X("mfe_density:Q", bin=alt.Bin(maxbins=50), title="MFE density (kcal/mol/nt)"),
            y=alt.Y("count():Q", title="Precursors"),
        )
        rules = alt.Chart(sub).mark_rule(strokeWidth=2).encode(
            x="mfe_density:Q", color=alt.Color("name:N", title=None), tooltip=["name", "mfe_density"],
        )
        st.altair_chart((base + rules).properties(height=260))

        cols = st.columns(min(len(chosen), 3))
        for i, n in enumerate(chosen):
            with cols[i % len(cols)]:
                with st.container(border=True):
                    render_structure_view(n, color_mode="region", height=320, show_details=False, est_width=330 if len(cols) == 3 else 520)

with tab_demo:
    st.warning(
        "Synthetic demonstration data. It shows the planned WT-vs-variant layer; values are not RNAfold output.",
        icon=":material/science:",
    )
    demo = structural_demo()
    left, right = st.columns(2, gap="medium")
    with left:
        st.markdown("**Contact-probability difference (variant − WT)**")
        contact_map(demo["contact_delta"])
    with right:
        st.markdown("**Unpaired probability**")
        unpaired_plot(demo["wt_unpaired"], demo["mut_unpaired"], demo["snv_position"])
    st.markdown("**Processing motifs**")
    annotation_panel(demo["wt_sequence"], demo["mutant_sequence"], demo["snv_position"])
    motif_track()
