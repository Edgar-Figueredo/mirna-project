"""Dashboard: project overview and a snapshot of the selected miRNA."""

import altair as alt
import streamlit as st

from mirscope import data
from mirscope.components import render_biogenesis_flow
from mirscope.hero import render_hero
from mirscope.structure.structure_components import render_structure_view

render_hero(data.selected())

if data.missing_files():
    st.stop()

pre, arm, expr, var = data.precursors(), data.arms(), data.expression(), data.variants()

st.subheader("Dashboard")

with st.container(horizontal=True):
    st.metric("Precursors with structure", f"{len(pre):,}", border=True)
    st.metric("Mature arms", f"{len(arm):,}", border=True)
    st.metric("Tissues with expression", f"{expr['tissue'].nunique():,}", border=True)
    st.metric("Curated variants", f"{len(var):,}", border=True)
    st.metric("miRNA–target pairs", f"{data.n_target_pairs():,}", border=True)

render_biogenesis_flow()

name = data.selected()
st.subheader(f"Snapshot: {name}")
st.caption("Change the precursor in the sidebar. Each card links to the full section.")

left, right = st.columns([1.3, 1], gap="medium")
with left:
    with st.container(border=True):
        render_structure_view(name, color_mode="region", height=360, show_details=False)
        st.page_link("app_pages/structure.py", label="Open structure", icon=":material/arrow_forward:")
with right:
    with st.container(border=True):
        st.markdown("**Top tissues by expression**")
        e = data.expression_for(name)
        if e.empty:
            st.info("No DASHR expression for this precursor's mature arms.")
        else:
            top = e.groupby("tissue", as_index=False)["peakRPM"].max().nlargest(8, "peakRPM")
            st.altair_chart(
                alt.Chart(top).mark_bar().encode(
                    x=alt.X("peakRPM:Q", title="Peak RPM"),
                    y=alt.Y("tissue:N", sort="-x", title=None),
                ).properties(height=220),
            )
        st.page_link("app_pages/expression.py", label="Open expression", icon=":material/arrow_forward:")
    with st.container(border=True):
        t, v = data.targets_for(name), data.variants_for(name)
        with st.container(horizontal=True):
            st.metric("Predicted targets", f"{t['target_gene'].nunique():,}")
            st.metric("CLIP-supported", f"{t.loc[t['has_CLIP_support'], 'target_gene'].nunique():,}")
            st.metric("Curated variants", f"{len(v):,}")
        with st.container(horizontal=True):
            st.page_link("app_pages/targets.py", label="Targets", icon=":material/arrow_forward:")
            st.page_link("app_pages/variants.py", label="Variants", icon=":material/arrow_forward:")
