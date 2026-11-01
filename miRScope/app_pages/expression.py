"""Tissue expression (DASHR) of the selected precursor's mature arms."""

import altair as alt
import streamlit as st

from mirscope import data

name = data.selected()
st.title(f"Expression: {name}")
st.caption("Peak RPM per tissue from DASHR, for each mature arm of this precursor.")

e = data.expression_for(name)
if e.empty:
    st.info("No DASHR expression is recorded for this precursor's mature arms.", icon=":material/info:")
    st.stop()

with st.container(horizontal=True):
    st.metric("Tissues detected", e["tissue"].nunique(), border=True)
    st.metric("Max peak RPM", f"{e['peakRPM'].max():,.0f}", border=True)
    st.metric("Tissue specificity", f"{e['tissueSpecificity'].max():.2f}", border=True)
    st.metric("Conservation", f"{e['consMean0'].max():.2f}", border=True)

log_scale = st.toggle("Log scale", value=True, key="expr_log")
chart = alt.Chart(e).mark_bar().encode(
    x=alt.X("peakRPM:Q", title="Peak RPM", scale=alt.Scale(type="log") if log_scale else alt.Scale()),
    y=alt.Y("tissue:N", sort="-x", title=None),
    color=alt.Color("mirna_name:N", title="Mature arm"),
    yOffset="mirna_name:N",
    tooltip=["mirna_name", "tissue", alt.Tooltip("peakRPM:Q", format=",.1f")],
).properties(height=max(240, 22 * e["tissue"].nunique()))
with st.container(border=True):
    st.altair_chart(chart)

with st.expander("Expression table"):
    st.dataframe(e.sort_values("peakRPM", ascending=False), hide_index=True)
