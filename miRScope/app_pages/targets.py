"""Predicted and CLIP-supported targets of the selected precursor."""

import streamlit as st

from mirscope import data

name = data.selected()
st.title(f"Targets: {name}")
st.caption("Target pairs from the miRNAScope database (miRDB v6, TargetScan MANE). CLIP, context++ and pathways come from the functional target table.")

t = data.targets_for(name)
if t.empty:
    st.info("No predicted targets for this precursor.", icon=":material/info:")
    st.stop()

with st.container(horizontal=True, vertical_alignment="bottom"):
    clip_only = st.toggle("CLIP-supported only", key="tgt_clip")
    gene_query = st.text_input("Search gene or pathway", placeholder="e.g. PTEN, apoptosis", key="tgt_query")

view = t
if clip_only:
    view = view[view["has_CLIP_support"]]
if gene_query:
    q = gene_query.strip()
    mask = view["target_gene"].str.contains(q, case=False, na=False, regex=False)
    for col in ("gene_name", "kegg_pathway", "reactome", "go_bp"):
        mask |= view[col].astype(str).str.contains(q, case=False, na=False, regex=False)
    view = view[mask]

with st.container(horizontal=True):
    st.metric("Target genes", view["target_gene"].nunique(), border=True)
    st.metric("CLIP-supported", view.loc[view["has_CLIP_support"], "target_gene"].nunique(), border=True)
    both = view.groupby("target_gene")["source"].nunique()
    st.metric("In both databases", int((both > 1).sum()), border=True)

st.dataframe(
    view[["mature_arm", "target_gene", "gene_name", "source", "has_CLIP_support", "ts_mean_context_score", "kegg_pathway", "reactome", "go_bp"]]
    .sort_values(["has_CLIP_support", "ts_mean_context_score"], ascending=[False, True]),
    hide_index=True,
    height=480,
    column_config={
        "target_gene": "Gene",
        "gene_name": "Name",
        "mature_arm": "Mature arm",
        "source": "Source",
        "has_CLIP_support": st.column_config.CheckboxColumn("CLIP"),
        "ts_mean_context_score": st.column_config.NumberColumn("TargetScan context++", format="%.3f"),
        "kegg_pathway": "KEGG",
        "reactome": "Reactome",
        "go_bp": "GO biological process",
    },
)
