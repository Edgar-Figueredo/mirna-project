"""Curated disease variants in miRNA loci (HGMD / LitRegVar)."""

import streamlit as st

from mirscope import data

st.title("Variants")

name = data.selected()
var = data.variants()

scope = st.segmented_control(
    "Show",
    options=["selected", "all"],
    format_func=lambda v: f"Only {name}" if v == "selected" else "All curated variants",
    default="all" if data.variants_for(name).empty else "selected",
    key="var_scope",
) or "all"

view = data.variants_for(name) if scope == "selected" else var
if view.empty:
    st.info(f"No curated variant falls in **{name}**. Showing none.", icon=":material/info:")
else:
    with st.container(horizontal=True):
        st.metric("Variants", len(view), border=True)
        st.metric("Genes", view["gene"].nunique(), border=True)
        st.metric(
            "ddG >= 95th pct",
            int((view["ddg_percentile"] >= 0.95).sum()),
            border=True,
            help="SNVs whose |ddG (MUT-WT)| ranks at or above the 95th percentile of every "
                 "possible single-base substitution at their own precursor (no fixed ddG "
                 "cut-off — a per-locus rank, not a pathogenicity call).",
        )
        st.metric("In seed", int(view["in_seed"].sum()), border=True)

    regions = st.pills("Region", sorted(view["region"].dropna().unique()), selection_mode="multi", key="var_regions")
    if regions:
        view = view[view["region"].isin(regions)]

    st.dataframe(
        view[["mut_id", "gene", "mirbase_name", "chrom", "pos", "ref", "alt", "var_type", "region", "in_seed", "wt_dg", "mut_dg", "delta_delta_G", "ddg_percentile", "disease", "clinvar", "pmid1"]],
        hide_index=True,
        column_config={
            "pos": st.column_config.NumberColumn("Position", format="%d"),
            "in_seed": st.column_config.CheckboxColumn("Seed"),
            "var_type": "Type",
            "wt_dg": st.column_config.NumberColumn("WT ΔG", format="%.1f"),
            "mut_dg": st.column_config.NumberColumn("Mut ΔG", format="%.1f"),
            "delta_delta_G": st.column_config.NumberColumn("ΔΔG (kcal/mol)", format="%+.1f"),
            "ddg_percentile": st.column_config.NumberColumn(
                "ΔΔG percentile", format="%.2f",
                help="Empirical percentile of |ΔΔG| vs. every possible SNV at this locus "
                     "(1.0 = most extreme possible change; no fixed threshold).",
            ),
            "pmid1": st.column_config.TextColumn("PMID"),
        },
    )
    gene_choices = [g for g in view["gene"].dropna().unique() if g in data.precursor_names()]
    if gene_choices:
        with st.container(horizontal=True, vertical_alignment="bottom"):
            pick = st.selectbox("Open a variant's precursor", gene_choices, key="var_pick")
            if st.button("Show structure", icon=":material/genetics:", on_click=data.select, args=(pick,)):
                st.switch_page("app_pages/structure.py")

with st.expander("LitRegVar literature evidence"):
    lrv = data.litregvar()
    st.dataframe(lrv[["mut_id", "gene", "region", "disease", "pmid1", "n_papers", "evidence_status"]], hide_index=True)
