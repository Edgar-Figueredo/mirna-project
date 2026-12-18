"""Browse every precursor with filters, and pick one to inspect."""

import streamlit as st

from mirscope import data

st.title("Browse miRNAs")
st.caption("Filter the catalogue, select a row, then open it in any section.")

pre = data.precursors()

with st.container(horizontal=True, vertical_alignment="bottom"):
    query = st.text_input("Search", placeholder="e.g. MIR21, LET7, MIR17", key="browse_query")
    tiers = st.pills("Confidence tier", sorted(pre["confidence_tier"].dropna().unique()), selection_mode="multi", key="browse_tiers")
    chroms = st.multiselect(
        "Chromosome",
        sorted(pre["chrom"].dropna().unique(), key=lambda c: (len(c), c)),
        key="browse_chroms",
    )

view = pre
if query:
    view = view[view["name"].str.contains(query.strip(), case=False, na=False, regex=False)]
if tiers:
    view = view[view["confidence_tier"].isin(tiers)]
if chroms:
    view = view[view["chrom"].isin(chroms)]

table = view[["name", "chrom", "length", "delta_G", "mfe_density", "confidence_tier", "seed_2_8"]].reset_index(drop=True)
st.caption(f"{len(table):,} of {len(pre):,} precursors")

event = st.dataframe(
    table,
    hide_index=True,
    on_select="rerun",
    selection_mode="single-row",
    key="browse_table",
    height=420,
    column_config={
        "name": st.column_config.TextColumn("Precursor"),
        "chrom": st.column_config.TextColumn("Chr"),
        "length": st.column_config.NumberColumn("Length (nt)"),
        "delta_G": st.column_config.NumberColumn("MFE (kcal/mol)", format="%.1f"),
        "mfe_density": st.column_config.NumberColumn("MFE density", format="%.3f"),
        "confidence_tier": st.column_config.TextColumn("Tier"),
        "seed_2_8": st.column_config.TextColumn("Seed (2–8)"),
    },
)

rows = event.selection.rows
if rows:
    chosen = table.iloc[rows[0]]["name"]
    st.success(f"Selected **{chosen}**. Open it in:", icon=":material/check_circle:")
    with st.container(horizontal=True):
        for label, target, icon in [
            ("Annotation", "app_pages/annotation.py", ":material/description:"),
            ("Structure", "app_pages/structure.py", ":material/genetics:"),
            ("Expression", "app_pages/expression.py", ":material/monitoring:"),
            ("Targets", "app_pages/targets.py", ":material/target:"),
            ("Variants", "app_pages/variants.py", ":material/bug_report:"),
        ]:
            if st.button(label, icon=icon, on_click=data.select, args=(chosen,), key=f"go_{label}"):
                st.switch_page(target)
else:
    st.info("Select a row to make it the active miRNA.", icon=":material/touch_app:")
