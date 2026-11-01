"""Genomic and sequence annotation of the selected precursor."""

import streamlit as st

from mirscope import data

name = data.selected()
st.title(f"Annotation: {name}")

pre = data.precursor_row(name)
arm_rows = data.arms_for(name)
locus = data.locus_row(name)

if pre is None and arm_rows.empty:
    st.warning("No annotation found for this precursor.", icon=":material/warning:")
    st.stop()

if pre is not None:
    with st.container(horizontal=True):
        st.metric("Chromosome", pre["chrom"], border=True)
        st.metric("Precursor length", f"{int(pre['length'])} nt", border=True)
        st.metric("Confidence", pre["confidence_tier"], border=True)
        st.metric("Mature arms", len(arm_rows), border=True)

if locus is not None:
    families = sorted({f for f in arm_rows["mirgenedb_family"].dropna()})
    with st.container(border=True):
        st.markdown("**Locus**")
        st.markdown(
            f"- miRBase: `{locus['mirbase_name']}` ({locus['mi_id']})\n"
            f"- Gene root: `{locus['gene_root']}`\n"
            f"- Coordinates: `{locus['chrom']}:{int(locus['start']):,}-{int(locus['end']):,} ({locus['strand']})`\n"
            f"- MirGeneDB family: `{', '.join(families) or '—'}`"
        )

st.subheader("Mature arms")
if arm_rows.empty:
    st.info("miRBase links no mature arm to this precursor.")
else:
    st.dataframe(
        arm_rows[["mirbase_name", "mimat_id", "arm", "sequence", "seed_2_8", "seed_family_size", "mirgenedb_id", "n_loci", "chrom", "start", "end", "strand"]],
        hide_index=True,
        column_config={
            "mirbase_name": "miRBase name",
            "mimat_id": "MIMAT",
            "seed_2_8": "Seed (2–8)",
            "seed_family_size": st.column_config.NumberColumn("Seed family size"),
            "n_loci": st.column_config.NumberColumn("Loci producing it", help="Mature arms made by several genomic copies, e.g. miR-9 from MIR9-1/2/3"),
        },
    )

if pre is not None:
    with st.expander("Precursor sequence", expanded=True):
        st.code(f">{name}\n{pre['sequence']}", language=None)
