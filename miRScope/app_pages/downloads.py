"""Download the miRScope database, its tables, or the selected miRNA's data."""

import streamlit as st

from mirscope import data

st.title("Downloads")

name = data.selected()

with st.container(border=True, horizontal=True, vertical_alignment="center"):
    st.markdown(f"**Full SQLite database**  \n`mirscope.db` · {data.DB_PATH.stat().st_size / 1e6:.1f} MB")
    st.download_button(
        "Download",
        data=data.DB_PATH.read_bytes(),
        file_name="mirscope.db",
        mime="application/vnd.sqlite3",
        icon=":material/database:",
        key="dl_db",
    )

st.subheader("Database tables")
st.caption("Each table exported as tab-separated text.")
provenance = data.table("data_source").set_index("name")
with st.container(horizontal=True):
    for tbl in data.DB_TABLES:
        df = data.table(tbl)
        st.download_button(
            f"{tbl} ({len(df):,})",
            data=df.to_csv(sep="\t", index=False).encode(),
            file_name=f"{tbl}.tsv",
            mime="text/tab-separated-values",
            icon=":material/download:",
            key=f"dl_{tbl}",
        )
with st.expander("Provenance (what was loaded, from where)"):
    st.dataframe(provenance, column_config={"file_path": "File", "n_rows": "Rows", "loaded_at": "Loaded at"})

st.subheader(f"Only {name}")
subsets = {
    "arms": data.arms_for(name),
    "expression": data.expression_for(name),
    "targets": data.targets_for(name),
    "variants": data.variants_for(name),
}
with st.container(horizontal=True):
    for key, df in subsets.items():
        st.download_button(
            f"{key.capitalize()} ({len(df)})",
            data=df.to_csv(sep="\t", index=False).encode(),
            file_name=f"{name}_{key}.tsv",
            mime="text/tab-separated-values",
            disabled=df.empty,
            icon=":material/download:",
            key=f"dl_sub_{key}",
        )
