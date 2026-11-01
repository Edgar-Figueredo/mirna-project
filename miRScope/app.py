"""miRScope entry point: page config, navigation and the shared miRNA selector."""

from __future__ import annotations

import streamlit as st

from mirscope import data
from mirscope.components import inject_styles, render_sidebar_brand

st.set_page_config(
    page_title="miRScope",
    page_icon=":material/genetics:",
    layout="wide",
    initial_sidebar_state="expanded",
)

inject_styles()
data.init_state()

# Deep link: ?mirna=MIR96 selects that precursor once, then the sidebar takes over.
_qp = st.query_params.get("mirna")
if _qp and st.session_state.get("_deep_link") != _qp:
    st.session_state[data.SESSION_KEY] = _qp
    st.session_state["_deep_link"] = _qp

page = st.navigation(
    {
        "": [
            st.Page("app_pages/dashboard.py", title="Dashboard", icon=":material/home:", default=True),
        ],
        "Explore": [
            st.Page("app_pages/browse.py", title="Browse miRNAs", icon=":material/search:"),
            st.Page("app_pages/annotation.py", title="Annotation", icon=":material/description:"),
            st.Page("app_pages/structure.py", title="Structure", icon=":material/genetics:"),
            st.Page("app_pages/expression.py", title="Expression", icon=":material/monitoring:"),
            st.Page("app_pages/targets.py", title="Targets", icon=":material/target:"),
            st.Page("app_pages/variants.py", title="Variants", icon=":material/bug_report:"),
        ],
        "Analysis": [
            st.Page("app_pages/comparative.py", title="Comparative analysis", icon=":material/compare_arrows:"),
        ],
        "Resources": [
            st.Page("app_pages/downloads.py", title="Downloads", icon=":material/download:"),
            st.Page("app_pages/about.py", title="About", icon=":material/info:"),
            st.Page("app_pages/documentation.py", title="Documentation", icon=":material/menu_book:"),
        ],
    },
    position="sidebar",
)

missing = data.missing_files()
if missing:
    st.error("Processed data files are missing, so data pages cannot load:\n\n" + "\n".join(f"- `{m}`" for m in missing))

with st.sidebar:
    render_sidebar_brand()
    if not missing:
        names = data.precursor_names()
        if st.session_state[data.SESSION_KEY] not in names:
            st.session_state[data.SESSION_KEY] = data.DEFAULT_MIRNA if data.DEFAULT_MIRNA in names else names[0]
        st.selectbox(
            "Selected miRNA precursor",
            options=names,
            key=data.SESSION_KEY,
            help="Type to search. Annotation, Structure, Expression, Targets and Variants show this precursor.",
        )

page.run()
