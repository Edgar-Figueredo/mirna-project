"""miRNAScope entry point: page config, landing/platform navigation, shared miRNA selector.

Two views:
  * Landing (app_pages/landing.py): full screen, no sidebar. Navigation runs in
    position="hidden" and nothing is written to st.sidebar, so Streamlit does
    not render a sidebar at all (no reserved space).
  * Platform (dashboard and every section): sidebar navigation + selector.
The switch is the session flag landing.ENTERED_KEY. A deep link to any section
(e.g. /structure?mirna=MIR96) enters the platform directly.
"""

from __future__ import annotations

import streamlit as st

from mirscope import data
from mirscope.components import inject_styles, render_sidebar_brand
from mirscope.landing import ENTERED_KEY, GO_LANDING_KEY, back_to_landing

WIDGET_KEY = "mirna_selector"

st.set_page_config(
    page_title="miRNAScope",
    page_icon=":material/genetics:",
    layout="wide",
    initial_sidebar_state="expanded",
)

inject_styles()
data.init_state()
entered = st.session_state.setdefault(ENTERED_KEY, False)

# Deep link: ?mirna=MIR96 selects that precursor once, then the sidebar takes over.
_qp = st.query_params.get("mirna")
if _qp and st.session_state.get("_deep_link") != _qp:
    st.session_state[data.SESSION_KEY] = _qp
    st.session_state["_deep_link"] = _qp

landing = st.Page("app_pages/landing.py", title="miRNAScope", icon=":material/genetics:",
                  url_path="welcome", default=not entered, visibility="visible" if not entered else "hidden")
dashboard = st.Page("app_pages/dashboard.py", title="Dashboard", icon=":material/home:",
                    url_path="dashboard", default=entered)

page = st.navigation(
    {
        "": [landing, dashboard],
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
    position="sidebar" if entered else "hidden",
)

on_landing = page.url_path == landing.url_path or page.title == landing.title
if on_landing:
    st.session_state.pop(GO_LANDING_KEY, None)
    if entered:                                   # landing opened while inside: leave the platform
        st.session_state[ENTERED_KEY] = False
        st.rerun()
elif not entered:
    if st.session_state.get(GO_LANDING_KEY):      # "Back to introduction" from the sidebar
        st.switch_page(landing)
    st.session_state[ENTERED_KEY] = True          # deep link into a section: enter the platform
    st.rerun()

missing = data.missing_files()
if missing and not on_landing:
    st.error("Processed data files are missing, so data pages cannot load:\n\n" + "\n".join(f"- `{m}`" for m in missing))

if not on_landing:
    with st.sidebar:
        render_sidebar_brand()
        if not missing:
            names = data.precursor_names()
            if st.session_state[data.SESSION_KEY] not in names:
                st.session_state[data.SESSION_KEY] = data.DEFAULT_MIRNA if data.DEFAULT_MIRNA in names else names[0]
            # The selection lives in data.SESSION_KEY (not owned by any widget, so it
            # survives the landing view, where this selector is not drawn). The widget
            # has its own key, is re-synced on every run and writes back on change.
            st.session_state[WIDGET_KEY] = st.session_state[data.SESSION_KEY]
            st.selectbox(
                "Selected miRNA precursor",
                options=names,
                key=WIDGET_KEY,
                on_change=lambda: data.select(st.session_state[WIDGET_KEY]),
                help="Type to search. Annotation, Structure, Expression, Targets and Variants show this precursor.",
            )
        st.button("Back to introduction", icon=":material/keyboard_return:", type="tertiary",
                  on_click=back_to_landing, key="back_to_landing")

page.run()
