"""miRNAScope — dashboard frontend prototype."""

from __future__ import annotations

import streamlit as st

from mirnascope.components import (
    inject_styles,
    metric_card,
    render_biogenesis_flow,
    render_expression_and_targets,
    render_sidebar,
    render_structure_panel,
    render_topbar,
    render_variant_table,
    hero,
)
from mirnascope.mock_data import structural_demo, variants


st.set_page_config(
    page_title="miRNAscope | Dashboard",
    page_icon="◉",
    layout="wide",
    initial_sidebar_state="expanded",
)


def main() -> None:
    inject_styles()
    render_sidebar()

    st.markdown("<div style='margin-left: 0;'></div>", unsafe_allow_html=True)
    render_topbar()

    hero()

    metric_values = [
        ("Total miRNAs", "2,588", "Total annotated"),
        ("Genomic loci", "2,344", "Unique loci"),
        ("Expression datasets", "186", "Tissues / conditions"),
        ("Variants", "15,842", "Total variants"),
        ("Predicted targets", "1.2M", "Predicted target interactions"),
    ]
    cols = st.columns(5)
    for col, (label, value, delta) in zip(cols, metric_values):
        metric_card(col, label, value, delta)

    st.markdown("<div style='height: 18px;'></div>", unsafe_allow_html=True)
    render_biogenesis_flow()

    demo_structure = structural_demo()
    st.markdown("<div style='height: 18px;'></div>", unsafe_allow_html=True)
    render_structure_panel(demo_structure)

    st.markdown("<div style='height: 18px;'></div>", unsafe_allow_html=True)
    render_expression_and_targets()

    st.markdown("<div style='height: 18px;'></div>", unsafe_allow_html=True)
    render_variant_table(variants())


if __name__ == "__main__":
    main()
