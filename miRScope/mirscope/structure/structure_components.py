"""Streamlit view of a precursor's 2D secondary structure."""

from __future__ import annotations

import streamlit as st

from mirscope import data
from mirscope.structure.structure_calculator import StructureCalculator
from mirscope.structure.structure_renderer import StructureRenderer


@st.cache_data(max_entries=64)
def _structure_figure(name: str, sequence: str, structure: str, seed: str | None, color_mode: str, height: int):
    coords = StructureCalculator.compute_layout(sequence=sequence, structure=structure, seed_sequence=seed)
    return StructureRenderer.render_structure(
        coords,
        color_mode=color_mode,
        title=f"{name} precursor (n={len(sequence)})",
        height=height,
    )


def render_structure_view(name: str, color_mode: str = "nucleotide", height: int = 420, show_details: bool = True) -> None:
    """Render the 2D structure of one precursor plus its key figures."""
    precursor = data.precursor_row(name)
    if precursor is None:
        st.warning(f"No RNAfold structure is available for **{name}**.", icon=":material/warning:")
        return

    arm_rows = data.arms_for(name)
    five_p = arm_rows[arm_rows["arm"] == "5p"]
    seed = five_p.iloc[0]["seed_2_8"] if not five_p.empty else None
    if not isinstance(seed, str) or not seed:
        seed = None  # arm known only from the GFF3, without a sequence

    fig = _structure_figure(name, precursor["sequence"], precursor["structure"], seed, color_mode, height)

    if not show_details:
        st.plotly_chart(fig, width="stretch", config={"displayModeBar": False})
        return

    left, right = st.columns([2.2, 1], gap="medium")
    with left:
        st.plotly_chart(fig, width="stretch", config={"displayModeBar": False})
        st.markdown(StructureRenderer.render_legend(), unsafe_allow_html=True)
    with right:
        st.metric("Minimum free energy", f"{precursor['delta_G']:.1f} kcal/mol", border=True)
        st.metric("MFE density", f"{precursor['mfe_density']:.3f} kcal/mol/nt", border=True)
        st.metric("Length", f"{int(precursor['length'])} nt", border=True)
        if "z_score" in precursor and precursor["z_score"] == precursor["z_score"]:
            st.metric("Shuffle z-score", f"{precursor['z_score']:.2f}", border=True,
                      help="MFE versus dinucleotide-shuffled sequences. More negative means more stable than chance.")
        if "gc_content" in precursor and precursor["gc_content"] == precursor["gc_content"]:
            st.metric("GC content", f"{precursor['gc_content']:.1%}" if precursor["gc_content"] <= 1 else f"{precursor['gc_content']:.1f}%", border=True)
        st.metric("Confidence", precursor["confidence_tier"], border=True)
        with st.expander("Sequence and dot-bracket"):
            st.code(f"{precursor['sequence']}\n{precursor['structure']}", language=None)
