"""Streamlit components for Structure view — replaces dummy _make_variant_structure_figure."""

from __future__ import annotations

import streamlit as st
from mirnascope.structure.data_loader import miRNADataCache
from mirnascope.structure.structure_calculator import StructureCalculator
from mirnascope.structure.structure_renderer import StructureRenderer
from pathlib import Path


def render_structure_view(
    data_cache: miRNADataCache,
    mirna_name: str = "MIR21",
    color_mode: str = "nucleotide",
) -> None:
    """Render the full Structure panel for a miRNA precursor."""
    st.markdown('<div class="card"><h3>Precursor Structure & Variant Viewer</h3>', unsafe_allow_html=True)

    left, right = st.columns([1.5, 0.9], gap="medium")

    with left:
        precursor = data_cache.get_precursor_by_name(mirna_name)
        if precursor is None:
            st.error(f"Precursor '{mirna_name}' not found.")
            return

        mature_arms = data_cache.get_mature_arms_by_precursor(mirna_name)
        seed_seq = None
        if mature_arms:
            five_p = next((a for a in mature_arms if a["arm"] == "5p"), None)
            if five_p:
                seed_seq = five_p["seed_2_8"]

        coords = StructureCalculator.compute_layout(
            sequence=precursor["sequence"],
            structure=precursor["structure"],
            seed_sequence=seed_seq,
        )

        fig = StructureRenderer.render_structure(
            coords,
            color_mode=color_mode,
            title=f"{mirna_name} Precursor Structure (n={precursor['length']})",
            height=330,
        )
        st.plotly_chart(fig, use_container_width=True, config={"displayModeBar": False})
        st.markdown(StructureRenderer.render_legend(), unsafe_allow_html=True)

    with right:
        tier_badge_class = ("tier-1" if precursor["confidence_tier"] == "Tier1" 
                           else "tier-2" if precursor["confidence_tier"] == "Tier2" 
                           else "tier-3")
        st.markdown(
            f"""
            <div style="display:flex;flex-direction:column;gap:12px;">
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">miRNA</div>
                    <div style="font-weight:800;font-size:1.4rem;letter-spacing:-0.04em;margin-top:4px;">{mirna_name}</div>
                    <div style="color:#64748b;font-size:0.8rem;margin-top:2px;">Precursor locus</div>
                </div>
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">MFE</div>
                    <div style="font-weight:800;font-size:1.8rem;letter-spacing:-0.05em;margin-top:4px;color:#0f172a;">{precursor['delta_G']:.1f}</div>
                    <div style="color:#64748b;font-size:0.8rem;margin-top:4px;">kcal/mol</div>
                </div>
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">Confidence</div>
                    <div style="margin-top:8px;"><span class="tier-badge {tier_badge_class}">{precursor["confidence_tier"]}</span></div>
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )

    st.markdown('</div>', unsafe_allow_html=True)


def render_structure_search() -> None:
    """Render a search/selection widget for choosing a miRNA."""
    data_cache = miRNADataCache()

    col1, col2 = st.columns([2, 1])
    with col1:
        query = st.text_input("🔍 Search miRNA", placeholder="e.g., MIR21, let-7", key="mirna_search")
    with col2:
        color_mode = st.selectbox("Color by", ["nucleotide", "region"], key="color_mode")

    if query:
        results = data_cache.search_mirnas(query)
        if results:
            selected = st.selectbox("Select:", results, key="mirna_select")
            render_structure_view(data_cache, selected, color_mode)
        else:
            st.info("No matches found.")
    else:
        render_structure_view(data_cache, "MIR21", color_mode)
