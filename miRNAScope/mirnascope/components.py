"""Reusable visual components for the miRNAScope dashboard."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from mirnascope.theme import inject_theme
from mirnascope.services.structural_analysis import (
    annotate_motifs,
    plot_accessibility_profile,
    plot_differential_heatmap,
)

TEAL = "#1ec7b1"
NAVY = "#111827"
SLATE = "#0f172a"
CORAL = "#f87171"
GOLD = "#fbbf24"
MINT = "#64d2c9"
MUTED = "#71868A"
WHITE = "#ffffff"
PANEL = "#f8fafc"
BORDER = "#dfe7ee"


def inject_styles() -> None:
    # Design tokens + theme (mirnascope/theme/tokens.css, theme.css) must be
    # injected first so the aliases below can point at them instead of
    # duplicating raw hex values in two places.
    inject_theme()
    st.markdown(
        """
        <style>
        :root {
            /* Legacy short names kept for backward compatibility with every
               var(--bg)/var(--text)/... call already in this file below —
               each now aliases the canonical token instead of repeating its
               literal value. See mirnascope/theme/tokens.css. */
            --bg: var(--color-background);
            --sidebar: var(--color-text-primary);
            --sidebar-strong: var(--gray-800);
            --panel: var(--color-surface);
            --panel-alt: var(--color-surface-elevated);
            --line: var(--color-border);
            --text: var(--color-text-primary);
            --muted: var(--color-text-muted);
            --mint: var(--color-primary); /* was the literal #1ec7b1 (declared, unused) — intentionally consolidated to the canonical teal #14b8a6 per the Design System's teal-drift fix; nothing reads var(--mint) today, so this is risk-free */
            --cyan: var(--cyan-400); /* exact match, #38bdf8 */
            --gold: var(--gold-400); /* exact match, #fbbf24 */
            --red: var(--red-500); /* exact match, #ef4444 — NOT --color-error (#b91c1c), which is a different, darker step used for tier-3 badge text */
        }
        html, body, [data-testid="stAppViewContainer"], .main {
            background: #edf3f7;
        }
        .stApp {
            background: linear-gradient(180deg, #edf3f7 0%, #edf3f7 100%);
            color: var(--text);
        }
        [data-testid="stSidebar"] {
            background: var(--sidebar);
            border-right: 1px solid rgba(148,163,184,0.22);
        }
        [data-testid="stSidebar"] * {
            color: #e2e8f0 !important;
        }
        .sidebar-brand {
            display: flex;
            align-items: center;
            gap: 12px;
            padding: 16px 8px 14px;
            color: #f8fafc;
            font-size: 1.1rem;
            font-weight: 800;
        }
        .sidebar-brand .brand-mark {
            width: 28px;
            height: 28px;
            border-radius: 10px;
            background: linear-gradient(135deg, #22d3ee, #34d399);
            display: inline-flex;
            align-items: center;
            justify-content: center;
            color: #0f172a;
            font-weight: 900;
        }
        .nav-item {
            display: flex;
            align-items: center;
            gap: 10px;
            padding: 9px 10px;
            border-radius: 10px;
            margin: 4px 0;
            font-size: 0.93rem;
            color: #dfe7ee;
            opacity: 0.9;
        }
        .nav-item.active {
            background: rgba(30, 199, 177, 0.12);
            border: 1px solid rgba(30, 199, 177, 0.30);
            color: #f8fafc;
        }
        .nav-item .icon {
            width: 18px;
            text-align: center;
            opacity: 0.9;
        }
        .topbar {
            display: flex;
            align-items: center;
            justify-content: space-between;
            gap: 16px;
            padding: 0 0 14px;
            margin-bottom: 14px;
        }
        .search-wrap {
            flex: 1;
            display: flex;
            align-items: center;
            background: rgba(255,255,255,0.8);
            border: 1px solid var(--line);
            border-radius: 12px;
            padding: 0 14px;
            height: 46px;
        }
        .search-wrap input {
            border: 0 !important;
            background: transparent !important;
            color: var(--text) !important;
            width: 100% !important;
            font-size: 0.96rem !important;
        }
        .titlebar-pill {
            display: inline-flex;
            align-items: center;
            gap: 8px;
            padding: 8px 14px;
            border-radius: 999px;
            background: #ffffff;
            border: 1px solid var(--line);
            color: var(--text);
            font-size: 0.8rem;
            box-shadow: 0 2px 8px rgba(15, 23, 42, 0.04);
        }
        .hero-shell {
            background: linear-gradient(135deg, #ffffff 0%, #f3fbfb 100%);
            border: 1px solid var(--line);
            border-radius: 22px;
            box-shadow: 0 14px 38px rgba(15, 23, 42, 0.05);
            padding: 20px 24px 18px;
            margin-bottom: 18px;
        }
        .hero-title {
            font-size: 3.3rem;
            line-height: 1;
            letter-spacing: -0.06em;
            margin: 0 0 12px;
            color: #0f172a;
            font-weight: 800;
        }
        .hero-title .accent {
            color: #14b8a6;
        }
        .hero-sub {
            font-size: 1.08rem;
            color: var(--muted);
            max-width: 620px;
            margin-bottom: 18px;
        }
        .hero-cta {
            padding: 0.9rem 1.4rem;
            border-radius: 12px;
            background: linear-gradient(135deg, #0f172a, #1d4ed8);
            border: 0;
            color: white;
            font-weight: 700;
            cursor: pointer;
        }
        .hero-visual {
            position: relative;
            min-height: 240px;
            border-radius: 18px;
            background: radial-gradient(circle at top, rgba(30,199,177,0.12), rgba(56,189,248,0.08) 45%, rgba(255,255,255,0) 70%);
            overflow: hidden;
        }
        .molecule {
            position: absolute;
            right: 18px;
            top: 12px;
            width: 300px;
            height: 200px;
            border-radius: 24px;
            background: linear-gradient(180deg, rgba(17,24,39,0.02), rgba(17,24,39,0));
        }
        .molecule .node {
            position: absolute;
            width: 12px;
            height: 12px;
            border-radius: 50%;
            background: #22d3ee;
            box-shadow: 0 0 0 4px rgba(34,211,238,0.14);
        }
        .molecule .node.alt {
            background: #0ea5e9;
        }
        .molecule .node.mint {
            background: #14b8a6;
        }
        .molecule .stem {
            position: absolute;
            inset: 24px 26px 18px 26px;
            border: 2px solid rgba(15, 23, 42, 0.12);
            border-radius: 32px;
            transform: rotate(-12deg);
        }
        .molecule .stem::before, .molecule .stem::after {
            content: "";
            position: absolute;
            inset: 18px 12px 18px 12px;
            border: 2px solid rgba(15, 23, 42, 0.1);
            border-radius: 28px;
            transform: rotate(12deg);
        }
        .card {
            background: rgba(255,255,255,0.92);
            border: 1px solid var(--line);
            border-radius: 18px;
            box-shadow: 0 8px 24px rgba(15, 23, 42, 0.04);
            padding: 18px 18px 12px;
        }
        .card h3 {
            margin: 0 0 12px;
            font-size: 1.1rem;
            color: var(--text);
        }
        .metric-grid {
            display: grid;
            grid-template-columns: repeat(5, minmax(0, 1fr));
            gap: 14px;
            margin-bottom: 18px;
        }
        .metric-card {
            background: #fff;
            border: 1px solid var(--line);
            border-radius: 14px;
            padding: 14px 16px 12px;
            box-shadow: 0 6px 16px rgba(15, 23, 42, 0.03);
        }
        .metric-card .label {
            font-size: 0.72rem;
            letter-spacing: 0.08em;
            text-transform: uppercase;
            color: var(--muted);
            margin-bottom: 8px;
            font-weight: 700;
        }
        .metric-card .value {
            font-size: 2rem;
            font-weight: 800;
            line-height: 1;
            letter-spacing: -0.06em;
            color: var(--text);
        }
        .metric-card .delta {
            font-size: 0.76rem;
            color: var(--muted);
            margin-top: 6px;
        }
        .biogenesis-grid {
            display: grid;
            grid-template-columns: 1.1fr 1.2fr 1.2fr 1.1fr;
            gap: 12px;
            margin-top: 14px;
        }
        .flow-step {
            position: relative;
            background: linear-gradient(180deg, #fefefe 0%, #f1f5f9 100%);
            border: 1px solid var(--line);
            border-radius: 14px;
            padding: 16px 12px 12px;
            text-align: center;
            min-height: 110px;
        }
        .flow-step .tag {
            display: inline-flex;
            background: rgba(15, 23, 42, 0.04);
            border: 1px solid rgba(15, 23, 42, 0.08);
            border-radius: 999px;
            padding: 4px 8px;
            font-size: 0.68rem;
            letter-spacing: 0.08em;
            color: var(--muted);
            text-transform: uppercase;
            margin-bottom: 10px;
        }
        .flow-step .title {
            font-size: 1.05rem;
            font-weight: 800;
            letter-spacing: -0.04em;
            color: var(--text);
        }
        .flow-step .meta {
            color: var(--muted);
            font-size: 0.76rem;
            margin-top: 4px;
        }
        .flow-arrow {
            display: flex;
            align-items: center;
            justify-content: center;
            font-size: 2rem;
            color: #64748b;
        }
        .panel-grid {
            display: grid;
            grid-template-columns: 1.2fr 0.9fr;
            gap: 18px;
            margin-top: 18px;
        }
        .mini-table {
            width: 100%;
            border-collapse: collapse;
            font-size: 0.86rem;
        }
        .mini-table th, .mini-table td {
            padding: 10px 12px;
            border-bottom: 1px solid var(--line);
            text-align: left;
        }
        .mini-table th {
            font-size: 0.68rem;
            color: var(--muted);
            letter-spacing: 0.08em;
            text-transform: uppercase;
        }
        .tier-badge {
            display: inline-flex;
            align-items: center;
            border-radius: 999px;
            padding: 4px 10px;
            font-size: 0.72rem;
            font-weight: 700;
        }
        .tier-1 { background: rgba(16,185,129,0.12); color: #047857; }
        .tier-2 { background: rgba(245,158,11,0.12); color: #b45309; }
        .tier-3 { background: rgba(239,68,68,0.12); color: #b91c1c; }
        .legend-item {
            display: flex;
            align-items: center;
            gap: 8px;
            font-size: 0.78rem;
            color: var(--muted);
        }
        .dot {
            width: 10px;
            height: 10px;
            border-radius: 50%;
            display: inline-block;
        }
        .lower-grid {
            display: grid;
            grid-template-columns: 1fr 1fr 1.2fr;
            gap: 18px;
            margin-top: 18px;
        }
        .table-panel {
            margin-top: 18px;
        }
        .stDataFrame {
            border-radius: 14px;
            overflow: hidden;
            border: 1px solid var(--line);
        }
        .stDataFrame > div {
            background: rgba(255,255,255,0.97);
        }
        .stTabs [data-baseweb="tab-list"] {
            gap: 16px;
            border-bottom: 1px solid var(--line);
        }
        .stTabs [data-baseweb="tab"] {
            padding: 8px 2px 10px;
            font-weight: 700;
            color: var(--muted);
        }
        .stTabs [aria-selected="true"] {
            color: var(--text) !important;
            border-bottom-color: #22c5b8 !important;
        }
        .stButton button {
            background: linear-gradient(135deg, #0f172a, #1d4ed8);
            color: #fff;
            border: 0;
            border-radius: 10px;
            font-weight: 700;
        }
        .stButton button:hover {
            filter: brightness(1.05);
        }
        @media (max-width: 1100px) {
            .metric-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
            .biogenesis-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
            .panel-grid, .lower-grid { grid-template-columns: 1fr; }
        }
        </style>
        """,
        unsafe_allow_html=True,
    )


def render_sidebar() -> None:
    with st.sidebar:
        st.markdown(
            """
            <div class="sidebar-brand">
                <span class="brand-mark">◌</span>
                <span>miRNA<span style="color:#1ec7b1;">Scope</span></span>
            </div>
            """,
            unsafe_allow_html=True,
        )
        nav = [
            ("🏠", "Dashboard", True),
            ("🧬", "Browse miRNAs", False),
            ("🧾", "Annotation", False),
            ("🧠", "Structure", False),
            ("📈", "Expression", False),
            ("🎯", "Targets", False),
            ("🧬", "Variants", False),
            ("📊", "Comparative Analysis", False),
            ("⬇️", "Downloads", False),
            ("ℹ️", "About", False),
            ("📘", "Documentation", False),
        ]
        for icon, label, active in nav:
            cls = "nav-item active" if active else "nav-item"
            st.markdown(f'<div class="{cls}"><span class="icon">{icon}</span><span>{label}</span></div>', unsafe_allow_html=True)
        st.markdown("<div style='margin-top:24px'></div>", unsafe_allow_html=True)


def render_topbar() -> None:
    left, right = st.columns([4, 1.6])
    with left:
        st.markdown(
            """
            <div class="search-wrap">
                <span style="font-size:1.2rem;margin-right:10px;color:#64748b;">⌕</span>
                <input value="hsa-miR-21-5p" style="font-weight:600;" />
            </div>
            """,
            unsafe_allow_html=True,
        )
    with right:
        cols = st.columns([1, 1])
        with cols[0]:
            st.markdown('<div class="titlebar-pill">👤 Profile</div>', unsafe_allow_html=True)
        with cols[1]:
            st.markdown('<div class="titlebar-pill">● Online</div>', unsafe_allow_html=True)


def metric_card(container, label: str, value: str, delta: str) -> None:
    with container:
        st.markdown(
            f"""
            <div class="metric-card">
                <div class="label">{label}</div>
                <div class="value">{value}</div>
                <div class="delta">{delta}</div>
            </div>
            """,
            unsafe_allow_html=True,
        )


def hero() -> None:
    left, right = st.columns([1.35, 1], gap="medium")
    with left:
        st.markdown(
            """
            <div class="hero-shell">
                <div class="hero-title">miRNA<span class="accent">Scope</span></div>
                <div class="hero-sub">Explore. Annotate. Interpret.<br>A comprehensive platform for miRNA annotation, structural analysis, expression, targets, and variant interpretation.</div>
                <button class="hero-cta">Explore miRNAs</button>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with right:
        st.markdown(
            """
            <div class="hero-shell hero-visual">
                <div class="molecule">
                    <div class="stem"></div>
                    <div class="node" style="left: 50px; top: 110px;"></div>
                    <div class="node alt" style="left: 110px; top: 70px;"></div>
                    <div class="node mint" style="left: 150px; top: 110px;"></div>
                    <div class="node" style="left: 220px; top: 70px;"></div>
                    <div class="node alt" style="left: 170px; top: 150px;"></div>
                    <div class="node mint" style="left: 110px; top: 150px;"></div>
                    <div class="node alt" style="left: 210px; top: 155px;"></div>
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )


def render_biogenesis_flow() -> None:
    st.markdown('<div class="card"><h3>miRNA Biogenesis</h3>', unsafe_allow_html=True)
    steps = [
        ("DNA", "Genome", "Genomic locus"),
        ("pri-miRNA", "Primary transcript", "Drosha step"),
        ("pre-miRNA", "Hairpin precursor", "Dicer processing"),
        ("mature miRNA", "Functional guide", "Target regulation"),
    ]
    cols = st.columns(4)
    for idx, (name, label, meta) in enumerate(steps):
        with cols[idx]:
            st.markdown(
                f"""
                <div class="flow-step">
                    <div class="tag">{label}</div>
                    <div class="title">{name}</div>
                    <div class="meta">{meta}</div>
                </div>
                """,
                unsafe_allow_html=True,
            )
    st.markdown('</div>', unsafe_allow_html=True)


def render_structure_panel(demo_structure: dict) -> None:
    st.markdown('<div class="card"><h3>Precursor Structure & Variant Viewer</h3>', unsafe_allow_html=True)
    left, right = st.columns([1.5, 0.9], gap="medium")
    with left:
        fig = _make_variant_structure_figure(demo_structure)
        st.plotly_chart(fig, use_container_width=True, config={"displayModeBar": False})
    with right:
        st.markdown(
            """
            <div style="display:flex;flex-direction:column;gap:12px;">
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">Variant</div>
                    <div style="font-weight:800;font-size:1.4rem;letter-spacing:-0.04em;margin-top:4px;">A &rarr; G</div>
                    <div style="color:#64748b;font-size:0.8rem;margin-top:2px;">chr17:59841234</div>
                </div>
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">ΔΔG</div>
                    <div style="font-weight:800;font-size:1.8rem;letter-spacing:-0.05em;margin-top:4px;color:#0f172a;">+3.45</div>
                    <div style="color:#64748b;font-size:0.8rem;margin-top:4px;">kcal/mol</div>
                </div>
                <div style="background:#f8fafc;border:1px solid #dfe7ee;border-radius:14px;padding:14px 16px;">
                    <div style="font-size:0.7rem;letter-spacing:0.08em;color:#64748b;text-transform:uppercase;font-weight:800;">Tier classification</div>
                    <div style="margin-top:8px;"><span class="tier-badge tier-2">Tier 2</span></div>
                    <div style="margin-top:8px;color:#64748b;font-size:0.8rem;">Disrupts structural stability</div>
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )
    st.markdown('</div>', unsafe_allow_html=True)


def render_expression_and_targets() -> None:
    left, mid, right = st.columns([1.2, 1.1, 1.2], gap="medium")
    with left:
        st.markdown('<div class="card"><h3>Expression Across Tissues</h3>', unsafe_allow_html=True)
        heatmap = _make_heatmap()
        st.plotly_chart(heatmap, use_container_width=True, config={"displayModeBar": False})
        st.markdown('</div>', unsafe_allow_html=True)
    with mid:
        st.markdown('<div class="card"><h3>Expression Overview</h3>', unsafe_allow_html=True)
        box = _make_boxplot()
        st.plotly_chart(box, use_container_width=True, config={"displayModeBar": False})
        st.markdown('</div>', unsafe_allow_html=True)
    with right:
        st.markdown('<div class="card"><h3>Predicted Targets</h3>', unsafe_allow_html=True)
        target_graph = _make_target_graph()
        st.plotly_chart(target_graph, use_container_width=True, config={"displayModeBar": False})
        st.markdown('</div>', unsafe_allow_html=True)


def render_variant_table(data: pd.DataFrame) -> None:
    st.markdown('<div class="card table-panel"><h3>Variants in miRNA Locus</h3>', unsafe_allow_html=True)
    display = data.copy()
    display["Tier"] = display["Impact"].map({"High": "Tier 3", "Moderate": "Tier 2", "Low": "Tier 1"})
    display["TierBadge"] = display["Impact"].map({"High": "tier-3", "Moderate": "tier-2", "Low": "tier-1"})
    table = display[["miRNA", "Genomic position", "SNV", "Region", "ΔΔG (kcal/mol)", "Impact", "Tier"]].copy()
    table["Impact"] = table["Impact"].map({"High": "High", "Moderate": "Moderate", "Low": "Low"})
    table = table.rename(columns={"Genomic position": "Chromosome", "SNV": "Ref/Alt", "Region": "Location", "ΔΔG (kcal/mol)": "ΔΔG"})
    st.dataframe(
        table.style.apply(_tier_style, axis=1),
        use_container_width=True,
        hide_index=True,
        column_config={
            "Chromosome": st.column_config.TextColumn(width="small"),
            "Ref/Alt": st.column_config.TextColumn(width="small"),
            "Location": st.column_config.TextColumn(width="small"),
            "ΔΔG": st.column_config.NumberColumn(format="%.2f"),
        },
    )
    st.markdown('</div>', unsafe_allow_html=True)


def _tier_style(row):
    impact = row["Impact"]
    if impact == "High":
        color = "#b91c1c"
        bg = "rgba(239,68,68,0.12)"
    elif impact == "Moderate":
        color = "#b45309"
        bg = "rgba(245,158,11,0.12)"
    else:
        color = "#047857"
        bg = "rgba(16,185,129,0.12)"
    return [f"background-color: {bg}; color: {color}; font-weight: 700;" for _ in row]


def impact_table(data: pd.DataFrame, compact: bool = False) -> None:
    display = data.copy()
    display["ΔΔG (kcal/mol)"] = display["ΔΔG (kcal/mol)"].map(lambda value: f"{value:+.2f}")
    if compact:
        display = display[["miRNA", "SNV", "ΔΔG (kcal/mol)", "Impact", "Motif / site"]]
    st.dataframe(display, use_container_width=True, hide_index=True)


def energy_plot(data: pd.DataFrame) -> None:
    fig = px.bar(
        data, x="miRNA", y="ΔΔG (kcal/mol)", color="Impact",
        color_discrete_map={"High": CORAL, "Moderate": GOLD, "Low": TEAL},
    )
    fig.update_traces(texttemplate="%{text:+.2f}", textposition="outside")
    _style(fig, 320)
    fig.update_layout(yaxis_title="ΔΔG (kcal/mol)", xaxis_title=None)
    st.plotly_chart(fig, use_container_width=True)


def contact_map(diff_matrix: np.ndarray) -> None:
    fig = plot_differential_heatmap(diff_matrix)
    _style(fig, 400)
    st.plotly_chart(fig, use_container_width=True)


def unpaired_plot(wt_profile: np.ndarray, mutant_profile: np.ndarray, snv_position: int) -> None:
    fig = plot_accessibility_profile(wt_profile, mutant_profile)
    fig.add_vrect(x0=snv_position - 0.5, x1=snv_position + 0.5, fillcolor="#EF4444", opacity=0.14, line_width=0)
    fig.add_vline(x=snv_position, line_color=CORAL, line_dash="dash", line_width=1)
    _style(fig, 400)
    st.plotly_chart(fig, use_container_width=True)


def annotation_panel(wt_sequence: str, mutant_sequence: str, snv_position: int) -> None:
    annotations = annotate_motifs(mutant_sequence, snv_position=snv_position, reference_sequence=wt_sequence)
    motif_states = {
        "UG": _motif_state(annotations, "UG basal"),
        "UGU": _motif_state(annotations, "UGU apical"),
        "CNNC": _motif_state(annotations, "CNNC 3′"),
    }
    cols = st.columns(4)
    cards = [
        ("UG", *motif_states["UG"]),
        ("UGU", *motif_states["UGU"]),
        ("CNNC", *motif_states["CNNC"]),
        ("Dicer site", "Pipeline pending", "#7A8F94"),
    ]
    for col, (label, state, color) in zip(cols, cards):
        col.markdown(f"<div style='background:#fff;border:1px solid #DCE8E7;border-top:4px solid {color};border-radius:12px;padding:15px'><small style='color:#60777D;font-weight:800'>{label}</small><br><b style='font-size:1.05rem;color:#112C35'>{state}</b></div>", unsafe_allow_html=True)


def motif_track() -> None:
    st.markdown(
        """
        <div style="background:#fff;border:1px solid #DCE8E7;border-radius:14px;padding:20px 24px">
          <div style="height:8px;background:#DDE8E5;border-radius:20px;position:relative;margin:28px 2% 8px">
            <span style="position:absolute;left:12%;top:-7px;width:16px;height:22px;background:#22C5B8;border-radius:4px" title="UG"></span>
            <span style="position:absolute;left:43%;top:-7px;width:16px;height:22px;background:#E66459;border-radius:4px" title="SNV"></span>
            <span style="position:absolute;left:68%;top:-7px;width:24px;height:22px;background:#E7AE47;border-radius:4px" title="CNNC"></span>
          </div>
          <div style="display:flex;justify-content:space-between;color:#60777D;font-size:.78rem"><span>5′ flanking</span><span>pre-miRNA hairpin</span><span>3′ flanking</span></div>
          <div style="margin-top:18px;font-size:.8rem;color:#516B70"><span style="color:#22C5B8">■</span> UG motif &nbsp;&nbsp; <span style="color:#E66459">■</span> selected SNV &nbsp;&nbsp; <span style="color:#E7AE47">■</span> CNNC motif</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def data_export_panel(data: pd.DataFrame) -> None:
    st.markdown("### Analysis package")
    st.info("Exports are generated from the mock table in this first UI milestone. The same controls will work with normalized pipeline output.")
    col1, col2 = st.columns([1, 2])
    with col1:
        st.download_button("Download variant table (CSV)", data.to_csv(index=False).encode(), "mirnascope_variants_demo.csv", "text/csv", use_container_width=True)
        st.download_button("Download run metadata (JSON)", b'{"mode":"demo","engine":"RNAfold","version":"0.1.0"}', "mirnascope_run_demo.json", "application/json", use_container_width=True)
    with col2:
        st.markdown("#### Integration checkpoint")
        st.code("run_pipeline(fasta_path, snv_path, engine, parameters)\n# → normalized VariantResult records\n# → DataFrame, matrices, dot-bracket, motif annotations", language="python")


def _style(fig: go.Figure, height: int) -> None:
    fig.update_layout(
        height=height,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="#FFFFFF",
        font=dict(family="Inter, sans-serif", color="#0f172a", size=12),
        margin=dict(l=10, r=10, t=15, b=10),
        legend=dict(orientation="h", y=1.12, x=0),
    )
    fig.update_xaxes(showgrid=False, linecolor="#DCE8E7")
    fig.update_yaxes(gridcolor="#EAF0EF", zerolinecolor="#B8CBC8")


def _motif_state(annotations: pd.DataFrame, motif: str) -> tuple[str, str]:
    rows = annotations[annotations["motif"] == motif]
    if rows.empty:
        return "Not detected", "#7A8F94"
    effect = str(rows.iloc[0]["effect"])
    if effect == "destroyed":
        return "Destroyed by SNV", "#D94E45"
    if effect == "created":
        return "Created by SNV", "#E39B35"
    if bool(rows["overlaps_snv"].any()):
        return "Overlaps SNV", "#E39B35"
    return "Detected", "#22C5B8"


def _make_variant_structure_figure(demo_structure: dict) -> go.Figure:
    positions = np.arange(1, 61)
    x = np.sin(np.linspace(0, 3.2 * np.pi, len(positions))) * 30 + np.linspace(0, 120, len(positions))
    y = np.cos(np.linspace(0, 2.4 * np.pi, len(positions))) * 18 + 30
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=x, y=y, mode="lines", line=dict(color="#1f2937", width=2), hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=[x[23]], y=[y[23]], mode="markers", marker=dict(size=16, color="#ef4444", line=dict(color="#ffffff", width=2)), name="Variant"))
    fig.add_trace(go.Scatter(x=[x[30]], y=[y[30]], mode="markers", marker=dict(size=14, color="#14b8a6", line=dict(color="#ffffff", width=2)), name="Reference"))
    fig.update_layout(
        height=330,
        margin=dict(l=10, r=10, t=10, b=10),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
        showlegend=False,
    )
    return fig


def _make_heatmap() -> go.Figure:
    tissues = ["Brain", "Heart", "Liver", "Lung", "Kidney", "Spleen", "Blood", "Skin"]
    samples = ["A", "B", "C", "D"]
    values = np.array([
        [2.1, 1.7, 2.4, 1.5],
        [1.6, 1.9, 2.1, 1.4],
        [3.2, 2.8, 4.0, 2.3],
        [2.8, 2.5, 3.0, 2.7],
        [2.0, 1.8, 2.5, 1.9],
        [1.5, 1.2, 1.8, 1.4],
        [2.6, 2.3, 2.9, 2.8],
        [1.7, 1.5, 2.2, 1.3],
    ])
    fig = go.Figure(data=go.Heatmap(z=values, x=samples, y=tissues, colorscale="BuPu", hovertemplate="Tissue %{y}<br>Sample %{x}<br>Expression: %{z}<extra></extra>"))
    fig.update_layout(height=260, margin=dict(l=10, r=10, t=10, b=10), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def _make_boxplot() -> go.Figure:
    tissues = ["Brain", "Heart", "Liver", "Lung", "Kidney", "Spleen", "Blood", "Skin"]
    arrays = [
        [12.1, 13.3, 14.0, 16.2, 15.0, 13.4, 12.9],
        [9.2, 10.8, 11.4, 10.1, 12.2, 11.8, 10.7],
        [15.4, 16.1, 17.3, 15.9, 18.0, 14.9, 16.8],
        [13.0, 14.2, 14.9, 12.8, 13.9, 12.5, 14.6],
        [8.8, 9.5, 10.0, 11.1, 9.7, 10.4, 9.9],
        [7.4, 8.0, 9.2, 8.9, 8.5, 7.6, 8.8],
        [11.0, 12.0, 12.5, 13.0, 11.8, 12.9, 11.7],
        [9.0, 9.8, 10.7, 9.4, 10.1, 9.2, 10.8],
    ]
    fig = go.Figure()
    for tissue, data in zip(tissues, arrays):
        fig.add_trace(go.Box(y=data, name=tissue, boxpoints=False, line=dict(color="#0f172a"), fillcolor="#8ad1ff", opacity=0.65))
    fig.update_layout(
        height=260,
        margin=dict(l=10, r=10, t=30, b=10),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        showlegend=False,
    )
    return fig


def _make_target_graph() -> go.Figure:
    nodes = [
        ("PTEN", 0.1, 0.7), ("FOXO1", 0.5, 0.8), ("PDCD4", 0.9, 0.7),
        ("TPM1", 0.2, 0.3), ("RECK", 0.8, 0.3), ("BCL2", 0.6, 0.1),
    ]
    edges = [
        ("PTEN", "FOXO1"), ("PTEN", "PDCD4"), ("PDCD4", "RECK"), ("TPM1", "BCL2"), ("FOXO1", "RECK"), ("PDCD4", "BCL2"),
    ]
    fig = go.Figure()
    for name, x, y in nodes:
        fig.add_trace(go.Scatter(x=[x], y=[y], mode="markers+text", text=[name], marker=dict(size=18, color="#14b8a6"), textposition="top center", showlegend=False))
    for source, target in edges:
        xs = [next(x for n, x, _ in nodes if n == source), next(x for n, _, y in nodes if n == target)]
        ys = [next(y for n, _, y in nodes if n == source), next(y for n, x, _ in nodes if n == target)]
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#9ca3af", width=1.5), showlegend=False, hoverinfo="skip"))
    fig.update_layout(
        height=260,
        margin=dict(l=10, r=10, t=10, b=10),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
    )
    return fig
