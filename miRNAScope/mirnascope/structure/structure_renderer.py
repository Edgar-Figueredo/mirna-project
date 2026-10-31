"""Structure rendering module — generates interactive SVG graphs from structure data."""

from __future__ import annotations

import plotly.graph_objects as go
from mirnascope.structure.structure_calculator import StructureCoordinates
from typing import Literal


class StructureRenderer:
    """Renders RNA secondary structure as interactive Plotly figures."""

    NUCLEOTIDE_COLORS = {
        "A": "#FF6B6B", "U": "#4ECDC4", "G": "#FFD93D", "C": "#6BCB77", "N": "#95A5A6",
    }

    PAIR_TYPE_COLORS = {
        "GC": "#1E3A8A", "AU": "#7C3AED", "GU": "#F59E0B", "other": "#9CA3AF",
    }

    REGION_COLORS = {
        "seed": "#EF4444", "stem": "#3B82F6", "loop": "#10B981", "unpaired": "#F3F4F6",
    }

    @staticmethod
    def render_structure(
        coords: StructureCoordinates,
        color_mode: Literal["nucleotide", "region", "pair_type"] = "nucleotide",
        title: str = "RNA Secondary Structure",
        height: int = 600,
    ) -> go.Figure:
        """Render structure as interactive Plotly figure."""
        fig = go.Figure()

        backbone_edges = [e for e in coords.edges if e["type"] == "backbone"]
        basepair_edges = [e for e in coords.edges if e["type"] == "basepair"]

        for edge in backbone_edges:
            src_node = coords.nodes[edge["source"]]
            tgt_node = coords.nodes[edge["target"]]
            fig.add_trace(go.Scatter(
                x=[src_node["x"], tgt_node["x"]],
                y=[src_node["y"], tgt_node["y"]],
                mode="lines",
                line=dict(color="#D1D5DB", width=2),
                hoverinfo="skip",
                showlegend=False,
            ))

        for edge in basepair_edges:
            src_node = coords.nodes[edge["source"]]
            tgt_node = coords.nodes[edge["target"]]
            pair_color = StructureRenderer.PAIR_TYPE_COLORS.get(edge.get("pair_type", "other"), "#9CA3AF")
            fig.add_trace(go.Scatter(
                x=[src_node["x"], tgt_node["x"]],
                y=[src_node["y"], tgt_node["y"]],
                mode="lines",
                line=dict(color=pair_color, width=3, dash="dash"),
                hoverinfo="skip",
                showlegend=False,
            ))

        node_colors = []
        node_sizes = []
        for node in coords.nodes:
            if coords.seed_region and coords.seed_region[0] <= node["id"] < coords.seed_region[1]:
                node_colors.append(StructureRenderer.REGION_COLORS["seed"])
                node_sizes.append(12)
            elif node["paired"]:
                if color_mode == "nucleotide":
                    node_colors.append(StructureRenderer.NUCLEOTIDE_COLORS.get(node["nucleotide_type"], "#95A5A6"))
                elif color_mode == "region":
                    node_colors.append(StructureRenderer.REGION_COLORS["stem"])
                else:
                    node_colors.append("#3B82F6")
                node_sizes.append(10)
            else:
                if color_mode == "nucleotide":
                    node_colors.append(StructureRenderer.NUCLEOTIDE_COLORS.get(node["nucleotide_type"], "#95A5A6"))
                elif color_mode == "region":
                    node_colors.append(StructureRenderer.REGION_COLORS["loop"])
                else:
                    node_colors.append("#E5E7EB")
                node_sizes.append(8)

        node_x = [node["x"] for node in coords.nodes]
        node_y = [node["y"] for node in coords.nodes]
        node_labels = [node["label"] for node in coords.nodes]

        fig.add_trace(go.Scatter(
            x=node_x,
            y=node_y,
            mode="markers",
            marker=dict(
                size=node_sizes,
                color=node_colors,
                line=dict(color="white", width=1),
            ),
            text=[f"Pos {i+1}<br>Nuc: {label}" for i, label in enumerate(node_labels)],
            hovertemplate="<b>%{text}</b><extra></extra>",
            showlegend=False,
        ))

        fig.update_layout(
            title=dict(text=title, x=0.5, xanchor="center"),
            showlegend=False,
            hovermode="closest",
            margin=dict(b=0, l=0, r=0, t=40),
            xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            plot_bgcolor="rgba(248, 250, 252, 1)",
            paper_bgcolor="white",
            height=height,
            template="plotly_white",
        )

        fig.update_xaxes(scaleanchor="y", scaleratio=1)
        fig.update_yaxes(scaleanchor="x", scaleratio=1)

        return fig

    @staticmethod
    def render_legend() -> str:
        """Return HTML legend for nucleotides and base-pair types."""
        return """
        <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 16px;">
            <div>
                <h4 style="margin: 0 0 8px; font-size: 0.9rem; font-weight: 700;">Nucleotide Types</h4>
                <div style="font-size: 0.85rem; line-height: 1.6;">
                    <div><span style="display: inline-block; width: 12px; height: 12px; background: #FF6B6B; border-radius: 50%; margin-right: 6px;"></span>Adenine (A)</div>
                    <div><span style="display: inline-block; width: 12px; height: 12px; background: #4ECDC4; border-radius: 50%; margin-right: 6px;"></span>Uracil (U)</div>
                    <div><span style="display: inline-block; width: 12px; height: 12px; background: #FFD93D; border-radius: 50%; margin-right: 6px;"></span>Guanine (G)</div>
                    <div><span style="display: inline-block; width: 12px; height: 12px; background: #6BCB77; border-radius: 50%; margin-right: 6px;"></span>Cytosine (C)</div>
                </div>
            </div>
            <div>
                <h4 style="margin: 0 0 8px; font-size: 0.9rem; font-weight: 700;">Base-Pair Types</h4>
                <div style="font-size: 0.85rem; line-height: 1.6;">
                    <div><span style="display: inline-block; width: 12px; height: 2px; background: #1E3A8A; margin-right: 6px;"></span>GC (Watson-Crick)</div>
                    <div><span style="display: inline-block; width: 12px; height: 2px; background: #7C3AED; margin-right: 6px;"></span>AU (Watson-Crick)</div>
                    <div><span style="display: inline-block; width: 12px; height: 2px; background: #F59E0B; margin-right: 6px;"></span>GU (Wobble)</div>
                </div>
            </div>
        </div>
        """
