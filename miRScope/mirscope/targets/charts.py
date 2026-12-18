"""Altair charts for the Targets module (tokens: teal / indigo / amber from tokens.css)."""

from __future__ import annotations

import altair as alt
import numpy as np
import pandas as pd

TEAL, INDIGO, AMBER, SLATE, NAVY = "#159a9c", "#4b35a8", "#b45309", "#64748b", "#0b1f3a"
SOURCE_COLORS = {"TargetScan": TEAL, "miRDB": INDIGO}
EVIDENCE_COLORS = {"Binding-site support (CLIP)": NAVY, "Predicted by 2 sources": TEAL, "Predicted by 1 source": "#99c9c9"}
SEQUENTIAL = ["#ccfbf1", "#99f6e4", "#5eead4", "#14b8a6", "#0d9488", "#115e59"]


def evidence_bar(counts: pd.DataFrame) -> alt.Chart:
    """counts: mature, evidence_level, n."""
    return alt.Chart(counts).mark_bar().encode(
        y=alt.Y("mature:N", title=None),
        x=alt.X("n:Q", title="Target genes", stack="zero"),
        color=alt.Color("evidence_level:N", title="Highest evidence",
                        scale=alt.Scale(domain=list(EVIDENCE_COLORS), range=list(EVIDENCE_COLORS.values()))),
        order=alt.Order("order:Q"),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("evidence_level:N", title="Evidence"),
                 alt.Tooltip("n:Q", title="Genes")],
    ).properties(height=max(60, 34 * counts["mature"].nunique()))


def upset_chart(up: pd.DataFrame, set_names: list[str], set_sizes: dict[str, int]) -> alt.VConcatChart:
    """UpSet: bars = exclusive intersection sizes; dot matrix below = which sets form each one."""
    up = up.head(30).reset_index(drop=True)
    keys = [f"{i:02d}" for i in range(len(up))]
    bars_df = pd.DataFrame({"key": keys, "count": up["count"].to_numpy(), "combination": up["combination"].to_numpy()})
    grid = pd.DataFrame([{"key": k, "set": f"{s} ({set_sizes.get(s, 0):,})", "member": s in combo}
                         for k, combo in zip(keys, up["sets"]) for s in set_names])
    set_order = [f"{s} ({set_sizes.get(s, 0):,})" for s in set_names]
    x = alt.X("key:O", sort=keys, axis=None)
    bars = alt.Chart(bars_df).mark_bar(color=NAVY).encode(
        x=x, y=alt.Y("count:Q", title="Genes (exclusive intersection)"),
        tooltip=[alt.Tooltip("combination:N", title="Sets"), alt.Tooltip("count:Q", title="Genes")])
    labels = alt.Chart(bars_df).mark_text(dy=-6, fontSize=10, color=NAVY).encode(x=x, y="count:Q", text="count:Q")
    top = alt.layer(bars, labels).properties(height=170, width=alt.Step(30))
    y = alt.Y("set:N", sort=set_order, title=None, axis=alt.Axis(labelLimit=220))
    dots = alt.Chart(grid).mark_circle(size=110).encode(
        x=x, y=y, color=alt.condition("datum.member", alt.value(NAVY), alt.value("#dfe7ee")))
    links = alt.Chart(grid).transform_filter("datum.member").mark_line(color=NAVY, strokeWidth=2).encode(x=x, y=y, detail="key:N")
    bottom = alt.layer(links, dots).properties(height=26 * len(set_names), width=alt.Step(30))
    return alt.vconcat(top, bottom, spacing=4)


def score_hist(df: pd.DataFrame, field: str, title: str, color: str, reverse: bool = False) -> alt.Chart:
    return alt.Chart(df).mark_bar(color=color, opacity=0.85).encode(
        x=alt.X(f"{field}:Q", bin=alt.Bin(maxbins=30), title=title, scale=alt.Scale(reverse=reverse)),
        y=alt.Y("count():Q", title="Target genes"),
    ).properties(height=200)


def rank_scatter(shared: pd.DataFrame) -> alt.LayerChart:
    """Within-miRNA percentile ranks of the two sources for genes predicted by both."""
    diag = alt.Chart(pd.DataFrame({"a": [0, 1], "b": [0, 1]})).mark_line(strokeDash=[5, 4], color="#94a3b8").encode(x="a:Q", y="b:Q")
    pts = alt.Chart(shared).mark_circle(size=40, opacity=0.7, color=NAVY).encode(
        x=alt.X("ts_rank_pct:Q", title="TargetScan percentile rank (cumulative weighted context++)", scale=alt.Scale(domain=[0, 1])),
        y=alt.Y("mirdb_rank_pct:Q", title="miRDB percentile rank (score)", scale=alt.Scale(domain=[0, 1])),
        tooltip=[alt.Tooltip("gene_symbol:N", title="Gene"), alt.Tooltip("ts_cumul_wt_ctx:Q", title="TargetScan cum. wt. context++", format=".3f"),
                 alt.Tooltip("mirdb_score:Q", title="miRDB score", format=".1f"),
                 alt.Tooltip("ts_rank_pct:Q", title="TargetScan pct rank", format=".2f"),
                 alt.Tooltip("mirdb_rank_pct:Q", title="miRDB pct rank", format=".2f")])
    return alt.layer(diag, pts).properties(height=360).interactive()


def jaccard_heatmap(m: pd.DataFrame) -> alt.LayerChart:
    long = m.reset_index(names="a").melt(id_vars="a", var_name="b", value_name="jaccard")
    order = list(m.index)
    base = alt.Chart(long).encode(x=alt.X("b:N", sort=order, title=None, axis=alt.Axis(labelAngle=-40, labelOverlap=False)),
                                  y=alt.Y("a:N", sort=order, title=None, axis=alt.Axis(labelOverlap=False)))
    rect = base.mark_rect(stroke="#fff").encode(
        color=alt.Color("jaccard:Q", title="Jaccard index", scale=alt.Scale(range=SEQUENTIAL, domain=[0, 1])),
        tooltip=[alt.Tooltip("a:N", title="miRNA"), alt.Tooltip("b:N", title="miRNA"), alt.Tooltip("jaccard:Q", format=".3f")])
    txt = base.mark_text(fontSize=10).encode(text=alt.Text("jaccard:Q", format=".2f"),
                                             color=alt.condition(alt.datum.jaccard > 0.5, alt.value("#fff"), alt.value(NAVY)))
    return alt.layer(rect, txt).properties(width=alt.Step(48), height=alt.Step(30))


def hubs_chart(h: pd.DataFrame) -> alt.Chart:
    order = h["gene_symbol"].tolist()
    long = h.melt(id_vars=["gene_symbol", "n_mirnas", "mirnas"], value_vars=["n_mirnas_clip", "n_mirnas_both_sources"],
                  var_name="kind", value_name="n")
    base = alt.Chart(h).mark_bar(color="#cbd5e1").encode(
        y=alt.Y("gene_symbol:N", sort=order, title=None, axis=alt.Axis(labelOverlap=False)),
        x=alt.X("n_mirnas:Q", title="Number of selected miRNAs predicted to target the gene"),
        tooltip=[alt.Tooltip("gene_symbol:N", title="Gene"), alt.Tooltip("n_mirnas:Q", title="miRNAs (predicted)"),
                 alt.Tooltip("n_mirnas_both_sources:Q", title="…predicted by both sources"),
                 alt.Tooltip("n_mirnas_clip:Q", title="…with CLIP-supported site"), alt.Tooltip("mirnas:N", title="miRNAs")])
    clip = alt.Chart(h).mark_tick(color=NAVY, thickness=3, size=14).encode(
        y=alt.Y("gene_symbol:N", sort=order), x="n_mirnas_clip:Q")
    return alt.layer(base, clip).properties(height=max(120, 18 * len(order)))


def enrichment_dot(res: pd.DataFrame, top: int = 20) -> alt.Chart:
    d = res.head(top).copy()
    d["neglog10_fdr"] = -np.log10(d["fdr"].clip(lower=1e-300))
    order = d.sort_values("gene_ratio", ascending=False)["term"].tolist()
    return alt.Chart(d).mark_circle(opacity=0.9).encode(
        y=alt.Y("term:N", sort=order, title=None, axis=alt.Axis(labelLimit=380, labelOverlap=False)),
        x=alt.X("gene_ratio:Q", title="Gene ratio (k / n)", axis=alt.Axis(format=".0%")),
        size=alt.Size("k:Q", title="Genes in term (k)", scale=alt.Scale(range=[40, 420])),
        color=alt.Color("neglog10_fdr:Q", title="−log10 FDR (BH)", scale=alt.Scale(range=SEQUENTIAL)),
        tooltip=[alt.Tooltip("term:N", title="Term"), alt.Tooltip("k:Q", title="Genes (k)"), alt.Tooltip("K:Q", title="Term size in universe (K)"),
                 alt.Tooltip("gene_ratio:Q", title="Gene ratio", format=".3f"), alt.Tooltip("bg_ratio:Q", title="Background ratio", format=".3f"),
                 alt.Tooltip("fold:Q", title="Fold enrichment", format=".2f"), alt.Tooltip("p_value:Q", title="p-value", format=".2e"),
                 alt.Tooltip("fdr:Q", title="FDR (BH)", format=".2e")],
    ).properties(height=max(160, 22 * len(d)))


def enrichment_bar(res: pd.DataFrame, top: int = 20) -> alt.Chart:
    d = res.head(top).copy()
    d["neglog10_p"] = -np.log10(d["p_value"].clip(lower=1e-300))
    order = d["term"].tolist()
    return alt.Chart(d).mark_bar(cornerRadiusEnd=3).encode(
        y=alt.Y("term:N", sort=order, title=None, axis=alt.Axis(labelLimit=380, labelOverlap=False)),
        x=alt.X("neglog10_p:Q", title="−log10 p-value"),
        color=alt.condition(alt.datum.fdr < 0.05, alt.value(TEAL), alt.value("#cbd5e1")),
        tooltip=[alt.Tooltip("term:N"), alt.Tooltip("k:Q", title="Genes"), alt.Tooltip("p_value:Q", format=".2e"),
                 alt.Tooltip("fdr:Q", title="FDR (BH)", format=".2e")],
    ).properties(height=max(160, 22 * len(d)))


def priority_components(top: pd.DataFrame, components: dict[str, str]) -> alt.Chart:
    cols = [f"w_{k}" for k in components]
    long = top.melt(id_vars=["gene_symbol", "mature", "priority_index"], value_vars=cols, var_name="component", value_name="contribution")
    long["component"] = long["component"].str.removeprefix("w_")
    order = top["gene_symbol"].astype(str).tolist()
    long["label"] = long["gene_symbol"].astype(str)
    return alt.Chart(long).mark_bar().encode(
        y=alt.Y("label:N", sort=order, title=None, axis=alt.Axis(labelOverlap=False)),
        x=alt.X("contribution:Q", title="Priority index (weighted components; relative, not a probability)", stack="zero"),
        color=alt.Color("component:N", title="Component", scale=alt.Scale(
            domain=list(components), range=[TEAL, INDIGO, NAVY, "#22b5a8", AMBER])),
        tooltip=[alt.Tooltip("label:N", title="Gene"), alt.Tooltip("mature:N", title="miRNA"), alt.Tooltip("component:N"),
                 alt.Tooltip("contribution:Q", format=".3f"), alt.Tooltip("priority_index:Q", format=".3f")],
    ).properties(height=max(160, 20 * len(order)))
