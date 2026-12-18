"""Altair charts for the Expression module. Inputs are tidy DataFrames from mirscope.expression.

Colours follow tokens.css: 5p/3p arms use --struct-arm-5p/--struct-arm-3p, the
heatmap uses the --sequential-1..6 teal ramp, cells without a DASHR record use
--gray-200 (never a colour of the scale, so "absent" cannot be read as "low").
Every chart has titled axes with units; tooltips show original peak RPM.
Image export (SVG/PNG) comes from each chart's own action menu.
"""

from __future__ import annotations

import altair as alt
import numpy as np
import pandas as pd

from mirscope.expression import TRANSFORM_LOG, Clustering, dendrogram_segments, log2p1

ARM_COLORS = {"5p": "#159a9c", "3p": "#4b35a8", "unknown": "#94a3b8"}
SEQUENTIAL = ["#ccfbf1", "#99f6e4", "#5eead4", "#14b8a6", "#0d9488", "#115e59"]   # --sequential-1..6
MISSING = "#dfe7ee"                                                              # --gray-200
RPM_FMT = ",.2f"


def _value_x(values: pd.Series, log: bool, title: str = "Peak RPM"):
    """x encoding (+ x2 baseline) for bars. Log bars need an explicit positive baseline:
    the decade below the smallest value (bars start there, not at 0)."""
    if not log:
        return alt.X("value:Q", title=title, scale=alt.Scale(zero=True)), None
    lo = 10 ** np.floor(np.log10(max(float(values.min()), 1e-6)))
    hi = 10 ** np.ceil(np.log10(float(values.max()) * 1.05))
    return (alt.X("value:Q", title=f"{title} (log scale)", scale=alt.Scale(type="log", domain=[lo, hi])),
            alt.X2(datum=lo))


def _arm_scale(arms) -> alt.Scale:
    arms = [a for a in ("5p", "3p", "unknown") if a in set(arms)]
    return alt.Scale(domain=arms, range=[ARM_COLORS[a] for a in arms])


def profile_chart(agg: pd.DataFrame, log: bool, color: str = "arm") -> alt.Chart:
    """Horizontal bars: tissues ordered by their highest value; one bar per mature miRNA.

    color="arm" colours by 5p/3p (single precursor); color="mature" by miRNA (comparisons).
    """
    order = agg.groupby("tissue")["value"].max().sort_values(ascending=False).index.tolist()
    n_t = len(order)
    n_m = agg["mature"].nunique()
    x, x2 = _value_x(agg["value"], log)
    enc = {"x2": x2} if x2 is not None else {}
    return alt.Chart(agg).mark_bar(cornerRadiusEnd=3).encode(
        y=alt.Y("tissue:N", sort=order, title=None, axis=alt.Axis(labelLimit=180, labelOverlap=False)),
        x=x, **enc,
        color=(alt.Color("arm:N", scale=_arm_scale(agg["arm"]), title="Mature arm") if color == "arm"
               else alt.Color("mature:N", title="Mature miRNA", scale=alt.Scale(scheme="tableau10"))),
        yOffset=alt.YOffset("mature:N"),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("arm:N", title="Arm"),
                 alt.Tooltip("tissue:N", title="Tissue"), alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT),
                 alt.Tooltip("n_records:Q", title="DASHR records"),
                 alt.Tooltip("rpm_min:Q", title="Lowest record", format=RPM_FMT),
                 alt.Tooltip("rpm_max:Q", title="Highest record", format=RPM_FMT)],
    ).properties(height=max(220, n_t * (14 + 9 * n_m)))


def heatmap_chart(m: pd.DataFrame, title: str = "", select: bool = True, cell: int = 22,
                  value_title: str = TRANSFORM_LOG) -> alt.LayerChart:
    """mature x tissue heatmap. Colour = log2(peak RPM + 1); grey = no DASHR record.

    m: wide matrix (rows = mature names in display order, columns = tissues in order).
    """
    long = m.reset_index().melt(id_vars=m.index.name or "mature", var_name="tissue", value_name="value")
    long = long.rename(columns={m.index.name or "mature": "mature"})
    long["log_value"] = log2p1(long["value"])
    long["status"] = np.where(long["value"].isna(), "No DASHR record", "Detected")
    rows, cols = list(m.index), list(m.columns)
    vmax = float(np.nanmax(long["log_value"])) if long["value"].notna().any() else 1.0
    base = alt.Chart(long).encode(
        x=alt.X("tissue:N", sort=cols, title="Tissue", axis=alt.Axis(labelAngle=-50, labelLimit=140, labelOverlap=False)),
        y=alt.Y("mature:N", sort=rows, title=None, axis=alt.Axis(labelLimit=200, labelOverlap=False)),
    )
    sel = alt.selection_point(name="row", fields=["mature"], on="click", clear="dblclick", empty=False)
    detected = base.transform_filter(alt.datum.status == "Detected").mark_rect(stroke="#ffffff", strokeWidth=1).encode(
        color=alt.Color("log_value:Q", title=value_title,
                        scale=alt.Scale(range=SEQUENTIAL, domain=[0, max(vmax, 1.0)])),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT),
                 alt.Tooltip("log_value:Q", title=value_title, format=".2f")],
        opacity=alt.condition(sel, alt.value(1), alt.value(0.85)) if select else alt.value(1),
    )
    if select:
        detected = detected.add_params(sel)
    missing = base.transform_filter(alt.datum.status != "Detected").mark_rect(
        fill=MISSING, stroke="#ffffff", strokeWidth=1).encode(
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("status:N", title="Value")])
    chart = alt.layer(missing, detected).properties(
        height=alt.Step(cell), width=alt.Step(cell))
    if title:
        chart = chart.properties(title=title)
    return chart


def arm_scatter(both: pd.DataFrame) -> alt.LayerChart:
    """5p vs 3p peak RPM per tissue (log-log) with the y = x line."""
    lo = float(min(both["rpm_5p"].min(), both["rpm_3p"].min())) / 1.5
    hi = float(max(both["rpm_5p"].max(), both["rpm_3p"].max())) * 1.5
    diag = pd.DataFrame({"a": [lo, hi], "b": [lo, hi]})
    scale = alt.Scale(type="log", domain=[lo, hi])
    rule = alt.Chart(diag).mark_line(strokeDash=[5, 4], color="#94a3b8").encode(
        x=alt.X("a:Q", scale=scale), y=alt.Y("b:Q", scale=scale))
    pts = alt.Chart(both).mark_circle(size=90, opacity=0.9, stroke="#ffffff", strokeWidth=1).encode(
        x=alt.X("rpm_5p:Q", scale=scale, title="5p peak RPM (log scale)"),
        y=alt.Y("rpm_3p:Q", scale=scale, title="3p peak RPM (log scale)"),
        color=alt.Color("higher:N", title="In this tissue",
                        scale=alt.Scale(domain=["5p ≥2× higher", "within 2×", "3p ≥2× higher"],
                                        range=[ARM_COLORS["5p"], "#94a3b8", ARM_COLORS["3p"]])),
        tooltip=[alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("mature_5p:N", title="5p arm"), alt.Tooltip("rpm_5p:Q", title="5p peak RPM", format=RPM_FMT),
                 alt.Tooltip("mature_3p:N", title="3p arm"), alt.Tooltip("rpm_3p:Q", title="3p peak RPM", format=RPM_FMT),
                 alt.Tooltip("log2_ratio:Q", title="log2(5p/3p)", format="+.2f")],
    )
    labels = pts.mark_text(align="left", dx=8, dy=-6, fontSize=10, color="#475569").encode(text="tissue:N")
    return alt.layer(rule, pts, labels).properties(height=420).interactive()


def share_chart(sh: pd.DataFrame) -> alt.Chart:
    """Ranked share of a miRNA's summed peak RPM, per tissue (relative expression)."""
    order = sh.sort_values("share", ascending=False)["tissue"].tolist()
    base = alt.Chart(sh).encode(
        y=alt.Y("tissue:N", sort=order, title=None),
        x=alt.X("share:Q", title="Share of summed peak RPM over tissues with a record", axis=alt.Axis(format="%")),
    )
    bars = base.mark_bar(cornerRadiusEnd=3).encode(
        color=alt.Color("arm:N", scale=_arm_scale(sh["arm"]), legend=None),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("share:Q", title="Share", format=".1%"),
                 alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT), alt.Tooltip("rank:Q", title="Rank")])
    text = base.mark_text(align="left", dx=4, fontSize=10, color="#475569").encode(text=alt.Text("share:Q", format=".1%"))
    return alt.layer(bars, text).properties(height=max(200, 20 * len(order)))


def distribution_chart(agg: pd.DataFrame) -> alt.LayerChart:
    """Spread of a miRNA's peak RPM across tissues, per arm: box + every tissue as a point."""
    d = agg.assign(log_value=log2p1(agg["value"]))
    y = alt.Y("mature:N", title=None, axis=alt.Axis(labelLimit=200))
    x = alt.X("log_value:Q", title=f"{TRANSFORM_LOG} across tissues")
    box = alt.Chart(d).mark_boxplot(extent="min-max", size=26, opacity=0.35, median={"color": "#0f172a"}).encode(
        x=x, y=y, color=alt.Color("arm:N", scale=_arm_scale(d["arm"]), title="Arm"))
    pts = alt.Chart(d).mark_circle(size=46, opacity=0.85).encode(
        x=x, y=y, yOffset=alt.YOffset("jitter:Q", scale=alt.Scale(domain=[-1, 1])),
        color=alt.Color("arm:N", scale=_arm_scale(d["arm"]), legend=None),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT)],
    ).transform_calculate(jitter="(random() - 0.5) * 1.2")
    return alt.layer(box, pts).properties(height=max(110, 70 * d["mature"].nunique()))


def ranking_chart(top: pd.DataFrame, log: bool) -> alt.Chart:
    """Top miRNAs of one or more tissues (bars, one per mature x tissue)."""
    order = top.groupby("mature")["value"].max().sort_values(ascending=False).index.tolist()
    x, x2 = _value_x(top["value"], log)
    enc = {"x2": x2} if x2 is not None else {}
    return alt.Chart(top).mark_bar(cornerRadiusEnd=3).encode(
        y=alt.Y("mature:N", sort=order, title=None, axis=alt.Axis(labelLimit=200, labelOverlap=False)),
        x=x, **enc,
        color=alt.Color("tissue:N", title="Tissue", scale=alt.Scale(range=["#0d9488", "#2a78d6", "#c2519e", "#b45309", "#4b35a8", "#64748b"])),
        yOffset=alt.YOffset("tissue:N"),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT), alt.Tooltip("n_records:Q", title="DASHR records")],
    ).properties(height=max(200, len(order) * (12 + 8 * top["tissue"].nunique())))


def clustered_heatmap(m, c: Clustering, zscore: bool) -> alt.HConcatChart:
    """Heatmap ordered by the clustering, with the row dendrogram on the left."""
    rows = [c.rows[i] for i in c.row_order]
    cols = [c.cols[i] for i in c.col_order]
    sub = m.loc[c.rows, c.cols]
    x = log2p1(sub.to_numpy())
    if zscore:
        sd = x.std(axis=1, keepdims=True)
        sd[sd == 0] = 1.0
        x = (x - x.mean(axis=1, keepdims=True)) / sd
    long = pd.DataFrame(x, index=sub.index, columns=sub.columns).reset_index().melt(
        id_vars="mature", var_name="tissue", value_name="score")
    long["value"] = sub.reset_index().melt(id_vars="mature", var_name="tissue", value_name="v")["v"].to_numpy()
    title = "Row z-score of log2(peak RPM + 1)" if zscore else TRANSFORM_LOG
    scale = (alt.Scale(scheme="blueorange", domainMid=0) if zscore else alt.Scale(range=SEQUENTIAL))
    cell = 18
    heat = alt.Chart(long).mark_rect().encode(
        x=alt.X("tissue:N", sort=cols, title="Tissue (clustered)", axis=alt.Axis(labelAngle=-50, labelOverlap=False)),
        y=alt.Y("mature:N", sort=rows, title=None, axis=alt.Axis(labelLimit=200, orient="right", labelOverlap=False)),
        color=alt.Color("score:Q", title=title, scale=scale),
        tooltip=[alt.Tooltip("mature:N", title="Mature miRNA"), alt.Tooltip("tissue:N", title="Tissue"),
                 alt.Tooltip("value:Q", title="Peak RPM", format=RPM_FMT), alt.Tooltip("score:Q", title=title, format=".2f")],
    ).properties(height=alt.Step(cell), width=alt.Step(cell))
    seg = dendrogram_segments(c)
    dendro = alt.Chart(seg).mark_rule(color="#64748b").encode(
        x=alt.X("x:Q", title="1 − r", scale=alt.Scale(reverse=True)), x2="x2:Q",
        y=alt.Y("y:Q", axis=None, scale=alt.Scale(domain=[-0.5, len(rows) - 0.5], reverse=True)), y2="y2:Q",
    ).properties(width=140, height=cell * len(rows))
    return alt.hconcat(dendro, heat, spacing=2).resolve_scale(y="independent")
