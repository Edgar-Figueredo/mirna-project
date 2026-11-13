"""Expression module: DASHR 2.0 tissue expression of mature miRNAs.

Data, aggregation and calculations: mirscope/expression.py. Charts:
mirscope/expression_charts.py. This page only wires controls, views and
downloads. Values are never modified: aggregation is explicit and labelled,
"no DASHR record" is never shown as zero, transformed values are labelled as
such and downloads always carry the original peak RPM.
"""

import pandas as pd
import streamlit as st

from mirscope import data
from mirscope import expression as ex
from mirscope import expression_charts as ch

# ── cached data ───────────────────────────────────────────────────────────────


@st.cache_data(show_spinner="Loading DASHR expression…")
def _records(version: float) -> pd.DataFrame:
    return ex.attach_samples(ex.flag_arm_unresolved(ex.load_records(data.query)))


@st.cache_data(show_spinner=False)
def _mature_precursors(version: float) -> pd.DataFrame:
    return ex.mature_precursors(data.query)


@st.cache_data(show_spinner=False)
def _source_info(version: float) -> dict:
    df = data.query("SELECT file_path, n_rows, loaded_at FROM data_source WHERE name = 'dashr2'")
    return df.iloc[0].to_dict() if not df.empty else {}


VERSION = data.DB_PATH.stat().st_mtime
RECORDS = _records(VERSION)
M2P = _mature_precursors(VERSION)
ALL_TISSUES = sorted(RECORDS["tissue"].unique())
PRECURSORS_WITH_EXPR = sorted(M2P.loc[M2P["mimat_id"].isin(RECORDS["mimat_id"]), "precursor"].unique())


def mimats_of(precursors: list[str]) -> list[str]:
    return M2P.loc[M2P["precursor"].isin(precursors), "mimat_id"].unique().tolist()


def precursor_of(mature: str) -> str | None:
    mm = RECORDS.loc[RECORDS["mature"] == mature, "mimat_id"]
    if mm.empty:
        return None
    p = M2P.loc[M2P["mimat_id"] == mm.iloc[0], "precursor"].sort_values()
    return p.iloc[0] if not p.empty else None


def open_profile(precursor: str) -> None:
    data.select(precursor)


# ── session defaults and reset ────────────────────────────────────────────────
DEFAULTS = {"expr_arm": "Both", "expr_scale": "Log", "expr_agg": "max", "expr_tissues": [], "expr_min": 0.0,
            "expr_unres": False}
for k, v in DEFAULTS.items():
    st.session_state.setdefault(k, v)


def reset_filters() -> None:
    for k, v in DEFAULTS.items():
        st.session_state[k] = v


# ── header ────────────────────────────────────────────────────────────────────
name = data.selected()
pre = data.precursor_row(name)
arms = data.arms_for(name)
st.title(f"Expression: {name}")
ids = f"`{pre['mi_id']}` · {pre['mirbase_name']}" if pre is not None else ""
matures_txt = " · ".join(f"{r.mirbase_name} ({r.arm})" for r in arms.itertuples()) or "no mature arm annotated"
st.markdown(f"{ids}  \n:gray[Mature arms: {matures_txt}]")

with st.container(horizontal=True, vertical_alignment="center"):
    st.caption(
        "Tissue expression from **DASHR 2.0** small-RNA-seq: **peak RPM**, reads per million of a miRNA locus "
        f"in one sample, across {ex.N_DASHR_SAMPLES} samples of {len(ALL_TISSUES)} tissues.",
        width="stretch",
    )
    with st.popover("About the data", icon=":material/info:"):
        src = _source_info(VERSION)
        st.markdown(f"""
**Source.** {ex.SOURCE}. Stored in `data/mirscope.db` (`expression`, {src.get('n_rows', '?'):,} records, loaded {src.get('loaded_at', '?')}).

**Peak RPM.** DASHR `peakRPM`: "Expression (reads per million)" of one sncRNA locus in **one sample**. It is not a tissue average.

**Several values per tissue.** Some tissues have 2–3 DASHR samples, and some mature miRNAs come from several loci. Each tissue value shown is therefore an explicit aggregate of its records (maximum by default, or median), with the number of records in the tooltip.

**No record ≠ zero.** DASHR lists detected peaks only. A tissue without a record is shown in grey as *no DASHR record*, never as 0, and is left empty in downloads.

**DASHR tissue specificity score.** DASHR `tissueSpecificity`, per locus and sample. DASHR documents neither its formula nor its direction, so it is listed in the data tables as provided and not used to rank tissues.

**Relative expression** (computed here). share = value in a tissue ÷ sum of values over the tissues with a record. It shows how the measured expression is distributed, which is not the same as tissue specificity.

**Conservation.** DASHR `consMean0`: "evolutionary conservation of sncRNA loci (phastCons)", per locus, 0–1.

**Tissue codes.** Tissue names are DASHR sample names without the replicate suffix (e.g. `liver1/2/3` → `liver`). `cd` is DASHR sample `cd4plustcell1` (CD4⁺ T cells): the integration step cut the name at the digit 4.

**Arm-unresolved records.** 169 DASHR records of class `mir-5p3pno` (DASHR could not tell 5p from 3p) were given a mature arm by genomic coordinate during integration. They are excluded unless *Include arm-unresolved records* is on, and flagged in downloads (`arm_unresolved`).

**Not shown.** 2,813 DASHR records annotated only at precursor level (class `mir-5p3pno`, no arm) were not loaded into the database and do not appear here.
""")

if arms.empty:
    st.info("This precursor has no mature arm in the database, so DASHR expression cannot be linked to it.",
            icon=":material/info:")
    st.stop()

# ── controls ──────────────────────────────────────────────────────────────────
with st.container(border=True):
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        st.segmented_control("Mature arm", ["Both", "5p", "3p"], key="expr_arm", required=True,
                             help="Restrict every view to the 5p arm, the 3p arm, or both.")
        st.segmented_control("Scale", ["Log", "Linear"], key="expr_scale", required=True,
                             help="Axis scale for peak RPM. Heatmaps always use log2(peak RPM + 1).")
        st.selectbox("Tissue value", list(ex.AGGREGATIONS), key="expr_agg",
                     format_func=lambda k: {"max": "Maximum", "median": "Median"}[k],
                     help="How the DASHR records of one tissue (several samples or loci) become one value.")
        st.number_input("Minimum peak RPM", min_value=0.0, step=1.0, key="expr_min",
                        help="Hide tissue values below this threshold. Hidden values are filtered, not set to zero.")
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        st.multiselect("Tissues", ALL_TISSUES, key="expr_tissues", placeholder="All tissues (type to search)",
                       help="Limit every view to these tissues.", width="stretch")
        st.toggle(f"Include arm-unresolved records ({int(RECORDS['arm_unresolved'].sum())})", key="expr_unres",
                  help="DASHR class mir-5p3pno: DASHR could not tell 5p from 3p for these peaks. During integration they "
                       "were given a mature arm by genomic coordinate. Excluded by default.")
        st.button("Reset filters", icon=":material/restart_alt:", on_click=reset_filters, key="expr_reset")

f = ex.Filters(arms=("5p", "3p") if st.session_state.expr_arm == "Both" else (st.session_state.expr_arm,),
               tissues=tuple(st.session_state.expr_tissues), min_rpm=float(st.session_state.expr_min),
               aggregation=st.session_state.expr_agg, include_unresolved=st.session_state.expr_unres)
LOG = st.session_state.expr_scale == "Log"
TIS_SCOPE = list(f.tissues) or ALL_TISSUES

own_records = ex.filter_records(RECORDS, f, mimats=arms["mimat_id"].tolist())
own = ex.aggregate(own_records, f.aggregation, f.min_rpm)

# ── metrics ───────────────────────────────────────────────────────────────────
with st.container(horizontal=True):
    if own.empty:
        st.metric("Tissues with a record", f"0 / {len(TIS_SCOPE)}", border=True)
    else:
        top = own.loc[own["value"].idxmax()]
        sh = ex.shares(own)
        top_share = sh.loc[sh["share"].idxmax()]
        samples = {s for v in own_records["dashr_sample"].dropna() for s in str(v).split(";")}
        cons = own_records["dashr_conservation"].dropna()
        st.metric("Tissues with a record", f"{own['tissue'].nunique()} / {len(TIS_SCOPE)}", border=True,
                  help="Tissues (within the current filters) where DASHR recorded at least one peak for this precursor's mature arms.")
        st.metric("Highest peak RPM", ex.fmt_rpm(top["value"]), border=True,
                  help=f"{top['mature']} in {top['tissue']} ({f.aggregation} of {int(top['n_records'])} DASHR record(s)). "
                       "Peak RPM = reads per million of the locus in one sample.")
        st.metric("Mature arms with data", f"{own['mature'].nunique()} / {len(arms)}", border=True,
                  help="Mature arms of this precursor that have at least one DASHR record under the current filters.")
        st.metric("DASHR samples", f"{len(samples)} / {ex.N_DASHR_SAMPLES}", border=True,
                  help="Distinct DASHR samples contributing records (recovered from the DASHR loci table).")
        st.metric("Top tissue share", f"{top_share['share']:.0%}", border=True,
                  help=f"{top_share['mature']}: {top_share['tissue']} holds this share of the summed peak RPM over the "
                       "tissues with a record (relative expression; not a specificity index).")
        if not cons.empty:
            rng = f"{cons.min():.2f}" if cons.min() == cons.max() else f"{cons.min():.2f}–{cons.max():.2f}"
            st.metric("Conservation", rng, border=True,
                      help="DASHR consMean0: mean phastCons conservation of the DASHR locus (0–1), as provided by DASHR.")


def no_data(msg: str = "No DASHR record matches the current filters.") -> None:
    st.info(msg, icon=":material/filter_alt_off:")


def downloads(view: str, sheets: dict[str, pd.DataFrame], mirnas: list[str], tissues: list[str],
              transformation: str = "none (original DASHR peak RPM)", key: str = "", extra: dict | None = None) -> None:
    meta = ex.export_metadata(view=view, mirnas=mirnas, tissues=tissues, filters=f,
                              transformation=transformation, extra=extra)
    first = next(iter(sheets.values()))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.download_button("CSV", ex.to_csv_bytes(first, meta), file_name=f"{name}_{key}.csv", mime="text/csv",
                           icon=":material/download:", on_click="ignore", key=f"dl_csv_{key}",
                           help="Table with metadata header lines (# key: value). Original peak RPM.")
        xlsx = ex.to_xlsx_bytes(sheets, meta)
        if xlsx is not None:
            st.download_button("Excel", xlsx, file_name=f"{name}_{key}.xlsx", icon=":material/table_view:",
                               mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                               on_click="ignore", key=f"dl_xlsx_{key}", help="One sheet per table plus a metadata sheet.")
        st.caption("Chart image: use the chart's ⋯ menu (SVG or PNG).", width="stretch")


# ── views ─────────────────────────────────────────────────────────────────────
VIEWS = {
    "profile": ":material/bar_chart: Profile", "heatmap": ":material/grid_on: Heatmap",
    "arms": ":material/compare_arrows: 5p vs 3p", "specificity": ":material/donut_small: Relative expression",
    "distribution": ":material/candlestick_chart: Distribution", "compare": ":material/stacked_line_chart: Compare miRNAs",
    "tissue": ":material/biotech: By tissue", "cluster": ":material/account_tree: Clustering",
    "data": ":material/download: Data",
}
st.session_state.setdefault("expr_view", "profile")
view = st.segmented_control("View", list(VIEWS), format_func=VIEWS.get, key="expr_view", required=True,
                            label_visibility="collapsed")

if view == "profile":
    st.subheader("Expression profile across tissues")
    st.caption(f"One bar per mature arm and tissue; value = {ex.AGGREGATIONS[f.aggregation][0].lower()}{ex.AGGREGATIONS[f.aggregation][1:]}. "
               "Tissues without a DASHR record are not drawn.")
    if own.empty:
        no_data()
    else:
        st.altair_chart(ch.profile_chart(own, LOG))
        table = own.sort_values("value", ascending=False).rename(columns={"value": "peak_rpm"})
        with st.expander("Values"):
            st.dataframe(table, hide_index=True, column_config={
                "peak_rpm": st.column_config.NumberColumn("Peak RPM", format="%.2f"),
                "rpm_min": st.column_config.NumberColumn("Lowest record", format="%.2f"),
                "rpm_max": st.column_config.NumberColumn("Highest record", format="%.2f")})
        downloads("Expression profile", {"profile": table}, own["mature"].unique().tolist(),
                  sorted(own["tissue"].unique()), key="profile")

elif view == "heatmap":
    st.subheader("Heatmap: mature miRNA × tissue")
    st.caption(f"Colour = {ex.TRANSFORM_LOG} of the tissue value; grey = no DASHR record. Rows of one precursor "
               "are adjacent, so 5p and 3p patterns can be compared. Click a row to open its profile.")
    st.session_state.setdefault("expr_set", [name] if name in PRECURSORS_WITH_EXPR else [])
    st.multiselect("Precursors", PRECURSORS_WITH_EXPR, key="expr_set", max_selections=25,
                   placeholder="Add precursors to the heatmap",
                   help="Shared with the Compare view. Up to 25 precursors.")
    sel = st.session_state.expr_set or [name]
    agg = ex.aggregate(ex.filter_records(RECORDS, f, mimats=mimats_of(sel)), f.aggregation, f.min_rpm)
    if agg.empty:
        no_data()
    else:
        order = (agg.merge(M2P, on="mimat_id").groupby("mature")["precursor"].min()
                 .reset_index().sort_values(["precursor", "mature"])["mature"].tolist())
        tissues = [t for t in TIS_SCOPE if t in set(agg["tissue"])]
        m = ex.matrix(agg, rows=order, tissues=tissues)
        ev = st.altair_chart(ch.heatmap_chart(m), on_select="rerun", key="expr_heat", width="content")
        picked = [p.get("mature") for p in (ev.selection.get("row") or [])] if ev else []
        if picked and picked[0]:
            target = precursor_of(picked[0])
            if target and target != name:
                st.button(f"Open the profile of {target}", icon=":material/arrow_forward:",
                          on_click=open_profile, args=(target,))
        out = m.reset_index()
        downloads("Heatmap", {"peak_rpm": out, "log2_rpm_plus_1": m.apply(ex.log2p1).reset_index()},
                  order, tissues, transformation=f"colour only: {ex.TRANSFORM_LOG}; sheet 'peak_rpm' and the CSV keep original values",
                  key="heatmap", extra={"rows": "; ".join(order), "columns": "; ".join(tissues)})

elif view == "arms":
    st.subheader("5p vs 3p")
    st.caption("Each point is a tissue where both arms have a DASHR record (log–log; dashed line = equal peak RPM). "
               "A difference in measured abundance is not, by itself, evidence of functional arm selection.")
    both = ex.arm_comparison(own)
    if both.empty:
        no_data("Both arms need a DASHR record in the same tissue for this comparison "
                f"({own['arm'].nunique() if not own.empty else 0} arm(s) with data under the current filters).")
    else:
        c1, c2, c3 = st.columns(3)
        c1.metric("Tissues with both arms", len(both), border=True)
        c2.metric("5p ≥ 2× higher", int((both["log2_ratio"] > 1).sum()), border=True)
        c3.metric("3p ≥ 2× higher", int((both["log2_ratio"] < -1).sum()), border=True)
        st.altair_chart(ch.arm_scatter(both))
        only5 = sorted(set(own.loc[own["arm"] == "5p", "tissue"]) - set(both["tissue"]))
        only3 = sorted(set(own.loc[own["arm"] == "3p", "tissue"]) - set(both["tissue"]))
        if only5 or only3:
            st.caption(f"Only one arm recorded: 5p only in {', '.join(only5) or '—'}; 3p only in {', '.join(only3) or '—'}.")
        downloads("5p vs 3p", {"arms": both}, arms["mirbase_name"].tolist(), both["tissue"].tolist(), key="arms",
                  transformation="log2_ratio = log2(5p peak RPM / 3p peak RPM); peak RPM columns are original")

elif view == "specificity":
    st.subheader("Relative expression across tissues")
    st.caption("Share of each mature miRNA's summed peak RPM that falls in each tissue, over tissues with a record. "
               "High expression and tissue specificity are different things: a miRNA can be abundant everywhere.")
    if own.empty:
        no_data()
    else:
        sh = ex.shares(own)
        for mat in sh["mature"].unique():
            s = sh[sh["mature"] == mat]
            st.markdown(f"**{mat}** · {len(s)} tissue(s) with a record")
            st.altair_chart(ch.share_chart(s))
        dts = (own_records.groupby(["mature", "tissue"])["dashr_tissue_specificity"]
               .agg(lambda v: "; ".join(f"{x:g}" for x in sorted(set(v)))).reset_index()
               .rename(columns={"dashr_tissue_specificity": "dashr_tissue_specificity_score"}))
        table = sh.merge(dts, on=["mature", "tissue"], how="left").rename(columns={"value": "peak_rpm"})
        with st.expander("Values, including DASHR's own tissue specificity score"):
            st.caption("DASHR's score is listed as provided (one per record). DASHR does not document its formula or "
                       "direction, so it is not used for ranking here.")
            st.dataframe(table, hide_index=True, column_config={
                "share": st.column_config.NumberColumn("Share", format="percent"),
                "peak_rpm": st.column_config.NumberColumn("Peak RPM", format="%.2f")})
        downloads("Relative expression", {"relative_expression": table}, sh["mature"].unique().tolist(),
                  sorted(sh["tissue"].unique()), key="share",
                  transformation="share = tissue value / sum of values over tissues with a record (computed here)")

elif view == "distribution":
    st.subheader("Distribution across tissues")
    st.caption(f"Box = spread of the tissue values of each mature arm ({ex.TRANSFORM_LOG}); every point is one tissue. "
               "Fewer than 5 tissues: read the points, not the box.")
    if own.empty:
        no_data()
    else:
        st.altair_chart(ch.distribution_chart(own))
        summ = own.groupby(["mature", "arm"])["value"].describe()[["count", "min", "25%", "50%", "75%", "max"]].reset_index()
        st.dataframe(summ, hide_index=True, column_config={c: st.column_config.NumberColumn(format="%.2f")
                                                            for c in ["min", "25%", "50%", "75%", "max"]})
        downloads("Distribution", {"summary": summ, "values": own}, own["mature"].unique().tolist(),
                  sorted(own["tissue"].unique()), key="distribution")

elif view == "compare":
    st.subheader("Compare miRNAs")
    st.session_state.setdefault("expr_set", [name] if name in PRECURSORS_WITH_EXPR else [])
    st.multiselect("Precursors to compare", PRECURSORS_WITH_EXPR, key="expr_set", max_selections=25,
                   help="All mature arms of the chosen precursors, with the arm, tissue and value filters above.")
    sel = st.session_state.expr_set
    if len(sel) < 2:
        st.info("Choose at least two precursors to compare.", icon=":material/stacked_line_chart:")
    else:
        agg = ex.aggregate(ex.filter_records(RECORDS, f, mimats=mimats_of(sel)), f.aggregation, f.min_rpm)
        if agg.empty:
            no_data()
        else:
            order = (agg.merge(M2P, on="mimat_id").groupby("mature")["precursor"].min()
                     .reset_index().sort_values(["precursor", "mature"])["mature"].tolist())
            tissues = [t for t in TIS_SCOPE if t in set(agg["tissue"])]
            m = ex.matrix(agg, rows=order, tissues=tissues)
            shared = [t for t in tissues if m[t].notna().all()]
            c1, c2, c3 = st.columns(3)
            c1.metric("Mature miRNAs", len(order), border=True)
            c2.metric("Tissues with any record", len(tissues), border=True)
            c3.metric("Tissues shared by all", len(shared), border=True,
                      help="Tissues where every compared mature miRNA has a DASHR record.")
            st.altair_chart(ch.heatmap_chart(m, select=False), width="content")
            st.markdown("**Profiles** (one bar per mature miRNA and tissue)")
            st.altair_chart(ch.profile_chart(agg, LOG, color="mature"))
            wide = m.reset_index()
            st.dataframe(wide, hide_index=True)
            if shared:
                st.caption(f"Shared tissues: {', '.join(shared)}.")
            downloads("Compare miRNAs", {"peak_rpm_wide": wide, "peak_rpm_long": agg}, order, tissues, key="compare",
                      extra={"precursors": "; ".join(sel), "shared_tissues": "; ".join(shared) or "none"})

elif view == "tissue":
    st.subheader("Explore by tissue")
    st.caption("Which mature miRNAs DASHR recorded in the chosen tissue(s), ranked by peak RPM. "
               "Select a row to open that miRNA's profile.")
    st.session_state.setdefault("expr_bt", [ALL_TISSUES[0]])
    cc = st.columns([3, 1])
    cc[0].multiselect("Tissues", ALL_TISSUES, key="expr_bt", max_selections=6, placeholder="Choose tissues")
    top_n = cc[1].number_input("Top miRNAs per tissue", 5, 100, 20, key="expr_bt_n")
    chosen = st.session_state.expr_bt
    if not chosen:
        st.info("Choose at least one tissue.")
    else:
        sub = ex.filter_records(RECORDS, ex.Filters(f.arms, tuple(chosen), f.min_rpm, f.aggregation))
        agg = ex.aggregate(sub, f.aggregation, f.min_rpm)
        if agg.empty:
            no_data()
        else:
            top = agg.sort_values("value", ascending=False).groupby("tissue").head(int(top_n))
            per = {t: set(agg.loc[agg["tissue"] == t, "mature"]) for t in chosen}
            shared = set.intersection(*per.values()) if per else set()
            cols = st.columns(len(chosen) + (1 if len(chosen) > 1 else 0))
            for c, t in zip(cols, chosen):
                c.metric(f"{t}", f"{len(per[t])} miRNAs", border=True)
            if len(chosen) > 1:
                cols[-1].metric("Shared by all", len(shared), border=True,
                                help="Mature miRNAs with a DASHR record in every chosen tissue.")
            st.altair_chart(ch.ranking_chart(top, LOG))
            wide = ex.matrix(agg, tissues=chosen)
            wide = wide.assign(_max=wide.max(axis=1)).sort_values("_max", ascending=False).drop(columns="_max").reset_index()
            wide.insert(1, "in_all_chosen_tissues", wide["mature"].isin(shared))
            ev = st.dataframe(wide, hide_index=True, on_select="rerun", selection_mode="single-row", key="expr_bt_table",
                              column_config={t: st.column_config.NumberColumn(f"{t} (peak RPM)", format="%.2f") for t in chosen})
            rows = ev.selection.rows if ev else []
            if rows:
                target = precursor_of(wide.iloc[rows[0]]["mature"])
                if target:
                    st.button(f"Open the profile of {target}", icon=":material/arrow_forward:",
                              on_click=open_profile, args=(target,), key="bt_open")
            downloads("By tissue", {"by_tissue": wide, "ranking": top}, [], chosen, key="tissue",
                      extra={"shared_by_all": len(shared)})

elif view == "cluster":
    st.subheader("Clustering of expression profiles")
    st.caption("Hierarchical clustering (average linkage, distance = 1 − Pearson correlation of log2(peak RPM + 1)) "
               "of mature miRNAs and tissues. Only complete cases are used: missing values are never imputed.")
    cc = st.columns([1.3, 1, 1, 1])
    src = cc[0].segmented_control("Rows", ["Broadly detected", "Compare set"], key="expr_cl_src", required=True,
                                  default="Broadly detected",
                                  help="Broadly detected: the mature miRNAs recorded in the most tissues. "
                                       "Compare set: the precursors chosen in Heatmap/Compare.")
    n_rows = cc[1].number_input("Candidate miRNAs", 10, 150, 50, key="expr_cl_n")
    cover = cc[2].slider("Tissue coverage", 0.5, 1.0, 0.9, 0.05, key="expr_cl_cov",
                         help="Keep tissues where at least this fraction of candidate miRNAs has a record; "
                              "then keep only miRNAs with a record in all kept tissues.")
    zscore = cc[3].toggle("Row z-score", value=True, key="expr_cl_z",
                          help="Colour by each miRNA's z-score across tissues (pattern) instead of absolute level.")
    all_agg = ex.aggregate(ex.filter_records(RECORDS, f), f.aggregation, f.min_rpm)
    if src == "Compare set" and st.session_state.get("expr_set"):
        cand = all_agg[all_agg["mimat_id"].isin(mimats_of(st.session_state.expr_set))]
    else:
        breadth = all_agg.groupby("mature")["tissue"].nunique().sort_values(ascending=False)
        cand = all_agg[all_agg["mature"].isin(breadth.head(int(n_rows)).index)]
    m = ex.matrix(cand)
    keep_t = m.columns[m.notna().mean() >= cover].tolist() if not m.empty else []
    m2 = m[keep_t].dropna(axis=0, how="any") if keep_t else m.iloc[0:0]
    cl = ex.cluster(m2) if not m2.empty else None
    if cl is None:
        no_data("Not enough complete data: need at least 3 miRNAs with a record in at least 3 common tissues. "
                "Lower the tissue coverage or add miRNAs.")
    else:
        st.caption(f"{len(cl.rows)} of {m.shape[0]} candidate miRNAs × {len(cl.cols)} of {m.shape[1]} tissues "
                   f"(rows lacking a record in a kept tissue were excluded, not imputed).")
        st.altair_chart(ch.clustered_heatmap(m2, cl, zscore), width="content")
        ordered = m2.iloc[cl.row_order, cl.col_order].reset_index()
        downloads("Clustering", {"peak_rpm_clustered_order": ordered}, list(ordered["mature"]),
                  [m2.columns[i] for i in cl.col_order], key="cluster",
                  transformation=("clustering on log2(peak RPM + 1); colour " + ("row z-score" if zscore else "log2 values")
                                  + "; exported values are original peak RPM"),
                  extra={"clustering": cl.method, "tissue_coverage_threshold": cover})

elif view == "data":
    st.subheader("Data")
    st.caption("Every DASHR record behind this page, one row per record, with its DASHR sample and locus. "
               "Original values; nothing aggregated or transformed.")
    shown = own_records[["mature", "arm", "arm_unresolved", "tissue", "peak_rpm", "dashr_sample", "dashr_locus",
                         "dashr_tissue_specificity", "dashr_conservation", "mimat_id", "record_id"]]
    st.dataframe(shown.sort_values(["mature", "tissue"]), hide_index=True,
                 column_config={"peak_rpm": st.column_config.NumberColumn("Peak RPM", format="%.4f")})
    st.markdown("**This precursor, current filters**")
    downloads("Records (filtered)", {"records": shown}, arms["mirbase_name"].tolist(), TIS_SCOPE, key="records")
    st.markdown("**All DASHR expression records in miRNAScope** (ignores every filter)")
    full = RECORDS[["mature", "arm", "arm_unresolved", "tissue", "peak_rpm", "dashr_sample", "dashr_locus",
                    "dashr_tissue_specificity", "dashr_conservation", "mimat_id", "record_id"]]
    meta_all = ex.export_metadata(view="All records", mirnas=[], tissues=[], filters=ex.Filters(),
                                  extra={"filters": "none (complete table)", "aggregation": "none (one row per DASHR record)"})
    with st.container(horizontal=True):
        st.download_button(f"All records CSV ({len(full):,} rows)", ex.to_csv_bytes(full, meta_all),
                           file_name="mirnascope_dashr_expression_all.csv", mime="text/csv",
                           icon=":material/download:", on_click="ignore", key="dl_all_csv")
        if st.toggle("Prepare Excel version", key="expr_all_xlsx", help="Building the workbook takes a few seconds."):
            st.download_button("All records Excel", ex.to_xlsx_bytes({"records": full}, meta_all),
                               file_name="mirnascope_dashr_expression_all.xlsx", icon=":material/table_view:",
                               mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                               on_click="ignore", key="dl_all_xlsx")
