"""Targets module: miRNA-mRNA interaction analysis.

Data: mirscope/targets/sources.py (complete TargetScan and miRDB files, CLIP
overlaps, MyGene.info annotations; read-only). Analyses:
mirscope/targets/analysis.py. Charts: mirscope/targets/charts.py. Networks:
mirscope/targets/network.py. This page wires selections, views and downloads.
"""

from datetime import datetime, timezone

import numpy as np
import pandas as pd
import streamlit as st

from mirscope import data
from mirscope import expression as ex
from mirscope.targets import analysis as an
from mirscope.targets import charts as tc
from mirscope.targets import network as nw
from mirscope.targets import sources as src

st.title(f"Targets: {data.selected()}")

if src.missing():
    st.error("Target resources are missing:\n\n" + "\n".join(f"- `{m}`" for m in src.missing()))
    st.stop()


# ── cached data ───────────────────────────────────────────────────────────────
@st.cache_resource(show_spinner="Loading the complete TargetScan and miRDB predictions (first time only)…")
def bundle(version: float) -> dict:
    mat = data.query("SELECT mimat_id, mirbase_name AS mature, arm FROM mature_arm")
    sites = src.load_ts_sites()
    ts_gene = src.ts_gene_level(sites)
    mirdb_gene, cov = src.mirdb_gene_level(src.load_mirdb(), src.load_refseq_map(), dict(zip(mat["mature"], mat["mimat_id"])))
    ann = src.annotation_frame(src.load_annotations())
    pairs = an.build_pairs(ts_gene, mirdb_gene, src.load_clip_pairs(), ann, mat)
    universe_ts = set(sites["gene_symbol"])
    universe_all = universe_ts | set(mirdb_gene["gene_symbol"])
    return {"sites": sites, "pairs": pairs, "ann": ann, "mirdb_cov": cov, "universe_ts": universe_ts,
            "universe_all": universe_all, "annotated": set(ann["gene_symbol"]),
            "ts_mirnas": set(ts_gene["mimat_id"]), "matures": mat}


@st.cache_resource(show_spinner=False)
def term_map(version: float, column: str) -> dict[str, set[str]]:
    return src.term_sets(bundle(version)["ann"], column)


@st.cache_data(show_spinner="Testing terms…", max_entries=64)
def run_enrichment(version: float, genes: tuple, universe: tuple, column: str, min_size: int, max_size: int):
    return an.enrich(set(genes), set(universe), term_map(version, column), min_size, max_size)


VERSION = data.DB_PATH.stat().st_mtime + src.TS_SITES.stat().st_mtime
B = bundle(VERSION)
PAIRS: pd.DataFrame = B["pairs"]
ANN: pd.DataFrame = B["ann"]
MATURES_WITH_TARGETS = sorted(PAIRS["mature"].dropna().astype(str).unique())
ONTOLOGIES = {"go_bp": "GO Biological Process", "go_mf": "GO Molecular Function", "go_cc": "GO Cellular Component",
              "kegg": "KEGG pathways", "reactome": "Reactome pathways"}


def pairs_for(matures: list[str]) -> pd.DataFrame:
    return PAIRS[PAIRS["mature"].isin(matures)]


def export_meta(view: str, matures: list[str], extra: dict | None = None) -> dict:
    m = {"module": "miRNAScope Targets", "view": view, "exported_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
         "mirnas": "; ".join(matures) or "none"}
    for s in src.source_info():
        m[f"source: {s.name}"] = f"{s.version}; {s.path} (modified {s.modified}); {s.note}"
    m["filters"] = filters_text()
    m["evidence_vocabulary"] = ("Predicted = TargetScan and/or miRDB; Binding-site support = TargetScan site overlapping a CLIP peak; "
                                "Validated interaction = " + an.VALIDATED_NOTE)
    m["identifiers"] = "gene_symbol (HGNC, as given by the sources), ensembl_gene (TargetScan), entrez_id (MyGene.info cache), mimat_id (miRBase)"
    if extra:
        m.update(extra)
    return m


def downloads(view: str, sheets: dict[str, pd.DataFrame], matures: list[str], key: str, extra: dict | None = None,
              gene_list: list[str] | None = None) -> None:
    meta = export_meta(view, matures, extra)
    first = next(iter(sheets.values()))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.download_button("CSV", ex.to_csv_bytes(first, meta), file_name=f"targets_{key}.csv", mime="text/csv",
                           icon=":material/download:", on_click="ignore", key=f"tdl_csv_{key}")
        x = ex.to_xlsx_bytes(sheets, meta)
        if x is not None:
            st.download_button("Excel", x, file_name=f"targets_{key}.xlsx", icon=":material/table_view:", on_click="ignore",
                               mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet", key=f"tdl_xlsx_{key}")
        if gene_list is not None:
            st.download_button(f"Gene list ({len(gene_list)})", "\n".join(gene_list), file_name=f"targets_{key}_genes.txt",
                               icon=":material/list:", on_click="ignore", key=f"tdl_genes_{key}", help="One HGNC symbol per line.")
        st.caption("Charts: use the chart's ⋯ menu for SVG or PNG.", width="stretch")


# ── selection and filters ─────────────────────────────────────────────────────
precursor = data.selected()
own_arms = data.arms_for(precursor)["mirbase_name"].tolist()
default_set = [m for m in own_arms if m in MATURES_WITH_TARGETS]
if st.session_state.get("_tg_precursor") != precursor:          # new precursor -> reset the set to its arms
    st.session_state["tg_set"] = default_set
    st.session_state["_tg_precursor"] = precursor
st.session_state.setdefault("tg_set", default_set)

st.caption("Predicted miRNA–mRNA interactions from **TargetScan** (conserved families, MANE 3′UTRs) and **miRDB v6.0**, "
           "with CLIP-overlapping sites and MyGene.info annotations. *Predicted*, *binding-site support* and *validated* "
           "are different levels of evidence and are never used as synonyms.")

with st.container(border=True):
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        st.multiselect("Mature miRNAs", MATURES_WITH_TARGETS, key="tg_set", max_selections=12, width="stretch",
                       placeholder="Choose mature miRNAs (any precursor)",
                       help="Defaults to the arms of the precursor selected in the sidebar. Comparison, network and "
                            "convergence views use all of them; single-miRNA views use the focus miRNA.")
        sel = st.session_state.tg_set
        st.selectbox("Focus miRNA", sel or ["—"], key="tg_focus", help="Used by the single-miRNA views.")
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        st.pills("Sources", ["TargetScan", "miRDB"], selection_mode="multi", default=["TargetScan", "miRDB"], key="tg_src",
                 help="Keep targets predicted by at least one of the chosen sources.")
        st.segmented_control("Minimum sources", [1, 2], default=1, key="tg_min", required=True,
                             help="2 = predicted by both TargetScan and miRDB.")
        st.toggle("Binding-site support only", key="tg_clip",
                  help="Only pairs with a TargetScan site overlapping a CLIP peak (binding evidence, not functional validation).")
        st.text_input("Gene search", key="tg_gene", placeholder="e.g. PTEN, PDCD4", help="Filter tables by gene symbol (substring).")

FOCUS = st.session_state.get("tg_focus") if sel else None
SRC = tuple(st.session_state.tg_src or ())


def filters_text() -> str:
    return (f"sources={'+'.join(SRC) or 'none'}; min_sources={st.session_state.tg_min}; "
            f"binding_site_support_only={st.session_state.tg_clip}; gene_search='{st.session_state.tg_gene}'")


def apply_filters(df: pd.DataFrame, gene_search: bool = True) -> pd.DataFrame:
    keep = pd.Series(False, index=df.index)
    if "TargetScan" in SRC:
        keep |= df["in_targetscan"]
    if "miRDB" in SRC:
        keep |= df["in_mirdb"]
    d = df[keep & (df["n_sources"] >= st.session_state.tg_min)]
    if st.session_state.tg_clip:
        d = d[d["clip_supported"]]
    q = st.session_state.tg_gene.strip()
    if gene_search and q:
        d = d[d["gene_symbol"].astype(str).str.contains(q, case=False, regex=False)]
    return d


if not sel:
    st.info("None of this precursor's mature arms has a TargetScan or miRDB prediction. Choose mature miRNAs above.",
            icon=":material/info:")
    st.stop()

VIEWS = {"overview": ":material/dashboard: Overview", "prediction": ":material/table_chart: Prediction",
         "comparison": ":material/join_inner: Comparison & convergence", "enrichment": ":material/insights: Enrichment",
         "pathways": ":material/route: Pathways", "network": ":material/hub: Network",
         "priority": ":material/sort: Prioritization", "evidence": ":material/verified: Evidence",
         "context": ":material/science: Expression & variants", "export": ":material/download: Export"}
st.session_state.setdefault("tg_view", "overview")
view = st.segmented_control("Section", list(VIEWS), format_func=VIEWS.get, key="tg_view", required=True,
                            label_visibility="collapsed")

focus_all = pairs_for([FOCUS])
focus = apply_filters(focus_all)
TABLE_COLS = ["gene_symbol", "ensembl_gene", "entrez_id", "gene_name", "mature", "arm", "in_targetscan", "in_mirdb", "n_sources",
              "ts_best_site", "ts_n_sites", "ts_cumul_wt_ctx", "ts_aggregate_pct", "mirdb_score", "mirdb_best_refseq",
              "clip_supported", "clip_sites", "evidence_level", "validated_interaction", "annotated"]
COLCFG = {
    "in_targetscan": st.column_config.CheckboxColumn("TargetScan"), "in_mirdb": st.column_config.CheckboxColumn("miRDB"),
    "clip_supported": st.column_config.CheckboxColumn("CLIP site", help="A TargetScan site of this pair overlaps a CLIP peak."),
    "ts_cumul_wt_ctx": st.column_config.NumberColumn("TS cum. wt. context++", format="%.3f",
                                                     help="TargetScan cumulative weighted context++ (more negative = stronger predicted repression)."),
    "ts_aggregate_pct": st.column_config.NumberColumn("TS aggregate P_CT", format="%.2f"),
    "mirdb_score": st.column_config.NumberColumn("miRDB score", format="%.1f", help="miRDB v6.0 target score (50–100)."),
    "n_sources": st.column_config.NumberColumn("Sources"),
}

# ── views ─────────────────────────────────────────────────────────────────────
if view == "overview":
    st.subheader(f"Target overview · {FOCUS}")
    in_ts = FOCUS and focus_all["in_targetscan"].any()
    s = an.source_sets(focus)
    both, ts_only, md_only = s["TargetScan"] & s["miRDB"], s["TargetScan"] - s["miRDB"], s["miRDB"] - s["TargetScan"]
    genes = set(focus["gene_symbol"].astype(str))
    ann_genes = genes & B["annotated"]
    paths = ANN[ANN["gene_symbol"].isin(ann_genes)]
    n_paths = len({t for col in ("kegg", "reactome") for v in paths[col] for t in str(v).split(";") if t.strip()})
    with st.container(horizontal=True):
        st.metric("Predicted targets", f"{len(genes):,}", border=True,
                  help="Genes predicted by at least one selected source (after filters).")
        st.metric("Shared by both sources", f"{len(both):,}", border=True, help="Predicted by TargetScan AND miRDB.")
        st.metric("TargetScan only", f"{len(ts_only):,}", border=True)
        st.metric("miRDB only", f"{len(md_only):,}", border=True)
        st.metric("Binding-site support", f"{int(focus['clip_supported'].sum()):,}", border=True,
                  help="Pairs with a TargetScan site overlapping a CLIP peak. Binding evidence, not functional validation.")
        st.metric("Validated interactions", "n/a", border=True, help=an.VALIDATED_NOTE)
        st.metric("Annotated genes", f"{len(ann_genes):,}", f"{len(ann_genes) / max(len(genes), 1):.0%} of targets",
                  delta_color="off", border=True, help="Genes with a MyGene.info annotation in the project cache.")
        st.metric("Pathways (KEGG + Reactome)", f"{n_paths:,}", border=True,
                  help="Distinct KEGG and Reactome pathways annotated to the annotated targets (association, not enrichment).")
    if not in_ts:
        st.warning(f"{FOCUS} has no TargetScan prediction: the TargetScan file covers conserved miRNA families only "
                   "(321 mature miRNAs). Only miRDB predictions are shown.", icon=":material/info:")
    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**TargetScan score distribution**")
        d = focus[focus["in_targetscan"]]
        if d.empty:
            st.caption("No TargetScan prediction.")
        else:
            st.altair_chart(tc.score_hist(d, "ts_cumul_wt_ctx", "Cumulative weighted context++ (more negative = stronger)", tc.TEAL, reverse=True))
    with c2:
        st.markdown("**miRDB score distribution**")
        d = focus[focus["in_mirdb"]]
        if d.empty:
            st.caption("No miRDB prediction.")
        else:
            st.altair_chart(tc.score_hist(d, "mirdb_score", "miRDB score (50–100, higher = more confident)", tc.INDIGO))
    cov = B["mirdb_cov"]
    st.caption(f"Scores are shown on their own scales; they are not interchangeable. miRDB coverage note: "
               f"{cov['pairs_mapped_symbol'] / cov['pairs']:.0%} of miRDB human pairs ({cov['refseq_mapped']:,} of "
               f"{cov['refseq']:,} RefSeq transcripts) map to a gene symbol in the project cache; unmapped pairs are not shown.")

elif view == "prediction":
    st.subheader(f"Target prediction · {FOCUS}")
    s = an.source_sets(apply_filters(focus_all, gene_search=False))
    sizes = {k: len(v) for k, v in s.items() if k in SRC}
    if len(sizes) == 2:
        up = an.upset({k: s[k] for k in sizes})
        st.markdown("**Source overlap** (UpSet: exclusive intersections)")
        st.altair_chart(tc.upset_chart(up, list(sizes), sizes), width="content")
        shared = focus[(focus["in_targetscan"]) & (focus["in_mirdb"])]
        if len(shared) >= 5:
            rho = shared[["ts_rank_pct", "mirdb_rank_pct"]].corr(method="spearman").iloc[0, 1]
            st.markdown(f"**Score comparison** for the {len(shared)} genes predicted by both (within-miRNA percentile ranks; "
                        f"Spearman ρ = {rho:.2f})")
            st.caption("Raw scores have different scales and meanings (context++ is a predicted log-fold repression; miRDB is a "
                       "machine-learning score), so they are compared through their ranks within this miRNA only.")
            st.altair_chart(tc.rank_scatter(shared))
    else:
        st.info("Select both sources to compare them.")
    st.markdown("**Ranked targets**")
    order = st.segmented_control("Rank by", ["TargetScan", "miRDB", "Sources"], default="TargetScan", key="tg_rank", required=True)
    key = {"TargetScan": ["ts_rank_pct"], "miRDB": ["mirdb_rank_pct"], "Sources": ["n_sources", "clip_supported", "ts_rank_pct"]}[order]
    table = focus.sort_values(key, ascending=False)[TABLE_COLS]
    ev = st.dataframe(table, hide_index=True, column_config=COLCFG, on_select="rerun", selection_mode="multi-row",
                      key="tg_pred_table", height=420)
    rows = ev.selection.rows if ev else []
    if rows:
        chosen = table.iloc[rows]
        st.markdown(f"**Selected genes ({len(chosen)})**")
        detail = an.with_annotations(chosen, ANN)
        for r in detail.head(5).itertuples():
            others = PAIRS[PAIRS["gene_symbol"] == r.gene_symbol]
            with st.expander(f"{r.gene_symbol} — {r.gene_name or 'no annotation in cache'}"):
                st.markdown(f"Ensembl `{r.ensembl_gene}` · Entrez `{r.entrez_id}` · evidence: **{r.evidence_level}** · "
                            f"predicted for {others['mature'].nunique()} mature miRNAs in total")
                for col, lbl in (("go_bp", "GO BP"), ("go_mf", "GO MF"), ("go_cc", "GO CC"), ("kegg", "KEGG"), ("reactome", "Reactome")):
                    terms = sorted({t for t in str(getattr(r, col) or "").split(";") if t and t != "nan"})
                    st.markdown(f"*{lbl}:* " + ("; ".join(terms[:12]) + (" …" if len(terms) > 12 else "") if terms else "—"))
    downloads("Target prediction", {"targets": table, "selected": table.iloc[rows] if rows else table.head(0)}, [FOCUS],
              key="prediction", gene_list=sorted(table["gene_symbol"].astype(str).unique()))

elif view == "comparison":
    st.subheader("Target comparison and convergent regulation")
    if len(sel) < 2:
        st.info("Choose at least two mature miRNAs above to compare their targets.", icon=":material/join_inner:")
    else:
        multi = apply_filters(pairs_for(sel), gene_search=False)
        sets = {m: set(multi.loc[multi["mature"] == m, "gene_symbol"].astype(str)) for m in sel}
        c1, c2 = st.columns([1, 1.2])
        with c1:
            st.markdown("**Target overlap (Jaccard index)**")
            jm = an.jaccard(sets)
            st.altair_chart(tc.jaccard_heatmap(jm), width="content")
            if len(sel) >= 3:
                order, _ = ex.average_linkage(1 - jm.to_numpy())
                st.caption("miRNA grouping by shared targets (average linkage on 1 − Jaccard): "
                           + " → ".join(jm.index[i] for i in order))
        with c2:
            st.markdown("**Exclusive intersections** (UpSet)")
            up = an.upset(sets)
            st.altair_chart(tc.upset_chart(up, sel, {k: len(v) for k, v in sets.items()}), width="content")
        st.markdown("**Convergent targets (hubs)**: genes predicted for several of the selected miRNAs")
        st.caption("Bars = number of selected miRNAs with a prediction for the gene; dark tick = how many of those pairs have "
                   "binding-site support. Predicted convergence is not demonstrated co-regulation.")
        h = an.hubs(multi)
        h = h[h["n_mirnas"] >= 2]
        if h.empty:
            st.info("No gene is predicted for two or more of the selected miRNAs under the current filters.")
        else:
            min_k = st.slider("Minimum miRNAs per gene", 2, len(sel), 2, key="tg_hub_k") if len(sel) > 2 else 2
            hh = h[h["n_mirnas"] >= min_k]
            st.altair_chart(tc.hubs_chart(hh.head(40)))
            st.dataframe(hh, hide_index=True, height=300)
            st.session_state["tg_shared_genes"] = hh["gene_symbol"].tolist()
            st.caption(f"{len(hh)} genes are available as the *shared genes* query in Enrichment and Pathways.")
            downloads("Comparison", {"hubs": hh, "upset": up.drop(columns="sets"), "jaccard": jm.reset_index(names="mirna")}, sel,
                      key="comparison", gene_list=hh["gene_symbol"].tolist(), extra={"min_mirnas_per_gene": min_k})


def enrichment_controls(prefix: str, default_onto: str) -> tuple[set[str], str, set[str], str, int, int, float]:
    c = st.columns([1.3, 1.2, 1.4])
    query_opts = ["Focus miRNA targets", "Union of selected miRNAs", "Shared genes (Comparison)", "Custom list"]
    q = c[0].selectbox("Query genes", query_opts, key=f"{prefix}_q")
    onto = c[1].selectbox("Annotation", list(ONTOLOGIES), format_func=ONTOLOGIES.get,
                          index=list(ONTOLOGIES).index(default_onto), key=f"{prefix}_onto")
    uni = c[2].selectbox("Background (universe)", ["TargetScan genes", "TargetScan ∪ miRDB genes", "Custom list"], key=f"{prefix}_u",
                         help="Genes that could have been selected. Always intersected with the genes annotated in the chosen ontology.")
    if q == "Focus miRNA targets":
        genes = set(focus["gene_symbol"].astype(str))
    elif q == "Union of selected miRNAs":
        genes = set(apply_filters(pairs_for(sel))["gene_symbol"].astype(str))
    elif q == "Shared genes (Comparison)":
        genes = set(st.session_state.get("tg_shared_genes", []))
    else:
        genes = {g.strip() for g in st.text_area("Query gene symbols", key=f"{prefix}_qtxt", height=90).replace(",", "\n").splitlines() if g.strip()}
    if uni == "TargetScan genes":
        universe = B["universe_ts"]
    elif uni == "TargetScan ∪ miRDB genes":
        universe = B["universe_all"]
    else:
        universe = {g.strip() for g in st.text_area("Universe gene symbols", key=f"{prefix}_utxt", height=90).replace(",", "\n").splitlines() if g.strip()}
    c2 = st.columns(3)
    mn = c2[0].number_input("Min term size", 2, 200, 5, key=f"{prefix}_min")
    mx = c2[1].number_input("Max term size", 20, 5000, 500, key=f"{prefix}_max")
    fdr = c2[2].select_slider("FDR threshold", [0.01, 0.05, 0.1, 0.25], value=0.05, key=f"{prefix}_fdr")
    return genes, onto, universe, uni, int(mn), int(mx), float(fdr)


def enrichment_view(prefix: str, title: str, default_onto: str) -> None:
    st.subheader(title)
    st.caption("Over-representation analysis: one-sided hypergeometric test per term; Benjamini–Hochberg FDR over all tested terms. "
               "Query and term genes are restricted to the background universe, itself restricted to genes annotated in the ontology.")
    genes, onto, universe0, uni_label, mn, mx, fdr = enrichment_controls(prefix, default_onto)
    terms = term_map(VERSION, onto)
    annotated_onto = set().union(*terms.values()) if terms else set()
    universe = universe0 & annotated_onto
    cov_q = len(genes & annotated_onto) / max(len(genes), 1)
    cov_u = len(universe0 & annotated_onto) / max(len(universe0), 1)
    with st.container(horizontal=True):
        st.metric("Query genes", f"{len(genes):,}", border=True)
        st.metric("Query annotated", f"{cov_q:.0%}", border=True, help=f"Fraction of the query annotated in {ONTOLOGIES[onto]}.")
        st.metric("Universe", f"{len(universe):,}", border=True, help=f"{uni_label} ∩ annotated in {ONTOLOGIES[onto]}.")
        st.metric("Universe annotated", f"{cov_u:.0%}", border=True)
    st.warning("**Provisional.** The annotation cache (MyGene.info) was built only for genes that appeared in a top-20 target list, "
               f"so it covers {cov_u:.0%} of this background and over-represents frequently targeted genes. Results are internally "
               "consistent (query and universe restricted to annotated genes) but should be confirmed after completing the "
               "annotation with `scripts/fetch_target_annotations.py`.", icon=":material/warning:")
    if len(genes & universe) < 5:
        st.info("Fewer than 5 query genes are in the annotated universe; nothing to test.")
        return
    res, info = run_enrichment(VERSION, tuple(sorted(genes)), tuple(sorted(universe)), onto, mn, mx)
    sig = res[res["fdr"] <= fdr]
    st.caption(f"{info['terms_tested']:,} terms tested ({info['term_size_range']}); {len(sig)} with FDR ≤ {fdr}. "
               f"Gene ratio = k/n (query genes in term / query genes in universe).")
    if res.empty:
        st.info("No term in the size range.")
        return
    show = sig if not sig.empty else res
    if sig.empty:
        st.caption("No term passes the FDR threshold; the most significant terms are shown for inspection only.")
    kind = st.segmented_control("Plot", ["Dot plot", "Bar plot", "Gene–concept network"], default="Dot plot", key=f"{prefix}_plot", required=True)
    if kind == "Dot plot":
        st.altair_chart(tc.enrichment_dot(show))
    elif kind == "Bar plot":
        st.altair_chart(tc.enrichment_bar(show))
    else:
        top = show.head(8)
        edges = pd.DataFrame([{"source": t, "target": g, "evidence_level": "Predicted by 2 sources", "n_sources": 1,
                               "in_targetscan": False, "in_mirdb": False, "clip_supported": False}
                              for t, gs in zip(top["term"], top["genes"]) for g in gs.split(";") if g])
        if edges.empty:
            st.info("No genes to draw.")
        else:
            deg = edges.groupby("target").size()
            nodes = pd.concat([pd.DataFrame({"id": top["term"], "kind": "term", "degree": top["k"]}),
                               pd.DataFrame({"id": deg.index, "kind": np.where(deg.values > 1, "hub", "gene"), "degree": deg.values})])
            pos = nw.layout(nodes, edges)
            info_txt = {t: f"k = {k}, FDR = {f:.2e}" for t, k, f in zip(top["term"], top["k"], top["fdr"])}
            st.iframe(nw.viewer_html(nodes, edges, pos, 520, info_txt, [("border-top:3px solid #b45309", "term"),
                                     ("border-top:3px solid #0f766e", "gene in ≥2 terms")], f"gene_concept_{onto}"), height=600)
    st.dataframe(show, hide_index=True, height=360, column_config={
        "p_value": st.column_config.NumberColumn("p-value", format="%.2e"), "fdr": st.column_config.NumberColumn("FDR (BH)", format="%.2e"),
        "gene_ratio": st.column_config.NumberColumn("Gene ratio", format="%.3f"), "fold": st.column_config.NumberColumn("Fold", format="%.2f")})
    downloads(title, {"enrichment": res, "significant": sig}, sel, key=f"{prefix}_{onto}",
              extra={"ontology": ONTOLOGIES[onto], "method": info["method"], "universe": f"{uni_label} ∩ annotated ({len(universe)} genes)",
                     "query": f"{len(genes)} genes ({len(genes & universe)} in universe)", "term_size": info["term_size_range"],
                     "fdr_threshold": fdr, "annotation_coverage_of_universe": f"{cov_u:.1%}",
                     "status": "provisional: partial annotation cache"})


if view == "enrichment":
    enrichment_view("en", "Functional enrichment", "go_bp")

elif view == "pathways":
    enrichment_view("pw", "Pathway analysis", "kegg")
    st.markdown("**Pathway coverage of the selected miRNAs**")
    st.caption("Number of predicted targets (current filters) of each selected miRNA in each of the most represented pathways. "
               "Association counts, not enrichment.")
    onto = st.session_state.get("pw_onto", "kegg")
    terms = term_map(VERSION, onto)
    multi = apply_filters(pairs_for(sel), gene_search=False)
    rows = []
    for m in sel:
        g = set(multi.loc[multi["mature"] == m, "gene_symbol"].astype(str))
        for t, members in terms.items():
            k = len(g & members)
            if k:
                rows.append({"mature": m, "pathway": t, "targets": k})
    cov = pd.DataFrame(rows)
    if not cov.empty:
        top_paths = cov.groupby("pathway")["targets"].sum().nlargest(20).index
        mat = cov[cov["pathway"].isin(top_paths)].pivot_table(index="pathway", columns="mature", values="targets", fill_value=0)
        st.dataframe(mat.loc[top_paths], height=420)

elif view == "network":
    st.subheader("miRNA–target network")
    st.caption("Bipartite network of the selected miRNAs (squares) and their top targets (circles; darker = targeted by several "
               "miRNAs). Edge style encodes evidence: thick = binding-site support, solid = both sources, dashed = one source. "
               "Click a node to highlight its connections; search to find a gene.")
    c = st.columns(4)
    per = c[0].number_input("Top genes per miRNA", 5, 150, 25, key="tg_net_n")
    lay = c[1].segmented_control("Layout", ["force", "bipartite"], default="force", key="tg_net_layout", required=True)
    rank = c[2].segmented_control("Keep top by", ["Sources", "TargetScan", "miRDB"], default="Sources", key="tg_net_rank", required=True)
    only_shared = c[3].toggle("Only genes shared by ≥2 miRNAs", key="tg_net_shared")
    base = apply_filters(pairs_for(sel), gene_search=False).copy()
    # "Sources": number of sources, then binding-site support, then the best within-miRNA percentile of any
    # source (so miRNAs predicted by one source only are not cut alphabetically)
    best_pct = base[["ts_rank_pct", "mirdb_rank_pct"]].max(axis=1).fillna(0)
    base["priority_index"] = {"Sources": base["n_sources"] * 10 + base["clip_supported"] * 5 + best_pct,
                              "TargetScan": base["ts_rank_pct"].fillna(0), "miRDB": base["mirdb_rank_pct"].fillna(0)}[rank]
    if only_shared:
        counts = base.groupby("gene_symbol", observed=True)["mature"].nunique()
        base = base[base["gene_symbol"].isin(counts[counts >= 2].index)]
    nodes, edges = nw.build_graph(base, int(per), st.session_state.tg_min, st.session_state.tg_clip, SRC)
    if edges.empty:
        st.info("No interaction passes the current filters.")
    else:
        if len(edges) > 1500:
            st.warning(f"{len(edges)} edges: the network is dense. Lower 'Top genes per miRNA' or require 2 sources.")
        pos = nw.layout(nodes, edges, lay)
        info_txt = {}
        for g, dfg in edges.groupby("target"):
            info_txt[g] = "; ".join(f"{s} ({e})" for s, e in zip(dfg["source"], dfg["evidence_level"]))
        for m, dfm in edges.groupby("source"):
            info_txt[m] = f"{len(dfm)} targets shown · {int(dfm['clip_supported'].sum())} with binding-site support"
        legend = [("border-top:3px solid #64748b", "binding-site support (CLIP)"), ("border-top:2px solid #94a3b8", "both sources"),
                  ("border-top:1px dashed #94a3b8", "one source"), ("border-top:8px solid #4b35a8", "miRNA"),
                  ("border-top:8px solid #0f766e", "gene shared by ≥2 miRNAs")]
        st.iframe(nw.viewer_html(nodes, edges, pos, 620, info_txt, legend, "mirna_target_network"), height=700)
        st.caption(f"{(nodes['kind'] == 'mirna').sum()} miRNAs · {(nodes['kind'] != 'mirna').sum()} genes · {len(edges)} interactions.")
        meta = export_meta("Network", sel, {"top_genes_per_mirna": per, "ranking": rank, "layout": lay})
        with st.container(horizontal=True):
            st.download_button("GraphML", nw.to_graphml(nodes, edges, meta), file_name="mirna_target_network.graphml",
                               mime="application/xml", icon=":material/hub:", on_click="ignore", key="tdl_graphml",
                               help="Opens in Cytoscape, Gephi or yEd.")
            st.download_button("Edges CSV", ex.to_csv_bytes(edges, meta), file_name="mirna_target_network_edges.csv",
                               mime="text/csv", icon=":material/download:", on_click="ignore", key="tdl_edges")
            st.download_button("Nodes CSV", ex.to_csv_bytes(nodes, meta), file_name="mirna_target_network_nodes.csv",
                               mime="text/csv", icon=":material/download:", on_click="ignore", key="tdl_nodes")

elif view == "priority":
    st.subheader("Target prioritization")
    st.caption("A transparent, relative ranking to choose candidates for follow-up. It is a weighted mean of documented components "
               "in [0, 1], not a probability of interaction and not evidence of regulation.")
    with st.expander("Components and how they are combined", expanded=False):
        for k, v in an.PRIORITY_COMPONENTS.items():
            st.markdown(f"- **{k}** — {v}")
        st.markdown("priority = Σ wᵢ·cᵢ / Σ wᵢ. Agreement between algorithms is reflected by the two per-source strengths; there is "
                    "no separate 'number of sources' term, to avoid counting the same predictions twice. Conservation comes from "
                    "TargetScan (aggregate P_CT), which is distinct from its context++ score.")
    w = {}
    cols = st.columns(5)
    defaults = {"ts_strength": 1.0, "mirdb_strength": 1.0, "binding": 1.0, "conservation": 0.5, "context": 0.0}
    for c, k in zip(cols, an.PRIORITY_COMPONENTS):
        w[k] = c.slider(k.replace("_", " "), 0.0, 2.0, defaults[k], 0.25, key=f"tg_w_{k}")
    scope = st.segmented_control("Scope", ["Focus miRNA", "All selected miRNAs"], default="Focus miRNA", key="tg_pr_scope", required=True)
    base = focus if scope == "Focus miRNA" else apply_filters(pairs_for(sel))
    terms_avail = sorted({t for col in ("kegg", "reactome") for v in ANN.loc[ANN["gene_symbol"].isin(set(base["gene_symbol"].astype(str))), col]
                          for t in str(v).split(";") if t.strip()})
    ctx_terms = st.multiselect("Biological context (pathways of interest)", terms_avail, key="tg_ctx",
                               help="Genes annotated to any of these KEGG/Reactome pathways get context = 1.")
    ctx_genes = set()
    for col in ("kegg", "reactome"):
        tm = term_map(VERSION, col)
        for t in ctx_terms:
            ctx_genes |= tm.get(t, set())
    if w["context"] > 0 and not ctx_terms:
        st.caption("Context weight is > 0 but no pathway is chosen, so every gene scores 0 on context.")
    pr = an.prioritise(base, w, ctx_genes)
    topn = st.number_input("Show top", 10, 200, 30, key="tg_pr_n")
    top = pr.head(int(topn))
    st.altair_chart(tc.priority_components(top, an.PRIORITY_COMPONENTS))
    show_cols = ["gene_symbol", "mature", "priority_index", *an.PRIORITY_COMPONENTS, "evidence_level", "ts_cumul_wt_ctx", "mirdb_score", "ensembl_gene"]
    st.dataframe(pr[show_cols], hide_index=True, height=360, column_config={
        "priority_index": st.column_config.ProgressColumn("Priority index", min_value=0, max_value=1, format="%.3f")})
    downloads("Prioritization", {"priority": pr[show_cols + [f"w_{k}" for k in an.PRIORITY_COMPONENTS]]}, sel if scope != "Focus miRNA" else [FOCUS],
              key="priority", extra={"weights": str(w), "context_pathways": "; ".join(ctx_terms) or "none",
                                     "formula": "priority = sum(w_i * c_i) / sum(w_i); relative index, not a probability"})

elif view == "evidence":
    st.subheader("Evidence and validation")
    c = st.columns(3)
    c[0].markdown("**Predicted target**  \nTargetScan and/or miRDB predict the pair. Computational; the most common level.")
    c[1].markdown("**Binding-site support**  \nA TargetScan site of the pair overlaps a CLIP peak: experimental evidence that the "
                  "miRNA–AGO complex binds there. It does not show that expression is regulated.")
    c[2].markdown("**Validated interaction**  \nFunctional validation (reporter assay, western blot, qPCR…). **Not available**: no "
                  "resource such as miRTarBase is integrated, so no pair is labelled validated.")
    multi = apply_filters(pairs_for(sel))
    counts = multi.groupby(["mature", "evidence_level"], observed=True).size().rename("n").reset_index()
    counts["order"] = counts["evidence_level"].map({k: i for i, k in enumerate(an.EVIDENCE_LEVELS)})
    st.altair_chart(tc.evidence_bar(counts))
    clip = multi[multi["clip_supported"]].sort_values("clip_sites", ascending=False)
    st.markdown(f"**Pairs with binding-site support** ({len(clip)})")
    st.dataframe(clip[["mature", "gene_symbol", "ensembl_gene", "clip_sites", "ts_best_site", "ts_cumul_wt_ctx", "in_mirdb"]],
                 hide_index=True, height=320)
    st.caption("The CLIP dataset behind data/3UTR/hsa_ts_mirna_sites_MANE_overlap_CLIP.bed is not recorded in the repository. "
               "To add validated interactions, integrate miRTarBase (functional MTIs, 'strong evidence') keyed on miRBase mature "
               "names and Entrez IDs.")
    downloads("Evidence", {"binding_site_support": clip[["mature", "gene_symbol", "ensembl_gene", "clip_sites", "ts_best_site"]]}, sel, key="evidence")

elif view == "context":
    st.subheader("Expression and variant context")
    st.markdown("#### miRNA and target expression")
    from mirscope.expression import aggregate, flag_arm_unresolved, load_records
    rec = flag_arm_unresolved(load_records(data.query))
    agg = aggregate(rec[(rec["mature"] == FOCUS) & ~rec["arm_unresolved"]])
    if agg.empty:
        st.caption(f"No DASHR expression record for {FOCUS}.")
    else:
        top = agg.sort_values("value", ascending=False).head(8)
        st.markdown(f"{FOCUS} is recorded by DASHR in **{len(agg)}** tissues; highest: "
                    + ", ".join(f"{t} ({ex.fmt_rpm(v)} peak RPM)" for t, v in zip(top["tissue"], top["value"])) + ".")
    st.info(an.MRNA_EXPRESSION_NEEDED + " Until then, co-expression and inverse-correlation views are not shown; an inverse "
            "correlation would in any case not demonstrate regulation.", icon=":material/info:")

    st.markdown("#### Variants in the mature miRNA")
    from mirscope.structure.structure_components import get_record
    rec_s = get_record(precursor)
    vars_ = data.variants_for(precursor)
    found = []
    if rec_s is not None and not vars_.empty:
        comp = str.maketrans("ACGTU", "UGCAA")
        for v in vars_.itertuples():
            if v.pos != v.pos or not isinstance(v.ref, str):
                continue
            idx = rec_s.genomic_to_index(int(v.pos))
            if idx is None:
                continue
            for m in rec_s.matures:
                if m.start is not None and m.start <= idx <= m.end:
                    ref, alt = v.ref.upper(), v.alt.upper()
                    ref, alt = ((ref.translate(comp)[::-1], alt.translate(comp)[::-1]) if rec_s.strand == "-"
                                else (ref.replace("T", "U"), alt.replace("T", "U")))
                    found.append({"variant": v.mut_id, "mature": m.name, "mature_position": idx - m.start + 1,
                                  "allele": f"{ref}>{alt}", "in_seed": 2 <= idx - m.start + 1 <= 8, "disease": v.disease})
    if not found:
        seeds = data.variants()
        cand = seeds[seeds["region"].isin(["seed", "mature"])]["gene"].dropna().unique()
        st.caption(f"No curated variant falls in a mature arm of {precursor}. Precursors with mature/seed variants: "
                   + ", ".join(sorted(cand)) + ".")
    else:
        vt = pd.DataFrame(found)
        st.dataframe(vt, hide_index=True)
        pick = st.selectbox("Variant", range(len(vt)), format_func=lambda i: f"{vt.iloc[i]['variant']} · {vt.iloc[i]['mature']} "
                            f"pos {vt.iloc[i]['mature_position']} {vt.iloc[i]['allele']}", key="tg_var")
        row = vt.iloc[pick]
        mimat = B["matures"].loc[B["matures"]["mature"] == row["mature"], "mimat_id"]
        arm_seq = data.arms().set_index("mimat_id")["sequence"]
        seq = str(arm_seq.get(mimat.iloc[0], "") or "").replace("T", "U") if not mimat.empty else ""
        p = int(row["mature_position"])
        if seq and p <= len(seq):
            alt_base = row["allele"].split(">")[1]
            mt = seq[:p - 1] + alt_base + seq[p:]
            st.markdown(f"WT `{seq[0]} {seq[1:8]} {seq[8:]}`  \nMT `{mt[0]} {mt[1:8]} {mt[8:]}`  (seed = positions 2–8)")
        sites = B["sites"]
        ws = sites[sites["mimat_id"] == (mimat.iloc[0] if not mimat.empty else "")]
        if ws.empty:
            st.caption(f"{row['mature']} has no TargetScan conserved-site prediction, so canonical-site effects cannot be assessed.")
        else:
            imp = an.seed_variant_impact(ws, p)
            n_lost = int(imp["all_canonical_sites_lost"].sum())
            st.markdown(f"**Computational expectation for WT TargetScan sites** ({len(imp)} genes): {n_lost} genes would keep no "
                        "canonical site after the substitution, by TargetScan site-type definitions.")
            st.caption("Rules: 8mer and 7mer-m8 need pairing at positions 2–8, 7mer-1a at 2–7. A substitution at position 8 turns an "
                       "8mer into a 7mer-1a and leaves 7mer-1a sites unchanged; outside 2–8, canonical sites are unaffected (3′ "
                       "supplementary pairing is not modelled). This is not evidence that targeting changes. Targets that the mutant "
                       "seed could gain cannot be computed: that needs the 3′UTR sequences (e.g. TargetScan UTR_Sequences / MANE 3′UTR FASTA).")
            st.dataframe(imp, hide_index=True, height=320)
            downloads("Seed variant impact (computational)", {"impact": imp}, [row["mature"]], key="variant",
                      extra={"variant": row["variant"], "mature_position": p, "allele": row["allele"],
                             "status": "computational expectation from site-type rules; gained sites not computed"})

elif view == "export":
    st.subheader("Data export")
    st.caption("Every predicted pair for the selected miRNAs, with identifiers, sources, scores, evidence and annotations. "
               "Filtered = current filters; complete = all predictions for the selected miRNAs regardless of filters.")
    filt = an.with_annotations(apply_filters(pairs_for(sel)), ANN)
    full = an.with_annotations(pairs_for(sel), ANN)
    cols = TABLE_COLS + ["go_bp", "go_mf", "go_cc", "kegg", "reactome"]
    st.dataframe(filt[cols], hide_index=True, height=360, column_config=COLCFG)
    st.markdown(f"**Filtered** ({len(filt):,} pairs)")
    downloads("Export (filtered)", {"targets_filtered": filt[cols]}, sel, key="export_filtered",
              gene_list=sorted(filt["gene_symbol"].astype(str).unique()))
    st.markdown(f"**Complete** ({len(full):,} pairs, no filters)")
    meta = export_meta("Export (complete)", sel, {"filters": "none (complete predictions for the selected miRNAs)"})
    with st.container(horizontal=True):
        st.download_button("Complete CSV", ex.to_csv_bytes(full[cols], meta), file_name="targets_complete.csv", mime="text/csv",
                           icon=":material/download:", on_click="ignore", key="tdl_full_csv")
        if st.toggle("Prepare Excel version", key="tg_full_xlsx"):
            st.download_button("Complete Excel", ex.to_xlsx_bytes({"targets": full[cols]}, meta), file_name="targets_complete.xlsx",
                               icon=":material/table_view:", on_click="ignore", key="tdl_full_xlsx",
                               mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
