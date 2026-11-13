"""Target analyses (pure pandas/numpy; no Streamlit, no plotting).

Evidence vocabulary, used consistently and never interchangeably:
  * Predicted target      - predicted by TargetScan and/or miRDB (computational).
  * Binding-site support  - a TargetScan site of the pair overlaps a CLIP peak
                            (experimental evidence of AGO/miRNA binding at that
                            site; not proof of functional regulation).
  * Validated interaction - functional validation (e.g. miRTarBase "strong").
                            No such resource is integrated: always "not available".
"""

from __future__ import annotations

import math
from itertools import combinations

import numpy as np
import pandas as pd

EVIDENCE_LEVELS = ["Binding-site support (CLIP)", "Predicted by 2 sources", "Predicted by 1 source"]
VALIDATED_NOTE = "not available: no experimentally validated interaction resource (e.g. miRTarBase) is integrated"


# ──────────────────────────────────────────────────────────────────────────────
# Pair table
# ──────────────────────────────────────────────────────────────────────────────
def build_pairs(ts_gene: pd.DataFrame, mirdb_gene: pd.DataFrame, clip: pd.DataFrame,
                ann: pd.DataFrame, matures: pd.DataFrame) -> pd.DataFrame:
    """One row per (mature miRNA, gene symbol) predicted by at least one source.

    matures: mimat_id, mature, arm (from the database).
    """
    p = ts_gene.merge(mirdb_gene, on=["mimat_id", "gene_symbol"], how="outer")
    p["in_targetscan"] = p["ts_n_sites"].notna()
    p["in_mirdb"] = p["mirdb_score"].notna()
    p["n_sources"] = p["in_targetscan"].astype(int) + p["in_mirdb"].astype(int)
    p = p.merge(clip, on=["ts_mirna", "gene_symbol"], how="left")
    p["clip_sites"] = p["clip_sites"].fillna(0).astype(int)
    p["clip_supported"] = p["clip_sites"] > 0
    p["evidence_level"] = np.select(
        [p["clip_supported"], p["n_sources"] == 2], EVIDENCE_LEVELS[:2], EVIDENCE_LEVELS[2])
    p["validated_interaction"] = "not available"
    p = p.merge(matures[["mimat_id", "mature", "arm"]], on="mimat_id", how="left")
    # light gene fields only; full GO/KEGG/Reactome strings are joined on demand (with_annotations)
    p = p.merge(ann[["gene_symbol", "entrez_id", "gene_name"]], on="gene_symbol", how="left")
    p["annotated"] = p["gene_name"].notna()
    for c in ("mimat_id", "mature", "arm", "gene_symbol", "ts_mirna", "mirdb_mirna", "ts_family",
              "family_conservation", "ts_best_site", "evidence_level", "validated_interaction"):
        if c in p:
            p[c] = p[c].astype("category")
    # within-miRNA percentile ranks (1 = strongest prediction of that source for that miRNA)
    p["ts_rank_pct"] = p.groupby("mimat_id")["ts_cumul_wt_ctx"].rank(ascending=False, pct=True)
    p["mirdb_rank_pct"] = p.groupby("mimat_id")["mirdb_score"].rank(ascending=True, pct=True)
    return p


def with_annotations(pairs: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    """Attach GO/KEGG/Reactome strings to a (small) subset of pairs."""
    cols = ["gene_symbol", "go_bp", "go_mf", "go_cc", "kegg", "reactome"]
    out = pairs.copy()
    out["gene_symbol"] = out["gene_symbol"].astype(str)
    return out.merge(ann[cols], on="gene_symbol", how="left")


def source_sets(pairs: pd.DataFrame) -> dict[str, set[str]]:
    return {"TargetScan": set(pairs.loc[pairs["in_targetscan"], "gene_symbol"]),
            "miRDB": set(pairs.loc[pairs["in_mirdb"], "gene_symbol"])}


def upset(sets: dict[str, set[str]]) -> pd.DataFrame:
    """Exclusive intersections: each element counted once, in the exact combination of sets it belongs to."""
    names = list(sets)
    membership: dict[str, tuple] = {}
    for g in set().union(*sets.values()) if sets else set():
        membership[g] = tuple(n for n in names if g in sets[n])
    rows = {}
    for g, combo in membership.items():
        rows.setdefault(combo, []).append(g)
    out = pd.DataFrame([{"combination": " ∩ ".join(c), "sets": list(c), "degree": len(c), "count": len(v),
                         "genes": ";".join(sorted(v))} for c, v in rows.items()])
    if out.empty:
        return pd.DataFrame(columns=["combination", "sets", "degree", "count", "genes"])
    return out.sort_values(["count", "degree"], ascending=[False, False]).reset_index(drop=True)


def jaccard(sets: dict[str, set[str]]) -> pd.DataFrame:
    names = list(sets)
    m = pd.DataFrame(np.eye(len(names)), index=names, columns=names)
    for a, b in combinations(names, 2):
        u = len(sets[a] | sets[b])
        v = len(sets[a] & sets[b]) / u if u else 0.0
        m.loc[a, b] = m.loc[b, a] = v
    return m


def hubs(pairs: pd.DataFrame) -> pd.DataFrame:
    """Genes ranked by how many of the given miRNAs target them (convergence)."""
    g = pairs.groupby("gene_symbol").agg(
        n_mirnas=("mature", "nunique"), mirnas=("mature", lambda v: ";".join(sorted(set(v)))),
        n_mirnas_clip=("clip_supported", lambda v: int(pairs.loc[v.index][v]["mature"].nunique())),
        n_mirnas_both_sources=("n_sources", lambda v: int(pairs.loc[v.index][v == 2]["mature"].nunique())),
        annotated=("annotated", "first"), gene_name=("gene_name", "first"))
    return g.sort_values(["n_mirnas", "n_mirnas_clip", "n_mirnas_both_sources"], ascending=False).reset_index()


# ──────────────────────────────────────────────────────────────────────────────
# Prioritisation
# ──────────────────────────────────────────────────────────────────────────────
PRIORITY_COMPONENTS = {
    "ts_strength": "TargetScan strength: within-miRNA percentile of cumulative weighted context++ (0 if not predicted)",
    "mirdb_strength": "miRDB strength: within-miRNA percentile of the miRDB score (0 if not predicted)",
    "binding": "Binding-site support: 1 if a TargetScan site overlaps a CLIP peak, else 0",
    "conservation": "Site conservation: TargetScan aggregate P_CT (0-1; 0 if absent)",
    "context": "Biological context: 1 if the gene is annotated to a chosen GO term / pathway, else 0",
}


def prioritise(pairs: pd.DataFrame, weights: dict[str, float], context_genes: set[str] | None = None) -> pd.DataFrame:
    """Transparent multi-criteria priority index in [0, 1] (weighted mean of components).

    Not a probability of interaction. Agreement between algorithms is captured
    by summing per-source strengths, so there is no separate "number of sources"
    term (that would count the same evidence twice). Components and weights are
    returned with every row.
    """
    d = pairs.copy()
    d["ts_strength"] = d["ts_rank_pct"].fillna(0.0)
    d["mirdb_strength"] = d["mirdb_rank_pct"].fillna(0.0)
    d["binding"] = d["clip_supported"].astype(float)
    d["conservation"] = d["ts_aggregate_pct"].fillna(0.0).clip(0, 1)
    d["context"] = d["gene_symbol"].isin(context_genes or set()).astype(float)
    total = sum(max(w, 0) for w in weights.values()) or 1.0
    d["priority_index"] = sum(d[k] * max(weights.get(k, 0), 0) for k in PRIORITY_COMPONENTS) / total
    for k in PRIORITY_COMPONENTS:
        d[f"w_{k}"] = d[k] * max(weights.get(k, 0), 0) / total
    return d.sort_values(["priority_index", "n_sources"], ascending=False).reset_index(drop=True)


# ──────────────────────────────────────────────────────────────────────────────
# Enrichment (one-sided hypergeometric, Benjamini-Hochberg)
# ──────────────────────────────────────────────────────────────────────────────
def _log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k: int, N: int, K: int, n: int) -> float:
    """P(X >= k), X ~ Hypergeometric(population N, successes K, draws n)."""
    if k <= 0:
        return 1.0
    hi = min(K, n)
    if k > hi:
        return 0.0
    denom = _log_comb(N, n)
    logs = [_log_comb(K, i) + _log_comb(N - K, n - i) - denom for i in range(k, hi + 1)]
    m = max(logs)
    return float(min(1.0, math.exp(m) * sum(math.exp(x - m) for x in logs)))


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (FDR)."""
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1.0)
    return out


def enrich(genes: set[str], universe: set[str], terms: dict[str, set[str]],
           min_size: int = 5, max_size: int = 500) -> tuple[pd.DataFrame, dict]:
    """Over-representation of `genes` in each term, against `universe`.

    Genes and term members are both restricted to the universe. Terms whose size
    within the universe is outside [min_size, max_size] are not tested. Every
    tested term enters the BH correction (including terms with no overlap).
    """
    S = genes & universe
    N, n = len(universe), len(S)
    rows = []
    for term, members in terms.items():
        Ku = members & universe
        K = len(Ku)
        if K < min_size or K > max_size:
            continue
        hit = S & Ku
        k = len(hit)
        rows.append({"term": term, "k": k, "K": K, "n": n, "N": N, "p_value": hypergeom_sf(k, N, K, n),
                     "genes": ";".join(sorted(hit))})
    res = pd.DataFrame(rows, columns=["term", "k", "K", "n", "N", "p_value", "genes"])
    info = {"universe_size": N, "query_in_universe": n, "query_total": len(genes), "terms_tested": len(res),
            "method": "one-sided hypergeometric test (over-representation); Benjamini-Hochberg FDR over all tested terms",
            "term_size_range": f"{min_size}-{max_size} genes within the universe"}
    if res.empty:
        return res.assign(fdr=[], gene_ratio=[], bg_ratio=[], fold=[]), info
    res["fdr"] = bh(res["p_value"].to_numpy())
    res["gene_ratio"] = res["k"] / max(n, 1)
    res["bg_ratio"] = res["K"] / max(N, 1)
    res["fold"] = res["gene_ratio"] / res["bg_ratio"]
    return res.sort_values(["p_value", "k"], ascending=[True, False]).reset_index(drop=True), info


# ──────────────────────────────────────────────────────────────────────────────
# Seed variants (preparation for WT vs MT target analysis)
# ──────────────────────────────────────────────────────────────────────────────
SITE_RULES = {
    # site type -> mature positions that must pair (TargetScan definitions)
    "8mer": set(range(2, 9)),      # 2-8 + A opposite position 1
    "7mer-m8": set(range(2, 9)),   # 2-8
    "7mer-1a": set(range(2, 8)),   # 2-7 + A opposite position 1
}


def site_after_variant(site_type: str, mature_pos: int) -> str:
    """Canonical site type expected after a substitution at `mature_pos` (1-based).

    Purely from TargetScan site definitions: a substitution that breaks a required
    pairing removes the canonical site; 8mer loses position 8 -> 7mer-1a. This is
    a computational expectation, not evidence that targeting changes.
    """
    need = SITE_RULES.get(site_type)
    if need is None:
        return "unknown site type"
    if mature_pos not in need:
        return f"{site_type} (unaffected)"
    if site_type == "8mer" and mature_pos == 8:
        return "7mer-1a (position 8 lost)"
    return "no canonical site"


def seed_variant_impact(ts_sites_for_mature: pd.DataFrame, mature_pos: int) -> pd.DataFrame:
    """Per gene: WT TargetScan sites and the canonical status expected after the variant."""
    if ts_sites_for_mature.empty:
        return pd.DataFrame(columns=["gene_symbol", "wt_sites", "after_variant", "sites_still_canonical"])
    s = ts_sites_for_mature.assign(after=ts_sites_for_mature["site_type"].map(lambda t: site_after_variant(t, mature_pos)))
    s["still"] = ~s["after"].eq("no canonical site")
    g = s.groupby("gene_symbol").agg(
        wt_sites=("site_type", lambda v: ", ".join(f"{t}×{c}" for t, c in v.value_counts().items())),
        after_variant=("after", lambda v: ", ".join(f"{t}×{c}" for t, c in v.value_counts().items())),
        sites_still_canonical=("still", "sum"), n_wt_sites=("site_type", "size")).reset_index()
    g["all_canonical_sites_lost"] = g["sites_still_canonical"] == 0
    return g.sort_values(["all_canonical_sites_lost", "n_wt_sites"], ascending=[False, False])


# ──────────────────────────────────────────────────────────────────────────────
# Expression integration (prepared)
# ──────────────────────────────────────────────────────────────────────────────
MRNA_EXPRESSION_NEEDED = (
    "Tissue mRNA expression of target genes is not integrated. A compatible resource would be GTEx v8 "
    "gene median TPM per tissue (GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz), joined on the "
    "Ensembl gene IDs that TargetScan already provides, with a curated mapping between GTEx tissues and DASHR tissues."
)


def mrna_expression_available() -> bool:
    return False
