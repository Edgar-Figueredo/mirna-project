"""Targets module: identifiers and values must match the original files; maths checked exactly."""

import gzip
import math
import sqlite3
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mirscope.targets import analysis as an
from mirscope.targets import network as nw
from mirscope.targets import sources as src

DB = Path(__file__).resolve().parents[2] / "data" / "mirscope.db"
needs = pytest.mark.skipif(bool(src.missing()) or not DB.exists(), reason="target resources not available")


# ── statistics ────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("k,N,K,n", [(3, 50, 10, 8), (0, 20, 5, 5), (5, 100, 5, 30), (1, 10, 1, 1), (7, 60, 12, 15)])
def test_hypergeom_matches_exact_combinatorics(k, N, K, n):
    exact = sum(math.comb(K, i) * math.comb(N - K, n - i) for i in range(k, min(K, n) + 1)) / math.comb(N, n)
    assert an.hypergeom_sf(k, N, K, n) == pytest.approx(min(1.0, exact) if k > 0 else 1.0, rel=1e-9)


def test_bh_matches_definition():
    p = np.array([0.01, 0.04, 0.03, 0.2, 0.5])
    # sorted 0.01,0.03,0.04,0.2,0.5 -> *5/rank = .05,.075,.0667,.25,.5 -> monotone from the end
    assert np.allclose(an.bh(p), [0.05, 0.0666667, 0.0666667, 0.25, 0.5], atol=1e-6)


def test_enrich_restricts_to_universe_and_tests_size_range():
    universe = {f"g{i}" for i in range(100)}
    terms = {"A": {f"g{i}" for i in range(10)} | {"outside"}, "tiny": {"g1", "g2"}, "B": {f"g{i}" for i in range(50, 70)}}
    res, info = an.enrich({"g1", "g2", "g3", "g4", "g60", "notinuniverse"}, universe, terms, min_size=5)
    assert info["universe_size"] == 100 and info["query_in_universe"] == 5 and info["terms_tested"] == 2
    a = res.set_index("term").loc["A"]
    assert (a["k"], a["K"], a["n"], a["N"]) == (4, 10, 5, 100)
    assert a["p_value"] == pytest.approx(an.hypergeom_sf(4, 100, 10, 5))
    assert "tiny" not in set(res["term"])


# ── sets, seed rules, prioritisation ──────────────────────────────────────────
def test_upset_is_an_exclusive_partition():
    sets = {"a": {1, 2, 3, 4}, "b": {3, 4, 5}, "c": {4, 6}}
    up = an.upset({k: {str(x) for x in v} for k, v in sets.items()})
    counts = dict(zip(up["combination"], up["count"]))
    assert counts == {"a": 2, "b": 1, "c": 1, "a ∩ b": 1, "a ∩ b ∩ c": 1}
    assert up["count"].sum() == len(set().union(*sets.values()))


def test_jaccard():
    j = an.jaccard({"a": {"1", "2"}, "b": {"2", "3"}})
    assert j.loc["a", "b"] == pytest.approx(1 / 3) and j.loc["a", "a"] == 1


@pytest.mark.parametrize("site,pos,expected", [
    ("8mer", 8, "7mer-1a (position 8 lost)"), ("7mer-1a", 8, "7mer-1a (unaffected)"), ("7mer-m8", 8, "no canonical site"),
    ("8mer", 4, "no canonical site"), ("7mer-1a", 2, "no canonical site"), ("8mer", 1, "8mer (unaffected)"),
    ("7mer-m8", 12, "7mer-m8 (unaffected)")])
def test_seed_site_rules(site, pos, expected):
    assert an.site_after_variant(site, pos) == expected


def test_priority_is_documented_weighted_mean():
    df = pd.DataFrame({"gene_symbol": ["x", "y"], "mature": ["m", "m"], "ts_rank_pct": [1.0, None], "mirdb_rank_pct": [0.5, 1.0],
                       "clip_supported": [True, False], "ts_aggregate_pct": [0.8, None], "n_sources": [2, 1]})
    w = {"ts_strength": 1, "mirdb_strength": 1, "binding": 1, "conservation": 1, "context": 0}
    p = an.prioritise(df, w).set_index("gene_symbol")
    assert p.loc["x", "priority_index"] == pytest.approx((1 + 0.5 + 1 + 0.8) / 4)
    assert p.loc["y", "priority_index"] == pytest.approx((0 + 1 + 0 + 0) / 4)
    comps = [f"w_{k}" for k in an.PRIORITY_COMPONENTS]
    assert np.allclose(p[comps].sum(axis=1), p["priority_index"])
    assert (p["priority_index"].between(0, 1)).all()


# ── against the original files ────────────────────────────────────────────────
@pytest.fixture(scope="module")
def built():
    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    mat = pd.read_sql("SELECT mimat_id, mirbase_name AS mature, arm FROM mature_arm", con)
    sites = src.load_ts_sites()
    tsg = src.ts_gene_level(sites)
    mg, cov = src.mirdb_gene_level(src.load_mirdb(), src.load_refseq_map(), dict(zip(mat["mature"], mat["mimat_id"])))
    ann = src.annotation_frame(src.load_annotations())
    pairs = an.build_pairs(tsg, mg, src.load_clip_pairs(), ann, mat)
    return {"sites": sites, "tsg": tsg, "mg": mg, "cov": cov, "pairs": pairs, "mat": mat}


@needs
def test_targetscan_pairs_match_raw_sites(built):
    raw = pd.read_csv(src.TS_SITES, usecols=["MIMAT_accession", "Gene_Symbol", "Gene_ID", "cumul_wt_ctx"])
    assert len(built["tsg"]) == raw.groupby(["MIMAT_accession", "Gene_Symbol"]).ngroups
    r = raw[(raw["MIMAT_accession"] == "MIMAT0000076") & (raw["Gene_Symbol"] == "PDCD4")]
    row = built["pairs"][(built["pairs"]["mimat_id"] == "MIMAT0000076") & (built["pairs"]["gene_symbol"] == "PDCD4")].iloc[0]
    assert row["mature"] == "hsa-miR-21-5p" and row["ensembl_gene"] == r["Gene_ID"].iloc[0].split(".")[0]
    assert row["ts_n_sites"] == len(r) and row["ts_cumul_wt_ctx"] == pytest.approx(r["cumul_wt_ctx"].iloc[0])


@needs
def test_mirdb_score_is_max_over_gene_transcripts(built):
    rmap = src.load_refseq_map()
    with gzip.open(src.MIRDB, "rt") as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.startswith("hsa-miR-21-5p\t")]
    raw = pd.DataFrame(rows, columns=["mirna", "refseq", "score"]).astype({"score": float})
    raw["sym"] = raw["refseq"].map(rmap)
    expect = raw.dropna(subset=["sym"]).groupby("sym")["score"].max()
    got = built["pairs"][(built["pairs"]["mature"] == "hsa-miR-21-5p") & built["pairs"]["in_mirdb"]].set_index("gene_symbol")["mirdb_score"]
    got.index = got.index.astype(str)
    assert set(got.index) == set(expect.index)
    assert np.allclose(got.loc[expect.index].to_numpy(), expect.to_numpy(), atol=1e-4)


@needs
def test_intersections_and_evidence(built):
    p = built["pairs"]
    x = p[p["mature"] == "hsa-miR-21-5p"]
    s = an.source_sets(x)
    both = x[(x["in_targetscan"]) & (x["in_mirdb"])]
    assert set(both["gene_symbol"].astype(str)) == s["TargetScan"] & s["miRDB"]
    assert (x["n_sources"] == x["in_targetscan"].astype(int) + x["in_mirdb"].astype(int)).all()
    assert not (x["clip_supported"] & ~x["in_targetscan"]).any()          # CLIP only exists for TargetScan sites
    assert (p["validated_interaction"].astype(str) == "not available").all()
    assert not p.duplicated(["mimat_id", "gene_symbol"]).any()


@needs
def test_network_edges_come_from_pairs_and_graphml_parses(built):
    p = built["pairs"]
    sub = p[p["mature"].isin(["hsa-miR-21-5p", "hsa-miR-155-5p"])]
    nodes, edges = nw.build_graph(sub, max_genes_per_mirna=20)
    keys = set(zip(sub["mature"].astype(str), sub["gene_symbol"].astype(str)))
    assert all((s, t) in keys for s, t in zip(edges["source"], edges["target"]))
    assert set(edges["source"]) | set(edges["target"]) == set(nodes["id"])
    assert edges.groupby("source").size().max() <= 20
    root = ET.fromstring(nw.to_graphml(nodes, edges, {"t": "x"}))
    ns = "{http://graphml.graphdrawing.org/xmlns}"
    assert len(root.findall(f".//{ns}edge")) == len(edges) and len(root.findall(f".//{ns}node")) == len(nodes)
