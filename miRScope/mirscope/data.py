"""Data access for every page, backed by the miRScope SQLite database.

Source of truth: <repo>/data/mirscope.db, built by scripts/build_database.py.
It is opened read-only. Every query result is cached with st.cache_data, and
the per-miRNA helpers filter those cached frames cheaply.

The returned DataFrames keep the column names the pages already use
(name, delta_G, peakRPM, target_gene, ...), so the pages do not depend on the
database's internal naming.

Two things are not in the database and still come from TSV files:
  - per-pair target annotation (gene name, GO, KEGG, Reactome, CLIP flag,
    TargetScan context++): the DB stores score and CLIP once per mature arm;
  - LitRegVar literature evidence.
"""

from __future__ import annotations

import os
import sqlite3
from pathlib import Path

import pandas as pd
import streamlit as st

REPO_DATA = Path(__file__).resolve().parents[2] / "data"
# MIRSCOPE_DB overrides the database path (tests, or a scratch copy during development).
DB_PATH = Path(os.environ.get("MIRSCOPE_DB", REPO_DATA / "mirscope.db"))
DATA_ROOT = REPO_DATA / "processed"

TSV_FILES = {
    "target_annotation": DATA_ROOT / "mirna_target_functional.tsv",
    "genes": DATA_ROOT / "master_table_gene_level.tsv",
    "litregvar": DATA_ROOT / "litregvar" / "litregvar_variants.tsv",
}

DEFAULT_MIRNA = "MIR21"
SESSION_KEY = "mirna"

DB_TABLES = ["mirna_locus", "mature_arm", "locus_arm", "structure", "expression", "target", "ts_conservation", "variant", "data_source"]


def missing_files() -> list[str]:
    paths = [DB_PATH, *TSV_FILES.values()]
    return [str(p) for p in paths if not p.exists()]


def _db_version() -> float:
    """Changes when the database file is rebuilt, which invalidates the cache."""
    return DB_PATH.stat().st_mtime


@st.cache_data(show_spinner="Querying database…")
def _query(sql: str, version: float) -> pd.DataFrame:
    con = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    try:
        return pd.read_sql_query(sql, con)
    finally:
        con.close()


def query(sql: str) -> pd.DataFrame:
    return _query(sql, _db_version())


@st.cache_data(show_spinner="Loading data…")
def _tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(TSV_FILES[name], sep="\t")


# ---------------------------------------------------------------------------
# Whole tables
# ---------------------------------------------------------------------------

def precursors() -> pd.DataFrame:
    """One row per GENCODE-named locus that has an RNAfold structure."""
    return query(
        """
        SELECT l.gencode_name           AS name,
               l.mi_id, l.mirbase_name, l.gene_root,
               l.chrom, l.start, l."end", l.strand,
               length(l.sequence)       AS length,
               l.sequence,
               s.dot_bracket            AS structure,
               s.mfe                    AS delta_G,
               s.mfe_density, s.mfei, s.gc_content, s.z_score, s.z_p_empirical,
               s.mfe_frequency, s.ensemble_diversity, s.seed_accessibility,
               l.confidence_tier,
               (SELECT a.seed FROM locus_arm la JOIN mature_arm a USING (mimat_id)
                 WHERE la.mi_id = l.mi_id AND a.arm = '5p' LIMIT 1) AS seed_2_8
        FROM mirna_locus l
        JOIN structure s USING (mi_id)
        WHERE l.gencode_name IS NOT NULL
        """
    )


def arms() -> pd.DataFrame:
    return query("SELECT * FROM mature_arm")


def expression() -> pd.DataFrame:
    return query(
        """
        SELECT a.mirbase_name AS mirna_name, e.mimat_id, e.tissue,
               e.rpm AS peakRPM, e.tissue_specificity AS tissueSpecificity,
               e.conservation AS consMean0, e.source
        FROM expression e JOIN mature_arm a USING (mimat_id)
        """
    )


def target_pairs() -> pd.DataFrame:
    return query(
        """
        SELECT la.mi_id, a.mirbase_name AS mature_arm, t.gene_symbol AS target_gene, t.source
        FROM target t
        JOIN mature_arm a USING (mimat_id)
        JOIN locus_arm la USING (mimat_id)
        """
    )


def n_target_pairs() -> int:
    return int(query("SELECT COUNT(*) AS n FROM target")["n"].iloc[0])


def variants() -> pd.DataFrame:
    return query(
        """
        SELECT v.hgmd_id AS mut_id, l.gencode_name AS gene, l.mirbase_name,
               v.chrom, v.pos, v.ref, v.alt, v.var_type, v.region,
               (v.region = 'seed') AS in_seed, v.pos_relative,
               v.wt_dg, v.mut_dg, v.ddg AS delta_delta_G, v.ddg_percentile,
               v.disease, v.clinvar, v.pmid AS pmid1, v.source
        FROM variant v LEFT JOIN mirna_locus l USING (mi_id)
        """
    ).astype({"in_seed": bool})


def litregvar() -> pd.DataFrame:
    return _tsv("litregvar")


def table(name: str) -> pd.DataFrame:
    """Raw database table, for Downloads."""
    if name not in DB_TABLES:
        raise ValueError(name)
    return query(f"SELECT * FROM {name}")


@st.cache_data
def precursor_names() -> list[str]:
    return sorted(precursors()["name"].dropna().unique().tolist())


# ---------------------------------------------------------------------------
# Selected miRNA (shared across pages through st.session_state)
# ---------------------------------------------------------------------------

def init_state() -> None:
    if SESSION_KEY not in st.session_state:
        st.session_state[SESSION_KEY] = DEFAULT_MIRNA


def selected() -> str:
    init_state()
    return st.session_state[SESSION_KEY]


def select(name: str) -> None:
    """Callback-safe setter: use as on_click=select, args=(name,)."""
    st.session_state[SESSION_KEY] = name


# ---------------------------------------------------------------------------
# Per-precursor lookups. Precursor ids are GENCODE gene symbols (MIR21).
# ---------------------------------------------------------------------------

def precursor_row(name: str) -> pd.Series | None:
    df = precursors()
    rows = df[df["name"] == name]
    return None if rows.empty else rows.iloc[0]


def locus_row(name: str) -> pd.Series | None:
    df = query("SELECT * FROM mirna_locus WHERE gencode_name IS NOT NULL")
    rows = df[df["gencode_name"] == name]
    return None if rows.empty else rows.iloc[0]


def _mi_ids(name: str) -> list[str]:
    df = query("SELECT mi_id, gencode_name FROM mirna_locus")
    return df.loc[df["gencode_name"] == name, "mi_id"].tolist()


def arms_for(name: str) -> pd.DataFrame:
    """Mature arms produced by this locus, via the locus_arm junction."""
    df = query(
        """
        SELECT la.mi_id, a.mirbase_name, a.mimat_id, a.arm, a.sequence,
               a.seed AS seed_2_8,
               (SELECT COUNT(*) FROM mature_arm b WHERE b.seed = a.seed) AS seed_family_size,
               a.mirgenedb_id, a.mirgenedb_family,
               l.chrom, la.arm_start AS start, la.arm_end AS "end", l.strand,
               l.confidence_tier,
               (SELECT COUNT(*) FROM locus_arm x WHERE x.mimat_id = a.mimat_id) AS n_loci
        FROM locus_arm la
        JOIN mature_arm a USING (mimat_id)
        JOIN mirna_locus l USING (mi_id)
        """
    )
    return df[df["mi_id"].isin(_mi_ids(name))].drop(columns="mi_id")


def expression_for(name: str) -> pd.DataFrame:
    mimats = arms_for(name)["mimat_id"].tolist()
    df = expression()
    return df[df["mimat_id"].isin(mimats)]


def gene_roots_for(name: str) -> list[str]:
    """Gene roots as used by the target-annotation TSV (e.g. hsa-mir-21)."""
    df = _tsv("genes")
    return df.loc[df["gencode_match"] == name, "gene_root"].dropna().unique().tolist()


@st.cache_data
def _target_gene_annotation() -> pd.DataFrame:
    """Per-target-gene annotation (name and pathways), one row per gene."""
    cols = ["target_gene", "gene_name", "kegg_pathway", "reactome", "go_bp"]
    return _tsv("target_annotation")[cols].drop_duplicates("target_gene")


def targets_for(name: str) -> pd.DataFrame:
    """Target pairs from the database, enriched with per-pair CLIP/context++ and gene annotation."""
    pairs = target_pairs()
    pairs = pairs[pairs["mi_id"].isin(_mi_ids(name))].drop(columns="mi_id")
    if pairs.empty:
        return pairs.assign(has_CLIP_support=pd.Series(dtype=bool), ts_mean_context_score=pd.Series(dtype=float))

    ann = _tsv("target_annotation")
    per_pair = (
        ann[ann["gene_root"].isin(gene_roots_for(name))]
        .groupby("target_gene", as_index=False)
        .agg(has_CLIP_support=("has_CLIP_support", "max"), ts_mean_context_score=("ts_mean_context_score", "min"))
    )
    out = pairs.merge(per_pair, on="target_gene", how="left").merge(_target_gene_annotation(), on="target_gene", how="left")
    out["has_CLIP_support"] = out["has_CLIP_support"].fillna(False).astype(bool)
    return out


def variants_for(name: str) -> pd.DataFrame:
    df = variants()
    return df[df["gene"] == name]
