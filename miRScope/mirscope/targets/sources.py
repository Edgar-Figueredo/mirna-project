"""Read-only access to the target-prediction resources of the project.

Nothing here writes. The `target` table in data/mirscope.db keeps only the top
20 genes per mature arm and source (scripts/build_functional_table.py,
TOP_N_TARGETS = 20) with arm-level score and CLIP flags, so it cannot support
overlaps, enrichment or networks. This module reads the complete original
files instead:

TargetScan  data/3UTR/hsa_ts_target_centric_MANE_overlap.csv
            One row per predicted site on a MANE 3'UTR. Contains only conserved
            miRNA families ("broadly conserved", "conserved mammals"): 321
            mature miRNAs. Columns pred_KD / pred_occ_* indicate TargetScanHuman
            8.0; the release file used was not recorded in the repository.
            Gene identifiers: Ensembl gene ID (versioned) + HGNC symbol.
miRDB       data/raw/miRDB_v6.0_prediction_result.txt.gz
            miRDB v6.0, one row per (miRNA, RefSeq transcript, score 50-100).
            RefSeq -> symbol via data/processed/targets/refseq_symbol_cache.json
            (MyGene.info, built by build_functional_table.py); unmapped
            transcripts are counted and reported, never guessed.
CLIP        data/3UTR/hsa_ts_mirna_sites_MANE_overlap_CLIP.bed
            TargetScan sites overlapping a CLIP peak (name = gene:tx:miRNA:pos).
            Binding evidence for that site; the CLIP dataset is not recorded.
Annotation  data/processed/targets/gene_annotations_cache.json
            MyGene.info: Entrez ID, name, GO BP/MF/CC, KEGG, Reactome, for the
            genes that were in a top-20 list (8,387 genes). Partial coverage of
            the prediction universe; reported wherever it matters.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import pandas as pd

REPO_DATA = Path(__file__).resolve().parents[3] / "data"
TS_SITES = REPO_DATA / "3UTR" / "hsa_ts_target_centric_MANE_overlap.csv"
MIRDB = REPO_DATA / "raw" / "miRDB_v6.0_prediction_result.txt.gz"
CLIP_BED = REPO_DATA / "3UTR" / "hsa_ts_mirna_sites_MANE_overlap_CLIP.bed"
ANNOT = REPO_DATA / "processed" / "targets" / "gene_annotations_cache.json"
REFSEQ = REPO_DATA / "processed" / "targets" / "refseq_symbol_cache.json"
# Optional complete versions (written by scripts/fetch_target_annotations.py once
# the user approves fetching them); preferred over the caches when present.
ANNOT_FULL = REPO_DATA / "processed" / "targets" / "gene_annotations_universe.json"
REFSEQ_FULL = REPO_DATA / "processed" / "targets" / "refseq_symbol_universe.json"

TS_LABEL = "TargetScanHuman (conserved families; MANE 3′UTRs)"
MIRDB_LABEL = "miRDB v6.0"
SOURCES = ("TargetScan", "miRDB")


@dataclass(frozen=True)
class SourceInfo:
    name: str
    path: str
    version: str
    modified: str
    note: str


def _mtime(p: Path) -> str:
    return datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="seconds") if p.exists() else "missing"


def source_info() -> list[SourceInfo]:
    return [
        SourceInfo("TargetScan", str(TS_SITES.relative_to(REPO_DATA.parent)), "TargetScanHuman 8.0 (inferred from columns)",
                   _mtime(TS_SITES), "conserved sites of broadly conserved and mammal-conserved families only"),
        SourceInfo("miRDB", str(MIRDB.relative_to(REPO_DATA.parent)), "miRDB v6.0", _mtime(MIRDB),
                   "score 50-100; RefSeq transcripts mapped to symbols via MyGene.info cache"),
        SourceInfo("CLIP-overlapping sites", str(CLIP_BED.relative_to(REPO_DATA.parent)), "not recorded", _mtime(CLIP_BED),
                   "TargetScan sites overlapping a CLIP peak; binding evidence, not functional validation"),
        SourceInfo("Gene annotation", str((ANNOT_FULL if ANNOT_FULL.exists() else ANNOT).relative_to(REPO_DATA.parent)),
                   "MyGene.info (date of cache)", _mtime(ANNOT_FULL if ANNOT_FULL.exists() else ANNOT),
                   "GO BP/MF/CC, KEGG, Reactome, Entrez"),
    ]


def missing() -> list[str]:
    return [str(p) for p in (TS_SITES, MIRDB, CLIP_BED, ANNOT, REFSEQ) if not p.exists()]


# ──────────────────────────────────────────────────────────────────────────────
# Loaders (pure; the page caches them)
# ──────────────────────────────────────────────────────────────────────────────
TS_COLS = ["Gene_ID", "Gene_Symbol", "Transcript_ID", "mirna_name", "MIMAT_accession", "mir_family",
           "site_type_str", "UTR_start_0b", "ctx_score", "wt_ctx_score", "PCT", "aggregate_PCT",
           "cumul_wt_ctx", "family_conservation_label", "Seed_m8"]


def load_ts_sites(path: Path = TS_SITES) -> pd.DataFrame:
    df = pd.read_csv(path, usecols=TS_COLS)
    df = df.rename(columns={"Gene_ID": "ensembl_gene_version", "Gene_Symbol": "gene_symbol", "Transcript_ID": "transcript",
                            "mirna_name": "ts_mirna", "MIMAT_accession": "mimat_id", "mir_family": "ts_family",
                            "site_type_str": "site_type", "UTR_start_0b": "utr_start_0b", "Seed_m8": "seed_m8",
                            "family_conservation_label": "family_conservation"})
    df["ensembl_gene"] = df["ensembl_gene_version"].str.split(".").str[0]
    return df


def ts_gene_level(sites: pd.DataFrame) -> pd.DataFrame:
    """One row per (mimat_id, gene): TargetScan's own gene-level fields.

    cumul_wt_ctx (cumulative weighted context++) and aggregate_PCT are already
    gene-level in TargetScan; they are taken as given, not recomputed.
    """
    order = {"8mer": 0, "7mer-m8": 1, "7mer-1a": 2}
    s = sites.assign(_rank=sites["site_type"].map(order), _is8=(sites["site_type"] == "8mer").astype(int))
    g = s.groupby(["mimat_id", "gene_symbol"], as_index=False, observed=True).agg(
        ts_mirna=("ts_mirna", "first"), ensembl_gene=("ensembl_gene", "first"), transcript=("transcript", "first"),
        ts_family=("ts_family", "first"), family_conservation=("family_conservation", "first"),
        ts_n_sites=("site_type", "size"), ts_n_8mer=("_is8", "sum"),
        _best=("_rank", "min"), ts_min_ctx=("ctx_score", "min"), ts_cumul_wt_ctx=("cumul_wt_ctx", "first"),
        ts_aggregate_pct=("aggregate_PCT", "first"))
    g["ts_best_site"] = g.pop("_best").map({v: k for k, v in order.items()})
    return g


def load_mirdb(path: Path = MIRDB) -> pd.DataFrame:
    """Human miRDB rows: mirna, refseq, score (as given)."""
    df = pd.read_csv(path, sep="\t", header=None, names=["mirna", "refseq", "score"], compression="gzip",
                     dtype={"mirna": "category", "refseq": "string", "score": "float32"})
    df = df[df["mirna"].str.startswith("hsa-")]
    df["mirna"] = df["mirna"].astype("category")
    return df.reset_index(drop=True)


def load_refseq_map() -> dict[str, str]:
    d = json.loads((REFSEQ_FULL if REFSEQ_FULL.exists() else REFSEQ).read_text())
    d.pop("_meta", None)
    return d


def mirdb_gene_level(mirdb: pd.DataFrame, refseq_map: dict[str, str], name_to_mimat: dict[str, str]) -> tuple[pd.DataFrame, dict]:
    """One row per (mimat_id, gene). Score = max over the gene's RefSeq transcripts.

    Returns the table and coverage counts (pairs whose RefSeq has no symbol are
    dropped and counted; miRNAs absent from the database are dropped and counted).
    """
    sym = mirdb["refseq"].map(refseq_map)
    mimat = mirdb["mirna"].astype(str).map(name_to_mimat)
    cov = {"pairs": int(len(mirdb)), "pairs_mapped_symbol": int(sym.notna().sum()),
           "refseq": int(mirdb["refseq"].nunique()), "refseq_mapped": int(mirdb["refseq"][sym.notna()].nunique()),
           "mirnas": int(mirdb["mirna"].nunique()), "mirnas_in_db": int(mirdb["mirna"].astype(str)[mimat.notna()].nunique())}
    d = pd.DataFrame({"mimat_id": mimat, "mirdb_mirna": mirdb["mirna"].astype(str), "gene_symbol": sym,
                      "refseq": mirdb["refseq"], "mirdb_score": mirdb["score"]}).dropna(subset=["mimat_id", "gene_symbol"])
    # best-scoring transcript per (miRNA, gene); n_refseq = transcripts of that gene predicted
    d = d.sort_values("mirdb_score", ascending=False)
    n_tx = d.groupby(["mimat_id", "gene_symbol"]).size().rename("mirdb_n_refseq")
    g = d.drop_duplicates(["mimat_id", "gene_symbol"]).rename(columns={"refseq": "mirdb_best_refseq"})
    g = g.merge(n_tx, left_on=["mimat_id", "gene_symbol"], right_index=True)
    return g.reset_index(drop=True), cov


def load_clip_pairs(path: Path = CLIP_BED) -> pd.DataFrame:
    """(ts_mirna, gene_symbol) pairs with at least one TargetScan site overlapping CLIP."""
    bed = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "name", "ctx", "strand"])
    parts = bed["name"].str.split(":")
    out = pd.DataFrame({"gene_symbol": parts.str[0], "ts_mirna": parts.str[2]})
    return out.groupby(["ts_mirna", "gene_symbol"]).size().rename("clip_sites").reset_index()


def load_annotations() -> dict[str, dict]:
    d = json.loads((ANNOT_FULL if ANNOT_FULL.exists() else ANNOT).read_text())
    d.pop("_meta", None)
    return d


def annotation_frame(ann: dict[str, dict]) -> pd.DataFrame:
    rows = []
    for sym, a in ann.items():
        rows.append({"gene_symbol": sym, "entrez_id": a.get("entrez_id") or None, "gene_name": a.get("gene_name") or None,
                     "go_bp": a.get("go_bp") or "", "go_mf": a.get("go_mf") or "", "go_cc": a.get("go_cc") or "",
                     "kegg": a.get("kegg_pathway") or "", "reactome": a.get("reactome") or ""})
    return pd.DataFrame(rows)


def term_sets(ann_df: pd.DataFrame, column: str) -> dict[str, set[str]]:
    """term -> set of gene symbols, for one annotation column (';'-separated, deduplicated)."""
    out: dict[str, set[str]] = {}
    for sym, terms in zip(ann_df["gene_symbol"], ann_df[column]):
        for t in {t.strip() for t in str(terms).split(";") if t.strip()}:
            out.setdefault(t, set()).add(sym)
    return out
