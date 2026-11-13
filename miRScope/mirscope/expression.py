"""Expression data layer and calculations (DASHR 2.0), no Streamlit or plotting here.

What the stored values are
--------------------------
`expression` in data/mirscope.db holds DASHR 2.0 loci-table records matched to a
mature miRNA (scripts/build_database.py from
data/processed/expression/dashr_mirna_expression.tsv, itself built by
scripts/analyze_dashr_expression.py from data/expression/dashr_loci_hg38.csv).

* rpm (shown as "peak RPM") = DASHR `peakRPM`, "Expression (reads per million)"
  of one sncRNA locus in ONE sample (DASHR readme, peaks_export_readme.txt).
  It is not a tissue mean.
* One tissue can have several DASHR samples (e.g. liver1/2/3) and a mature
  miRNA can come from several DASHR loci, so (mature, tissue) is NOT unique.
  Views aggregate explicitly (maximum or median across records) and always
  report how many records/samples were behind each value.
* No record != zero. DASHR lists detected peaks only; a tissue without a record
  is "no DASHR record", never 0. Matrices keep it as NaN.
* tissue_specificity = DASHR `tissueSpecificity`, "tissue specificity score",
  per locus and sample. DASHR does not document its formula or direction, so it
  is shown as provided and never used to rank tissues.
* conservation = DASHR `consMean0`, "evolutionary conservation of sncRNA loci
  (phastCons)", per DASHR locus.
* Relative expression computed here: share_t = value_t / sum(value over the
  tissues with a record). It describes how a miRNA's measured expression is
  distributed over the tissues where it was detected; it is not DASHR's score.
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

SOURCE = "DASHR 2.0 (Database of small human noncoding RNAs), loci table; matched to miRBase mature miRNAs"
UNIT = "peak RPM: DASHR peakRPM, reads per million of one locus in one sample"
TRANSFORM_LOG = "log2(peak RPM + 1)"
AGGREGATIONS = {
    "max": "Maximum across DASHR records (samples/loci) of the tissue",
    "median": "Median across DASHR records (samples/loci) of the tissue",
}
N_DASHR_SAMPLES = 42
RAW_DASHR = Path(__file__).resolve().parents[2] / "data" / "expression" / "dashr_loci_hg38.csv"
INTEGRATED_TSV = Path(__file__).resolve().parents[2] / "data" / "processed" / "expression" / "dashr_mirna_expression.tsv"


# ──────────────────────────────────────────────────────────────────────────────
# Loading
# ──────────────────────────────────────────────────────────────────────────────
RECORDS_SQL = """
SELECT e.id AS record_id, e.mimat_id, a.mirbase_name AS mature, a.arm, e.tissue,
       e.rpm AS peak_rpm, e.tissue_specificity AS dashr_tissue_specificity,
       e.conservation AS dashr_conservation, e.source
FROM expression e JOIN mature_arm a USING (mimat_id)
"""

MATURE_LOCI_SQL = """
SELECT la.mimat_id, l.gencode_name AS precursor, l.mi_id
FROM locus_arm la JOIN mirna_locus l USING (mi_id)
WHERE l.gencode_name IS NOT NULL
"""


def load_records(query: Callable[[str], pd.DataFrame]) -> pd.DataFrame:
    """Every stored expression record, original values, one row per DB row."""
    df = query(RECORDS_SQL)
    df["arm"] = df["arm"].fillna("unknown")
    return df


def mature_precursors(query: Callable[[str], pd.DataFrame]) -> pd.DataFrame:
    """mimat_id -> precursor(s). A mature miRNA can be produced by several loci."""
    return query(MATURE_LOCI_SQL)


def flag_arm_unresolved(records: pd.DataFrame, tsv: Path = INTEGRATED_TSV) -> pd.DataFrame:
    """Mark records whose arm DASHR did NOT resolve.

    DASHR class `mir-5p3pno` means the peak could not be assigned to 5p or 3p.
    169 such records were given a mature name by coordinate disambiguation during
    integration (match_method 'name+coord_disambig') and so sit in `expression`
    under a specific arm. They are flagged (arm_unresolved=True) so views can
    exclude them by default. Missing TSV -> nothing flagged.
    """
    out = records.copy()
    out["arm_unresolved"] = False
    if not Path(tsv).exists():
        return out
    t = pd.read_csv(tsv, sep="\t", usecols=["mirna_name", "tissue", "peakRPM", "rnaClass"])
    keys = set(map(tuple, t.loc[t["rnaClass"] == "mir-5p3pno", ["mirna_name", "tissue", "peakRPM"]].to_numpy()))
    resolved = set(map(tuple, t.loc[t["rnaClass"] != "mir-5p3pno", ["mirna_name", "tissue", "peakRPM"]].to_numpy()))
    k = list(zip(out["mature"], out["tissue"], out["peak_rpm"]))
    out["arm_unresolved"] = [x in keys and x not in resolved for x in k]
    return out


def attach_samples(records: pd.DataFrame, raw_csv: Path = RAW_DASHR) -> pd.DataFrame:
    """Recover the DASHR sample and locus behind each record (read-only join).

    The integrated table kept only the tissue word (liver1_ERP000773 -> liver).
    Each stored record is matched back to the raw DASHR loci table on
    (mature name, tissue, peakRPM). Ties (identical values from several loci or
    samples) are reported joined with ';'. Missing file -> columns left empty.
    """
    out = records.copy()
    out["dashr_sample"] = pd.NA
    out["dashr_locus"] = pd.NA
    if not Path(raw_csv).exists():
        return out
    raw = pd.read_csv(raw_csv, usecols=["rnaID", "rnaClass", "tissue", "peakRPM"], low_memory=False)
    raw = raw[raw["rnaClass"].isin(["mir-5p", "mir-3p"])]
    raw = raw.assign(mature=raw["rnaID"].astype(str).str.split(":").str[-1],
                     tissue_word=raw["tissue"].astype(str).str.extract(r"^([a-z]+)")[0])
    grouped = (raw.groupby(["mature", "tissue_word", "peakRPM"])
                  .agg(dashr_sample=("tissue", lambda s: ";".join(sorted(set(s)))),
                       dashr_locus=("rnaID", lambda s: ";".join(sorted(set(s)))))
                  .reset_index())
    m = out.drop(columns=["dashr_sample", "dashr_locus"]).merge(
        grouped, left_on=["mature", "tissue", "peak_rpm"], right_on=["mature", "tissue_word", "peakRPM"], how="left")
    return m.drop(columns=["tissue_word", "peakRPM"])


# ──────────────────────────────────────────────────────────────────────────────
# Filters and aggregation
# ──────────────────────────────────────────────────────────────────────────────
@dataclass
class Filters:
    arms: tuple[str, ...] = ("5p", "3p")
    tissues: tuple[str, ...] = ()          # empty = all
    min_rpm: float = 0.0
    aggregation: str = "max"
    include_unresolved: bool = False        # DASHR mir-5p3pno records with an integration-assigned arm

    def describe(self) -> str:
        parts = [f"arms={'+'.join(self.arms)}",
                 f"tissues={'all' if not self.tissues else ','.join(self.tissues)}",
                 f"min aggregated peak RPM={self.min_rpm:g}",
                 f"aggregation={self.aggregation} ({AGGREGATIONS[self.aggregation]})",
                 "arm-unresolved DASHR records (mir-5p3pno) " + ("included" if self.include_unresolved else "excluded")]
        return "; ".join(parts)


def filter_records(records: pd.DataFrame, f: Filters, mimats: list[str] | None = None) -> pd.DataFrame:
    df = records
    if mimats is not None:
        df = df[df["mimat_id"].isin(mimats)]
    df = df[df["arm"].isin(f.arms)]
    if not f.include_unresolved and "arm_unresolved" in df:
        df = df[~df["arm_unresolved"]]
    if f.tissues:
        df = df[df["tissue"].isin(f.tissues)]
    return df


def aggregate(records: pd.DataFrame, how: str = "max", min_rpm: float = 0.0) -> pd.DataFrame:
    """One value per (mature, tissue): the aggregate over that tissue's records.

    Columns: mimat_id, mature, arm, tissue, value, n_records, rpm_min, rpm_max.
    `value` keeps the original unit (peak RPM). Rows below min_rpm are dropped
    (filtered, not zeroed).
    """
    if how not in AGGREGATIONS:
        raise ValueError(how)
    if records.empty:
        return pd.DataFrame(columns=["mimat_id", "mature", "arm", "tissue", "value", "n_records", "rpm_min", "rpm_max"])
    g = records.groupby(["mimat_id", "mature", "arm", "tissue"], as_index=False)
    agg = g.agg(value=("peak_rpm", how), n_records=("peak_rpm", "size"),
                rpm_min=("peak_rpm", "min"), rpm_max=("peak_rpm", "max"))
    if min_rpm > 0:
        agg = agg[agg["value"] >= min_rpm]
    return agg.reset_index(drop=True)


def log2p1(values):
    return np.log2(np.asarray(values, dtype=float) + 1.0)


def matrix(agg: pd.DataFrame, rows: list[str] | None = None, tissues: list[str] | None = None) -> pd.DataFrame:
    """Wide mature x tissue matrix of the aggregated value; NaN = no DASHR record."""
    m = agg.pivot_table(index="mature", columns="tissue", values="value", aggfunc="first")
    if rows is not None:
        m = m.reindex(rows)
    if tissues is not None:
        m = m.reindex(columns=tissues)
    return m


def shares(agg: pd.DataFrame) -> pd.DataFrame:
    """Relative expression per mature: value / sum over its tissues with a record."""
    out = agg.copy()
    out["share"] = out["value"] / out.groupby("mature")["value"].transform("sum")
    out["rank"] = out.groupby("mature")["value"].rank(ascending=False, method="first").astype(int)
    return out.sort_values(["mature", "rank"])


def arm_comparison(agg: pd.DataFrame) -> pd.DataFrame:
    """Tissues where BOTH a 5p and a 3p arm have a record, side by side.

    log2_ratio = log2(5p / 3p). Positive: higher 5p peak RPM in that tissue.
    Describes measured abundance only; it is not evidence of arm selection.
    """
    five = agg[agg["arm"] == "5p"].groupby("tissue").agg(mature_5p=("mature", "first"), rpm_5p=("value", "sum"))
    three = agg[agg["arm"] == "3p"].groupby("tissue").agg(mature_3p=("mature", "first"), rpm_3p=("value", "sum"))
    both = five.join(three, how="inner").reset_index()
    both["log2_ratio"] = np.log2(both["rpm_5p"] / both["rpm_3p"])
    both["higher"] = np.where(both["log2_ratio"] > 1, "5p ≥2× higher",
                              np.where(both["log2_ratio"] < -1, "3p ≥2× higher", "within 2×"))
    return both.sort_values("log2_ratio", ascending=False)


# ──────────────────────────────────────────────────────────────────────────────
# Hierarchical clustering (numpy, no imputation)
# ──────────────────────────────────────────────────────────────────────────────
@dataclass
class Clustering:
    rows: list[str]
    cols: list[str]
    row_order: list[int]
    col_order: list[int]
    row_merges: list[tuple[int, int, float]] = field(default_factory=list)
    method: str = ("hierarchical, average linkage, distance = 1 − Pearson correlation of "
                   "log2(peak RPM + 1) profiles; complete cases only (no imputation)")


def correlation_distance(x: np.ndarray) -> np.ndarray:
    """1 − Pearson correlation between rows. Constant rows get distance 1 to all."""
    xc = x - x.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(xc, axis=1)
    norm[norm == 0] = np.inf
    corr = (xc @ xc.T) / np.outer(norm, norm)
    d = 1.0 - corr
    np.fill_diagonal(d, 0.0)
    return np.clip(d, 0.0, 2.0)


def average_linkage(d: np.ndarray) -> tuple[list[int], list[tuple[int, int, float]]]:
    """UPGMA on a distance matrix. Returns leaf order and merges (a, b, height).

    Cluster ids: leaves 0..n-1, merged clusters n, n+1, ... (scipy convention).
    Deterministic: ties broken by lowest index.
    """
    n = d.shape[0]
    if n == 1:
        return [0], []
    clusters = {i: [i] for i in range(n)}
    dist = {(i, j): d[i, j] for i in range(n) for j in range(i + 1, n)}
    merges = []
    nxt = n
    while len(clusters) > 1:
        (a, b), h = min(dist.items(), key=lambda kv: (kv[1], kv[0]))
        members = clusters.pop(a) + clusters.pop(b)
        dist = {k: v for k, v in dist.items() if a not in k and b not in k}
        for c, cm in clusters.items():
            dist[(c, nxt)] = float(np.mean([d[p, q] for p in members for q in cm]))
        clusters[nxt] = members
        merges.append((a, b, h))
        nxt += 1
    order = clusters[nxt - 1]
    return order, merges


def cluster(m: pd.DataFrame, min_rows: int = 3) -> Clustering | None:
    """Cluster rows and columns of a mature x tissue matrix of peak RPM.

    Only complete cases: rows with a value in every column. Returns None when
    fewer than `min_rows` rows or 3 columns remain.
    """
    complete = m.dropna(axis=0, how="any")
    if complete.shape[0] < min_rows or complete.shape[1] < 3:
        return None
    x = log2p1(complete.to_numpy())
    row_order, merges = average_linkage(correlation_distance(x))
    col_order, _ = average_linkage(correlation_distance(x.T))
    return Clustering(rows=list(complete.index), cols=list(complete.columns),
                      row_order=row_order, col_order=col_order, row_merges=merges)


def dendrogram_segments(c: Clustering) -> pd.DataFrame:
    """Line segments (x = height, y = leaf position) for a row dendrogram."""
    n = len(c.rows)
    pos = {leaf: i for i, leaf in enumerate(c.row_order)}
    ypos = {i: float(pos[i]) for i in range(n)}
    xpos = {i: 0.0 for i in range(n)}
    segs = []
    for k, (a, b, h) in enumerate(c.row_merges):
        cid = n + k
        for child in (a, b):
            segs.append({"x": xpos[child], "x2": h, "y": ypos[child], "y2": ypos[child]})
        segs.append({"x": h, "x2": h, "y": ypos[a], "y2": ypos[b]})
        ypos[cid] = (ypos[a] + ypos[b]) / 2
        xpos[cid] = h
    return pd.DataFrame(segs)


# ──────────────────────────────────────────────────────────────────────────────
# Export
# ──────────────────────────────────────────────────────────────────────────────
def export_metadata(*, view: str, mirnas: list[str], tissues: list[str], filters: Filters,
                    transformation: str = "none (original DASHR peak RPM)", extra: dict | None = None) -> dict:
    meta = {
        "source": SOURCE,
        "source_files": "data/mirscope.db table expression <- data/processed/expression/dashr_mirna_expression.tsv "
                        "<- data/expression/dashr_loci_hg38.csv (DASHR loci table)",
        "exported_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "view": view,
        "mirnas": "; ".join(mirnas) if mirnas else "all",
        "tissues": "; ".join(tissues) if tissues else "all",
        "unit": UNIT,
        "aggregation": AGGREGATIONS[filters.aggregation],
        "transformation": transformation,
        "filters": filters.describe(),
        "missing_values": "empty = no DASHR record for that miRNA in that tissue (not zero)",
    }
    if extra:
        meta.update(extra)
    return meta


def to_csv_bytes(df: pd.DataFrame, meta: dict) -> bytes:
    """CSV with the metadata as leading '# key: value' lines."""
    head = "".join(f"# {k}: {v}\n" for k, v in meta.items())
    return (head + df.to_csv(index=False)).encode("utf-8")


def to_xlsx_bytes(sheets: dict[str, pd.DataFrame], meta: dict) -> bytes | None:
    """XLSX with one sheet per table plus a 'metadata' sheet. None if openpyxl is missing."""
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        return None
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name[:31], index=df.index.name is not None)
        pd.DataFrame({"field": list(meta), "value": [str(v) for v in meta.values()]}).to_excel(
            xw, sheet_name="metadata", index=False)
    return buf.getvalue()


def fmt_rpm(v: float) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "—"
    return f"{v:,.0f}" if v >= 100 else f"{v:,.2f}"
