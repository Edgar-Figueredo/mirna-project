"""Expression module: values must match the DASHR source; no zero filling; documented maths."""

import io
import math
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mirscope import expression as ex

REPO = Path(__file__).resolve().parents[2]
DB = REPO / "data" / "mirscope.db"
TSV = REPO / "data" / "processed" / "expression" / "dashr_mirna_expression.tsv"


def query(sql):
    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    try:
        return pd.read_sql_query(sql, con)
    finally:
        con.close()


needs_db = pytest.mark.skipif(not DB.exists() or not TSV.exists(), reason="data not available")


@pytest.fixture(scope="module")
def records():
    return ex.flag_arm_unresolved(ex.load_records(query))


# ── pure maths ────────────────────────────────────────────────────────────────
def toy():
    return pd.DataFrame({
        "record_id": range(7), "mimat_id": ["M5"] * 4 + ["M3"] * 3, "mature": ["x-5p"] * 4 + ["x-3p"] * 3,
        "arm": ["5p"] * 4 + ["3p"] * 3, "tissue": ["liver", "liver", "lung", "brain", "liver", "lung", "skin"],
        "peak_rpm": [10.0, 30.0, 5.0, 1.0, 20.0, 40.0, 2.0],
    })


def test_aggregate_max_and_median_keep_units_and_counts():
    a = ex.aggregate(toy(), "max").set_index(["mature", "tissue"])
    assert a.loc[("x-5p", "liver"), "value"] == 30.0 and a.loc[("x-5p", "liver"), "n_records"] == 2
    m = ex.aggregate(toy(), "median").set_index(["mature", "tissue"])
    assert m.loc[("x-5p", "liver"), "value"] == 20.0


def test_min_rpm_filters_rather_than_zeroes():
    a = ex.aggregate(toy(), "max", min_rpm=5.0)
    assert (a["value"] >= 5).all() and 0 not in a["value"].values
    assert ("x-5p", "brain") not in set(zip(a["mature"], a["tissue"]))


def test_matrix_keeps_absence_as_nan():
    m = ex.matrix(ex.aggregate(toy()), tissues=["liver", "lung", "brain", "skin"])
    assert math.isnan(m.loc["x-3p", "brain"]) and math.isnan(m.loc["x-5p", "skin"])
    assert not (m.fillna(-1) == 0).any().any()


def test_shares_sum_to_one_per_mature():
    sh = ex.shares(ex.aggregate(toy()))
    assert np.allclose(sh.groupby("mature")["share"].sum(), 1.0)


def test_arm_comparison_only_tissues_with_both_arms():
    both = ex.arm_comparison(ex.aggregate(toy()))
    assert set(both["tissue"]) == {"liver", "lung"}
    liver = both.set_index("tissue").loc["liver"]
    assert liver["log2_ratio"] == pytest.approx(math.log2(30 / 20))


def test_average_linkage_and_complete_cases():
    d = np.array([[0, 1, 9, 9], [1, 0, 9, 9], [9, 9, 0, 2], [9, 9, 2, 0]], float)
    order, merges = ex.average_linkage(d)
    assert merges[0][:2] == (0, 1) and merges[1][:2] == (2, 3) and merges[2][2] == pytest.approx(9.0)
    assert set(order[:2]) == {0, 1}
    m = pd.DataFrame([[1, 2, 3, 4], [2, 4, 6, 8], [8, 6, 4, 2], [np.nan, 1, 1, 1]],
                     index=pd.Index(["a", "b", "c", "d"], name="mature"), columns=list("pqrs"))
    c = ex.cluster(m)
    assert c is not None and "d" not in c.rows and len(c.rows) == 3


def test_exports_carry_metadata_and_original_values():
    f = ex.Filters()
    meta = ex.export_metadata(view="t", mirnas=["x-5p"], tissues=["liver"], filters=f)
    csv = ex.to_csv_bytes(ex.aggregate(toy()), meta).decode()
    assert csv.startswith("# source: DASHR 2.0")
    for k in ("exported_at", "unit", "aggregation", "transformation", "filters", "missing_values"):
        assert f"# {k}:" in csv
    body = pd.read_csv(io.StringIO(csv), comment="#")
    assert body["value"].max() == 40.0                         # original peak RPM, not log
    x = ex.to_xlsx_bytes({"data": body}, meta)
    if x is not None:
        sheets = pd.read_excel(io.BytesIO(x), sheet_name=None)
        assert set(sheets) == {"data", "metadata"} and "unit" in set(sheets["metadata"]["field"])


# ── against the real data ─────────────────────────────────────────────────────
@needs_db
def test_records_match_the_dashr_table(records):
    raw = pd.read_csv(TSV, sep="\t")
    raw = raw[raw["rnaClass"].isin(["mir-5p", "mir-3p"])]
    assert records["arm_unresolved"].sum() == 169
    resolved = records[~records["arm_unresolved"]]
    db_max = resolved.groupby(["mature", "tissue"])["peak_rpm"].max()
    raw_max = raw.groupby(["mirna_name", "tissue"])["peakRPM"].max()
    common = db_max.index.intersection(raw_max.index)
    assert len(common) > 9000
    assert np.allclose(db_max.loc[common].to_numpy(), raw_max.loc[common].to_numpy())
    assert (records["peak_rpm"] > 0).all()


@needs_db
def test_mir21_values(records):
    agg = ex.aggregate(records[records["mature"] == "hsa-miR-21-5p"], "max").set_index("tissue")
    assert agg.loc["peripheralbmc", "value"] == pytest.approx(226694.0214)
    assert agg.index.nunique() == 32
    liver3p = records[(records["mature"] == "hsa-miR-21-3p") & (records["tissue"] == "liver")]
    assert len(liver3p) == 3                                   # liver1/2/3 samples, aggregated explicitly


@needs_db
def test_samples_recovered_from_raw_dashr(records):
    if not ex.RAW_DASHR.exists():
        pytest.skip("raw DASHR loci table not available")
    s = ex.attach_samples(records)
    ok = s["dashr_sample"].notna()
    assert ok.mean() > 0.95
    first = s.loc[ok, "dashr_sample"].str.split(";").str[0].str.extract(r"^([a-z]+)")[0]
    assert (first == s.loc[ok, "tissue"]).all()
