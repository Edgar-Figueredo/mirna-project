"""Tests for precursor -> mature-arm lookup against the real master table."""

import pytest

from mirnascope.structure.data_loader import DEFAULT_DATA_ROOT, miRNADataCache

pytestmark = pytest.mark.skipif(
    not (DEFAULT_DATA_ROOT / "master_table_arm_level.tsv").exists(),
    reason="processed data not available",
)


def _names(precursor: str) -> list[str]:
    return sorted(a["mirbase_name"] for a in miRNADataCache().get_mature_arms_by_precursor(precursor))


def test_exact_precursor_match():
    """MIR21 must not pick up miR-210, miR-211, ..."""
    assert _names("MIR21") == ["hsa-miR-21-3p", "hsa-miR-21-5p"]


def test_let7_paralog():
    assert _names("MIRLET7A1") == ["hsa-let-7a-3p", "hsa-let-7a-5p"]
    assert _names("MIRLET7A2") == ["hsa-let-7a-2-3p"]


def test_unknown_precursor_returns_empty():
    assert _names("MIR_DOES_NOT_EXIST") == []
