"""Unit tests for scripts/03_parse_rosetta_results.py.

The module name starts with a digit (not a valid Python identifier), so it
is loaded via ``importlib.import_module`` exactly as the numbered stage
scripts import each other's siblings.
"""

from __future__ import annotations

import importlib
from pathlib import Path

import pytest

parse_rosetta_results = importlib.import_module("03_parse_rosetta_results")


SCORE_SC_CONTENT = """SEQUENCE:
SCORE:     score     fa_atr     fa_rep description
SCORE:    -45.231     -80.1       12.4 S_000001
SCORE:    -52.876     -85.3       11.1 S_000002
SCORE:    -30.112     -70.0       15.9 S_000003
"""


class TestParseScoreFile:
    def test_parses_all_rows(self, tmp_path: Path) -> None:
        path = tmp_path / "score.sc"
        path.write_text(SCORE_SC_CONTENT, encoding="utf-8")
        df = parse_rosetta_results.parse_score_file(path)
        assert len(df) == 3
        assert list(df.columns) == ["score", "fa_atr", "fa_rep", "description"]

    def test_missing_file_raises(self, tmp_path: Path) -> None:
        with pytest.raises(parse_rosetta_results.ScoreFileError, match="not found"):
            parse_rosetta_results.parse_score_file(tmp_path / "missing.sc")

    def test_no_score_lines_raises(self, tmp_path: Path) -> None:
        path = tmp_path / "empty.sc"
        path.write_text("SEQUENCE:\n", encoding="utf-8")
        with pytest.raises(parse_rosetta_results.ScoreFileError, match="No SCORE"):
            parse_rosetta_results.parse_score_file(path)

    def test_malformed_row_is_skipped_not_fatal(self, tmp_path: Path) -> None:
        content = SCORE_SC_CONTENT + "SCORE:   incomplete_row\n"
        path = tmp_path / "score.sc"
        path.write_text(content, encoding="utf-8")
        df = parse_rosetta_results.parse_score_file(path)
        assert len(df) == 3  # the malformed row is dropped, not counted


class TestSelectBestModel:
    def test_selects_minimum_score(self, tmp_path: Path) -> None:
        path = tmp_path / "score.sc"
        path.write_text(SCORE_SC_CONTENT, encoding="utf-8")
        df = parse_rosetta_results.parse_score_file(path)
        tag, score = parse_rosetta_results.select_best_model(df)
        assert tag == "S_000002"
        assert score == pytest.approx(-52.876)

    def test_missing_column_raises(self, tmp_path: Path) -> None:
        path = tmp_path / "score.sc"
        path.write_text(SCORE_SC_CONTENT, encoding="utf-8")
        df = parse_rosetta_results.parse_score_file(path)
        with pytest.raises(parse_rosetta_results.ScoreFileError, match="not found"):
            parse_rosetta_results.select_best_model(df, score_column="does_not_exist")


class TestProcessPrecursor:
    def test_no_score_file_reports_status(self, tmp_path: Path) -> None:
        result = parse_rosetta_results.process_precursor(
            name="MIR1",
            slug="MIR1",
            rosetta_dir=tmp_path,
            pdb_dir=tmp_path / "pdb",
            extract_exe=None,
        )
        assert result.status == "no_score_file"
        assert result.pdb_path is None

    def test_extraction_skipped_without_executable(self, tmp_path: Path) -> None:
        job_dir = tmp_path / "MIR1"
        job_dir.mkdir()
        (job_dir / "MIR1.score.sc").write_text(SCORE_SC_CONTENT, encoding="utf-8")
        result = parse_rosetta_results.process_precursor(
            name="MIR1",
            slug="MIR1",
            rosetta_dir=tmp_path,
            pdb_dir=tmp_path / "pdb",
            extract_exe=None,
        )
        assert result.status == "extraction_skipped"
        assert result.best_tag == "S_000002"
        assert result.n_decoys_scored == 3
