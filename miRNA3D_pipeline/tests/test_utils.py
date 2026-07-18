"""Unit tests for scripts/utils.py."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from conftest import MIR1_1_SEQUENCE, MIR1_1_STRUCTURE
from utils import (
    InputTableError,
    SequenceValidationError,
    analyze_secondary_structure,
    contact_map,
    dna_to_rna,
    gc_content,
    load_precursors,
    parse_base_pairs,
    radius_of_gyration,
    retry,
    run_command,
    sanitize_filename,
    validate_dot_bracket,
    validate_sequence,
    write_fasta,
)


class TestDnaToRna:
    def test_converts_thymine(self) -> None:
        assert dna_to_rna("ACGT") == "ACGU"

    def test_lowercase(self) -> None:
        assert dna_to_rna("acgt") == "ACGU"

    def test_already_rna_is_noop(self) -> None:
        assert dna_to_rna("ACGU") == "ACGU"


class TestSanitizeFilename:
    def test_replaces_illegal_chars(self) -> None:
        assert sanitize_filename("hsa-mir-29a/b") == "hsa-mir-29a_b"

    def test_preserves_safe_chars(self) -> None:
        assert sanitize_filename("MIR29A.1") == "MIR29A.1"


class TestValidateSequence:
    def test_valid_sequence_passes(self) -> None:
        validate_sequence("test", "ACGU")

    def test_empty_sequence_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="empty"):
            validate_sequence("test", "")

    def test_illegal_character_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="illegal"):
            validate_sequence("test", "ACGUX")

    def test_dna_before_conversion_raises(self) -> None:
        with pytest.raises(SequenceValidationError):
            validate_sequence("test", "ACGT")


class TestValidateDotBracket:
    def test_valid_structure_passes(self) -> None:
        validate_dot_bracket("test", "ACGU", "(.).")

    def test_length_mismatch_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="length"):
            validate_dot_bracket("test", "ACGU", "(.)")

    def test_unbalanced_open_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="unbalanced"):
            validate_dot_bracket("test", "ACGU", "((.)")

    def test_unbalanced_close_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="unbalanced"):
            validate_dot_bracket("test", "ACGU", "(.))")

    def test_illegal_character_raises(self) -> None:
        with pytest.raises(SequenceValidationError, match="illegal"):
            validate_dot_bracket("test", "ACGU", "(.X)")


class TestLoadPrecursors:
    def test_loads_valid_records(self, sample_tsv: Path) -> None:
        records = load_precursors(sample_tsv)
        assert len(records) == 2
        assert records[0].name in {"MIR1-1", "MIR100"}

    def test_sorted_by_name(self, sample_tsv: Path) -> None:
        records = load_precursors(sample_tsv)
        assert [r.name for r in records] == sorted(r.name for r in records)

    def test_dna_converted_to_rna(self, sample_tsv: Path) -> None:
        records = load_precursors(sample_tsv)
        for record in records:
            assert "T" not in record.sequence

    def test_missing_file_raises(self, tmp_path: Path) -> None:
        with pytest.raises(InputTableError, match="not found"):
            load_precursors(tmp_path / "does_not_exist.tsv")

    def test_missing_column_raises(self, tmp_path: Path) -> None:
        path = tmp_path / "bad.tsv"
        path.write_text("name\tlength\tsequence\n MIR1\t4\tACGU\n", encoding="utf-8")
        with pytest.raises(InputTableError, match="Missing required column"):
            load_precursors(path)

    def test_conflicting_duplicate_names_raise(self, tmp_path: Path) -> None:
        path = tmp_path / "dup.tsv"
        path.write_text(
            "name\tlength\tsequence\tstructure\tdelta_G\n"
            "MIR1\t4\tACGU\t(.).\t-1.0\n"
            "MIR1\t4\tACGU\t(..)\t-2.0\n",
            encoding="utf-8",
        )
        with pytest.raises(InputTableError, match="conflicting"):
            load_precursors(path)

    def test_fully_duplicate_rows_are_collapsed(self, tmp_path: Path) -> None:
        path = tmp_path / "dup_ok.tsv"
        path.write_text(
            "name\tlength\tsequence\tstructure\tdelta_G\n"
            "MIR1\t4\tACGU\t(.).\t-1.0\n"
            "MIR1\t4\tACGU\t(.).\t-1.0\n",
            encoding="utf-8",
        )
        records = load_precursors(path)
        assert len(records) == 1

    def test_declared_length_mismatch_raises(self, tmp_path: Path) -> None:
        path = tmp_path / "badlen.tsv"
        path.write_text(
            "name\tlength\tsequence\tstructure\tdelta_G\nMIR1\t99\tACGU\t(.).\t-1.0\n",
            encoding="utf-8",
        )
        with pytest.raises(InputTableError, match="declared length"):
            load_precursors(path)


class TestParseBasePairs:
    def test_simple_hairpin(self) -> None:
        pairs = parse_base_pairs("((..))")
        assert pairs[0] == 5
        assert pairs[5] == 0
        assert pairs[1] == 4

    def test_no_pairs(self) -> None:
        assert parse_base_pairs("....") == {}

    def test_unmatched_close_raises(self) -> None:
        with pytest.raises(SequenceValidationError):
            parse_base_pairs("(.))")

    def test_unmatched_open_raises(self) -> None:
        with pytest.raises(SequenceValidationError):
            parse_base_pairs("((.)")


class TestGcContent:
    def test_all_gc(self) -> None:
        assert gc_content("GGCC") == 1.0

    def test_no_gc(self) -> None:
        assert gc_content("AUAU") == 0.0

    def test_mixed(self) -> None:
        assert gc_content("AUGC") == pytest.approx(0.5)

    def test_empty(self) -> None:
        assert gc_content("") == 0.0


class TestAnalyzeSecondaryStructure:
    def test_mir1_1_terminal_loop(self) -> None:
        features = analyze_secondary_structure(MIR1_1_SEQUENCE, MIR1_1_STRUCTURE)
        assert features.terminal_loop == (32, 36)
        assert features.loop_size == 5

    def test_mir1_1_arms(self) -> None:
        features = analyze_secondary_structure(MIR1_1_SEQUENCE, MIR1_1_STRUCTURE)
        assert features.five_prime_arm is not None
        assert features.three_prime_arm is not None
        assert features.five_prime_arm[0] == 1
        assert features.three_prime_arm[1] == len(MIR1_1_SEQUENCE) - 1

    def test_seed_region_default(self) -> None:
        features = analyze_secondary_structure(MIR1_1_SEQUENCE, MIR1_1_STRUCTURE)
        assert features.seed_region == (2, 8)

    def test_custom_seed_region(self) -> None:
        features = analyze_secondary_structure(MIR1_1_SEQUENCE, MIR1_1_STRUCTURE, seed_start=1, seed_end=5)
        assert features.seed_region == (1, 5)

    def test_gc_content_matches(self) -> None:
        features = analyze_secondary_structure(MIR1_1_SEQUENCE, MIR1_1_STRUCTURE)
        assert features.gc_content == pytest.approx(gc_content(MIR1_1_SEQUENCE))

    def test_unstructured_sequence_has_no_loop(self) -> None:
        features = analyze_secondary_structure("ACGUACGU", "........")
        assert features.terminal_loop is None
        assert features.num_base_pairs == 0


class TestWriteFasta:
    def test_writes_header_and_sequence(self, tmp_path: Path) -> None:
        path = tmp_path / "out.fasta"
        write_fasta(path, "MIR1", "ACGUACGU")
        content = path.read_text(encoding="utf-8")
        assert content.startswith(">MIR1\n")
        assert "ACGUACGU" in content

    def test_wraps_long_sequences(self, tmp_path: Path) -> None:
        path = tmp_path / "out.fasta"
        write_fasta(path, "MIR1", "A" * 200, line_width=80)
        lines = path.read_text(encoding="utf-8").splitlines()
        assert all(len(line) <= 80 for line in lines[1:])


class TestRetry:
    def test_succeeds_without_retry(self) -> None:
        calls = []

        @retry(max_attempts=3, delay_seconds=0)
        def f() -> str:
            calls.append(1)
            return "ok"

        assert f() == "ok"
        assert len(calls) == 1

    def test_retries_then_succeeds(self) -> None:
        calls = []

        @retry(max_attempts=3, delay_seconds=0)
        def f() -> str:
            calls.append(1)
            if len(calls) < 3:
                raise ValueError("boom")
            return "ok"

        assert f() == "ok"
        assert len(calls) == 3

    def test_exhausts_and_raises(self) -> None:
        @retry(max_attempts=2, delay_seconds=0)
        def f() -> None:
            raise ValueError("always fails")

        with pytest.raises(ValueError, match="always fails"):
            f()


class TestRunCommand:
    def test_successful_command(self) -> None:
        result = run_command(["echo", "hello"])
        assert result.returncode == 0
        assert "hello" in result.stdout

    def test_nonzero_exit_is_reported_not_raised(self) -> None:
        result = run_command(["python3", "-c", "import sys; sys.exit(3)"])
        assert result.returncode == 3

    def test_timeout_is_reported(self) -> None:
        result = run_command(["sleep", "5"], timeout_seconds=0.1)
        assert result.timed_out is True


class TestGeometryHelpers:
    def test_radius_of_gyration_of_symmetric_points(self) -> None:
        coords = np.array([[1.0, 0, 0], [-1.0, 0, 0], [0, 1.0, 0], [0, -1.0, 0]])
        assert radius_of_gyration(coords) == pytest.approx(1.0)

    def test_radius_of_gyration_empty(self) -> None:
        assert radius_of_gyration(np.empty((0, 3))) == 0.0

    def test_contact_map_self_contact(self) -> None:
        coords = np.array([[0.0, 0, 0], [1.0, 0, 0], [100.0, 0, 0]])
        cmap = contact_map(coords, cutoff_angstrom=10.0)
        assert cmap[0, 1]
        assert not cmap[0, 2]
        assert cmap[0, 0]  # self-distance is 0, always "in contact"
