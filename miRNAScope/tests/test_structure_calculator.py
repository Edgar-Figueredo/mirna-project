"""Unit tests for structure_calculator module."""

import pytest
from mirnascope.structure.structure_calculator import StructureCalculator, StructureCoordinates


def test_fallback_layout_basic():
    """Test fallback (non-ViennaRNA) layout generation."""
    seq = "AUGC"
    struct = "(())"
    coords = StructureCalculator.compute_layout(seq, struct)

    assert isinstance(coords, StructureCoordinates)
    assert len(coords.nodes) == 4
    assert len(coords.edges) > 0
    assert all(node["label"] in "AUGC" for node in coords.nodes)


def test_seed_region_detection():
    """Test seed region identification."""
    seq = "AUGCACUGAGUCAGUGAUG"
    struct = "(((((((((()))))))))"
    seed = "AUGCAC"

    coords = StructureCalculator.compute_layout(seq, struct, seed_sequence=seed)
    assert coords.seed_region is not None
    start, end = coords.seed_region
    assert seq[start:end] == seed


def test_nucleotide_classification():
    """Test nucleotide type classification."""
    assert StructureCalculator._nucleotide_class("A") == "A"
    assert StructureCalculator._nucleotide_class("U") == "U"
    assert StructureCalculator._nucleotide_class("G") == "G"
    assert StructureCalculator._nucleotide_class("C") == "C"
    assert StructureCalculator._nucleotide_class("X") == "N"


def test_pair_type():
    """Test base-pair type determination."""
    assert StructureCalculator._pair_type("G", "C") == "GC"
    assert StructureCalculator._pair_type("A", "U") == "AU"
    assert StructureCalculator._pair_type("G", "U") == "GU"
    assert StructureCalculator._pair_type("C", "A") == "other"
    # Order-independent, and DNA T is treated as U
    assert StructureCalculator._pair_type("C", "G") == "GC"
    assert StructureCalculator._pair_type("U", "G") == "GU"
    assert StructureCalculator._pair_type("A", "T") == "AU"
    assert StructureCalculator._pair_type("T", "G") == "GU"
    assert StructureCalculator._pair_type("A", "G") == "other"


def test_nodes_have_coordinates():
    """Test that all nodes have valid XY coordinates."""
    seq = "AUGCAUGCAUGC"
    struct = "((()))(()())"
    coords = StructureCalculator.compute_layout(seq, struct)

    for node in coords.nodes:
        assert "x" in node and "y" in node
        assert isinstance(node["x"], (int, float))
        assert isinstance(node["y"], (int, float))


def test_paired_flag():
    """Test that paired nodes are correctly marked."""
    seq = "AUGCACUGAGUC"
    struct = "((((((())))"
    coords = StructureCalculator.compute_layout(seq, struct)

    paired_count = sum(1 for node in coords.nodes if node["paired"])
    assert paired_count > 0


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
