"""Unit tests for scripts/04_generate_pymol.py."""

from __future__ import annotations

import importlib

from config import ColorConfig

generate_pymol = importlib.import_module("04_generate_pymol")

COLORS = ColorConfig(
    base_a="forest",
    base_u="firebrick",
    base_g="skyblue",
    base_c="yellow",
    five_prime_arm="orange",
    three_prime_arm="purple",
    terminal_loop="grey60",
    stem="teal",
    seed_region="magenta",
)


class TestCompressRanges:
    def test_single_contiguous_range(self) -> None:
        assert generate_pymol.compress_ranges([1, 2, 3, 4]) == "1-4"

    def test_multiple_ranges(self) -> None:
        assert generate_pymol.compress_ranges([1, 2, 3, 6, 7, 10]) == "1-3+6-7+10"

    def test_single_value(self) -> None:
        assert generate_pymol.compress_ranges([5]) == "5"

    def test_empty_list(self) -> None:
        assert generate_pymol.compress_ranges([]) == ""

    def test_unsorted_input_is_sorted(self) -> None:
        assert generate_pymol.compress_ranges([4, 1, 3, 2]) == "1-4"

    def test_duplicates_are_deduplicated(self) -> None:
        assert generate_pymol.compress_ranges([1, 1, 2, 2, 3]) == "1-3"


class TestBuildRegionColorCommands:
    def test_hairpin_uses_arm_and_loop_colors(self) -> None:
        features = {
            "five_prime_arm": [1, 10],
            "three_prime_arm": [20, 30],
            "terminal_loop": [11, 19],
            "stem_positions": list(range(1, 11)) + list(range(20, 31)),
        }
        commands = generate_pymol.build_region_color_commands("obj", features, COLORS)
        assert "color orange, obj and resi 1-10" in commands
        assert "color purple, obj and resi 20-30" in commands
        assert "color grey60, obj and resi 11-19" in commands

    def test_fallback_to_stem_color_without_loop(self) -> None:
        features = {
            "five_prime_arm": None,
            "three_prime_arm": None,
            "terminal_loop": None,
            "stem_positions": [1, 2, 3],
        }
        commands = generate_pymol.build_region_color_commands("obj", features, COLORS)
        assert "color teal, obj and resi 1-3" in commands

    def test_no_pairs_produces_empty_block(self) -> None:
        features = {
            "five_prime_arm": None,
            "three_prime_arm": None,
            "terminal_loop": None,
            "stem_positions": [],
        }
        assert generate_pymol.build_region_color_commands("obj", features, COLORS) == ""


class TestBuildBaseColorCommands:
    def test_all_four_bases_present(self) -> None:
        commands = generate_pymol.build_base_color_commands("obj", COLORS)
        assert "color forest, obj and resn A+RA+ADE+RAD and sticks" in commands
        assert "color firebrick, obj and resn U+RU+URA+URI and sticks" in commands
        assert "color skyblue, obj and resn G+RG+GUA+RGU and sticks" in commands
        assert "color yellow, obj and resn C+RC+CYT+RCY and sticks" in commands


class TestBuildSeedHighlightCommands:
    def test_with_seed_region(self) -> None:
        features = {"seed_region": [2, 8]}
        commands = generate_pymol.build_seed_highlight_commands("obj", features, COLORS)
        assert "color magenta, obj and resi 2-8 and sticks" in commands
        assert "label" in commands

    def test_without_seed_region(self) -> None:
        assert generate_pymol.build_seed_highlight_commands("obj", {"seed_region": None}, COLORS) == ""
