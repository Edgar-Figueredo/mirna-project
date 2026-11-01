"""Layout algorithm of scripts/build_structure_layouts.py on synthetic structures.

Runs without the database and without ViennaRNA (the ladder needs neither).
"""

import importlib.util
import math
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "build_structure_layouts.py"
spec = importlib.util.spec_from_file_location("build_structure_layouts", SCRIPT)
bsl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bsl)


def dist(x, y, a, b):
    return math.hypot(x[a] - x[b], y[a] - y[b])


@pytest.mark.parametrize("db,single", [
    ("((((...))))", True),
    ("..((((.((...)).))))...", True),
    ("((((...))((...))))", False),
    ("((...))((...))", False),       # two hairpins side by side: no enclosing pair
    ("......", False),
])
def test_single_hairpin_classification(db, single):
    assert bsl.is_single_hairpin(db) is single


@pytest.mark.parametrize("db", [
    "((((...))))",                                  # 3-nt apical loop
    "(((((((.....)))))))",
    "..((((.((((.....)))).))))...",                 # bulges on both sides
    "((((((.....((((((........))))))......))))))",  # big internal loop
    "(((((.....((((((((((......))))))))))))))).",   # large one-sided bulge
    "....((((((((((((((((..((((((((.....)))...))))).))))))))))))))))....",
])
def test_ladder_keeps_every_nucleotide_apart(db):
    x, y = bsl.ladder_layout(db)
    assert len(x) == len(y) == len(db)
    assert all(math.isfinite(v) for v in x + y)
    assert bsl.min_distance(x, y) >= bsl.DEFAULT_MIN_DIST


def test_ladder_pairs_are_horizontal_rungs():
    db = "..((((.((...)).))))..."
    x, y = bsl.ladder_layout(db)
    for i, j in bsl.pairs_from_dot_bracket(db):
        assert y[i] == pytest.approx(y[j])
        assert x[i] == pytest.approx(-bsl.HALF) and x[j] == pytest.approx(bsl.HALF)


def test_three_nt_loop_closes_on_the_closing_nucleotide():
    """Regression: spacing the loop at 2π/m put the last loop nt on top of j."""
    db = "((((...))))"
    x, y = bsl.ladder_layout(db)
    i, j = 3, 7
    for k in range(i, j):                      # consecutive steps around the loop
        assert dist(x, y, k, k + 1) == pytest.approx(bsl.STEP, rel=1e-6)
    assert dist(x, y, 6, j) >= bsl.DEFAULT_MIN_DIST
    assert all(y[k] > y[i] for k in range(i + 1, j))   # loop above the closing pair


def test_tails_diverge_downwards():
    db = "....((((...))))...."
    x, y = bsl.ladder_layout(db)
    assert all(y[k] < 0 for k in range(4)) and all(y[k] < 0 for k in range(15, 19))
    assert x[0] < x[3] and x[18] > x[15]


def test_structural_regions():
    db = "..((((.((...))..))))..."
    r = bsl.structural_regions(db)
    assert r[0] == r[-1] == "exterior"
    assert r[6] == r[14] == r[15] == "internal_loop"   # unpaired on both sides of pair (5, 16)
    assert r[10] == "apical_loop"
    assert bsl.structural_regions("(((.((...)))))")[3] == "bulge"
    assert bsl.structural_regions("((.((...)).((...))..))")[2] == "multiloop"
    assert bsl.structural_regions("((..((...))..))")[2] == "internal_loop"


def test_minus_strand_mapping_and_offsets():
    # precursor of 20 nt on the minus strand at genomic 1001..1020
    seq = "AAAACCCCGGGGTTTTACGT"
    locus = {"start": 1001, "end": 1020, "strand": "-"}
    arm = {"mimat_id": "M1", "mirbase_name": "x-5p", "arm": "5p",
           "arm_start": 1013, "arm_end": 1017, "sequence": "CCCCG"}   # idx 3..7 expected
    extra, cuts, offsets = bsl.map_matures(seq, locus, [arm])
    m = extra["matures"][0]
    assert (m["start"], m["end"]) == (3, 7)
    assert (m["seed_start"], m["seed_end"]) == (4, 7)
    # annotated CCCCG occurs at 4, GFF3 says 3 -> offset +1 recorded, regions not moved
    assert offsets[0]["status"] == "shifted" and offsets[0]["offset"] == 1
    assert extra["arm"][3] == "5p" and extra["arm"][8] is None
    assert cuts["drosha_5p"] == 2 and cuts["dicer_5p"] == 7 and cuts["drosha_3p"] is None


def test_unknown_arm_is_not_imputed():
    seq = "A" * 30
    locus = {"start": 1, "end": 30, "strand": "+"}
    arm = {"mimat_id": "M1", "mirbase_name": "x", "arm": "unknown",
           "arm_start": 5, "arm_end": 26, "sequence": ""}
    extra, cuts, offsets = bsl.map_matures(seq, locus, [arm])
    assert all(a is None for a in extra["arm"])
    assert offsets[0]["status"] == "no_sequence"
    assert all(v is None for k, v in cuts.items() if k != "convention")


def test_length_mismatch_is_not_evaluable():
    extra, cuts, offsets = bsl.map_matures("A" * 50, {"start": 1, "end": 72, "strand": "+"},
                                           [{"mimat_id": "M", "mirbase_name": "x-5p", "arm": "5p",
                                             "arm_start": 5, "arm_end": 26, "sequence": "A"}])
    assert extra["coord_mapping"].startswith("not_evaluable")
    assert offsets[0]["status"] == "not_evaluable"
