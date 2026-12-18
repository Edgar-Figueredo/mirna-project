"""SVG renderer on a hand-built StructureRecord (no database needed)."""

import re

import pytest

from mirscope.structure.model import Mature, StructureRecord, pairs_from_dot_bracket
from mirscope.structure.render_svg import (Annotation, nucleotide_class, pair_diff, pair_type,
                                           render_comparison_svg, render_svg)


def make_record():
    seq, db = "GGGAAAUCCC", "(((....)))"
    x = [-20, -20, -20, -24, 0, 24, 20, 20, 20, 20]
    y = [0, 20, 40, 58, 75, 58, 40, 40, 20, 0]
    n = len(seq)
    return StructureRecord(
        mi_id="MI0", name="TEST", mirbase_name="hsa-mir-test", sequence=seq, dot_bracket=db,
        pairs=pairs_from_dot_bracket(db), x=tuple(x), y=tuple(y), layout_type="ladder",
        renderer_version="ladder-1.0.0", min_nt_distance=16.0,
        struct_regions=("stem",) * 3 + ("apical_loop",) * 4 + ("stem",) * 3,
        arm=("5p",) * 3 + (None,) * 7, seed=(None, 0, 0) + (None,) * 7, flank=(False,) * n,
        matures=(Mature("M1", "t-5p", "5p", 0, 2, 1, 2, "mapped"),), coord_mapping="ok",
        cuts={"drosha_5p": None, "dicer_5p": 2, "dicer_3p": None, "drosha_3p": None},
        arm_offsets=({"status": "exact", "offset": 0},), mfe=-3.2, viennarna_version="2.7.2",
    )


def test_pair_type_and_nucleotides():
    assert pair_type("G", "C") == pair_type("C", "G") == "GC"
    assert pair_type("A", "U") == pair_type("A", "T") == "AU"
    assert pair_type("U", "G") == pair_type("T", "G") == "GU"
    assert pair_type("A", "G") == "other"
    assert [nucleotide_class(c) for c in "ACGUTX"] == ["A", "C", "G", "U", "U", "N"]


def test_svg_nucleotides_and_pairs_match_input():
    rec = make_record()
    svg = render_svg(rec)
    letters = re.findall(r'<g class="nt[^"]*" data-pos="(\d+)"[^>]*>.*?<text[^>]*>(.)</text>', svg)
    assert "".join(b for _, b in letters) == rec.sequence
    pairs = {(int(i) - 1, int(j) - 1) for i, j in re.findall(r'class="bp bp-\w+" data-i="(\d+)" data-j="(\d+)"', svg)}
    assert pairs == set(rec.pairs)
    assert 'class="bp bp-gc"' in svg
    assert "RNAfold 2.7.2, default parameters" in svg and "layout: ladder (display only)" in svg
    assert 'class="cut cut-dicer" data-after="3"' in svg


def test_annotations_are_drawn_and_validated():
    rec = make_record()
    svg = render_svg(rec, annotations=[Annotation(4, "variant", "A>G", "A>G"),
                                       Annotation(5, "delta_unpaired", 0.8),
                                       Annotation(6, "motif"), Annotation(7, "rbp"), Annotation(1, "cut")])
    for kind in ("variant", "delta_unpaired", "motif", "rbp", "cut"):
        assert f"ann-{kind}-g" in svg
    with pytest.raises(ValueError):
        render_svg(rec, annotations=[Annotation(99, "variant")])
    with pytest.raises(ValueError):
        render_svg(rec, annotations=[Annotation(1, "unknown")])


def test_wt_mt_view_is_prepared_but_not_implemented():
    d = pair_diff({(0, 9), (1, 8)}, {(0, 9), (2, 7)})
    assert d == {"gained": {(2, 7)}, "lost": {(1, 8)}, "kept": {(0, 9)}}
    with pytest.raises(NotImplementedError):
        render_comparison_svg(make_record(), make_record())


def test_screen_svg_is_transparent_and_export_is_white():
    rec = make_record()
    screen = render_svg(rec, show_header=False, show_legend=False)
    assert 'class="bg"' not in screen and "#ffffff\"/>" not in screen.split("<g", 1)[0]
    export = render_svg(rec, background="#ffffff")
    assert '<rect class="bg"' in export and 'fill="#ffffff"' in export


def test_palette_mirrors_design_tokens():
    import re
    from pathlib import Path
    from mirscope.structure.render_svg import STRUCT_PALETTE
    css = (Path(__file__).resolve().parents[1] / "mirscope" / "theme" / "tokens.css").read_text()
    tokens = dict(re.findall(r"--(struct-[a-z0-9-]+):\s*(#[0-9a-fA-F]{6})", css))
    assert {k: v.lower() for k, v in tokens.items()} == {k: v.lower() for k, v in STRUCT_PALETTE.items()}


def test_wt_mt_pair_hooks():
    rec = make_record()
    svg = render_svg(rec, pair_styles={(0, 9): "lost"}, extra_pairs=[(3, 6, "gained")])
    assert 'class="bp bp-gc bp-lost" data-i="1" data-j="10"' in svg
    assert 'class="bp-extra bp-gained" data-i="4" data-j="7"' in svg


def test_segments_and_classification():
    rec = make_record()
    segs = rec.segments()
    assert sorted(p for s in segs for p in s["positions"]) == list(range(rec.length))
    assert {s["type"] for s in segs} == {"helix", "apical_loop"}
    c = rec.classify_position(1)
    assert c["in_seed"] and c["partner"] == 9 and c["arm"] == "5p"
    assert rec.classify_position(2)["near_cut"] == [{"site": "Dicer 5p", "distance": 0}]
