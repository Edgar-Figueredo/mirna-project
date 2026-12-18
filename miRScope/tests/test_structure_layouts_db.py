"""Validate the stored layouts in the database (skipped until the migration is applied).

Database: $MIRSCOPE_DB, else <repo>/data/mirscope.db.
Backup used for the before/after comparison: $MIRSCOPE_DB_BACKUP, else
<repo>/data/mirscope.db.bak_20261031_pre_layouts.
"""

import hashlib
import math
import os
import re
import sqlite3
from pathlib import Path

import pytest

from mirscope.structure.model import layouts_available, load_structure, pairs_from_dot_bracket
from mirscope.structure.render_svg import Annotation, render_svg

REPO_DATA = Path(__file__).resolve().parents[2] / "data"
DB = Path(os.environ.get("MIRSCOPE_DB", REPO_DATA / "mirscope.db"))
BACKUP = Path(os.environ.get("MIRSCOPE_DB_BACKUP", REPO_DATA / "mirscope.db.bak_20261031_pre_layouts"))
EXISTING = ("mirna_locus", "mature_arm", "locus_arm", "structure", "expression",
            "target", "ts_conservation", "variant", "data_source")
MIN_DIST = 16.0

pytestmark = pytest.mark.skipif(not DB.exists() or not layouts_available(DB),
                                reason="structure_layout not in the database yet")


def ro(path):
    return sqlite3.connect(f"file:{path}?mode=ro", uri=True)


def all_ids():
    with ro(DB) as con:
        return [r[0] for r in con.execute("SELECT mi_id FROM structure ORDER BY mi_id")]


def test_every_structure_has_a_layout():
    with ro(DB) as con:
        n_struct = con.execute("SELECT COUNT(*) FROM structure").fetchone()[0]
        n_layout = con.execute("SELECT COUNT(*) FROM structure_layout").fetchone()[0]
        missing = con.execute("SELECT COUNT(*) FROM structure WHERE mi_id NOT IN (SELECT mi_id FROM structure_layout)").fetchone()[0]
    assert n_layout == n_struct and missing == 0


def test_all_layouts_reproduce_sequence_pairs_and_coordinates():
    """For every precursor: SVG letters == sequence, SVG pairs == dot-bracket pairs,
    one finite coordinate per nucleotide, minimum distance respected."""
    with ro(DB) as con:
        truth = {r[0]: (r[1].upper().replace("T", "U"), r[2]) for r in con.execute(
            "SELECT l.mi_id, l.sequence, s.dot_bracket FROM structure s JOIN mirna_locus l USING (mi_id)")}
    bad = []
    for mi in all_ids():
        rec = load_structure(DB, mi)
        seq, db = truth[mi]
        svg = render_svg(rec)
        letters = "".join(re.findall(r'<g class="nt[^"]*" data-pos="\d+"[^>]*>.*?<text[^>]*>(.)</text>', svg))
        pairs = {(int(i) - 1, int(j) - 1) for i, j in re.findall(r'data-i="(\d+)" data-j="(\d+)"', svg)}
        ok = (rec.sequence == seq and letters == seq
              and pairs == set(pairs_from_dot_bracket(db)) == set(rec.pairs)
              and len(rec.x) == len(rec.y) == len(seq)
              and all(math.isfinite(v) for v in rec.x + rec.y)
              and rec.min_nt_distance >= MIN_DIST)
        if not ok:
            bad.append(mi)
    assert bad == []


def test_mir96_seed_and_variant_position():
    rec = load_structure(DB, "MI0000098")
    assert rec.name == "MIR96" and rec.strand == "-"
    m5 = next(m for m in rec.matures if m.name == "hsa-miR-96-5p")
    seed = rec.sequence[m5.seed_start:m5.seed_end + 1]
    assert seed == "UUGGCAC"
    assert (m5.seed_start + 1, m5.seed_end + 1) == (10, 16)          # 1-based precursor positions
    idx = rec.genomic_to_index(129774756)
    assert idx + 1 == 14 and idx - m5.start + 1 == 6                  # mature position 6
    assert all(rec.seed[k] is not None for k in range(9, 16))
    svg = render_svg(rec, annotations=[Annotation(idx, "variant", "C>A", "C>A")])
    assert 'data-pos="14"' in svg and "ann-variant" in svg


def test_branched_structure_uses_vienna_layout():
    with ro(DB) as con:
        mi = con.execute("SELECT mi_id FROM structure_layout WHERE layout_type LIKE 'vienna_%' ORDER BY mi_id LIMIT 1").fetchone()[0]
        n = con.execute("SELECT COUNT(*) FROM structure_layout WHERE layout_type LIKE 'vienna_%'").fetchone()[0]
    rec = load_structure(DB, mi)
    assert n == 57
    assert rec.region_summary()["hairpin_loops"] >= 2      # branched = more than one hairpin
    assert rec.min_nt_distance >= MIN_DIST


def test_three_nt_apical_loop():
    with ro(DB) as con:
        rows = con.execute("SELECT s.mi_id, s.dot_bracket FROM structure s JOIN structure_layout l USING (mi_id) "
                           "WHERE l.layout_type = 'ladder'").fetchall()
    mi, db = next((m, d) for m, d in rows if re.search(r"\(\.\.\.\)", d))
    rec = load_structure(DB, mi)
    i = re.search(r"\(\.\.\.\)", db).start()
    j = i + 4
    assert math.hypot(rec.x[j - 1] - rec.x[j], rec.y[j - 1] - rec.y[j]) >= MIN_DIST
    assert all(rec.y[k] > rec.y[i] for k in range(i + 1, j))


def _fingerprint(con, table, max_id=None):
    where = f"WHERE id <= {int(max_id)}" if max_id is not None else ""
    h, n = hashlib.sha256(), 0
    for row in con.execute(f"SELECT * FROM {table} {where} ORDER BY rowid"):
        h.update(repr(row).encode())
        n += 1
    return n, h.hexdigest()


@pytest.mark.skipif(not BACKUP.exists(), reason="pre-migration backup not found")
def test_existing_tables_unchanged_against_backup():
    with ro(BACKUP) as b, ro(DB) as c:
        max_src = b.execute("SELECT MAX(id) FROM data_source").fetchone()[0]
        for t in EXISTING:
            mid = max_src if t == "data_source" else None
            assert _fingerprint(b, t, mid) == _fingerprint(c, t, mid), t
        assert c.execute("SELECT COUNT(*) FROM data_source WHERE id > ?", (max_src,)).fetchone()[0] == 1


def test_labels_never_overlap_nucleotides():
    """Cut, number, end and variant labels are placed off every nucleotide circle."""
    from mirscope.structure.render_svg import NT_R, screen_coords
    bad = []
    for mi in all_ids():
        rec = load_structure(DB, mi)
        svg = render_svg(rec, show_header=False, show_legend=False)
        xs, ys = screen_coords(rec)
        labels = re.findall(r'<g class="(?:numbers|cuts)">(.*?)</g>(?=<g|$)', svg)
        for x, y, text in re.findall(r'<text x="([-\d.]+)" y="([-\d.]+)"[^>]*>([^<]+)</text>', "".join(labels)):
            x, y = float(x), float(y)
            if any(math.hypot(x - a, y - b) < NT_R + 2 for a, b in zip(xs, ys)):
                bad.append((mi, text))
    assert bad == []
