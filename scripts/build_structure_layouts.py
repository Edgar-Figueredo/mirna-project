#!/usr/bin/env python3
"""
build_structure_layouts.py
==========================
Compute DISPLAY layouts for every precursor structure in data/mirscope.db and
store them, with the provenance of the RNAfold run, in three NEW tables
(migration scripts/migrations/20261031_structure_layouts.{up,down}.sql).

What this script does and does not do
-------------------------------------
Three operations must never be mixed:
  1. graphical layout   <- the ONLY thing computed here;
  2. prediction algorithm  (RNAfold MFE)  <- untouched;
  3. RNAfold parameters                   <- untouched.
Base pairs, sequence and numbering come verbatim from structure.dot_bracket and
mirna_locus.sequence. Nothing is refolded. The layout is stored as coordinates
only; the pairs are re-derived from the dot-bracket when drawing.

Layouts
-------
* ladder           single-hairpin precursors (all '(' precede all ')' once the
                   dots are removed: the outermost pair encloses every pair and
                   there is no multiloop). Pairs are rungs at x = +/-HALF; bulges
                   and internal loops bow outwards; the apical loop is a circular
                   arc above the closing pair whose radius is solved so that the
                   backbone spacing along the arc is STEP (the arc runs from the
                   angle of nucleotide i to the angle of nucleotide j, so the
                   last loop nucleotide never lands on the closing nucleotide);
                   5' and 3' tails diverge downwards.
* vienna_puzzler   branched precursors. ViennaRNA 2.7.2's Python API does not
                   return RNApuzzler coordinates directly: they are obtained by
                   setting RNA.cvar.rna_plot_type = RNA.PLOT_TYPE_PUZZLER and
                   calling RNA.get_xy_coordinates(structure). Coordinates are
                   rescaled so the median backbone step equals STEP.
                   (2.7.2 exposes SIMPLE, NAVIEW, CIRCULAR, TURTLE and PUZZLER;
                   PUZZLER is used because it is designed to avoid overlaps.)

Every layout is validated: the minimum distance between any two nucleotide
centres must be >= --min-dist. Failures are reported, never hidden, and are
still stored with their measured min_nt_distance.

Regions (0-based index on the precursor) come from GENOMIC coordinates of the
locus and of each mature arm (locus_arm.arm_start/arm_end), strand-aware:
  + strand: idx = pos - start        - strand: idx = end - pos
A mature's annotated sequence is compared with sequence[arm]; a mismatch is
recorded as an offset in arm_offsets_json and NOT corrected. Arms labelled
'unknown' and loci without arms get arm = null (not evaluable), never imputed.

Usage
-----
  # validate, report, estimate size; writes nothing
  miRNA_env/bin/python scripts/build_structure_layouts.py --dry-run

  # real run: requires a verified byte-identical backup of the database
  miRNA_env/bin/python scripts/build_structure_layouts.py \\
      --backup data/mirscope.db.bak_20261031_pre_layouts

  # undo
  sqlite3 data/mirscope.db < scripts/migrations/20261031_structure_layouts.down.sql
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import os
import re
import sqlite3
import sys
from collections import Counter

LAYOUT_VERSION = "1.0.0"
STEP = 20.0          # backbone spacing between consecutive nucleotides
HALF = 20.0          # half rung width: paired nucleotides sit at x = -HALF / +HALF
TAIL_ANGLE = math.radians(35)   # tail divergence from the vertical
NT_RADIUS = 9.0      # drawing radius used by the app (for reference)
DEFAULT_MIN_DIST = 16.0

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MIGRATION_UP = os.path.join(BASE, "scripts/migrations/20261031_structure_layouts.up.sql")
MIGRATION_DOWN = os.path.join(BASE, "scripts/migrations/20261031_structure_layouts.down.sql")
FASTA = "data/processed/mirna_sequences.fa"
RNAFOLD_TSV = "data/processed/rnafold/mirna_rnafold.tsv"
RNAFOLD_LOG = "data/processed/rnafold/rnafold.log"

NEW_TABLES = ("fold_run", "structure_fold_run", "structure_layout")
EXISTING_TABLES = ("mirna_locus", "mature_arm", "locus_arm", "structure", "expression",
                   "target", "ts_conservation", "variant", "data_source")


# ══════════════════════════════════════════════════════════════════════════════
# Structure parsing and classification
# ══════════════════════════════════════════════════════════════════════════════
def pair_table(db: str) -> list[int]:
    """Partner index for every position, -1 if unpaired."""
    pt, stack = [-1] * len(db), []
    for k, c in enumerate(db):
        if c == "(":
            stack.append(k)
        elif c == ")":
            if not stack:
                raise ValueError(f"unbalanced ')' at {k}")
            i = stack.pop()
            pt[i], pt[k] = k, i
        elif c != ".":
            raise ValueError(f"unexpected character {c!r} at {k}")
    if stack:
        raise ValueError(f"unbalanced '(' at {stack[-1]}")
    return pt


def pairs_from_dot_bracket(db: str) -> list[tuple[int, int]]:
    pt = pair_table(db)
    return [(i, j) for i, j in enumerate(pt) if j > i]


def is_single_hairpin(db: str) -> bool:
    core = db.replace(".", "")
    h = len(core) // 2
    return h > 0 and core == "(" * h + ")" * h


def structural_regions(db: str) -> list[str]:
    """stem | apical_loop | hairpin_loop | bulge | internal_loop | multiloop | exterior."""
    pt = pair_table(db)
    n = len(db)
    single = is_single_hairpin(db)
    out = ["exterior"] * n
    # innermost enclosing pair of each position
    enclosing = [-1] * n
    stack: list[int] = []
    for k in range(n):
        if pt[k] > k:
            enclosing[k] = stack[-1] if stack else -1
            stack.append(k)
        elif pt[k] != -1 and pt[k] < k:
            stack.pop()
            enclosing[k] = stack[-1] if stack else -1
        else:
            enclosing[k] = stack[-1] if stack else -1
    # pairs directly inside each pair
    children: dict[int, list[int]] = {}
    for k in range(n):
        if pt[k] > k and enclosing[k] != -1:
            children.setdefault(enclosing[k], []).append(k)
    for k in range(n):
        if pt[k] != -1:
            out[k] = "stem"
            continue
        i = enclosing[k]
        if i == -1:
            out[k] = "exterior"
            continue
        j = pt[i]
        inner = children.get(i, [])
        if not inner:
            out[k] = "apical_loop" if single else "hairpin_loop"
        elif len(inner) == 1:
            p = inner[0]
            q = pt[p]
            out[k] = "bulge" if (p - i - 1 == 0 or j - q - 1 == 0) else "internal_loop"
        else:
            out[k] = "multiloop"
    return out


# ══════════════════════════════════════════════════════════════════════════════
# Ladder layout
# ══════════════════════════════════════════════════════════════════════════════
def arc_points(p0, p1, m: int, step: float, out) -> list[tuple[float, float]]:
    """m-1 interior points between p0 and p1 so that m segments of ~`step` join them.

    If the chord is already long enough the points lie on the straight chord.
    Otherwise they lie on a circular arc bulging towards `out`, with equal
    chords of exactly `step`: solve 2R*sin(m*theta/2) = d, R = step/(2*sin(theta/2)).
    """
    if m <= 1:
        return []
    cx, cy = p1[0] - p0[0], p1[1] - p0[1]
    d = math.hypot(cx, cy)
    if m * step <= d * (1 + 1e-9):
        return [(p0[0] + cx * k / m, p0[1] + cy * k / m) for k in range(1, m)]

    # unit normal of the chord, pointing to the bulge side
    nx, ny = -cy / d, cx / d
    if nx * out[0] + ny * out[1] < 0:
        nx, ny = -nx, -ny

    lo, hi = 1e-12, 2 * math.pi / m
    for _ in range(200):
        th = (lo + hi) / 2
        R = step / (2 * math.sin(th / 2))
        if 2 * R * math.sin(m * th / 2) - d > 0:
            lo = th
        else:
            hi = th
    th = (lo + hi) / 2
    R = step / (2 * math.sin(th / 2))
    total = m * th
    mx, my = (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2
    # centre lies opposite the bulge for arcs < pi, on the bulge side for arcs > pi
    off = R * math.cos(total / 2)
    ox, oy = mx - nx * off, my - ny * off
    a0 = math.atan2(p0[1] - oy, p0[0] - ox)

    def gap(sgn: float) -> float:
        a = a0 + sgn * total
        return math.hypot(ox + R * math.cos(a) - p1[0], oy + R * math.sin(a) - p1[1])

    # the rotation sense that lands exactly on p1 is the one through the bulge side
    sgn = 1.0 if gap(1.0) <= gap(-1.0) else -1.0
    if gap(sgn) > 1e-6 * max(1.0, d):
        raise RuntimeError("arc does not close on its end point")
    pts = [(ox + R * math.cos(a0 + sgn * k * th), oy + R * math.sin(a0 + sgn * k * th)) for k in range(1, m)]
    # the arc must bulge towards `out`, never towards the opposite strand
    mid = pts[len(pts) // 2]
    if (mid[0] - mx) * nx + (mid[1] - my) * ny <= 0:
        raise RuntimeError("arc bulges to the wrong side")
    return pts


def ladder_layout(db: str, step: float = STEP, half: float = HALF) -> tuple[list[float], list[float]]:
    if not is_single_hairpin(db):
        raise ValueError("ladder layout requires a single hairpin")
    pt = pair_table(db)
    n = len(db)
    pairs = [(i, pt[i]) for i in range(n) if db[i] == "("]
    x = [math.nan] * n
    y = [math.nan] * n

    yk = 0.0
    for k, (i, j) in enumerate(pairs):
        x[i], y[i], x[j], y[j] = -half, yk, half, yk
        if k + 1 < len(pairs):
            i2, j2 = pairs[k + 1]
            u5, u3 = i2 - i - 1, j - j2 - 1
            # Grow the gap between rungs until neither side's arc overhangs its
            # own rungs: every loop nucleotide must project at least STEP/2
            # inside the gap, or it would crowd the neighbouring loop.
            rows = min(u5, u3) + 1
            while True:
                ynext = yk + step * rows
                left = arc_points((-half, yk), (-half, ynext), u5 + 1, step, (-1, 0))
                right = arc_points((half, ynext), (half, yk), u3 + 1, step, (1, 0))
                inside = [py for _, py in left + right]
                if all(yk + step / 2 - 1e-9 <= py <= ynext - step / 2 + 1e-9 for py in inside):
                    break
                rows += 1
            for idx, (px, py) in zip(range(i + 1, i2), left):
                x[idx], y[idx] = px, py
            for idx, (px, py) in zip(range(j2 + 1, j), right):
                x[idx], y[idx] = px, py
            yk = ynext

    # apical loop above the closing pair
    i, j = pairs[-1]
    for idx, (px, py) in zip(range(i + 1, j), arc_points((-half, yk), (half, yk), j - i, step, (0, 1))):
        x[idx], y[idx] = px, py

    # diverging tails
    i0, j0 = pairs[0]
    sx, sy = step * math.sin(TAIL_ANGLE), step * math.cos(TAIL_ANGLE)
    for k in range(1, i0 + 1):
        x[i0 - k], y[i0 - k] = -half - k * sx, -k * sy
    for k in range(1, n - j0):
        x[j0 + k], y[j0 + k] = half + k * sx, -k * sy

    if any(math.isnan(v) for v in x + y):
        raise RuntimeError("ladder layout left a nucleotide without coordinates")
    return x, y


# ══════════════════════════════════════════════════════════════════════════════
# ViennaRNA layout (branched structures)
# ══════════════════════════════════════════════════════════════════════════════
def vienna_layout(db: str, kind: str = "puzzler", step: float = STEP,
                  min_dist: float = DEFAULT_MIN_DIST) -> tuple[list[float], list[float]]:
    import RNA  # imported lazily: the ladder code and the tests do not need it

    plot_type = {"puzzler": RNA.PLOT_TYPE_PUZZLER, "naview": RNA.PLOT_TYPE_NAVIEW,
                 "simple": RNA.PLOT_TYPE_SIMPLE, "turtle": RNA.PLOT_TYPE_TURTLE}[kind]
    previous = RNA.cvar.rna_plot_type
    RNA.cvar.rna_plot_type = plot_type
    try:
        c = RNA.get_xy_coordinates(db)
        x = [float(c.get(i).X) for i in range(len(db))]
        y = [float(c.get(i).Y) for i in range(len(db))]
    finally:
        RNA.cvar.rna_plot_type = previous
    steps = sorted(math.hypot(x[k + 1] - x[k], y[k + 1] - y[k]) for k in range(len(db) - 1))
    # Uniform scaling only (the drawing's shape is ViennaRNA's): median backbone
    # step = STEP, enlarged if needed so no two nucleotides are closer than min_dist.
    raw_min = min_distance(x, y)
    scale = max(step / steps[len(steps) // 2], (1.01 * min_dist / raw_min) if raw_min > 0 else 0.0)
    return [v * scale for v in x], [-v * scale for v in y]   # flip to y-up like the ladder


def min_distance(x: list[float], y: list[float]) -> float:
    best = math.inf
    n = len(x)
    for a in range(n):
        xa, ya = x[a], y[a]
        for b in range(a + 1, n):
            d = (x[b] - xa) ** 2 + (y[b] - ya) ** 2
            if d < best:
                best = d
    return math.sqrt(best)


# ══════════════════════════════════════════════════════════════════════════════
# Genomic regions
# ══════════════════════════════════════════════════════════════════════════════
def genomic_to_index(pos: int, start: int, end: int, strand: str) -> int:
    return pos - start if strand == "+" else end - pos


def map_matures(seq: str, locus: dict, arms: list[dict]) -> tuple[dict, dict, list]:
    """Return (regions_extra, cut_sites, arm_offsets) for one locus."""
    n = len(seq)
    start, end, strand = locus["start"], locus["end"], locus["strand"]
    glen = None if start is None or end is None else end - start + 1
    mapping = "ok"
    if not arms:
        mapping = "not_evaluable: locus has no mature arms in locus_arm"
    elif glen != n:
        mapping = f"not_evaluable: precursor sequence length {n} != miRBase locus length {glen}"
    elif strand not in ("+", "-"):
        mapping = "not_evaluable: unknown strand"

    arm_attr = [None] * n
    mature_attr = [None] * n
    seed_attr = [None] * n
    matures, offsets = [], []

    for k, a in enumerate(sorted(arms, key=lambda r: r["mirbase_name"])):
        label = a["arm"] if a["arm"] in ("5p", "3p") else "unknown"
        entry = {"mimat_id": a["mimat_id"], "name": a["mirbase_name"], "arm": label,
                 "start": None, "end": None, "seed_start": None, "seed_end": None, "status": None}
        off = {"mimat_id": a["mimat_id"], "name": a["mirbase_name"], "arm": label,
               "expected_start": None, "found_start": None, "offset": None,
               "genomic_length": None, "annotated_length": None, "status": None}
        if mapping != "ok":
            entry["status"] = off["status"] = "not_evaluable"
            matures.append(entry)
            offsets.append(off)
            continue
        i1 = genomic_to_index(a["arm_start"], start, end, strand)
        i2 = genomic_to_index(a["arm_end"], start, end, strand)
        lo, hi = min(i1, i2), max(i1, i2)
        off["expected_start"] = lo
        if lo < 0 or hi >= n:
            entry["status"] = off["status"] = "out_of_range"
            matures.append(entry)
            offsets.append(off)
            continue
        entry.update(start=lo, end=hi, seed_start=lo + 1, seed_end=min(lo + 7, hi), status="mapped")

        # Annotated mature sequence vs the precursor at the GFF3 coordinates.
        # offset = (start where the annotated sequence occurs) - (GFF3 start),
        # in precursor orientation. Recorded, never corrected: regions keep GFF3.
        mseq = (a["sequence"] or "").upper().replace("U", "T")
        off["genomic_length"] = hi - lo + 1
        off["annotated_length"] = len(mseq) or None
        if not mseq:
            off["status"] = "no_sequence"
        elif seq[lo:hi + 1] == mseq:
            off.update(found_start=lo, offset=0, status="exact")
        else:
            hits = [m.start() for m in re.finditer(f"(?={re.escape(mseq)})", seq)]
            if not hits:
                off["status"] = "not_found"
            else:
                f = min(hits, key=lambda h: abs(h - lo))
                off.update(found_start=f, offset=f - lo,
                           status="shifted" if f != lo else "length_mismatch")

        for p in range(lo, hi + 1):
            mature_attr[p] = k
            if label in ("5p", "3p"):
                arm_attr[p] = label   # 'unknown' arms stay null: never imputed
        for p in range(entry["seed_start"], entry["seed_end"] + 1):
            seed_attr[p] = k
        matures.append(entry)
        offsets.append(off)

    def span(label):
        sp = [(m["start"], m["end"]) for m in matures if m["arm"] == label and m["status"] == "mapped"]
        return (min(s for s, _ in sp), max(e for _, e in sp)) if sp else None

    s5, s3 = span("5p"), span("3p")
    # a cut is stored as the index AFTER which the backbone is cut (between k and k+1)
    cuts = {
        "convention": "value k = cut between precursor index k and k+1 (0-based)",
        "drosha_5p": s5[0] - 1 if s5 else None,
        "dicer_5p": s5[1] if s5 else None,
        "dicer_3p": s3[0] - 1 if s3 else None,
        "drosha_3p": s3[1] if s3 else None,
    }
    flank = [None] * n
    if cuts["drosha_5p"] is not None and cuts["drosha_3p"] is not None:
        flank = [p <= cuts["drosha_5p"] or p > cuts["drosha_3p"] for p in range(n)]

    extra = {"coord_mapping": mapping, "arm": arm_attr, "mature": mature_attr, "seed": seed_attr,
             "flank": flank, "matures": matures}
    return extra, cuts, offsets


# ══════════════════════════════════════════════════════════════════════════════
# Database helpers
# ══════════════════════════════════════════════════════════════════════════════
def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def table_fingerprint(con: sqlite3.Connection, table: str, where: str = "") -> tuple[int, str]:
    h = hashlib.sha256()
    n = 0
    for row in con.execute(f"SELECT * FROM {table} {where} ORDER BY rowid"):
        h.update(repr(row).encode())
        n += 1
    return n, h.hexdigest()


def fingerprints(con: sqlite3.Connection, max_source_id: int) -> dict:
    out = {}
    for t in EXISTING_TABLES:
        where = f"WHERE id <= {int(max_source_id)}" if t == "data_source" else ""
        out[t] = table_fingerprint(con, t, where)
    return out


def sql_statements(path: str) -> list[str]:
    text = "\n".join(l for l in open(path, encoding="utf-8").read().splitlines() if not l.strip().startswith("--"))
    stmts, buf = [], ""
    for line in text.splitlines(keepends=True):
        buf += line
        if sqlite3.complete_statement(buf):
            if buf.strip():
                stmts.append(buf.strip())
            buf = ""
    if buf.strip():
        raise ValueError(f"incomplete SQL statement in {path}: {buf[:80]}")
    return stmts


def db_size(con: sqlite3.Connection) -> int:
    return con.execute("PRAGMA page_count").fetchone()[0] * con.execute("PRAGMA page_size").fetchone()[0]


# ══════════════════════════════════════════════════════════════════════════════
# Provenance of the RNAfold run
# ══════════════════════════════════════════════════════════════════════════════
def read_fasta(path: str) -> tuple[dict, Counter]:
    seqs, counts, name = {}, Counter(), None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].replace("(+)", "").replace("(-)", "").strip()
                counts[name] += 1
                seqs[name] = ""
            elif name:
                seqs[name] += line.upper()
    return seqs, counts


def fold_provenance() -> dict:
    log = open(os.path.join(BASE, RNAFOLD_LOG), encoding="utf-8").read()
    m = re.search(r"ViennaRNA version\s*:\s*(\S+)", log)
    version = m.group(1) if m else None
    params = {
        "recorded_in_log": False,
        "declared": f"ViennaRNA {version} default parameters: scripts/run_rnafold.py calls RNA.fold(seq) "
                    "with no model details; rnafold.log does not record parameters",
        "call": "RNA.fold(seq)",
        "energy_parameters": "ViennaRNA default set (Turner 2004)",
    }
    try:
        import RNA
        if RNA.__version__ == version:
            md = RNA.md()
            params["defaults_of_installed_version"] = {
                k: getattr(md, k) for k in ("temperature", "dangles", "noLP", "noGU", "noGUclosure",
                                            "special_hp", "gquad", "circ", "max_bp_span", "energy_set")}
            params["defaults_source"] = f"RNA.md() of the installed ViennaRNA {RNA.__version__} at layout build time"
        else:
            params["defaults_source"] = f"not read: installed ViennaRNA {RNA.__version__} != {version}"
    except ImportError:
        params["defaults_source"] = "not read: ViennaRNA not importable when building layouts"
    tsv = os.path.join(BASE, RNAFOLD_TSV)
    run_date = _dt.datetime.fromtimestamp(os.path.getmtime(tsv)).isoformat(timespec="seconds")
    return {
        "tool": "RNAfold (ViennaRNA Python API, RNA.fold)",
        "viennarna_version": version,
        "parameters": json.dumps(params, sort_keys=True),
        "input_path": FASTA,
        "input_sha256": sha256_file(os.path.join(BASE, FASTA)),
        "run_date": run_date,
        "notes": (f"run_date is the modification time of {RNAFOLD_TSV} (rnafold.log has no timestamp). "
                  f"Script: scripts/run_rnafold.py. Raw output: {RNAFOLD_TSV}."),
    }


def verify_against_fold_output(rows: list[dict]) -> tuple[set, list]:
    """mi_ids whose sequence/structure/MFE match the FASTA and the raw RNAfold TSV."""
    fasta, counts = read_fasta(os.path.join(BASE, FASTA))
    raw = {}
    with open(os.path.join(BASE, RNAFOLD_TSV), encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            raw[r["name"]] = r
    ok, problems = set(), []
    for r in rows:
        name = r["gencode_name"]
        f, t = fasta.get(name), raw.get(name)
        why = []
        if counts.get(name, 0) != 1:
            why.append(f"FASTA records: {counts.get(name, 0)}")
        if f is None or f != r["sequence"]:
            why.append("sequence != FASTA")
        if t is None:
            why.append("not in raw RNAfold TSV")
        else:
            if t["structure"] != r["dot_bracket"]:
                why.append("dot-bracket != raw RNAfold")
            if t["sequence"].upper() != r["sequence"]:
                why.append("sequence != raw RNAfold")
            if abs(float(t["delta_G"]) - r["mfe"]) > 1e-6:
                why.append("MFE != raw RNAfold")
        if why:
            problems.append((r["mi_id"], name, "; ".join(why)))
        else:
            ok.add(r["mi_id"])
    return ok, problems


# ══════════════════════════════════════════════════════════════════════════════
# Build
# ══════════════════════════════════════════════════════════════════════════════
def load_inputs(con: sqlite3.Connection) -> tuple[list[dict], dict]:
    con.row_factory = sqlite3.Row
    rows = [dict(r) for r in con.execute(
        """SELECT s.mi_id, s.dot_bracket, s.mfe, l.gencode_name, l.sequence, l.chrom,
                  l.start, l."end" AS "end", l.strand
           FROM structure s JOIN mirna_locus l USING (mi_id) ORDER BY s.mi_id""")]
    arms: dict[str, list[dict]] = {}
    for r in con.execute(
            """SELECT la.mi_id, la.mimat_id, la.arm_start, la.arm_end, a.mirbase_name, a.arm, a.sequence
               FROM locus_arm la JOIN mature_arm a USING (mimat_id)"""):
        arms.setdefault(r["mi_id"], []).append(dict(r))
    con.row_factory = None
    return rows, arms


def build_layouts(rows: list[dict], arms: dict, min_dist: float) -> tuple[list[tuple], dict]:
    now = _dt.datetime.now().isoformat(timespec="seconds")
    out, stats = [], {"types": Counter(), "failures": [], "mapping": Counter(), "offsets": Counter(),
                      "offset_examples": [], "cuts_complete": 0}
    for r in rows:
        seq, db = r["sequence"], r["dot_bracket"]
        if seq is None or len(seq) != len(db):
            raise ValueError(f"{r['mi_id']}: sequence and dot-bracket lengths differ")
        if is_single_hairpin(db):
            x, y = ladder_layout(db)
            ltype = "ladder"
        else:
            x, y = vienna_layout(db, "puzzler", min_dist=min_dist)
            ltype = "vienna_puzzler"
        md = min_distance(x, y)
        stats["types"][ltype] += 1
        if md < min_dist:
            stats["failures"].append((r["mi_id"], r["gencode_name"], ltype, round(md, 2)))

        extra, cuts, offsets = map_matures(seq, r, arms.get(r["mi_id"], []))
        regions = {"n": len(seq), "struct": structural_regions(db), **extra}
        stats["mapping"][extra["coord_mapping"].split(":")[0]] += 1
        for o in offsets:
            stats["offsets"][o["status"]] += 1
            if o["status"] == "shifted":
                stats["offset_examples"].append((o["name"], o["offset"]))
        if all(cuts[k] is not None for k in ("drosha_5p", "dicer_5p", "dicer_3p", "drosha_3p")):
            stats["cuts_complete"] += 1

        coords = {"x": [round(v, 2) for v in x], "y": [round(v, 2) for v in y]}
        out.append((r["mi_id"], ltype, f"{ltype}-{LAYOUT_VERSION}",
                    json.dumps(coords, separators=(",", ":")),
                    json.dumps(regions, separators=(",", ":")),
                    json.dumps(cuts, separators=(",", ":")),
                    json.dumps(offsets, separators=(",", ":")),
                    round(md, 3), now))
    return out, stats


def apply(con: sqlite3.Connection, layouts: list[tuple], prov: dict, verified: set, stats: dict) -> None:
    for stmt in sql_statements(MIGRATION_UP):
        con.execute(stmt)
    cur = con.execute(
        "INSERT INTO fold_run (tool, viennarna_version, parameters, input_path, input_sha256, run_date, notes) "
        "VALUES (?,?,?,?,?,?,?)",
        (prov["tool"], prov["viennarna_version"], prov["parameters"], prov["input_path"],
         prov["input_sha256"], prov["run_date"], prov["notes"]))
    run_id = cur.lastrowid
    con.executemany("INSERT INTO structure_fold_run (mi_id, fold_run_id) VALUES (?,?)",
                    [(m, run_id) for m in sorted(verified)])
    con.executemany(
        "INSERT INTO structure_layout (mi_id, layout_type, renderer_version, coords_json, regions_json, "
        "cut_sites_json, arm_offsets_json, min_nt_distance, created_at) VALUES (?,?,?,?,?,?,?,?,?)", layouts)
    notes = (f"display layouts only (no refolding); {dict(stats['types'])}; "
             f"min-distance failures: {len(stats['failures'])}; layout {LAYOUT_VERSION}")
    con.execute("INSERT INTO data_source (name, file_path, n_rows, loaded_at, notes) VALUES (?,?,?,?,?)",
                ("structure_layout", "scripts/build_structure_layouts.py", len(layouts),
                 _dt.datetime.now().isoformat(timespec="seconds"), notes))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default="data/mirscope.db")
    ap.add_argument("--dry-run", action="store_true", help="validate and report; write nothing")
    ap.add_argument("--backup", help="path of a byte-identical backup of --db (required for a real run)")
    ap.add_argument("--min-dist", type=float, default=DEFAULT_MIN_DIST)
    args = ap.parse_args()
    db_path = os.path.join(BASE, args.db)

    print("=" * 72)
    print(f"  miRScope — structure layouts {LAYOUT_VERSION}  ({'DRY RUN' if args.dry_run else 'REAL RUN'})")
    print("=" * 72)
    print(f"  Database : {db_path}")

    ro = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    present = {r[0] for r in ro.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    clash = present & set(NEW_TABLES)
    if clash:
        print(f"\n[ERROR] tables already present: {sorted(clash)}. Run the DOWN migration first.")
        return 1

    rows, arms = load_inputs(ro)
    print(f"\n[1] Inputs: {len(rows)} structures, {sum(map(len, arms.values()))} locus-arm links")

    print("\n[2] Provenance of the RNAfold run")
    prov = fold_provenance()
    verified, problems = verify_against_fold_output(rows)
    print(f"  tool             : {prov['tool']}")
    print(f"  ViennaRNA        : {prov['viennarna_version']}")
    print(f"  input            : {prov['input_path']}  sha256={prov['input_sha256'][:16]}…")
    print(f"  run_date         : {prov['run_date']}  (file mtime)")
    print(f"  parameters       : {prov['parameters']}")
    print(f"  verified rows    : {len(verified)} / {len(rows)} match FASTA + raw RNAfold output")
    for p in problems[:20]:
        print(f"    [unverified] {p}")

    print("\n[3] Layouts")
    layouts, stats = build_layouts(rows, arms, args.min_dist)
    print(f"  layout types     : {dict(stats['types'])}")
    print(f"  min-dist failures: {len(stats['failures'])}  (threshold {args.min_dist})")
    for f in stats["failures"]:
        print(f"    [FAIL] {f}")
    mds = sorted(l[7] for l in layouts)
    print(f"  min nt distance  : min {mds[0]:.2f}  median {mds[len(mds) // 2]:.2f}")

    print("\n[4] Regions")
    print(f"  coordinate mapping : {dict(stats['mapping'])}")
    print(f"  mature placement   : {dict(stats['offsets'])}")
    dist = Counter(o for _, o in stats["offset_examples"])
    print(f"  shifted offsets    : {dict(sorted(dist.items()))}")
    for name, o in stats["offset_examples"]:
        if name in ("hsa-miR-3622b-3p", "hsa-miR-412-3p", "hsa-miR-499b-3p"):
            print(f"    [check] {name}: {o:+d}")
    print(f"  loci with all 4 cut sites: {stats['cuts_complete']}")

    payload = sum(len(l[3]) + len(l[4]) + len(l[5]) + len(l[6]) for l in layouts)
    print(f"\n[5] JSON payload: {payload / 1e6:.2f} MB")

    # Exercise the migration on an in-memory copy: up + inserts + down.
    mem = sqlite3.connect(":memory:")
    ro.backup(mem)
    mem.execute("PRAGMA foreign_keys = ON")
    max_src = mem.execute("SELECT COALESCE(MAX(id),0) FROM data_source").fetchone()[0]
    before = fingerprints(mem, max_src)
    size0 = db_size(mem)
    mem.isolation_level = None
    mem.execute("BEGIN")
    apply(mem, layouts, prov, verified, stats)
    mem.execute("COMMIT")
    fk = mem.execute("PRAGMA foreign_key_check").fetchall()
    size1 = db_size(mem)
    mid = fingerprints(mem, max_src)
    for stmt in sql_statements(MIGRATION_DOWN):
        mem.execute(stmt)
    mem.execute("VACUUM")
    after = fingerprints(mem, max_src)
    leftovers = {r[0] for r in mem.execute("SELECT name FROM sqlite_master WHERE type='table'")} & set(NEW_TABLES)
    n_src_after = mem.execute("SELECT COUNT(*) FROM data_source").fetchone()[0]
    print("\n[6] Migration rehearsal on an in-memory copy")
    print(f"  size growth            : {(size1 - size0) / 1e6:.2f} MB")
    print(f"  foreign-key violations : {len(fk)}")
    print(f"  existing tables unchanged after UP  : {before == mid}")
    print(f"  existing tables unchanged after DOWN: {before == after}; new tables left: {sorted(leftovers)}; "
          f"data_source rows: {n_src_after}")
    if fk or before != mid or before != after or leftovers:
        print("\n[ERROR] migration rehearsal failed; nothing written.")
        return 1

    if args.dry_run:
        print("\n[DRY RUN] Nothing was written.")
        return 0

    # ── Real run ────────────────────────────────────────────────────────────
    if not args.backup:
        print("\n[ERROR] a real run requires --backup <byte-identical copy of the database>.")
        return 1
    bpath = os.path.join(BASE, args.backup)
    ro.close()
    if sha256_file(bpath) != sha256_file(db_path):
        print(f"\n[ERROR] backup {bpath} is not byte-identical to the database.")
        return 1
    bcon = sqlite3.connect(f"file:{bpath}?mode=ro", uri=True)
    integrity = bcon.execute("PRAGMA integrity_check").fetchone()[0]
    bcon.close()
    if integrity != "ok":
        print(f"\n[ERROR] backup integrity_check: {integrity}")
        return 1
    print(f"\n[7] Backup verified: {bpath} (sha256 identical, integrity ok)")

    con = sqlite3.connect(db_path, isolation_level=None)
    con.execute("PRAGMA foreign_keys = ON")
    con.execute("BEGIN IMMEDIATE")
    try:
        max_src = con.execute("SELECT COALESCE(MAX(id),0) FROM data_source").fetchone()[0]
        before = fingerprints(con, max_src)
        apply(con, layouts, prov, verified, stats)
        if fingerprints(con, max_src) != before or con.execute("PRAGMA foreign_key_check").fetchall():
            raise RuntimeError("existing tables changed or foreign keys violated")
        con.execute("COMMIT")
    except Exception:
        con.execute("ROLLBACK")
        raise
    n = con.execute("SELECT COUNT(*) FROM structure_layout").fetchone()[0]
    con.close()
    print(f"\n[DONE] structure_layout rows: {n}. Undo with:\n"
          f"  sqlite3 {args.db} < scripts/migrations/20261031_structure_layouts.down.sql")
    return 0


if __name__ == "__main__":
    sys.exit(main())
