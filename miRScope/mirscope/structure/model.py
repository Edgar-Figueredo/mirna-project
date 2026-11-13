"""StructureRecord: one precursor's stored structure and display layout.

Everything here is READ from data/mirscope.db; nothing is computed by a folding
algorithm. Pairs come from structure.dot_bracket, the sequence from
mirna_locus.sequence (converted to the RNA alphabet), and the coordinates,
regions and cut sites from structure_layout (written by
scripts/build_structure_layouts.py). This module has no Streamlit or ViennaRNA
dependency so it can be tested on its own.
"""

from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path

REGION_LABELS = {
    "stem": "Stem",
    "apical_loop": "Terminal loop",
    "hairpin_loop": "Hairpin loop",
    "bulge": "Bulge",
    "internal_loop": "Internal loop",
    "multiloop": "Multiloop",
    "exterior": "Unpaired end",
}


@dataclass(frozen=True)
class Mature:
    mimat_id: str
    name: str
    arm: str                 # '5p' | '3p' | 'unknown'
    start: int | None        # 0-based on the precursor, inclusive
    end: int | None
    seed_start: int | None   # mature positions 2-8
    seed_end: int | None
    status: str              # mapped | out_of_range | not_evaluable


@dataclass(frozen=True)
class StructureRecord:
    mi_id: str
    name: str
    mirbase_name: str
    sequence: str            # RNA alphabet (U)
    dot_bracket: str
    pairs: tuple[tuple[int, int], ...]
    x: tuple[float, ...]
    y: tuple[float, ...]
    layout_type: str
    renderer_version: str
    min_nt_distance: float
    struct_regions: tuple[str, ...]
    arm: tuple[str | None, ...]
    seed: tuple[int | None, ...]
    flank: tuple[bool | None, ...]
    matures: tuple[Mature, ...]
    coord_mapping: str
    cuts: dict = field(hash=False)
    arm_offsets: tuple[dict, ...] = field(hash=False)
    mfe: float | None = None
    mfe_density: float | None = None
    gc_content: float | None = None
    z_score: float | None = None
    confidence_tier: str | None = None
    chrom: str | None = None
    start: int | None = None
    end: int | None = None
    strand: str | None = None
    viennarna_version: str | None = None
    fold_parameters: str | None = None

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def partner(self) -> tuple[int, ...]:
        pt = [-1] * self.length
        for i, j in self.pairs:
            pt[i], pt[j] = j, i
        return tuple(pt)

    @property
    def paired_fraction(self) -> float:
        return 2 * len(self.pairs) / self.length if self.length else 0.0

    def region_summary(self) -> dict[str, int]:
        """Counts of loops (by closing pair) and of nucleotides per structural region."""
        pt = self.partner
        out = {"stem_nt": 0, "unpaired_nt": self.length - 2 * len(self.pairs), "hairpin_loops": 0,
               "bulges": 0, "internal_loops": 0, "multiloops": 0}
        for r in self.struct_regions:
            out[f"{r}_nt"] = out.get(f"{r}_nt", 0) + 1
        for i, j in self.pairs:
            inner, k = [], i + 1
            while k < j:
                if pt[k] > k:
                    inner.append(k)
                    k = pt[k] + 1
                else:
                    k += 1
            if not inner:
                out["hairpin_loops"] += 1
            elif len(inner) == 1:
                p, q = inner[0], pt[inner[0]]
                left, right = p - i - 1, j - q - 1
                if left and right:
                    out["internal_loops"] += 1
                elif left or right:
                    out["bulges"] += 1
            else:
                out["multiloops"] += 1
        return out

    def segments(self) -> list[dict]:
        """Selectable structural elements, each nucleotide in exactly one.

        helix          maximal run of stacked pairs (both strands)
        apical_loop / hairpin_loop / internal_loop / bulge / multiloop
                       unpaired nucleotides of one loop, identified by its closing pair
        exterior       unpaired run outside every pair (5' end, 3' end, or between branches)

        Derived only from the dot-bracket pairs; positions are 0-based.
        """
        pt = self.partner
        n = self.length
        seg_of = [-1] * n
        segs: list[dict] = []

        def add(kind: str, positions: list[int], closing: list[tuple[int, int]]) -> None:
            sid = len(segs)
            for p in positions:
                seg_of[p] = sid
            segs.append({"id": sid, "type": kind, "positions": sorted(positions),
                         "closing_pairs": [list(c) for c in closing]})

        # helices
        i = 0
        while i < n:
            if pt[i] > i and seg_of[i] == -1:
                run = [(i, pt[i])]
                while (run[-1][0] + 1 < n and pt[run[-1][0] + 1] == run[-1][1] - 1
                       and pt[run[-1][0] + 1] > run[-1][0] + 1):
                    a, b = run[-1]
                    run.append((a + 1, b - 1))
                add("helix", [p for pr in run for p in pr], [run[0], run[-1]])
            i += 1
        # loops closed by a pair
        for i, j in self.pairs:
            unpaired, inner, k = [], [], i + 1
            while k < j:
                if pt[k] > k:
                    inner.append((k, pt[k]))
                    k = pt[k] + 1
                else:
                    unpaired.append(k)
                    k += 1
            if not unpaired:
                continue
            if not inner:
                kind = self.struct_regions[unpaired[0]]          # apical_loop / hairpin_loop
            elif len(inner) == 1:
                p, q = inner[0]
                kind = "internal_loop" if (p - i - 1 and j - q - 1) else "bulge"
            else:
                kind = "multiloop"
            add(kind, unpaired, [(i, j), *inner])
        # exterior runs
        k = 0
        while k < n:
            if seg_of[k] == -1:
                run = [k]
                while k + 1 < n and seg_of[k + 1] == -1 and pt[k + 1] == -1:
                    k += 1
                    run.append(k)
                add("exterior", run, [])
            k += 1
        for sg in segs:
            sg["label"] = _segment_label(sg, n)
        return segs

    def classify_position(self, k: int) -> dict:
        """Everything known about one precursor position (0-based).

        Used by tooltips today and by the planned WT-vs-MT view to say whether a
        variant falls in a stem, loop, bulge, seed or near a processing site.
        """
        p = self.partner[k]
        matures = [{"name": m.name, "arm": m.arm, "position": k - m.start + 1,
                    "seed": m.seed_start is not None and m.seed_start <= k <= m.seed_end}
                   for m in self.matures if m.start is not None and m.start <= k <= m.end]
        near_cut = []
        for key, label in (("drosha_5p", "Drosha 5′"), ("dicer_5p", "Dicer 5p"),
                           ("dicer_3p", "Dicer 3p"), ("drosha_3p", "Drosha 3′")):
            c = (self.cuts or {}).get(key)
            if c is not None:
                # cut between c and c+1: distance in nt from this position to the cut
                d = (c - k) if k <= c else (k - c - 1)
                if d <= 2:
                    near_cut.append({"site": label, "distance": d})
        return {
            "position": k + 1,
            "base": self.sequence[k],
            "region": self.struct_regions[k],
            "region_label": REGION_LABELS.get(self.struct_regions[k], self.struct_regions[k]),
            "arm": self.arm[k],
            "in_seed": self.seed[k] is not None,
            "matures": matures,
            "partner": p + 1 if p >= 0 else None,
            "partner_base": self.sequence[p] if p >= 0 else None,
            "flank": self.flank[k],
            "near_cut": near_cut,
        }

    def genomic_to_index(self, pos: int) -> int | None:
        """0-based precursor index of a genomic position, or None if not evaluable."""
        if self.coord_mapping != "ok" or self.start is None or self.end is None:
            return None
        idx = pos - self.start if self.strand == "+" else self.end - pos
        return idx if 0 <= idx < self.length else None


SEGMENT_LABELS = {
    "helix": "Stem helix", "apical_loop": "Terminal loop", "hairpin_loop": "Hairpin loop",
    "internal_loop": "Internal loop", "bulge": "Bulge", "multiloop": "Multiloop", "exterior": "Unpaired region",
}


def _segment_label(seg: dict, n: int) -> str:
    if seg["type"] == "exterior":
        pos = seg["positions"]
        if pos[0] == 0:
            return "Unpaired 5′ end"
        if pos[-1] == n - 1:
            return "Unpaired 3′ end"
        return "Exterior loop"
    return SEGMENT_LABELS[seg["type"]]


def pairs_from_dot_bracket(db: str) -> tuple[tuple[int, int], ...]:
    stack, pairs = [], []
    for k, c in enumerate(db):
        if c == "(":
            stack.append(k)
        elif c == ")":
            pairs.append((stack.pop(), k))
    if stack:
        raise ValueError("unbalanced dot-bracket")
    return tuple(sorted(pairs))


def layouts_available(db_path: Path | str) -> bool:
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        return con.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='structure_layout'").fetchone() is not None
    finally:
        con.close()


_QUERY = """
SELECT l.mi_id, l.gencode_name, l.mirbase_name, l.sequence, l.chrom, l.start, l."end", l.strand,
       l.confidence_tier, s.dot_bracket, s.mfe, s.mfe_density, s.gc_content, s.z_score,
       sl.layout_type, sl.renderer_version, sl.coords_json, sl.regions_json, sl.cut_sites_json,
       sl.arm_offsets_json, sl.min_nt_distance,
       fr.viennarna_version, fr.parameters
FROM structure_layout sl
JOIN structure s USING (mi_id)
JOIN mirna_locus l USING (mi_id)
LEFT JOIN structure_fold_run sfr USING (mi_id)
LEFT JOIN fold_run fr ON fr.id = sfr.fold_run_id
WHERE l.mi_id = ? OR l.gencode_name = ?
"""


def load_structure(db_path: Path | str, key: str) -> StructureRecord | None:
    """Load by mi_id (MI0000098) or GENCODE symbol (MIR96). None if no layout."""
    if not layouts_available(db_path):
        return None
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        row = con.execute(_QUERY, (key, key)).fetchone()
    finally:
        con.close()
    if row is None:
        return None

    seq = row["sequence"].upper().replace("T", "U")
    db = row["dot_bracket"]
    coords = json.loads(row["coords_json"])
    regions = json.loads(row["regions_json"])
    if not (len(seq) == len(db) == len(coords["x"]) == len(coords["y"]) == regions["n"]):
        raise ValueError(f"{row['mi_id']}: sequence, dot-bracket and layout lengths differ")
    matures = tuple(Mature(m["mimat_id"], m["name"], m["arm"], m["start"], m["end"],
                           m["seed_start"], m["seed_end"], m["status"]) for m in regions["matures"])
    return StructureRecord(
        mi_id=row["mi_id"], name=row["gencode_name"], mirbase_name=row["mirbase_name"],
        sequence=seq, dot_bracket=db, pairs=pairs_from_dot_bracket(db),
        x=tuple(coords["x"]), y=tuple(coords["y"]),
        layout_type=row["layout_type"], renderer_version=row["renderer_version"],
        min_nt_distance=row["min_nt_distance"],
        struct_regions=tuple(regions["struct"]), arm=tuple(regions["arm"]),
        seed=tuple(regions["seed"]), flank=tuple(regions["flank"]), matures=matures,
        coord_mapping=regions["coord_mapping"],
        cuts=json.loads(row["cut_sites_json"]), arm_offsets=tuple(json.loads(row["arm_offsets_json"])),
        mfe=row["mfe"], mfe_density=row["mfe_density"], gc_content=row["gc_content"],
        z_score=row["z_score"], confidence_tier=row["confidence_tier"],
        chrom=row["chrom"], start=row["start"], end=row["end"], strand=row["strand"],
        viennarna_version=row["viennarna_version"], fold_parameters=row["parameters"],
    )
