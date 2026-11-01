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
    "apical_loop": "Apical loop",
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

    def genomic_to_index(self, pos: int) -> int | None:
        """0-based precursor index of a genomic position, or None if not evaluable."""
        if self.coord_mapping != "ok" or self.start is None or self.end is None:
            return None
        idx = pos - self.start if self.strand == "+" else self.end - pos
        return idx if 0 <= idx < self.length else None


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
