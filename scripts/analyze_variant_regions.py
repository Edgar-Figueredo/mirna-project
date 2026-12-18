#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
analyze_variant_regions.py
==========================
Classify HGMD miRNA variants by functional region (seed / mature / precursor /
flanking) and predict their structural impact on the hairpin precursor using
RNAfold (ViennaRNA).

Every variant in the workbook is kept and typed (`variant_class`):
  SNV             single-nucleotide variant  -> region + ddG
  insertion       small insertion/duplication -> region only
  deletion        small deletion              -> region only
  large_deletion  CNV removing the whole gene -> region 'whole_gene_del'
  tandem_repeat   repeat expansion, e.g. (CT)n -> region from the annotation
Only SNVs enter the RNAfold ddG calculation; the remaining classes are still
counted in the region tables and in the summary figures as what they are.

No fixed ddG cut-off is used to call a variant "stabilizing" or
"destabilizing" (2026-12-18: replaces the earlier +/-2 kcal/mol threshold,
flagged in audit/SCIENTIFIC_METHODOLOGY_AUDIT.md SS7 as a violation of the
project's own no-binary-thresholds rule). Instead, every possible single-base
substitution in the same precursor is folded once per locus (the saturation
null, cached per precursor) and the observed ddG is reported as
`pct_delta_mfe`, its empirical percentile of |ddG| against that null (1.0 =
larger than every other possible SNV at this locus) — the same no-threshold,
per-locus-null style already used by run_variant_pairs.py /
mirscope_structure.py elsewhere in the project.

Usage (from the project root):
    python3 scripts/analyze_variant_regions.py
    python3 scripts/analyze_variant_regions.py --force          # ignore cache
    python3 scripts/analyze_variant_regions.py --variants path.xlsx

Phases:
  PHASE 0  Load xlsx, type every variant, normalise CHROM, look up tier
  PHASE 1  Region assignment using hsa_mirbase.gff3
  PHASE 2  Structural impact ddG + per-locus saturation-null percentile
           (RNAfold, WT vs MUT precursor, and every possible SNV) — SNVs only
  PHASE 3  Output table + figures
  PHASE 4  Summary printed to stdout and written to functional_variant_summary.txt
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

# --------------------------------------------------------------------------- #
# 0. Dependencies (auto-install)
# --------------------------------------------------------------------------- #

REQUIRED = [
    ("pandas", "pandas"),
    ("openpyxl", "openpyxl"),
    ("matplotlib", "matplotlib"),
    ("seaborn", "seaborn"),
    ("numpy", "numpy"),
    ("pyfaidx", "pyfaidx"),
    ("RNA", "ViennaRNA"),
]


def ensure_deps() -> None:
    """Install any missing dependency with pip before the analysis starts."""
    for module, pkg in REQUIRED:
        try:
            __import__(module)
        except ImportError:
            print(f"[INFO] Installing missing dependency: {pkg}")
            try:
                subprocess.check_call(
                    [sys.executable, "-m", "pip", "install", "--quiet", pkg]
                )
            except subprocess.CalledProcessError:
                print(f"[WARN] pip failed for {pkg}; retrying with --user")
                subprocess.check_call(
                    [sys.executable, "-m", "pip", "install", "--quiet", "--user", pkg]
                )


ensure_deps()

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import seaborn as sns  # noqa: E402

try:
    import RNA  # noqa: E402

    HAVE_RNA = True
except Exception as exc:  # pragma: no cover
    print(f"[WARN] ViennaRNA not available ({exc}); PHASE 2 will be skipped")
    HAVE_RNA = False

try:
    from pyfaidx import Fasta  # noqa: E402

    HAVE_FAIDX = True
except Exception as exc:  # pragma: no cover
    print(f"[WARN] pyfaidx not available ({exc}); PHASE 2 will be skipped")
    HAVE_FAIDX = False


# --------------------------------------------------------------------------- #
# Paths and constants
# --------------------------------------------------------------------------- #

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

sys.path.insert(0, str(SCRIPT_DIR))
import mirscope_structure as ms  # noqa: E402

MASTER_TABLE = PROJECT_ROOT / "data" / "processed" / "master_table_arm_level.tsv"
GFF3 = PROJECT_ROOT / "data" / "raw" / "hsa_mirbase.gff3"
GENOME = PROJECT_ROOT / "data" / "raw" / "genome.fa"

OUT_DIR = PROJECT_ROOT / "data" / "processed" / "hgmd"
CACHE_DIR = OUT_DIR / "cache"

VARIANT_CANDIDATES = [
    PROJECT_ROOT.parent / "HGMD review" / "Variants.xlsx",
    PROJECT_ROOT.parent / "HGMD review" / "variant.xlsx",
    PROJECT_ROOT.parent / "HGMD review" / "variants.xlsx",
    PROJECT_ROOT / "data" / "raw" / "Variants.xlsx",
    PROJECT_ROOT / "data" / "raw" / "variant.xlsx",
]

PALETTE = {
    "seed": "#C0504D",
    "mature": "#D4703E",
    "precursor": "#1A8C9C",
    "flanking": "#94A3B8",
    "distal": "#64748B",
    "whole_gene_del": "#475569",
    "unmapped": "#CBD5E1",
}
TIER_PALETTE = {
    "Tier1": "#1A6B3A",
    "Tier2": "#E07B39",
    "Tier3": "#D4703E",
    "unmatched": "#94A3B8",
}
REGION_ORDER = ["seed", "mature", "precursor", "flanking", "distal",
                "whole_gene_del", "unmapped"]
CLASS_ORDER = ["SNV", "insertion", "deletion", "tandem_repeat", "large_deletion", "other"]

# Maximum distance (bp) from the precursor for a variant to be called
# 'flanking'. Beyond that the variant is 'distal' when its genomic position is
# confirmed by the HGMD transcript offset, and 'unmapped' when it is not.
FLANK_MAX_DIST = 1000

COMPLEMENT = {
    "A": "T", "T": "A", "G": "C", "C": "G", "N": "N",
    "a": "t", "t": "a", "g": "c", "c": "g", "n": "n",
    "U": "A", "u": "a",
}


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #

def revcomp(seq: str) -> str:
    """Reverse complement of a DNA string."""
    return "".join(COMPLEMENT.get(b, "N") for b in reversed(seq))


def norm_chrom(value) -> str:
    """Normalise CHROM to the 'chrN' convention used by the miRBase GFF3."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    s = str(value).strip()
    if s in ("", ".", "nan", "None"):
        return ""
    if s.endswith(".0"):
        s = s[:-2]
    s = s.replace("chr", "").replace("CHR", "").replace("Chr", "")
    if s in ("23",):
        s = "X"
    if s in ("24",):
        s = "Y"
    if s in ("25", "MT", "M"):
        s = "M"
    return f"chr{s.upper() if s.lower() in ('x', 'y', 'm') else s}"


def norm_mirna_name(name) -> str:
    """
    Normalise a miRNA name to a canonical key comparable across HGMD/GENCODE
    (MIR9-2, MIRLET7A2) and miRBase (hsa-mir-9-2, hsa-let-7a-2).

    Returns e.g. 'mir-9-2', 'let-7a-2', 'mir-29b-2', 'mir-499a'.
    """
    if name is None or (isinstance(name, float) and np.isnan(name)):
        return ""
    s = str(name).strip().lower()
    if s in ("", ".", "nan", "none"):
        return ""

    s = re.sub(r"^hsa[-_]", "", s)
    # drop the arm suffix present in arm-level miRBase names: -3p / -5p
    s = re.sub(r"-[35]p(\*)?$", "", s)
    s = s.replace("_", "-")

    # let-7 family
    m = re.match(r"^(?:mir)?-?let-?(.*)$", s)
    if m:
        rest = m.group(1)
        return "let-" + _split_numeric_suffix(rest)

    m = re.match(r"^mir-?(.*)$", s)
    if m:
        return "mir-" + _split_numeric_suffix(m.group(1))
    return s


def _split_numeric_suffix(rest: str) -> str:
    """
    Insert the hyphen that separates the paralogue copy number, so that
    unhyphenated HGMD/GENCODE names match hyphenated miRBase names.

    '218-2'  -> '218-2'
    '29b2'   -> '29b-2'
    '499a'   -> '499a'
    '7a2'    -> '7a-2'
    '96'     -> '96'
    """
    rest = rest.strip("-")
    if not rest:
        return ""
    if "-" in rest:
        return rest
    m = re.match(r"^(\d+)([a-z]*)(\d*)$", rest)
    if m:
        num, letters, copy_n = m.groups()
        out = f"{num}{letters}"
        if copy_n:
            out += f"-{copy_n}"
        return out
    return rest


def gene_root(key: str) -> str:
    """
    Strip the trailing locus number from a canonical miRNA key.

    'mir-9-2'   -> 'mir-9'
    'let-7a-2'  -> 'let-7a'
    'mir-29b-2' -> 'mir-29b'
    'mir-96'    -> 'mir-96'   (no locus suffix, unchanged)
    """
    return re.sub(r"-\d+$", "", key)


def build_tier_maps(master_df: pd.DataFrame) -> dict:
    """
    Build two lookups from the master table:
      'exact'  canonical miRNA key            -> confidence tier
      'root'   gene root (locus number gone)  -> best tier across all loci

    The root map exists because multi-locus miRNAs share a single mature
    sequence: MIR9-1/MIR9-2/MIR9-3 all produce hsa-miR-9-5p (MIMAT0000441),
    so the MIMAT-centric crossref keeps only one locus in `gencode_match`
    (MIR9-1) and the other two never match by exact name. That is real biology,
    not a defect of the table, so a variant in MIR9-2 must inherit the tier of
    its gene family. Tier1 wins if any locus of the family is Tier1.
    """
    exact: dict[str, str] = {}
    root: dict[str, str] = {}
    for _, r in master_df.iterrows():
        tier = str(r.get("confidence_tier", "")).strip()
        if not tier or tier == "nan":
            continue
        for key in (norm_mirna_name(r.get("gencode_match")),
                    norm_mirna_name(r.get("mirbase_name"))):
            if not key:
                continue
            # Tier1 < Tier2 < Tier3 lexicographically, so min() keeps the best
            prev = exact.get(key)
            if prev is None or tier < prev:
                exact[key] = tier
            rk = gene_root(key)
            prev_root = root.get(rk)
            if prev_root is None or tier < prev_root:
                root[rk] = tier
    return {"exact": exact, "root": root}


def resolve_tier(name, maps: dict) -> tuple[str, str]:
    """
    Resolve the confidence tier for a miRNA name.

    Returns (tier, source) where source is 'exact', 'gene_root' or '' when the
    name could not be resolved at all.
    """
    key = norm_mirna_name(name)
    if not key:
        return "", ""
    if key in maps["exact"]:
        return maps["exact"][key], "exact"
    rk = gene_root(key)
    if rk in maps["root"]:
        return maps["root"][rk], "gene_root"
    return "", ""


def clean_meta(value) -> str:
    """Coerce a metadata cell to a clean string ('' for NaN/None/'.')."""
    if value is None:
        return ""
    if isinstance(value, float) and np.isnan(value):
        return ""
    s = str(value).strip()
    return "" if s.lower() in ("nan", "none", ".") else s


def parse_hgvs_offset(row: pd.Series) -> int | None:
    """
    Extract the HGMD transcript offset, i.e. the N in 'NR_030741.1:n.115172A>C'
    or in '(A-C) +115172 to transcription initiation site'.

    HGMD numbers every variant from the 5' end of the RefSeq miRNA gene using a
    continuous genomic scale (no intron skipping), so this offset is a
    build-independent statement about where the variant sits relative to the
    hairpin. Comparing it with the offset recomputed from GRCh38 coordinates is
    the cheapest way to tell a genuine distal variant from a wrong coordinate.
    """
    for col in ("MUT_DNA", "HGVS1", "MUT_DESC"):
        txt = clean_meta(row.get(col))
        if not txt:
            continue
        m = re.search(r"n\.([+-]?\d+)", txt)
        if m:
            return int(m.group(1))
        m = re.search(r"([+-]\d+)\s+to\s+transcription\s+initiation", txt)
        if m:
            return int(m.group(1))
    return None


def offset_from_precursor(pos: int, prec: dict) -> int:
    """
    Offset of a genomic position from the 5' end of a precursor, strand-aware
    and in HGVS numbering (there is no position 0: the base immediately 5' of
    position 1 is -1, which is why upstream offsets get an extra -1).
    """
    off = (pos - prec["start"] + 1) if prec["strand"] == "+" else (prec["end"] - pos + 1)
    return off - 1 if off <= 0 else off


def find_variant_file(user_path: str | None) -> Path:
    """Resolve the variant workbook, either user-supplied or from known paths."""
    if user_path:
        p = Path(user_path).expanduser().resolve()
        if not p.exists():
            sys.exit(f"[WARN] Variant file not found: {p}")
        return p
    for cand in VARIANT_CANDIDATES:
        if cand.exists():
            return cand
    sys.exit(
        "[WARN] No variant file found. Use --variants PATH.\n"
        "       Paths tried:\n  " + "\n  ".join(str(c) for c in VARIANT_CANDIDATES)
    )


# --------------------------------------------------------------------------- #
# Variant typing
# --------------------------------------------------------------------------- #

def classify_variant_type(row: pd.Series) -> tuple[str, str, str]:
    """
    Assign a `variant_class` to a row, plus an optional region override and a
    short human-readable note.

    Rows that carry REF/ALT are typed from the alleles. Rows without usable
    coordinates (POS/REF/ALT are '.') are typed from the free-text annotation
    in MUT_DESC / MUT_DNA / REMARK, which is where HGMD records large CNVs and
    repeat expansions.

    Returns (variant_class, region_override, class_note); an empty
    region_override means the region must be derived from the genomic position.
    """
    ref, alt = row["_ref"], row["_alt"]
    has_alleles = bool(ref) and bool(alt) and ref != "." and alt != "."
    bases = set("ACGT")

    if has_alleles and len(ref) == 1 and len(alt) == 1 and {ref, alt} <= bases:
        return "SNV", "", ""

    text = " | ".join(
        clean_meta(row.get(c)) for c in ("MUT_DESC", "MUT_DNA", "HGVS1", "REMARK")
    ).lower()

    # large CNV removing the whole miRNA locus (HGMD records these as gross del)
    if re.search(r"deletion.*\b\d+(\.\d+)?\s*kb\b", text) or (
        "deletion" in text and "entire gene" in text
    ):
        size = re.search(r"(\d+(?:\.\d+)?)\s*kb", text)
        note = f"gross deletion {size.group(1)} kb, whole gene" if size else "gross deletion, whole gene"
        return "large_deletion", "whole_gene_del", note

    # repeat expansion, e.g. "(CT)n in 3' flank"
    m = re.search(r"\(([acgt]{1,6})\)n", text)
    if m:
        if "flank" in text or "upstream" in text or "downstream" in text:
            region = "flanking"
        else:
            region = ""
        note = f"({m.group(1).upper()})n tandem repeat"
        return "tandem_repeat", region, note

    # small indels, typed from the alleles when available, else from the text
    if has_alleles and len(alt) > len(ref):
        return "insertion", "", f"{len(alt) - len(ref)} bp insertion"
    if has_alleles and len(alt) < len(ref):
        return "deletion", "", f"{len(ref) - len(alt)} bp deletion"
    if re.search(r"\bins\b|\bdup\b", text):
        return "insertion", "", "insertion/duplication (from annotation)"
    if re.search(r"\bdel\b", text):
        return "deletion", "", "deletion (from annotation)"

    return "other", "", "unclassified (no alleles, no recognised annotation)"


# --------------------------------------------------------------------------- #
# PHASE 0 — Load and type
# --------------------------------------------------------------------------- #

def phase0(variant_path: Path, force: bool) -> tuple[pd.DataFrame, dict]:
    """Read the workbook, type every variant and attach a confidence tier."""
    print("\n[PHASE 0] Loading and typing variants")
    cache = CACHE_DIR / "phase0_variants.tsv"

    raw = pd.read_excel(variant_path, engine="openpyxl")
    raw.columns = [str(c).strip() for c in raw.columns]
    total = len(raw)
    print(f"[INFO] File: {variant_path}")
    print(f"[INFO] Total variants in file: {total}")

    for col in ("REF", "ALT", "CHROM", "POS", "GENE"):
        if col not in raw.columns:
            sys.exit(f"[WARN] Required column missing from the workbook: {col}")

    raw["_ref"] = raw["REF"].map(clean_meta).str.upper()
    raw["_alt"] = raw["ALT"].map(clean_meta).str.upper()
    raw["_chrom"] = raw["CHROM"].map(norm_chrom)
    raw["_pos"] = pd.to_numeric(raw["POS"], errors="coerce")
    raw["_has_coord"] = (raw["_chrom"] != "") & raw["_pos"].notna()

    typed = raw.apply(classify_variant_type, axis=1, result_type="expand")
    raw["variant_class"] = typed[0]
    raw["_region_override"] = typed[1]
    raw["class_note"] = typed[2]
    raw["is_snv"] = raw["variant_class"] == "SNV"

    class_counts = raw["variant_class"].value_counts().to_dict()
    print("[INFO] Variant classes:")
    for c in CLASS_ORDER:
        if class_counts.get(c):
            print(f"[INFO]   {c:<15}: {class_counts[c]}")
    print(f"[INFO] SNVs eligible for ddG: {int(raw['is_snv'].sum())}")
    print(f"[INFO] Non-SNV variants kept for the region/summary tables: "
          f"{int((~raw['is_snv']).sum())}")
    for _, r in raw[~raw["is_snv"]].iterrows():
        print(f"[INFO]   {clean_meta(r.get('MUT_ID')):<5} {clean_meta(r.get('GENE')):<10} "
              f"{r['variant_class']:<15} {r['class_note']}")

    n_nocoord = int((~raw["_has_coord"]).sum())
    if n_nocoord:
        print(f"[INFO] Variants without genomic coordinates: {n_nocoord} "
              f"(region taken from the HGMD annotation, not from POS)")
    unclassified = raw[(raw["variant_class"] == "other")]
    if len(unclassified):
        print(f"[WARN] Unclassified variants: {len(unclassified)} -> "
              f"{', '.join(unclassified['MUT_ID'].map(clean_meta))}")

    raw["_pos_int"] = raw["_pos"].fillna(-1).astype(int)
    raw["_gene_key"] = raw["GENE"].map(norm_mirna_name)

    # ---- confidence tier from the master table --------------------------- #
    tier_maps = {"exact": {}, "root": {}}
    if MASTER_TABLE.exists():
        mt = pd.read_csv(MASTER_TABLE, sep="\t", dtype=str)
        tier_maps = build_tier_maps(mt)
        print(f"[INFO] Tier keys built from the master table: "
              f"{len(tier_maps['exact'])} exact, {len(tier_maps['root'])} gene roots")
    else:
        print(f"[WARN] Master table not found: {MASTER_TABLE}")

    resolved = raw["GENE"].map(lambda g: resolve_tier(g, tier_maps))
    raw["confidence_tier"] = [t for t, _ in resolved]
    raw["tier_source"] = [s for _, s in resolved]

    n_root = int((raw["tier_source"] == "gene_root").sum())
    if n_root:
        for _, r in raw[raw["tier_source"] == "gene_root"].iterrows():
            print(f"[INFO] {clean_meta(r.get('MUT_ID'))} ({clean_meta(r.get('GENE'))}): "
                  f"no exact match in the master table; tier {r['confidence_tier']} "
                  f"inherited from gene root '{gene_root(r['_gene_key'])}' "
                  f"(multi-locus miRNA sharing one mature sequence)")
    n_unmatched = int((raw["confidence_tier"] == "").sum())
    if n_unmatched:
        missing = sorted(set(raw.loc[raw["confidence_tier"] == "", "GENE"].map(clean_meta)))
        print(f"[WARN] Variants without a tier by name: {n_unmatched} -> {', '.join(missing)}")
        print("[INFO] Tier assignment will be retried after genomic mapping (PHASE 1)")
    else:
        print("[INFO] All variants were assigned a tier by name "
              f"({int((raw['tier_source'] == 'exact').sum())} exact, {n_root} via gene root)")

    raw.to_csv(cache, sep="\t", index=False)
    print(f"[DONE] PHASE 0 -> {cache}")

    stats = {
        "total": total,
        "class_counts": class_counts,
        "n_snv": int(raw["is_snv"].sum()),
        "n_non_snv": int((~raw["is_snv"]).sum()),
        "n_nocoord": n_nocoord,
        "n_tier_unmatched_by_name": n_unmatched,
        "n_tier_by_gene_root": n_root,
        "tier_maps": tier_maps,
    }
    return raw, stats


# --------------------------------------------------------------------------- #
# PHASE 1 — Region assignment
# --------------------------------------------------------------------------- #

def parse_gff3(path: Path) -> tuple[dict, dict]:
    """Return (precursors indexed by chromosome, mature arms indexed by precursor ID)."""
    if not path.exists():
        sys.exit(f"[WARN] miRBase GFF3 not found: {path}")

    precursors: dict[str, list[dict]] = {}
    matures: dict[str, list[dict]] = {}
    n_prec = n_mat = 0

    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, feat, start, end, strand, attrs = (
                norm_chrom(f[0]), f[2], int(f[3]), int(f[4]), f[6], f[8]
            )
            attr = dict(
                kv.split("=", 1) for kv in attrs.strip(";").split(";") if "=" in kv
            )
            rec = {
                "id": attr.get("ID", ""),
                "name": attr.get("Name", ""),
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
                "derives_from": attr.get("Derives_from", ""),
            }
            if feat == "miRNA_primary_transcript":
                precursors.setdefault(chrom, []).append(rec)
                n_prec += 1
            elif feat == "miRNA":
                matures.setdefault(rec["derives_from"], []).append(rec)
                n_mat += 1

    print(f"[INFO] GFF3 parsed: {n_prec} precursors, {n_mat} mature arms")
    return precursors, matures


def index_by_name(precursors: dict) -> dict[str, list[dict]]:
    """Index precursors by normalised name, for variants that lack coordinates."""
    by_name: dict[str, list[dict]] = {}
    for recs in precursors.values():
        for p in recs:
            by_name.setdefault(norm_mirna_name(p["name"]), []).append(p)
    return by_name


def classify_variants(variants: pd.DataFrame, precursors: dict, matures: dict) -> pd.DataFrame:
    """Assign every variant to seed / mature / precursor / flanking / whole_gene_del / unmapped."""
    by_name = index_by_name(precursors)
    rows = []

    for _, v in variants.iterrows():
        rec = dict(v)
        override = str(v.get("_region_override", "") or "")

        # --- variants without coordinates: region comes from the annotation --
        if not v["_has_coord"]:
            # try to recover the locus from the gene name so the row still
            # carries a miRBase identity and strand
            hits = by_name.get(v["_gene_key"], [])
            prec = hits[0] if len(hits) == 1 else None
            if len(hits) > 1:
                print(f"[INFO] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"{len(hits)} loci share this name and there are no coordinates; "
                      f"locus left unresolved")
            region = override or "unmapped"
            if not override:
                print(f"[WARN] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"no coordinates and no region could be derived from the "
                      f"annotation -> unmapped")
            else:
                print(f"[INFO] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"{v['variant_class']} without coordinates -> region '{region}' "
                      f"from the HGMD annotation")
            rec.update({
                "region": region, "in_seed": False, "pos_rel": np.nan,
                "mirbase_name": prec["name"] if prec else "",
                "precursor_id": prec["id"] if prec else "",
                "mature_name": "", "mature_id": "",
                "strand": prec["strand"] if prec else "",
                "prec_start": prec["start"] if prec else np.nan,
                "prec_end": prec["end"] if prec else np.nan,
                "nearest_mirna": prec["name"] if prec else "",
                "dist_to_precursor": np.nan,
                "hgvs_offset": parse_hgvs_offset(v),
                "calc_offset": None,
                "offset_check_ok": pd.NA,
            })
            rows.append(rec)
            continue

        # --- variants with coordinates: region from the genomic position -----
        chrom, pos = v["_chrom"], int(v["_pos_int"])
        hits = [p for p in precursors.get(chrom, []) if p["start"] <= pos <= p["end"]]

        best = None
        for prec in hits:
            for mat in matures.get(prec["id"], []):
                if mat["start"] <= pos <= mat["end"]:
                    # relative position within the mature arm, strand-aware
                    if mat["strand"] == "+":
                        pos_rel = pos - mat["start"] + 1
                    else:
                        pos_rel = mat["end"] - pos + 1
                    region = "seed" if 2 <= pos_rel <= 8 else "mature"
                    cand = {
                        "precursor": prec, "mature": mat,
                        "region": region, "pos_rel": pos_rel,
                    }
                    # with overlapping mature arms, seed wins
                    if best is None or (region == "seed" and best["region"] != "seed"):
                        best = cand

        if best is None and hits:
            # inside a primary transcript but outside every mature arm
            prec = sorted(hits, key=lambda p: p["end"] - p["start"])[0]
            best = {"precursor": prec, "mature": None,
                    "region": "precursor", "pos_rel": np.nan}

        # name/locus consistency check: warn if the reported gene disagrees
        gene_key = v["_gene_key"]
        if best is not None:
            matched_key = norm_mirna_name(best["precursor"]["name"])
            if gene_key and matched_key and gene_key != matched_key:
                print(f"[WARN] {clean_meta(v.get('MUT_ID'))}: GENE={clean_meta(v.get('GENE'))} "
                      f"but the position falls inside {best['precursor']['name']} "
                      f"(genomic locus takes precedence)")
            if len(hits) > 1:
                names = ", ".join(p["name"] for p in hits)
                print(f"[INFO] {clean_meta(v.get('MUT_ID'))}: {len(hits)} overlapping "
                      f"precursors ({names}); assigned -> {best['precursor']['name']}")

        # the offset check is exact only for substitutions: indel HGVS uses a
        # range (n.60_62dup) and the VCF anchor base sits outside it, so the
        # comparison is left as NA for non-SNVs rather than reported as a failure
        hgvs_off = parse_hgvs_offset(v) if v["variant_class"] == "SNV" else None

        if best is None:
            # No precursor contains the position. Anchor the check on the
            # variant's own gene when that locus is unambiguous, otherwise on
            # the nearest hairpin of the chromosome.
            named = by_name.get(gene_key, [])
            named = [p for p in named if p["chrom"] == chrom]
            near = named[0] if len(named) == 1 else None
            if near is None:
                same_chrom = precursors.get(chrom, [])
                if same_chrom:
                    near = min(same_chrom,
                               key=lambda p: min(abs(pos - p["start"]), abs(pos - p["end"])))
            dist = (int(min(abs(pos - near["start"]), abs(pos - near["end"])))
                    if near else np.nan)

            calc_off = offset_from_precursor(pos, near) if near else None
            offset_ok = (hgvs_off is not None and calc_off is not None
                         and calc_off == hgvs_off)

            if near is not None and dist <= FLANK_MAX_DIST:
                region = "flanking"
            elif offset_ok:
                # far from the hairpin, but HGMD's own numbering agrees with
                # the GRCh38 coordinate: a real distal/regulatory variant
                region = "distal"
                print(f"[INFO] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"{dist} bp from {near['name']}, and the HGMD offset "
                      f"n.{hgvs_off} matches the coordinate -> region 'distal' "
                      f"(regulatory, outside the hairpin)")
            else:
                region = "unmapped"
                detail = (f"HGMD offset n.{hgvs_off} vs {calc_off} recomputed"
                          if hgvs_off is not None else "no HGMD offset to check against")
                print(f"[WARN] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"{chrom}:{pos} is {dist} bp from {near['name'] if near else 'NA'} "
                      f"and the coordinate could not be confirmed ({detail}) "
                      f"-> unmapped (check genome build / coordinates)")

            rec.update({
                "region": region, "in_seed": False, "pos_rel": np.nan,
                "mirbase_name": near["name"] if (near is not None and region == "distal") else "",
                "precursor_id": near["id"] if (near is not None and region == "distal") else "",
                "mature_name": "", "mature_id": "",
                "strand": near["strand"] if near is not None else "",
                "prec_start": np.nan, "prec_end": np.nan,
                "nearest_mirna": near["name"] if near else "",
                "dist_to_precursor": dist,
                "hgvs_offset": hgvs_off,
                "calc_offset": calc_off,
                "offset_check_ok": offset_ok if hgvs_off is not None else pd.NA,
            })
        else:
            prec, mat = best["precursor"], best["mature"]
            calc_off = offset_from_precursor(pos, prec)
            offset_ok = hgvs_off is not None and calc_off == hgvs_off
            if hgvs_off is not None and not offset_ok and v["variant_class"] == "SNV":
                print(f"[WARN] {clean_meta(v.get('MUT_ID'))} ({clean_meta(v.get('GENE'))}): "
                      f"HGMD offset n.{hgvs_off} but the GRCh38 coordinate gives "
                      f"{calc_off} on {prec['name']} (off by {calc_off - hgvs_off})")
            rec.update({
                "region": best["region"],
                "in_seed": best["region"] == "seed",
                "pos_rel": best["pos_rel"],
                "mirbase_name": prec["name"],
                "precursor_id": prec["id"],
                "mature_name": mat["name"] if mat else "",
                "mature_id": mat["id"] if mat else "",
                "strand": prec["strand"],
                "prec_start": prec["start"],
                "prec_end": prec["end"],
                "nearest_mirna": prec["name"],
                "dist_to_precursor": 0,
                "hgvs_offset": hgvs_off,
                "calc_offset": calc_off,
                "offset_check_ok": offset_ok if hgvs_off is not None else pd.NA,
            })
        rows.append(rec)

    return pd.DataFrame(rows)


def phase1(variants: pd.DataFrame, tier_maps: dict, force: bool) -> pd.DataFrame:
    """Run region assignment and rescue missing tiers via the mapped locus."""
    print("\n[PHASE 1] Region assignment (seed / mature / precursor / flanking)")
    cache = CACHE_DIR / "phase1_regions.tsv"
    if cache.exists() and not force:
        print(f"[INFO] Resuming from cache: {cache}")
        return pd.read_csv(cache, sep="\t")

    precursors, matures = parse_gff3(GFF3)
    df = classify_variants(variants, precursors, matures)

    # rescue the tier using the precursor the variant actually maps to
    rescued = 0
    for i, r in df.iterrows():
        if not str(r.get("confidence_tier", "")).strip() and r.get("mirbase_name"):
            t, src = resolve_tier(r["mirbase_name"], tier_maps)
            if t:
                df.at[i, "confidence_tier"] = t
                df.at[i, "tier_source"] = f"locus_{src}"
                rescued += 1
    if rescued:
        print(f"[INFO] Tiers rescued via genomic locus: {rescued}")
    n_no_tier = int((df["confidence_tier"].fillna("") == "").sum())
    if n_no_tier:
        genes = sorted(set(df.loc[df["confidence_tier"].fillna("") == "", "GENE"].map(clean_meta)))
        print(f"[WARN] Variants still without a tier: {n_no_tier} -> {', '.join(genes)}")

    checked = df["offset_check_ok"].notna()
    n_ok = int((df["offset_check_ok"] == True).sum())  # noqa: E712
    print(f"[INFO] HGMD offset check (coordinate confirmed against n. numbering): "
          f"{n_ok}/{int(checked.sum())}")

    counts = df["region"].value_counts().to_dict()
    for reg in REGION_ORDER:
        print(f"[INFO]   {reg:<15}: {counts.get(reg, 0)}")

    df.to_csv(cache, sep="\t", index=False)
    print(f"[DONE] PHASE 1 -> {cache}")
    return df


# --------------------------------------------------------------------------- #
# PHASE 2 — Structural impact (ddG)
# --------------------------------------------------------------------------- #

def phase2(df: pd.DataFrame, force: bool) -> pd.DataFrame:
    """Fold WT and mutant precursors with RNAfold and score ddG = MUT - WT,
    then rank |ddG| against a per-locus saturation null (every possible SNV
    in that precursor) to get `pct_delta_mfe` — no fixed ddG threshold.

    Restricted to SNVs: a single base substitution keeps the hairpin length
    constant, so WT and mutant free energies are directly comparable. Indels,
    repeat expansions and whole-gene deletions are left with NA and are
    reported separately.
    """
    print("\n[PHASE 2] Structural impact (RNAfold, WT vs MUT) — SNVs only")
    cache = CACHE_DIR / "phase2_ddg.tsv"
    if cache.exists() and not force:
        print(f"[INFO] Resuming from cache: {cache}")
        return pd.read_csv(cache, sep="\t")

    df = df.copy()
    for col in ("wt_dg", "mut_dg", "delta_delta_G", "pct_delta_mfe", "null_n"):
        df[col] = np.nan
    df["ref_check_ok"] = pd.NA
    df["wt_struct"] = ""
    df["mut_struct"] = ""

    eligible = df[df["is_snv"] & df["region"].isin(["seed", "mature", "precursor"])]
    skipped = df[(~df["is_snv"]) & df["region"].isin(["seed", "mature", "precursor"])]
    if len(skipped):
        print(f"[INFO] Non-SNV variants inside a precursor, excluded from ddG: {len(skipped)}")
        for _, r in skipped.iterrows():
            print(f"[INFO]   {clean_meta(r.get('MUT_ID')):<5} {clean_meta(r.get('GENE')):<10} "
                  f"{r['variant_class']} in {r['region']}")

    if eligible.empty:
        print("[WARN] No SNVs fall inside a precursor; skipping PHASE 2")
        df.to_csv(cache, sep="\t", index=False)
        return df

    if not (HAVE_RNA and HAVE_FAIDX):
        print("[WARN] ViennaRNA or pyfaidx missing; skipping the ddG calculation")
        df.to_csv(cache, sep="\t", index=False)
        return df
    if not GENOME.exists():
        print(f"[WARN] genome.fa not found at {GENOME}; skipping the ddG calculation")
        df.to_csv(cache, sep="\t", index=False)
        return df

    fai = GENOME.with_suffix(GENOME.suffix + ".fai")
    if not fai.exists():
        print("[INFO] Building the genome.fa.fai index (samtools faidx)")
        try:
            subprocess.check_call(["samtools", "faidx", str(GENOME)])
        except (subprocess.CalledProcessError, FileNotFoundError):
            print("[INFO] samtools unavailable; pyfaidx will build the index instead")

    genome = Fasta(str(GENOME), as_raw=True, sequence_always_upper=True)

    n_mismatch = 0
    seq_cache: dict[str, str] = {}
    null_cache: dict[str, list] = {}   # precursor key -> every possible SNV's ddG (the null)

    def ddg_null(key: str, wt_rna: str, wt_dg: float) -> list:
        """Fold every possible single-base substitution in this precursor once
        and cache it: the saturation null that `pct_delta_mfe` is ranked
        against, so no fixed ddG threshold is needed (same no-threshold design
        as run_variant_pairs.py / mirscope_structure.py's own saturation())."""
        if key not in null_cache:
            vals = []
            for p in range(len(wt_rna)):
                ref_nt = wt_rna[p]
                for alt_nt in "ACGU":
                    if alt_nt == ref_nt:
                        continue
                    _, m_dg = RNA.fold(wt_rna[:p] + alt_nt + wt_rna[p + 1:])
                    vals.append(m_dg - wt_dg)
            null_cache[key] = vals
        return null_cache[key]

    for i, r in eligible.iterrows():
        chrom = r["_chrom"]
        strand = r["strand"]
        p_start, p_end = int(r["prec_start"]), int(r["prec_end"])
        pos, ref, alt = int(r["_pos_int"]), r["_ref"], r["_alt"]

        key = f"{chrom}:{p_start}-{p_end}:{strand}"
        if key not in seq_cache:
            try:
                plus = str(genome[chrom][p_start - 1:p_end])
            except KeyError:
                print(f"[WARN] Chromosome {chrom} absent from genome.fa")
                continue
            seq_cache[key] = revcomp(plus) if strand == "-" else plus
        wt = seq_cache[key]

        idx_plus = pos - p_start                      # 0-based offset on the + strand
        if strand == "-":
            # the precursor is read from the - strand: flip index and bases
            idx = len(wt) - 1 - idx_plus
            exp_ref, new_base = COMPLEMENT[ref], COMPLEMENT[alt]
        else:
            idx = idx_plus
            exp_ref, new_base = ref, alt

        if not (0 <= idx < len(wt)):
            print(f"[WARN] {clean_meta(r.get('MUT_ID'))}: index falls outside the precursor")
            continue

        ok = wt[idx] == exp_ref
        if not ok:
            n_mismatch += 1
            print(f"[WARN] REF QC: {clean_meta(r.get('MUT_ID'))} {r['mirbase_name']} "
                  f"{chrom}:{pos} expected {exp_ref} (strand {strand}) but the genome "
                  f"has {wt[idx]}")
        df.at[i, "ref_check_ok"] = bool(ok)

        mut = wt[:idx] + new_base + wt[idx + 1:]
        wt_rna, mut_rna = wt.replace("T", "U"), mut.replace("T", "U")

        wt_ss, wt_dg = RNA.fold(wt_rna)
        mut_ss, mut_dg = RNA.fold(mut_rna)
        ddg = mut_dg - wt_dg

        null = ddg_null(key, wt_rna, wt_dg)
        pct = ms.empirical_percentile(ddg, null)

        df.at[i, "wt_dg"] = round(wt_dg, 3)
        df.at[i, "mut_dg"] = round(mut_dg, 3)
        df.at[i, "delta_delta_G"] = round(ddg, 3)
        df.at[i, "pct_delta_mfe"] = pct
        df.at[i, "null_n"] = len(null)
        df.at[i, "wt_struct"] = wt_ss
        df.at[i, "mut_struct"] = mut_ss

    n_folded = int(df["delta_delta_G"].notna().sum())
    print(f"[INFO] Precursors folded (WT+MUT): {n_folded}")
    print(f"[INFO] REF/genome mismatches (QC): {n_mismatch}")

    # keep the extracted sequences so runs can be inspected or resumed
    with open(CACHE_DIR / "precursor_sequences.fa", "w") as fh:
        for key, seq in seq_cache.items():
            fh.write(f">{key}\n{seq}\n")

    df.to_csv(cache, sep="\t", index=False)
    print(f"[DONE] PHASE 2 -> {cache}")
    return df


# --------------------------------------------------------------------------- #
# PHASE 3 — Outputs
# --------------------------------------------------------------------------- #

FINAL_COLS = [
    "mut_id", "gene", "mirbase_name", "confidence_tier", "chrom", "pos",
    "ref", "alt", "strand", "variant_class", "region", "in_seed", "pos_rel",
    "wt_dg", "mut_dg", "delta_delta_G", "pct_delta_mfe", "null_n", "ref_check_ok",
    "disease", "clinvar", "verified", "pmid1",
    # extra QC columns
    "tier_source", "class_note", "nearest_mirna", "dist_to_precursor",
    "hgvs_offset", "calc_offset", "offset_check_ok",
]


def build_final_table(df: pd.DataFrame) -> pd.DataFrame:
    """Assemble the deliverable table with tidy column names and ordering."""
    verified_col = next(
        (c for c in df.columns if c.strip().upper().startswith("VERIFIED")), None
    )
    out = pd.DataFrame({
        "mut_id": df.get("MUT_ID", "").map(clean_meta),
        "gene": df.get("GENE", "").map(clean_meta),
        "mirbase_name": df.get("mirbase_name", "").fillna("") if "mirbase_name" in df else "",
        "confidence_tier": df.get("confidence_tier", "").fillna(""),
        "chrom": df["_chrom"],
        "pos": df["_pos"],
        "ref": df["_ref"],
        "alt": df["_alt"],
        "strand": df.get("strand", "").fillna(""),
        "variant_class": df["variant_class"],
        "region": df["region"],
        "in_seed": df["in_seed"],
        "pos_rel": df["pos_rel"],
        "wt_dg": df.get("wt_dg", np.nan),
        "mut_dg": df.get("mut_dg", np.nan),
        "delta_delta_G": df.get("delta_delta_G", np.nan),
        "pct_delta_mfe": df.get("pct_delta_mfe", np.nan),
        "null_n": df.get("null_n", np.nan),
        "ref_check_ok": df.get("ref_check_ok", pd.NA),
        "disease": df.get("DISEASE", "").map(clean_meta),
        "clinvar": df.get("CLINVAR", "").map(clean_meta),
        "verified": df[verified_col].map(clean_meta) if verified_col else "",
        "pmid1": df.get("PMID1", "").map(clean_meta),
        "tier_source": df.get("tier_source", "").fillna(""),
        "class_note": df.get("class_note", "").fillna(""),
        "nearest_mirna": df.get("nearest_mirna", "").fillna(""),
        "dist_to_precursor": df.get("dist_to_precursor", np.nan),
        "hgvs_offset": df.get("hgvs_offset", np.nan),
        "calc_offset": df.get("calc_offset", np.nan),
        "offset_check_ok": df.get("offset_check_ok", pd.NA),
    })
    out["confidence_tier"] = out["confidence_tier"].replace("", "unmatched")
    region_rank = {r: i for i, r in enumerate(REGION_ORDER)}
    out = out.sort_values(
        by=["region", "delta_delta_G"],
        key=lambda s: s.map(region_rank) if s.name == "region" else s,
        ascending=[True, False],
    ).reset_index(drop=True)
    return out[FINAL_COLS]


def fig_variant_regions(tab: pd.DataFrame, path: Path) -> None:
    """Stacked barplot: all variants per region, coloured by tier.

    SNVs are drawn solid and non-SNV variants (indels, repeat expansions,
    whole-gene deletions) are hatched, so the functional distribution and the
    variant type are visible in the same panel.
    """
    regions = [r for r in REGION_ORDER if (tab["region"] == r).any()]
    tiers = [t for t in ["Tier1", "Tier2", "Tier3", "unmatched"]
             if t in set(tab["confidence_tier"])]

    fig, ax = plt.subplots(figsize=(8.5, 5))
    bottom = np.zeros(len(regions))
    for t in tiers:
        for is_snv, hatch in ((True, None), (False, "//")):
            sub = tab[(tab["confidence_tier"] == t) & (tab["variant_class"].eq("SNV") == is_snv)]
            vals = np.array([int((sub["region"] == r).sum()) for r in regions], dtype=float)
            if vals.sum() == 0:
                continue
            ax.bar(regions, vals, bottom=bottom,
                   label=t if is_snv else None,
                   color=TIER_PALETTE.get(t, "#94A3B8"), hatch=hatch,
                   edgecolor="white", linewidth=0.8)
            bottom += vals
    # make sure every tier appears in the legend even if it has no SNVs
    handles = [Patch(facecolor=TIER_PALETTE.get(t, "#94A3B8"), label=t) for t in tiers]
    handles.append(Patch(facecolor="white", edgecolor="#475569", hatch="//",
                         label="non-SNV (indel / repeat / CNV)"))

    for x, total in zip(range(len(regions)), bottom):
        if total > 0:
            ax.text(x, total + 0.15, int(total), ha="center", va="bottom",
                    fontsize=10, fontweight="bold")

    ax.set_xlabel("Functional region")
    ax.set_ylabel("Number of variants")
    ax.set_title("HGMD miRNA variants by functional region\n(stacked by confidence tier)",
                 fontsize=12, fontweight="bold")
    ax.legend(handles=handles, title="Confidence tier", frameon=False,
              loc="upper right", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0, max(bottom.max() * 1.22, 1))
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(f"[INFO] Figure -> {path}")


def fig_variant_classes(tab: pd.DataFrame, path: Path) -> None:
    """Stacked barplot: variant classes, coloured by the region they affect."""
    classes = [c for c in CLASS_ORDER if (tab["variant_class"] == c).any()]
    regions = [r for r in REGION_ORDER if (tab["region"] == r).any()]

    fig, ax = plt.subplots(figsize=(8.5, 5))
    bottom = np.zeros(len(classes))
    for r in regions:
        vals = np.array(
            [int(((tab["variant_class"] == c) & (tab["region"] == r)).sum())
             for c in classes], dtype=float
        )
        if vals.sum() == 0:
            continue
        ax.bar(classes, vals, bottom=bottom, label=r,
               color=PALETTE.get(r, "#94A3B8"), edgecolor="white", linewidth=0.8)
        for x, (val, b) in enumerate(zip(vals, bottom)):
            if val > 0:
                ax.text(x, b + val / 2, int(val), ha="center", va="center",
                        color="white", fontsize=9, fontweight="bold")
        bottom += vals

    for x, total in zip(range(len(classes)), bottom):
        if total > 0:
            ax.text(x, total + 0.15, int(total), ha="center", va="bottom",
                    fontsize=10, fontweight="bold")

    ax.set_xlabel("Variant class")
    ax.set_ylabel("Number of variants")
    ax.set_title("Variant classes in the HGMD miRNA set\n"
                 "(only SNVs enter the ddG analysis)",
                 fontsize=12, fontweight="bold")
    ax.legend(title="Functional region", frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0, max(bottom.max() * 1.22, 1))
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(f"[INFO] Figure -> {path}")


def fig_variant_impact(tab: pd.DataFrame, path: Path) -> None:
    """Distribution of ddG per region, with the seed column highlighted."""
    d = tab[tab["delta_delta_G"].notna()].copy()
    if d.empty:
        print("[WARN] No ddG values; skipping fig_variant_impact.png")
        return
    order = [r for r in REGION_ORDER if r in set(d["region"])]

    fig, ax = plt.subplots(figsize=(7.5, 5))
    if d.groupby("region").size().max() >= 3:
        sns.violinplot(data=d, x="region", y="delta_delta_G", order=order,
                       hue="region", palette=PALETTE, legend=False,
                       cut=0, inner=None, linewidth=1, ax=ax, alpha=0.55)
    else:
        sns.boxplot(data=d, x="region", y="delta_delta_G", order=order,
                    hue="region", palette=PALETTE, legend=False,
                    width=0.5, fliersize=0, ax=ax)
    sns.stripplot(data=d, x="region", y="delta_delta_G", order=order,
                  color="#1F2933", size=6, jitter=0.14, alpha=0.85, ax=ax)

    ax.axhline(0, color="#334155", linewidth=1.2, linestyle="--", zorder=0)

    if "seed" in order:
        i = order.index("seed")
        ax.axvspan(i - 0.45, i + 0.45, color=PALETTE["seed"], alpha=0.10, zorder=0)
        ax.get_xticklabels()[i].set_color(PALETTE["seed"])
        ax.get_xticklabels()[i].set_fontweight("bold")

    ax.set_xlabel("Functional region")
    ax.set_ylabel(r"$\Delta\Delta G$ (kcal/mol)  [MUT - WT]")
    ax.set_title("Structural impact of SNVs on the precursor hairpin",
                 fontsize=12, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(f"[INFO] Figure -> {path}")


def fig_impact_by_region(tab: pd.DataFrame, path: Path) -> None:
    """Per-locus saturation-null percentile of |ddG| (pct_delta_mfe) by region.

    No fixed ddG cut-off: each SNV's percentile is already ranked against
    every possible substitution in its own precursor (phase2/ddg_null), so
    this plots that continuous rank directly, the same no-threshold style as
    run_variant_pairs.py's percentile reports."""
    d = tab[tab["pct_delta_mfe"].notna()].copy()
    if d.empty:
        print("[WARN] No pct_delta_mfe values; skipping fig_impact_by_region.png")
        return
    order = [r for r in REGION_ORDER if r in set(d["region"])]

    fig, ax = plt.subplots(figsize=(7.5, 5))
    if d.groupby("region").size().max() >= 3:
        sns.violinplot(data=d, x="region", y="pct_delta_mfe", order=order,
                       hue="region", palette=PALETTE, legend=False,
                       cut=0, inner=None, linewidth=1, ax=ax, alpha=0.55)
    else:
        sns.boxplot(data=d, x="region", y="pct_delta_mfe", order=order,
                    hue="region", palette=PALETTE, legend=False,
                    width=0.5, fliersize=0, ax=ax)
    sns.stripplot(data=d, x="region", y="pct_delta_mfe", order=order,
                  color="#1F2933", size=6, jitter=0.14, alpha=0.85, ax=ax)

    ax.set_xlabel("Functional region")
    ax.set_ylabel(r"ddG percentile vs. every possible SNV in the precursor")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("Structural-impact rank by functional region\n"
                 "(1.0 = larger |ddG| than every other possible SNV at this locus)",
                 fontsize=12, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(f"[INFO] Figure -> {path}")


def phase3(df: pd.DataFrame) -> pd.DataFrame:
    """Write the final table and the figures."""
    print("\n[PHASE 3] Table and figures")
    tab = build_final_table(df)
    out_tsv = OUT_DIR / "variant_region_impact.tsv"
    tab.to_csv(out_tsv, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Table -> {out_tsv}")

    sns.set_theme(style="whitegrid", font_scale=1.0)
    plt.rcParams["axes.grid"] = True
    plt.rcParams["grid.alpha"] = 0.25

    fig_variant_regions(tab, OUT_DIR / "fig_variant_regions.png")
    fig_variant_classes(tab, OUT_DIR / "fig_variant_classes.png")
    fig_variant_impact(tab, OUT_DIR / "fig_variant_impact.png")
    fig_impact_by_region(tab, OUT_DIR / "fig_impact_by_region.png")
    print("[DONE] PHASE 3")
    return tab


# --------------------------------------------------------------------------- #
# PHASE 4 — Summary
# --------------------------------------------------------------------------- #

def phase4(tab: pd.DataFrame, stats: dict) -> None:
    """Print the summary block and persist it to functional_variant_summary.txt."""
    print("\n[PHASE 4] Summary")
    n_all = len(tab)
    snv = tab[tab["variant_class"] == "SNV"]
    non_snv = tab[tab["variant_class"] != "SNV"]
    mapped = tab[~tab["region"].isin(["unmapped"])]
    in_mirna = tab[tab["region"].isin(["seed", "mature", "precursor"])]
    pct = lambda n: (100.0 * n / n_all) if n_all else 0.0  # noqa: E731

    reg_counts = {r: int((tab["region"] == r).sum()) for r in REGION_ORDER}
    cls_counts = {c: int((tab["variant_class"] == c).sum()) for c in CLASS_ORDER}
    tier_counts = mapped["confidence_tier"].value_counts().to_dict()

    ddg = tab[tab["delta_delta_G"].notna()]
    pct_vals = tab["pct_delta_mfe"].dropna()
    seed_ddg = ddg[ddg["region"] == "seed"]["delta_delta_G"].abs()
    non_seed_ddg = ddg[ddg["region"] != "seed"]["delta_delta_G"].abs()
    m_seed = seed_ddg.mean() if len(seed_ddg) else float("nan")
    m_non = non_seed_ddg.mean() if len(non_seed_ddg) else float("nan")

    n_mm = int((tab["ref_check_ok"] == False).sum())  # noqa: E712

    top5 = ddg.sort_values("pct_delta_mfe", ascending=False).head(5)

    L = []
    a = L.append
    a("[SUMMARY] Variant Region & Structural Impact Analysis")
    a(f"  Total variants in file      : {stats['total']}")
    a(f"  SNVs (ddG eligible)         : {len(snv)}")
    a(f"  Non-SNV variants            : {len(non_snv)} "
      f"(counted by region, excluded from ddG)")
    a("")
    a("  By variant class:")
    for c in CLASS_ORDER:
        if cls_counts[c]:
            a(f"    {c:<15}: {cls_counts[c]}")
    if len(non_snv):
        a("")
        a("  Non-SNV detail:")
        for _, r in non_snv.iterrows():
            a(f"    {r['mut_id']:<5} {r['gene']:<10} {r['variant_class']:<15} "
              f"{r['region']:<15} {r['class_note']}")
    a("")
    a(f"  Variants inside a miRNA     : {len(in_mirna)}")
    a(f"  Unmapped                    : {reg_counts['unmapped']}")
    a("")
    a("  By region (all variant classes):")
    for r in REGION_ORDER:
        a(f"    {r:<15}: {reg_counts[r]} ({pct(reg_counts[r]):.1f}%)")
    a("")
    a("  By tier (mapped variants):")
    for t in ["Tier1", "Tier2", "Tier3", "unmatched"]:
        if tier_counts.get(t):
            a(f"    {t:<6}: {tier_counts[t]}")
    n_root = int(tab["tier_source"].astype(str).str.contains("gene_root").sum())
    if n_root:
        roots = ", ".join(sorted(set(
            tab.loc[tab["tier_source"].astype(str).str.contains("gene_root"), "gene"]
        )))
        a(f"    (of which {n_root} resolved via gene root: {roots})")
    a("")
    a(f"  Structural impact (ddG, n={len(ddg)} SNVs; no fixed threshold —")
    a(f"  each ddG is ranked against every possible SNV at its own locus):")
    if len(pct_vals):
        a(f"    pct_delta_mfe   mean {pct_vals.mean():.2f}  median {pct_vals.median():.2f}  "
          f"min {pct_vals.min():.2f}  max {pct_vals.max():.2f}")
        a(f"    at/above the 0.95 percentile of their own locus's null: "
          f"{int((pct_vals >= 0.95).sum())}/{len(pct_vals)}")
    else:
        a("    (no percentile values)")
    a("")
    a(f"  Seed variants (highest functional risk): {reg_counts['seed']}")
    a(f"  Mean |ddG| seed vs non-seed : {m_seed:.2f} vs {m_non:.2f} kcal/mol")
    a(f"  REF/genome mismatches (QC)  : {n_mm}")
    n_off_checked = int(tab["offset_check_ok"].notna().sum())
    n_off_ok = int((tab["offset_check_ok"] == True).sum())  # noqa: E712
    a(f"  HGMD offset check (QC)      : {n_off_ok}/{n_off_checked} coordinates confirmed")
    bad = tab[tab["offset_check_ok"] == False]  # noqa: E712
    for _, r in bad.iterrows():
        a(f"    {r['mut_id']} {r['gene']}: HGMD n.{r['hgvs_offset']} vs "
          f"{r['calc_offset']} recomputed on GRCh38")
    a("")
    a("  Top 5 variants by ddG percentile (vs. every possible SNV at their own locus):")
    a("    gene | region | ddG | pct_delta_mfe | disease | pmid")
    if top5.empty:
        a("    (none)")
    for _, r in top5.iterrows():
        dis = (r["disease"] or "NA")
        dis = dis[:45] + "..." if len(dis) > 45 else dis
        a(f"    {r['gene']} | {r['region']} | {r['delta_delta_G']:+.2f} | "
          f"{r['pct_delta_mfe']:.2f} | {dis} | {r['pmid1'] or 'NA'}")

    text = "\n".join(L)
    print("\n" + text)
    out = OUT_DIR / "functional_variant_summary.txt"
    out.write_text(text + "\n")
    print(f"\n[DONE] PHASE 4 -> {out}")


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variants", default=None, help="path to the variant xlsx")
    ap.add_argument("--force", action="store_true", help="ignore cache and recompute")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 74)
    print("  analyze_variant_regions.py — functional region & structural impact")
    print("=" * 74)
    print(f"[INFO] Project root: {PROJECT_ROOT}")

    variant_path = find_variant_file(args.variants)
    variants, stats = phase0(variant_path, args.force)
    df = phase1(variants, stats["tier_maps"], args.force)
    df = phase2(df, args.force)
    tab = phase3(df)
    phase4(tab, stats)

    print(f"\n[DONE] Analysis complete. Results in: {OUT_DIR}")


if __name__ == "__main__":
    main()
