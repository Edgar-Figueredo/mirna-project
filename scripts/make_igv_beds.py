"""
make_igv_beds.py
----------------
Generates two BED6 files for IGV visualization from the miRNA master tables.

BED6 columns:
  chrom  chromStart  chromEnd  name  score  strand

Score mapping (confidence_tier → BED score 0-1000):
  Tier1 → 1000
  Tier2 →  666
  Tier3 →  333
  other →    0

Coordinate system:
  The master tables store coordinates in 0-based half-open intervals
  (same convention as BED), so no offset is applied.
"""

import csv
import sys
from pathlib import Path

# ── paths ────────────────────────────────────────────────────────────────────
BASE_DIR  = Path(__file__).resolve().parents[1]
PROCESSED = BASE_DIR / "data" / "processed"
ARM_TSV   = PROCESSED / "master_table_arm_level.tsv"
GENE_TSV  = PROCESSED / "master_table_gene_level.tsv"
ARM_BED   = PROCESSED / "mirna_arm_level.bed"
GENE_BED  = PROCESSED / "mirna_gene_level.bed"

TIER_SCORE = {"Tier1": 1000, "Tier2": 666, "Tier3": 333}

def tier_to_score(tier: str) -> int:
    return TIER_SCORE.get(tier.strip(), 0)

def tsv_to_bed(tsv_path: Path, bed_path: Path,
               name_col: str, track_name: str, track_desc: str) -> int:
    """Convert a master table TSV to BED6. Returns number of records written."""
    rows = []
    with open(tsv_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for rec in reader:
            chrom  = rec["chrom"].strip()
            start  = rec["start"].strip()
            end    = rec["end"].strip()
            name   = rec[name_col].strip()
            score  = tier_to_score(rec["confidence_tier"])
            strand = rec["strand"].strip()

            # basic guard: skip rows with missing coordinates or chrom
            if not chrom or not start or not end:
                continue
            try:
                int(start); int(end)
            except ValueError:
                continue

            rows.append((chrom, int(start), int(end), name, score, strand))

    # sort by chrom (lexicographic) then start
    rows.sort(key=lambda r: (r[0], r[1]))

    with open(bed_path, "w") as out:
        # UCSC-style track header — IGV renders it as a named track
        out.write(f'track name="{track_name}" description="{track_desc}" '
                  f'useScore=1 visibility=2\n')
        for chrom, start, end, name, score, strand in rows:
            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")

    return len(rows)

# ── arm level ────────────────────────────────────────────────────────────────
n_arm = tsv_to_bed(
    ARM_TSV, ARM_BED,
    name_col="mirbase_name",
    track_name="miRNA_arm_level",
    track_desc="miRNA arm-level annotations (miRBase name; score=confidence tier)"
)
print(f"[arm_level]  {n_arm} records → {ARM_BED.name}")

# ── gene level ───────────────────────────────────────────────────────────────
n_gene = tsv_to_bed(
    GENE_TSV, GENE_BED,
    name_col="gene_root",
    track_name="miRNA_gene_level",
    track_desc="miRNA gene-level annotations (gene root; score=confidence tier)"
)
print(f"[gene_level] {n_gene} records → {GENE_BED.name}")
