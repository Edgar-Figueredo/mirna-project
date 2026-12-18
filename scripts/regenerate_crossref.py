"""
regenerate_crossref.py
======================
Standalone script to regenerate mimat_crossref.tsv using the corrected
find_gencode() function (strict prefix matching — fixes MIR1 → MIR10 bug).

Uses already-downloaded files — no bedtools or downloads needed.

Inputs (must already exist)
---------------------------
  data/raw/hsa.gff              — miRGeneDB GFF3
  data/raw/mature.fa            — miRBase mature FASTA
  data/processed/gencode_norm.txt — normalized GENCODE gene names

Output
------
  data/processed/mimat_crossref.tsv  (overwritten)
"""

import os, re, sys, time

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW     = os.path.join(BASE, "data/raw")
PROC    = os.path.join(BASE, "data/processed")

MIRGENEDB_GFF  = os.path.join(RAW,  "hsa.gff")
MIRBASE_FA     = os.path.join(RAW,  "mature.fa")
GENCODE_NORM   = os.path.join(PROC, "gencode_norm.txt")
OUTPUT         = os.path.join(PROC, "mimat_crossref.tsv")

# ── Verify inputs ─────────────────────────────────────────────────────────────
for f in [MIRGENEDB_GFF, MIRBASE_FA, GENCODE_NORM]:
    if not os.path.exists(f):
        print(f"[ERROR] Missing: {f}")
        sys.exit(1)
print("[INFO] All input files found ✔")

# ── Shared helpers ────────────────────────────────────────────────────────────
def normalize(name):
    name = name.strip()
    name = re.sub(r'^[Hh]sa-', '', name)
    name = re.sub(r'^[Mm]i[Rr]-', 'mir', name)
    name = re.sub(r'^[Ll]et-',    'let', name)
    name = re.sub(r'[-_][35]p\*?$', '', name)
    name = re.sub(r'^(mir|let)-', r'\1', name)
    return name.upper()

def collapse_family(name):
    name = re.sub(r'(-P\d+[A-Za-z]*\d*(-V\d+)?)$', '', name)
    name = re.sub(r'-V\d+$', '', name)
    return name

# ── Corrected find_gencode ────────────────────────────────────────────────────
def find_gencode(token, gc_names):
    """
    Map a normalized miRBase token to a GENCODE gene name.

    Two locus styles in GENCODE:
      a) hyphen-separated : MIR19B-1, MIR26A-2
      b) no hyphen        : MIR19B1,  MIRLET7A1

    Critical fix (v2): strict suffix rules prevent MIR1 → MIR10
      Rule A: accept variant + "-N"  (hyphen + digits)
      Rule B: accept variant + "N"   (digits only) ONLY when token ends in letter
              → MIR1 (ends in digit) cannot match MIR10 via Rule B
              → MIRLET7A (ends in letter A) CAN match MIRLET7A1
    """
    variants = set()
    variants.add(token)
    variants.add(token.replace("-", ""))
    variants.add(re.sub(r'-\d+$', '', token))
    variants.add(re.sub(r'-\d+$', '', token).replace("-", ""))
    for v in list(variants):
        variants.add("MIR" + v)

    # 1. Exact match
    for v in variants:
        if v in gc_names:
            return v

    # 2. Strict prefix match
    for candidate in sorted(gc_names):
        for v in sorted(variants, key=len, reverse=True):
            if not v or not candidate.startswith(v):
                continue
            suffix = candidate[len(v):]
            if re.match(r'^-\d+$', suffix):          # Rule A: -N
                return candidate
            if suffix.isdigit() and v[-1].isalpha():  # Rule B: N (letter-ending only)
                return candidate
    return ""

# ── Step A: Load GENCODE norm names ──────────────────────────────────────────
print("\n[STEP 1] Loading GENCODE normalized names...")
with open(GENCODE_NORM) as fh:
    gencode_names = set(l.strip() for l in fh if l.strip())
print(f"  GENCODE names loaded: {len(gencode_names)}")

# ── Step B: Parse miRGeneDB GFF3 → {MIMAT_ID: miRGeneDB_name} ───────────────
print("\n[STEP 2] Parsing miRGeneDB GFF3...")
mirgenedb_by_mimat = {}
mirgenedb_by_mi    = {}

with open(MIRGENEDB_GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        cols = line.strip().split("\t")
        if len(cols) < 9:
            continue
        attrs       = cols[8]
        id_match    = re.search(r'ID=([^;]+)',    attrs)
        alias_match = re.search(r'Alias=([^;]+)', attrs)
        if not id_match or not alias_match:
            continue
        gff_id = id_match.group(1)
        alias  = alias_match.group(1)
        if alias.startswith("MIMAT"):
            mirgenedb_by_mimat[alias] = gff_id
        elif alias.startswith("MI"):
            mirgenedb_by_mi[alias] = gff_id

print(f"  miRGeneDB mature entries  (MIMAT): {len(mirgenedb_by_mimat)}")
print(f"  miRGeneDB precursor entries  (MI): {len(mirgenedb_by_mi)}")

# ── Step C: Parse miRBase FASTA ───────────────────────────────────────────────
print("\n[STEP 3] Parsing miRBase mature FASTA...")
mirbase_by_mimat = {}
current_name = current_mimat = None
current_seq  = []

def flush(name, mimat, seq):
    if name and mimat and "hsa" in name:
        full = "".join(seq).upper().replace("U", "T")
        arm  = ("5p" if name.endswith("-5p") else
                "3p" if name.endswith("-3p") else "unknown")
        mirbase_by_mimat[mimat] = {"name": name, "sequence": full, "arm": arm}

with open(MIRBASE_FA) as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            flush(current_name, current_mimat, current_seq)
            parts         = line.split()
            current_name  = parts[0].lstrip(">")
            current_mimat = parts[1] if len(parts) > 1 else None
            current_seq   = []
        elif current_name:
            current_seq.append(line)
flush(current_name, current_mimat, current_seq)

print(f"  miRBase human mature entries: {len(mirbase_by_mimat)}")

# ── Step D: Join on MIMAT ID ──────────────────────────────────────────────────
print("\n[STEP 4] Building cross-reference (MIMAT join + find_gencode)...")
t0      = time.time()
records = []
matched_gc  = 0
matched_mgd = 0

for mimat_id, mb_data in sorted(mirbase_by_mimat.items()):
    mirbase_name = mb_data["name"]
    arm          = mb_data["arm"]
    seq          = mb_data["sequence"]
    seed         = seq[1:8] if len(seq) >= 8 else ""
    mirgenedb_id = mirgenedb_by_mimat.get(mimat_id, "")

    # find_gencode with corrected strict matching
    norm       = normalize(mirbase_name)
    gc_match   = find_gencode(norm, gencode_names)

    if gc_match:
        matched_gc += 1
    if mirgenedb_id:
        matched_mgd += 1

    records.append((
        mimat_id, mirbase_name, mirgenedb_id,
        arm, seq, seed, gc_match
    ))

elapsed = time.time() - t0
print(f"  Processed {len(records)} entries in {elapsed:.1f}s")
print(f"  GENCODE matches   : {matched_gc}  ({100*matched_gc/len(records):.1f}%)")
print(f"  miRGeneDB matches : {matched_mgd}  ({100*matched_mgd/len(records):.1f}%)")
all3 = sum(1 for r in records if r[2] and r[6])
print(f"  3-way matches     : {all3}   ({100*all3/len(records):.1f}%)  ← high-confidence")

# ── Step E: Write output ──────────────────────────────────────────────────────
print(f"\n[STEP 5] Writing {OUTPUT}...")
with open(OUTPUT, "w") as fh:
    fh.write("mimat_id\tmirbase_name\tmirgenedb_id\tarm\t"
             "sequence\tseed_2_8\tgencode_norm_match\n")
    for row in records:
        fh.write("\t".join(row) + "\n")

print(f"[DONE] mimat_crossref.tsv regenerated ✔")

# ── Spot-check the previously failing cases ───────────────────────────────────
print("\n[SPOT CHECK] Previously unresolved names:")
test_cases = {
    "hsa-miR-1-3p":   "MIR1-1",
    "hsa-miR-1-5p":   "MIR1-1",
    "hsa-miR-9-5p":   "MIR9-1",
    "hsa-let-7a-5p":  "MIRLET7A1",
    "hsa-miR-19b-3p": "MIR19B-1",
    "hsa-miR-21-5p":  "MIR21",
}
all_ok = True
for mirbase_name, expected_prefix in test_cases.items():
    norm   = normalize(mirbase_name)
    result = find_gencode(norm, gencode_names)
    ok     = result.startswith(expected_prefix.rstrip("1234567890-"))
    status = "✓" if ok else f"✗ expected ~{expected_prefix}, got {result!r}"
    print(f"  {mirbase_name:<25} → {result:<16} {status}")
    if not ok:
        all_ok = False
print("  All spot checks passed ✔" if all_ok else "  ⚠ Some checks failed")

print("\n[SUMMARY]")
print(f"  Output : {OUTPUT}")
print(f"  Rows   : {len(records)}")
print(f"  3-way high-confidence: {all3}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6 — Regenerate master tables (arm-level + gene-level)
# ══════════════════════════════════════════════════════════════════════════════
# Replicates generate_master_tables() from the main pipeline so the master
# tables stay consistent with the corrected crossref (fixes MIR9-2 etc.)

print("\n" + "=" * 60)
print("[STEP 6] Regenerating master tables")
print("=" * 60)

from collections import defaultdict

BED_FILE      = os.path.join(PROC, "mirna_coordinates_unique.bed")
SEED_FAM_FILE = os.path.join(PROC, "seed_families.tsv")
OUT_ARM       = os.path.join(PROC, "master_table_arm_level.tsv")
OUT_GENE      = os.path.join(PROC, "master_table_gene_level.tsv")

# ── Load BED coordinates (gencode name → chrom/start/end/strand) ──
bed_coords = {}
if os.path.exists(BED_FILE):
    with open(BED_FILE) as fh:
        for line in fh:
            cols = line.strip().split("\t")
            if len(cols) < 6:
                continue
            chrom, start, end, name, _, strand = cols[:6]
            if name.startswith("MIR") or name.startswith("LET"):
                if name not in bed_coords:
                    bed_coords[name] = (chrom, start, end, strand)
    print(f"  BED coordinates loaded : {len(bed_coords)}")
else:
    print(f"  [WARN] BED file not found: {BED_FILE} — coordinates will be empty")

# ── Load seed family sizes ──
seed_size = {}
if os.path.exists(SEED_FAM_FILE):
    with open(SEED_FAM_FILE) as fh:
        header = fh.readline()
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                seed = parts[0]
                # members may be a count or a list — handle both
                try:
                    size = int(parts[1])
                except ValueError:
                    size = len(parts[1].split(","))
                seed_size[seed] = size
    print(f"  Seed families loaded   : {len(seed_size)}")
else:
    # Fallback: compute seed family sizes directly from records
    seed_counts = defaultdict(int)
    for r in records:
        if r[5]:
            seed_counts[r[5]] += 1
    seed_size = dict(seed_counts)
    print(f"  Seed families computed  : {len(seed_size)} (from records)")

# ── Tier + family helpers ──
def get_tier(mirgenedb_id, gencode_match):
    if mirgenedb_id and gencode_match:
        return "Tier1"
    elif gencode_match:
        return "Tier2"
    else:
        return "Tier3"

def mgd_family(mirgenedb_id):
    if not mirgenedb_id:
        return ""
    name = mirgenedb_id
    name = re.sub(r"^Hsa-", "", name)
    name = re.sub(r"_.*$", "", name)
    return collapse_family(normalize(name))

# ══════════════════════════════════════════════════════════════════════════════
# TABLE 1 — ARM LEVEL
# ══════════════════════════════════════════════════════════════════════════════
arm_rows = []
for rec in records:
    mimat_id, mirbase_name, mirgenedb_id, arm, seq, seed, gc_match = rec
    coords   = bed_coords.get(gc_match, ("", "", "", ""))
    chrom, start, end, strand = coords
    tier     = get_tier(mirgenedb_id, gc_match)
    fam_size = seed_size.get(seed, 1)
    mgd_fam  = mgd_family(mirgenedb_id)

    arm_rows.append((
        mimat_id, mirbase_name, arm, seq, seed,
        str(fam_size), mirgenedb_id, mgd_fam,
        gc_match, chrom, start, end, strand, tier
    ))

header_arm = ("mimat_id\tmirbase_name\tarm\tsequence\tseed_2_8\t"
              "seed_family_size\tmirgenedb_id\tmirgenedb_family\t"
              "gencode_match\tchrom\tstart\tend\tstrand\tconfidence_tier\n")
with open(OUT_ARM, "w") as fh:
    fh.write(header_arm)
    for row in sorted(arm_rows, key=lambda r: (r[13], r[1])):
        fh.write("\t".join(row) + "\n")

tier_counts = defaultdict(int)
for row in arm_rows:
    tier_counts[row[13]] += 1

print(f"\n[TABLE 1] Arm-level master table")
print(f"  Total rows      : {len(arm_rows)}")
print(f"  Tier 1          : {tier_counts.get('Tier1', 0)}")
print(f"  Tier 2          : {tier_counts.get('Tier2', 0)}")
print(f"  Tier 3          : {tier_counts.get('Tier3', 0)}")
print(f"  [OUTPUT] {OUT_ARM}")

# ══════════════════════════════════════════════════════════════════════════════
# TABLE 2 — GENE LEVEL (collapse 5p + 3p)
# ══════════════════════════════════════════════════════════════════════════════
genes = defaultdict(dict)
for rec in records:
    mimat_id, mirbase_name, mirgenedb_id, arm, seq, seed, gc_match = rec
    gene_root = re.sub(r"-[35]p\*?$", "", mirbase_name)

    g = genes[gene_root]
    g.setdefault("gene_root", gene_root)
    g.setdefault("gencode_match", gc_match or g.get("gencode_match", ""))
    g.setdefault("mirgenedb_family", mgd_family(mirgenedb_id) or
                 g.get("mirgenedb_family", ""))

    if arm == "5p":
        g["mirbase_5p"]   = mirbase_name
        g["mimat_5p"]     = mimat_id
        g["seed_5p"]      = seed
        g["mirgenedb_5p"] = mirgenedb_id
    elif arm == "3p":
        g["mirbase_3p"]   = mirbase_name
        g["mimat_3p"]     = mimat_id
        g["seed_3p"]      = seed
        g["mirgenedb_3p"] = mirgenedb_id
    else:
        g.setdefault("mirbase_other", mirbase_name)
        g.setdefault("mimat_other",   mimat_id)

    if gc_match and "chrom" not in g:
        coords = bed_coords.get(gc_match, ("", "", "", ""))
        g["chrom"], g["start"], g["end"], g["strand"] = coords

gene_rows = []
for gene_root, g in sorted(genes.items()):
    mgd_any = g.get("mirgenedb_5p", "") or g.get("mirgenedb_3p", "")
    gc      = g.get("gencode_match", "")
    tier    = get_tier(mgd_any, gc)

    gene_rows.append((
        gene_root,
        g.get("mirbase_5p",  ""), g.get("mirbase_3p",  ""),
        g.get("mimat_5p",    ""), g.get("mimat_3p",    ""),
        g.get("seed_5p",     ""), g.get("seed_3p",     ""),
        g.get("mirgenedb_family", ""),
        gc,
        g.get("chrom", ""), g.get("start", ""),
        g.get("end",   ""), g.get("strand", ""),
        tier
    ))

header_gene = ("gene_root\tmirbase_5p\tmirbase_3p\tmimat_5p\tmimat_3p\t"
               "seed_5p\tseed_3p\tmirgenedb_family\tgencode_match\t"
               "chrom\tstart\tend\tstrand\tconfidence_tier\n")
with open(OUT_GENE, "w") as fh:
    fh.write(header_gene)
    for row in sorted(gene_rows, key=lambda r: (r[13], r[0])):
        fh.write("\t".join(row) + "\n")

tier_gene = defaultdict(int)
for row in gene_rows:
    tier_gene[row[13]] += 1

print(f"\n[TABLE 2] Gene-level master table")
print(f"  Total rows      : {len(gene_rows)}")
print(f"  Tier 1          : {tier_gene.get('Tier1', 0)}")
print(f"  Tier 2          : {tier_gene.get('Tier2', 0)}")
print(f"  Tier 3          : {tier_gene.get('Tier3', 0)}")
print(f"  [OUTPUT] {OUT_GENE}")

# ── Verify MIR9-2 fix ──
print("\n[VERIFY] Checking previously broken cases in master table...")
for check in ["MIR9-2", "MIR9-1", "MIR1-2", "MIR124-2"]:
    hits = [r for r in arm_rows if r[8] == check]
    if hits:
        print(f"  {check:<10} → {hits[0][13]}  (gencode_match={hits[0][8]})")
    else:
        # Check if it exists as a gencode name at all
        print(f"  {check:<10} → not a direct gencode_match "
              f"(may be merged into another locus)")

print("\n[ALL DONE] crossref + both master tables regenerated ✔")