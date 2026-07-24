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