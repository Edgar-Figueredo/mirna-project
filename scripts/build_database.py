"""
build_database.py
=================
Builds the miRScope SQLite database from the pipeline outputs.

Key point — how the MIR9-2 problem is solved
--------------------------------------------
Loci are loaded from the miRBase GFF3, which lists every genomic copy
(mir-9-1, mir-9-2, mir-9-3) and links each mature arm to its precursor via
the `Derives_from` attribute. That gives the locus<->arm relationship
directly from the source of truth, so no name-based prefix matching is
needed and multi-locus miRNAs are represented correctly.

GENCODE names are attached by EXACT lookup against gencode_norm.txt using a
small set of deterministic candidates derived from the miRBase name, e.g.
  hsa-mir-9-2   -> MIR9-2
  hsa-let-7a-1  -> MIRLET7A1
This cannot produce the MIR1 -> MIR10 false positives that the old
prefix-matching find_gencode() suffered from, because membership must be exact.

Usage
-----
  python3 scripts/build_database.py
  python3 scripts/build_database.py --db data/mirscope.db --force
  python3 scripts/build_database.py --check      # report only, no writes
"""

import os, re, sys, csv, sqlite3, argparse, datetime
from collections import defaultdict

# ── Args ──────────────────────────────────────────────────────────────────────
ap = argparse.ArgumentParser()
ap.add_argument("--db", default="data/mirscope.db", help="Output database path")
ap.add_argument("--force", action="store_true", help="Overwrite existing database")
ap.add_argument("--check", action="store_true", help="Report inputs, write nothing")
ap.add_argument("--schema", default="scripts/schema.sql")
ap.add_argument("--targets", default=None,
                help="Override path to the targets TSV (default: "
                     "data/processed/master_table_arm_with_targets.tsv)")
args = ap.parse_args()

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB_PATH     = os.path.join(BASE, args.db)
SCHEMA_PATH = os.path.join(BASE, args.schema)


def P(rel):
    return os.path.join(BASE, rel)


# ── Input files (missing ones are skipped with a warning) ────────────────────
SOURCES = {
    "mirbase_gff":   "data/raw/hsa_mirbase.gff3",
    "gencode_norm":  "data/processed/gencode_norm.txt",
    "crossref":      "data/processed/mimat_crossref.tsv",
    "arm_table":     "data/processed/master_table_arm_level.tsv",
    "rnafold":       "data/processed/rnafold/rnafold_summary.tsv",
    "ensemble":      "data/processed/rnafold/ensemble_metrics.tsv",
    "zscore":        "data/processed/rnafold/shuffle_zscore.tsv",
    "expression":    "data/processed/expression/dashr_mirna_expression.tsv",
    "targets":       args.targets or "data/processed/master_table_arm_with_targets.tsv",
    "ts_cons":       "data/3UTR/hsa_ts_mirna_centric_v2.csv",
    "variants":      "data/processed/hgmd/variant_region_impact.tsv",
}

print("=" * 72)
print("  miRScope — database builder")
print("=" * 72)
print(f"  Project : {BASE}")
print(f"  Database: {DB_PATH}\n")

print(f"  {'source':<16}{'status':<12}file")
print("  " + "-" * 68)
available = {}
for key, rel in SOURCES.items():
    ok = os.path.exists(P(rel))
    available[key] = ok
    print(f"  {key:<16}{'found' if ok else 'MISSING':<12}{rel}")

if not available["mirbase_gff"]:
    print("\n[ERROR] hsa_mirbase.gff3 is required (it defines loci and arms).")
    sys.exit(1)

if args.check:
    print("\n[CHECK] No database was written.")
    sys.exit(0)

if os.path.exists(DB_PATH) and not args.force:
    print(f"\n[ERROR] {DB_PATH} already exists. Use --force to overwrite.")
    sys.exit(1)


# ══════════════════════════════════════════════════════════════════════════════
# Helpers
# ══════════════════════════════════════════════════════════════════════════════
def normalize(name):
    """hsa-mir-9-2 -> MIR9-2 ; hsa-let-7a-1 -> LET7A-1"""
    n = name.strip()
    n = re.sub(r"^[Hh]sa-", "", n)
    n = re.sub(r"^[Mm]i[Rr]-", "mir", n)
    n = re.sub(r"^[Ll]et-", "let", n)
    n = re.sub(r"[-_][35]p\*?$", "", n)
    return n.upper()


def gencode_candidates(mirbase_name):
    """Deterministic candidate GENCODE symbols for a miRBase precursor name."""
    n = normalize(mirbase_name)
    # ORDERED, most specific first. The hyphenated form must win: for
    # hsa-mir-9-3 both MIR9-3 and MIR93 exist in GENCODE, and MIR93 is a
    # different gene. (An unordered set made this choice random per run.)
    # Dehyphenated forms cover LET7A-1 -> MIRLET7A1 style symbols.
    cands = [n, "MIR" + n, n.replace("-", ""), "MIR" + n.replace("-", "")]
    return [c for c in dict.fromkeys(cands) if c]


def gene_root(gencode_or_name):
    """
    MIR9-2    -> MIR9
    MIRLET7A1 -> MIRLET7A
    MIR9      -> MIR9      (the trailing digit is part of the family name)
    MIR19B1   -> MIR19B
    """
    if not gencode_or_name:
        return None
    r = re.sub(r"-\d+$", "", gencode_or_name)          # hyphenated locus number
    m = re.match(r"^(.*?)(\d+)$", r)                   # unhyphenated locus number
    if m and re.search(r"\d", m.group(1)) and m.group(1)[-1].isalpha():
        # only strip when what remains still carries the family number
        # (MIRLET7A1 -> MIRLET7A) and never when it would leave a bare prefix
        # (MIR9 must stay MIR9, not MIR)
        r = m.group(1)
    return r


def read_tsv(path, sep="\t"):
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter=sep):
            yield row


def num(v, cast=float):
    if v is None:
        return None
    s = str(v).strip()
    if s == "" or s.lower() in ("nan", "na", "none"):
        return None
    try:
        return cast(float(s)) if cast is int else cast(s)
    except ValueError:
        return None


# ══════════════════════════════════════════════════════════════════════════════
# Create database
# ══════════════════════════════════════════════════════════════════════════════
os.makedirs(os.path.dirname(DB_PATH), exist_ok=True)
if os.path.exists(DB_PATH):
    os.remove(DB_PATH)

con = sqlite3.connect(DB_PATH)
con.execute("PRAGMA foreign_keys = ON")

print(f"\n[STEP 1] Applying schema from {args.schema}")
with open(SCHEMA_PATH, encoding="utf-8") as fh:
    con.executescript(fh.read())
print("  Schema applied")

now = datetime.datetime.now().isoformat(timespec="seconds")
prov = []


def log_source(name, path, n, notes=""):
    prov.append((name, path, n, now, notes))


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2 — GENCODE symbol set
# ══════════════════════════════════════════════════════════════════════════════
gencode = set()
if available["gencode_norm"]:
    with open(P(SOURCES["gencode_norm"]), encoding="utf-8") as fh:
        gencode = {l.strip() for l in fh if l.strip()}
print(f"\n[STEP 2] GENCODE symbols: {len(gencode)}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — Loci and arms from the miRBase GFF3
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 3] Parsing miRBase GFF3 (loci, arms, Derives_from links)")

loci = {}          # mi_id -> dict
arms_gff = {}      # mimat_id -> dict
links = []         # (mi_id, mimat_id, start, end)

attr_re = re.compile(r"(\w+)=([^;]+)")

with open(P(SOURCES["mirbase_gff"]), encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        chrom, _, feat, start, end, _, strand, _, attrs = f[:9]
        a = dict(attr_re.findall(attrs))
        name = a.get("Name", "")
        strand = str(strand).strip() if strand is not None else ""
        if strand not in ("+", "-"):
            strand = None

        if feat == "miRNA_primary_transcript":
            mi = a.get("ID", "")
            if not mi:
                continue
            gc = next((c for c in gencode_candidates(name) if c in gencode), None)
            loci[mi] = {
                "mi_id": mi, "mirbase_name": name, "gencode_name": gc,
                "gene_root": gene_root(gc or normalize(name)),
                "chrom": chrom, "start": int(start), "end": int(end),
                "strand": strand, "length": int(end) - int(start) + 1,
                "in_gencode": 1 if gc else 0,
            }
        elif feat == "miRNA":
            mimat = a.get("ID", "")
            derives = a.get("Derives_from", "")
            if not mimat:
                continue
            arms_gff[mimat] = {"mimat_id": mimat, "mirbase_name": name}
            if derives:
                links.append((derives, mimat, int(start), int(end)))

# Two-pass GENCODE assignment: an exact-form match always beats a
# dehyphenated one, so MIR93 stays with hsa-mir-93 and never goes to mir-9-3.
exact = {L["gencode_name"] for L in loci.values()
         if L["gencode_name"] and L["gencode_name"] == normalize(L["mirbase_name"])}
for L in loci.values():
    gc = L["gencode_name"]
    if gc and gc in exact and gc != normalize(L["mirbase_name"]):
        L["gencode_name"] = None
        L["in_gencode"] = 0
        L["gene_root"] = gene_root(normalize(L["mirbase_name"]))
claimed = defaultdict(list)
for mi, L in loci.items():
    if L["gencode_name"]:
        claimed[L["gencode_name"]].append(L["mirbase_name"])
dup = {g: v for g, v in claimed.items() if len(v) > 1}
if dup:
    print(f"  [WARN] GENCODE symbols claimed by >1 locus: {dup}")

print(f"  Loci (precursors)        : {len(loci)}")
print(f"  Mature arms in GFF3      : {len(arms_gff)}")
print(f"  locus<->arm links        : {len(links)}")
print(f"  Loci matched to GENCODE  : {sum(1 for v in loci.values() if v['in_gencode'])}")

multi = defaultdict(set)
for mi, mimat, _, _ in links:
    multi[mimat].add(mi)
n_multi = sum(1 for v in multi.values() if len(v) > 1)
print(f"  Multi-locus mature arms  : {n_multi}   <- these are what broke the flat tables")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4 — Mature arm details from the cross-reference
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 4] Mature arm attributes")
arms = {}
if available["crossref"]:
    for r in read_tsv(P(SOURCES["crossref"])):
        mimat = r["mimat_id"]
        seq = (r.get("sequence") or "").upper()
        arms[mimat] = {
            "mimat_id": mimat,
            "mirbase_name": r.get("mirbase_name", ""),
            "arm": r.get("arm") or "unknown",
            "sequence": seq,
            "length": len(seq) if seq else None,
            "seed": r.get("seed_2_8") or None,
            "mirgenedb_id": r.get("mirgenedb_id") or None,
            "mirgenedb_family": None,
        }
if available["arm_table"]:
    for r in read_tsv(P(SOURCES["arm_table"])):
        mimat = r["mimat_id"]
        if mimat in arms:
            arms[mimat]["mirgenedb_family"] = r.get("mirgenedb_family") or None

# arms present only in the GFF3
for mimat, g in arms_gff.items():
    arms.setdefault(mimat, {
        "mimat_id": mimat, "mirbase_name": g["mirbase_name"],
        "arm": "5p" if g["mirbase_name"].endswith("-5p")
               else "3p" if g["mirbase_name"].endswith("-3p") else "unknown",
        "sequence": "", "length": None, "seed": None,
        "mirgenedb_id": None, "mirgenedb_family": None,
    })
print(f"  Mature arms total        : {len(arms)}")
print(f"  With miRGeneDB validation: {sum(1 for a in arms.values() if a['mirgenedb_id'])}")

# ── Assign tiers at locus level ───────────────────────────────────────────────
mgd_by_mimat = {m: bool(a["mirgenedb_id"]) for m, a in arms.items()}
locus_has_mgd = defaultdict(bool)
for mi, mimat, _, _ in links:
    if mgd_by_mimat.get(mimat):
        locus_has_mgd[mi] = True

for mi, L in loci.items():
    L["has_mirgenedb"] = 1 if locus_has_mgd[mi] else 0
    if L["in_gencode"] and L["has_mirgenedb"]:
        L["confidence_tier"] = "Tier1"
    elif L["in_gencode"]:
        L["confidence_tier"] = "Tier2"
    else:
        L["confidence_tier"] = "Tier3"

tier_counts = defaultdict(int)
for L in loci.values():
    tier_counts[L["confidence_tier"]] += 1
print(f"  Tier1 / Tier2 / Tier3    : {tier_counts['Tier1']} / "
      f"{tier_counts['Tier2']} / {tier_counts['Tier3']}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5 — Precursor sequences and structures
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 5] Structures")
by_gencode = {L["gencode_name"]: mi for mi, L in loci.items() if L["gencode_name"]}
struct = {}

if available["rnafold"]:
    n_hit = n_miss = 0
    for r in read_tsv(P(SOURCES["rnafold"])):
        mi = by_gencode.get(r["name"])
        if not mi:
            n_miss += 1
            continue
        n_hit += 1
        seq = (r.get("sequence") or "").upper()
        loci[mi]["sequence"] = seq
        dg = num(r.get("delta_G"))
        ln = num(r.get("length"), int) or len(seq)
        struct[mi] = {
            "mi_id": mi, "dot_bracket": r.get("structure", ""),
            "mfe": dg, "mfe_density": (dg / ln) if dg and ln else None,
        }
    print(f"  rnafold_summary matched  : {n_hit}   unmatched: {n_miss}")

if available["ensemble"]:
    n = 0
    for r in read_tsv(P(SOURCES["ensemble"])):
        mi = by_gencode.get(r["name"])
        if not mi:
            continue
        s = struct.setdefault(mi, {"mi_id": mi, "dot_bracket": "", "mfe": None,
                                   "mfe_density": None})
        s.update({
            "ensemble_dg":        num(r.get("ensemble_dg")),
            "dg_gap":             num(r.get("dg_gap")),
            "mfe_frequency":      num(r.get("mfe_frequency")),
            "ensemble_diversity": num(r.get("ensemble_diversity")),
            "ens_div_norm":       num(r.get("ens_div_norm")),
            "mean_pos_entropy":   num(r.get("mean_pos_entropy")),
            "ensemble_defect":    num(r.get("ensemble_defect")),
            "mean_unpaired":      num(r.get("mean_unpaired")),
            "seed_accessibility": num(r.get("seed_accessibility")),
            "loop_accessibility": num(r.get("loop_accessibility")),
        })
        n += 1
    print(f"  ensemble metrics merged  : {n}")

if available["zscore"]:
    n = 0
    for r in read_tsv(P(SOURCES["zscore"])):
        mi = by_gencode.get(r["name"])
        if not mi:
            continue
        s = struct.setdefault(mi, {"mi_id": mi, "dot_bracket": "", "mfe": None,
                                   "mfe_density": None})
        s.update({
            "z_score":      num(r.get("z_score")),
            "z_p_empirical": num(r.get("p_empirical")),
            "dg_shuf_mean": num(r.get("dg_shuf_mean")),
            "dg_shuf_sd":   num(r.get("dg_shuf_sd")),
            "gc_content":   num(r.get("gc_content")),
            "mfei":         num(r.get("mfei")),
        })
        n += 1
    print(f"  z-scores merged          : {n}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6 — Insert core tables
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 6] Writing core tables")

con.executemany(
    """INSERT INTO mirna_locus
       (mi_id, mirbase_name, gencode_name, gene_root, chrom, start, "end",
        strand, length, sequence, in_gencode, has_mirgenedb, confidence_tier)
       VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)""",
    [(L["mi_id"], L["mirbase_name"], L["gencode_name"], L["gene_root"],
      L["chrom"], L["start"], L["end"], L["strand"], L["length"],
      L.get("sequence"), L["in_gencode"], L["has_mirgenedb"],
      L["confidence_tier"]) for L in loci.values()])
print(f"  mirna_locus  : {len(loci)}")

con.executemany(
    """INSERT INTO mature_arm
       (mimat_id, mirbase_name, arm, sequence, length, seed,
        mirgenedb_id, mirgenedb_family)
       VALUES (?,?,?,?,?,?,?,?)""",
    [(a["mimat_id"], a["mirbase_name"], a["arm"], a["sequence"], a["length"],
      a["seed"], a["mirgenedb_id"], a["mirgenedb_family"])
     for a in arms.values()])
print(f"  mature_arm   : {len(arms)}")

valid_links = [(mi, mm, s, e) for mi, mm, s, e in links
               if mi in loci and mm in arms]
con.executemany(
    "INSERT OR IGNORE INTO locus_arm (mi_id, mimat_id, arm_start, arm_end) "
    "VALUES (?,?,?,?)", valid_links)
print(f"  locus_arm    : {len(valid_links)}")

STRUCT_COLS = ["mi_id", "dot_bracket", "mfe", "mfe_density", "ensemble_dg",
               "dg_gap", "mfe_frequency", "ensemble_diversity", "ens_div_norm",
               "mean_pos_entropy", "ensemble_defect", "mean_unpaired",
               "seed_accessibility", "loop_accessibility", "z_score",
               "z_p_empirical", "dg_shuf_mean", "dg_shuf_sd", "gc_content",
               "mfei"]
con.executemany(
    f"INSERT INTO structure ({','.join(STRUCT_COLS)}) "
    f"VALUES ({','.join('?' * len(STRUCT_COLS))})",
    [tuple(s.get(c) for c in STRUCT_COLS) for s in struct.values()])
print(f"  structure    : {len(struct)}")

log_source("mirbase_gff3", SOURCES["mirbase_gff"], len(loci))
log_source("crossref", SOURCES["crossref"], len(arms))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7 — Expression
# ══════════════════════════════════════════════════════════════════════════════
if available["expression"]:
    print("\n[STEP 7] Expression")
    by_name = {a["mirbase_name"]: m for m, a in arms.items() if a["mirbase_name"]}
    rows, miss = [], 0
    for r in read_tsv(P(SOURCES["expression"])):
        mimat = r.get("mimat_id") or by_name.get(r.get("mirna_name") or r.get("mirbase_name", ""))
        if not mimat or mimat not in arms:
            miss += 1
            continue
        rows.append((mimat, r.get("tissue", ""), num(r.get("peakRPM") or r.get("rpm")),
                     num(r.get("tissueSpecificity")), num(r.get("consMean0")),
                     "DASHR2"))
    con.executemany(
        "INSERT INTO expression (mimat_id, tissue, rpm, tissue_specificity, "
        "conservation, source) VALUES (?,?,?,?,?,?)", rows)
    print(f"  expression rows : {len(rows)}   unmatched: {miss}")
    log_source("dashr2", SOURCES["expression"], len(rows))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8 — Targets
# ══════════════════════════════════════════════════════════════════════════════
if available["targets"]:
    print("\n[STEP 8] Targets")
    rows = []
    for r in read_tsv(P(SOURCES["targets"])):
        mimat = r.get("mimat_id")
        if not mimat or mimat not in arms:
            continue
        genes = (r.get("final_target_genes") or "").strip()
        if not genes:
            continue
        src = r.get("final_target_source") or "unknown"
        clip = 1 if str(r.get("ts_has_CLIP_support", "")).lower() in ("true", "1") else 0
        score = num(r.get("ts_mean_context_score") or r.get("mirdb_mean_score"))
        for g in [x.strip() for x in genes.split(";") if x.strip()]:
            rows.append((mimat, g, src, score, None, clip))
    con.executemany(
        "INSERT INTO target (mimat_id, gene_symbol, source, score, n_sites, "
        "clip_support) VALUES (?,?,?,?,?,?)", rows)
    print(f"  target rows : {len(rows)}")
    log_source("targets", SOURCES["targets"], len(rows))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9 — TargetScan conservation
# ══════════════════════════════════════════════════════════════════════════════
if available["ts_cons"]:
    print("\n[STEP 9] TargetScan conservation")
    rows = []
    for r in read_tsv(P(SOURCES["ts_cons"]), sep=","):
        mimat = r.get("MIMAT_accession")
        if not mimat or mimat not in arms:
            continue
        rows.append((mimat, r.get("ts_family"), r.get("ts_family_conservation"),
                     num(r.get("high_confidence"), int),
                     num(r.get("n_targets_total"), int),
                     num(r.get("n_sites_total"), int),
                     num(r.get("mean_ctx_score"))))
    con.executemany(
        "INSERT OR REPLACE INTO ts_conservation (mimat_id, ts_family, "
        "conservation_class, high_confidence, n_targets_total, n_sites_total, "
        "mean_ctx_score) VALUES (?,?,?,?,?,?,?)", rows)
    print(f"  ts_conservation rows : {len(rows)}")
    log_source("targetscan", SOURCES["ts_cons"], len(rows))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 10 — Variants
# ══════════════════════════════════════════════════════════════════════════════
if available["variants"]:
    print("\n[STEP 10] Variants")
    rows, miss, no_pos = [], 0, 0
    for r in read_tsv(P(SOURCES["variants"])):
        pos = num(r.get("pos"), int)
        if pos is None:
            no_pos += 1      # tandem repeats / whole-gene deletions: kept, no coordinate

        mi = by_gencode.get(r.get("gene", ""))
        if not mi:
            miss += 1
        rows.append((mi, r.get("mimat_id") or None, r.get("chrom", ""),
                     pos, r.get("ref") or None, r.get("alt") or None,
                     r.get("variant_class") or None, r.get("region") or "unmapped",
                     num(r.get("pos_rel"), int),
                     num(r.get("wt_dg")), num(r.get("mut_dg")),
                     num(r.get("delta_delta_G")), num(r.get("pct_delta_mfe")),
                     "HGMD", r.get("rs_id"), r.get("mut_id"), r.get("clinvar"),
                     r.get("disease"), None, (r.get("pmid1") or None)))
    con.executemany(
        """INSERT INTO variant (mi_id, mimat_id, chrom, pos, ref, alt, var_type,
           region, pos_relative, wt_dg, mut_dg, ddg, ddg_percentile, source,
           rs_id, hgmd_id, clinvar, disease, allele_freq, pmid)
           VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""", rows)
    print(f"  variant rows : {len(rows)}   without locus: {miss}   without position: {no_pos}")
    log_source("hgmd", SOURCES["variants"], len(rows))

# ══════════════════════════════════════════════════════════════════════════════
# FINALISE
# ══════════════════════════════════════════════════════════════════════════════
con.executemany(
    "INSERT INTO data_source (name, file_path, n_rows, loaded_at, notes) "
    "VALUES (?,?,?,?,?)", prov)
con.commit()
con.execute("ANALYZE")
con.commit()

# ══════════════════════════════════════════════════════════════════════════════
# VERIFICATION
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 72)
print("  VERIFICATION")
print("=" * 72)

cur = con.cursor()
for tbl in ["mirna_locus", "mature_arm", "locus_arm", "structure",
            "expression", "target", "ts_conservation", "variant"]:
    n = cur.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
    print(f"  {tbl:<18}{n:>10,}")

print("\n  Tier distribution (loci):")
for tier, n in cur.execute(
        "SELECT confidence_tier, COUNT(*) FROM mirna_locus "
        "GROUP BY confidence_tier ORDER BY confidence_tier"):
    print(f"    {tier:<8}{n:>6}")

print("\n  Multi-locus mature arms (top 5):")
for row in cur.execute(
        "SELECT mirbase_name, n_loci, loci, tiers FROM v_multilocus "
        "ORDER BY n_loci DESC LIMIT 5"):
    print(f"    {row[0]:<20}{row[1]} loci: {row[2]}  [{row[3]}]")

print("\n  The MIR9 case that broke the flat tables:")
q = cur.execute(
    """SELECT l.gencode_name, l.mi_id, l.confidence_tier, a.mirbase_name
       FROM mirna_locus l
       JOIN locus_arm la ON la.mi_id = l.mi_id
       JOIN mature_arm a ON a.mimat_id = la.mimat_id
       WHERE l.gene_root = 'MIR9' AND l.gencode_name IS NOT NULL
       ORDER BY l.gencode_name, a.mirbase_name""").fetchall()
if q:
    for gc, mi, tier, arm in q:
        print(f"    {gc:<10}{mi:<14}{tier:<8}{arm}")
else:
    print("    (no MIR9 loci found — check the GFF3)")

size_mb = os.path.getsize(DB_PATH) / 1024 / 1024
print(f"\n[DONE] {DB_PATH}  ({size_mb:.1f} MB)")
print("\n  Try it:")
print(f"    sqlite3 {args.db}")
print("    .tables")
print("    SELECT * FROM v_multilocus LIMIT 10;")
print("    SELECT * FROM v_tier_summary;")

con.close()
