-- ============================================================================
-- miRScope — database schema
-- ============================================================================
-- Target: SQLite (portable, zero-config). The DDL is deliberately written in
-- portable SQL so the same schema migrates to PostgreSQL with minimal edits
-- (mainly INTEGER PRIMARY KEY -> SERIAL and TEXT -> VARCHAR where desired).
--
-- Core modelling decision
-- -----------------------
-- A mature miRNA and a genomic locus are NOT the same thing. hsa-miR-9-5p
-- (MIMAT0000441) is produced from three distinct loci: mir-9-1, mir-9-2 and
-- mir-9-3. Flat tables cannot represent this, which is why MIR9-2 kept
-- disappearing from the cross-reference and showed up as "unmapped" in the
-- variant analysis.
--
-- Here the relationship is explicit:
--
--     mirna_locus  1 ──< locus_arm >── 1  mature_arm
--
-- so miR-9 has ONE row in mature_arm per arm, THREE rows in mirna_locus, and
-- three rows in locus_arm linking them. Genomic things (structure, variants)
-- attach to the locus; sequence-driven things (targets, expression, seed)
-- attach to the mature arm.
-- ============================================================================

PRAGMA foreign_keys = ON;

-- ----------------------------------------------------------------------------
-- 1. GENOMIC LOCI  (precursor hairpins)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS mirna_locus;
CREATE TABLE mirna_locus (
    mi_id            TEXT PRIMARY KEY,      -- miRBase precursor acc. (MI0000466)
    mirbase_name     TEXT NOT NULL,         -- hsa-mir-9-2
    gencode_name     TEXT,                  -- MIR9-2  (NULL if not in GENCODE)
    gene_root        TEXT,                  -- MIR9    (family/locus root)
    chrom            TEXT,
    start            INTEGER,               -- 1-based, from miRBase GFF3
    end              INTEGER,
    strand           TEXT CHECK (strand IN ('+', '-')),
    length           INTEGER,
    sequence         TEXT,                  -- precursor sequence (DNA alphabet)
    in_gencode       INTEGER NOT NULL DEFAULT 0,   -- 0/1
    has_mirgenedb    INTEGER NOT NULL DEFAULT 0,   -- 0/1 (any arm validated)
    confidence_tier  TEXT CHECK (confidence_tier IN ('Tier1','Tier2','Tier3'))
);

CREATE INDEX idx_locus_gencode  ON mirna_locus(gencode_name);
CREATE INDEX idx_locus_root     ON mirna_locus(gene_root);
CREATE INDEX idx_locus_tier     ON mirna_locus(confidence_tier);
CREATE INDEX idx_locus_position ON mirna_locus(chrom, start, end);

-- ----------------------------------------------------------------------------
-- 2. MATURE ARMS
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS mature_arm;
CREATE TABLE mature_arm (
    mimat_id         TEXT PRIMARY KEY,      -- MIMAT0000441
    mirbase_name     TEXT NOT NULL,         -- hsa-miR-9-5p
    arm              TEXT CHECK (arm IN ('5p','3p','unknown')),
    sequence         TEXT NOT NULL,
    length           INTEGER,
    seed             TEXT,                  -- positions 2-8
    mirgenedb_id     TEXT,                  -- Hsa-Mir-9-P2_5p  (NULL if absent)
    mirgenedb_family TEXT
);

CREATE INDEX idx_arm_name   ON mature_arm(mirbase_name);
CREATE INDEX idx_arm_seed   ON mature_arm(seed);
CREATE INDEX idx_arm_family ON mature_arm(mirgenedb_family);

-- ----------------------------------------------------------------------------
-- 3. LOCUS <-> ARM  (the junction that fixes multi-locus miRNAs)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS locus_arm;
CREATE TABLE locus_arm (
    mi_id       TEXT NOT NULL REFERENCES mirna_locus(mi_id) ON DELETE CASCADE,
    mimat_id    TEXT NOT NULL REFERENCES mature_arm(mimat_id) ON DELETE CASCADE,
    arm_start   INTEGER,     -- genomic coords of this arm within this locus
    arm_end     INTEGER,
    PRIMARY KEY (mi_id, mimat_id)
);

CREATE INDEX idx_la_mimat ON locus_arm(mimat_id);
CREATE INDEX idx_la_mi    ON locus_arm(mi_id);

-- ----------------------------------------------------------------------------
-- 4. SECONDARY STRUCTURE  (one row per locus)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS structure;
CREATE TABLE structure (
    mi_id               TEXT PRIMARY KEY REFERENCES mirna_locus(mi_id) ON DELETE CASCADE,
    dot_bracket         TEXT NOT NULL,
    mfe                 REAL,        -- kcal/mol
    mfe_density         REAL,        -- mfe / length
    -- Boltzmann ensemble
    ensemble_dg         REAL,
    dg_gap              REAL,
    mfe_frequency       REAL,
    ensemble_diversity  REAL,
    ens_div_norm        REAL,
    mean_pos_entropy    REAL,
    ensemble_defect     REAL,
    mean_unpaired       REAL,
    seed_accessibility  REAL,
    loop_accessibility  REAL,
    -- dinucleotide-shuffle negative control
    z_score             REAL,
    z_p_empirical       REAL,
    dg_shuf_mean        REAL,
    dg_shuf_sd          REAL,
    -- composition
    gc_content          REAL,
    mfei                REAL
);

CREATE INDEX idx_struct_mfe   ON structure(mfe);
CREATE INDEX idx_struct_z     ON structure(z_score);

-- ----------------------------------------------------------------------------
-- 5. EXPRESSION  (mature arm x tissue)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS expression;
CREATE TABLE expression (
    id                  INTEGER PRIMARY KEY,
    mimat_id            TEXT REFERENCES mature_arm(mimat_id) ON DELETE CASCADE,
    tissue              TEXT NOT NULL,
    rpm                 REAL,
    tissue_specificity  REAL,
    conservation        REAL,
    source              TEXT DEFAULT 'DASHR2'
);

CREATE INDEX idx_expr_mimat  ON expression(mimat_id);
CREATE INDEX idx_expr_tissue ON expression(tissue);
CREATE INDEX idx_expr_rpm    ON expression(rpm);

-- ----------------------------------------------------------------------------
-- 6. TARGETS  (mature arm x target gene)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS target;
CREATE TABLE target (
    id             INTEGER PRIMARY KEY,
    mimat_id       TEXT REFERENCES mature_arm(mimat_id) ON DELETE CASCADE,
    gene_symbol    TEXT NOT NULL,
    source         TEXT NOT NULL,      -- TargetScan_MANE | miRDB_v6
    score          REAL,               -- context++ score or miRDB score
    n_sites        INTEGER,
    clip_support   INTEGER DEFAULT 0   -- 0/1
);

CREATE INDEX idx_target_mimat ON target(mimat_id);
CREATE INDEX idx_target_gene  ON target(gene_symbol);
CREATE INDEX idx_target_src   ON target(source);

-- ----------------------------------------------------------------------------
-- 7. VARIANTS  (genomic -> locus; optionally assigned to an arm)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS variant;
CREATE TABLE variant (
    id              INTEGER PRIMARY KEY,
    mi_id           TEXT REFERENCES mirna_locus(mi_id) ON DELETE CASCADE,
    mimat_id        TEXT REFERENCES mature_arm(mimat_id),   -- NULL if precursor-only
    chrom           TEXT NOT NULL,
    pos             INTEGER,     -- NULL for tandem repeats / whole-gene deletions
    ref             TEXT,
    alt             TEXT,
    var_type        TEXT,        -- SNV | insertion | tandem_repeat | large_deletion
    region          TEXT CHECK (region IN ('seed','mature','precursor','flanking',
                                           'distal','whole_gene_del','unmapped')),
    pos_relative    INTEGER,     -- position within the mature arm (1-based)
    -- structural impact
    wt_dg           REAL,
    mut_dg          REAL,
    ddg             REAL,
    -- empirical percentile of |ddg| vs every possible SNV at this precursor
    -- (saturation null; see scripts/analyze_variant_regions.py phase2).
    -- No fixed ddg threshold: 1.0 = larger |ddg| than every other possible
    -- SNV at this locus. Replaces the former categorical impact_class
    -- (stabilizing/neutral/destabilizing), removed 2026-12-18 per
    -- audit/SCIENTIFIC_METHODOLOGY_AUDIT.md SS7.
    ddg_percentile  REAL,
    -- provenance
    source          TEXT,        -- HGMD | gnomAD | ClinVar
    rs_id           TEXT,
    hgmd_id         TEXT,
    clinvar         TEXT,
    disease         TEXT,
    allele_freq     REAL,        -- gnomAD AF
    pmid            TEXT
);

CREATE INDEX idx_var_locus   ON variant(mi_id);
CREATE INDEX idx_var_mimat   ON variant(mimat_id);
CREATE INDEX idx_var_pos     ON variant(chrom, pos);
CREATE INDEX idx_var_region  ON variant(region);
CREATE INDEX idx_var_source  ON variant(source);
CREATE INDEX idx_var_rs      ON variant(rs_id);

-- ----------------------------------------------------------------------------
-- 8. TARGETSCAN CONSERVATION  (per mature arm)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS ts_conservation;
CREATE TABLE ts_conservation (
    mimat_id            TEXT PRIMARY KEY REFERENCES mature_arm(mimat_id) ON DELETE CASCADE,
    ts_family           TEXT,
    conservation_class  TEXT,    -- broadly conserved | conserved mammals | poorly conserved
    high_confidence     INTEGER,
    n_targets_total     INTEGER,
    n_sites_total       INTEGER,
    mean_ctx_score      REAL
);

CREATE INDEX idx_tscons_class ON ts_conservation(conservation_class);

-- ----------------------------------------------------------------------------
-- 9. PROVENANCE  (what was loaded, when, from where)
-- ----------------------------------------------------------------------------
DROP TABLE IF EXISTS data_source;
CREATE TABLE data_source (
    id          INTEGER PRIMARY KEY,
    name        TEXT NOT NULL,
    file_path   TEXT,
    n_rows      INTEGER,
    loaded_at   TEXT,
    notes       TEXT
);

-- ============================================================================
-- VIEWS  — convenience joins the API can query directly
-- ============================================================================

-- Everything about a locus in one row (the "gene page" query)
DROP VIEW IF EXISTS v_locus_full;
CREATE VIEW v_locus_full AS
SELECT
    l.mi_id, l.mirbase_name, l.gencode_name, l.gene_root,
    l.chrom, l.start, l.end, l.strand, l.length, l.confidence_tier,
    l.sequence,
    s.dot_bracket, s.mfe, s.mfe_density, s.mfe_frequency,
    s.ensemble_defect, s.mean_pos_entropy, s.seed_accessibility,
    s.z_score, s.gc_content,
    (SELECT COUNT(*) FROM locus_arm la WHERE la.mi_id = l.mi_id)   AS n_arms,
    (SELECT COUNT(*) FROM variant v   WHERE v.mi_id = l.mi_id)     AS n_variants
FROM mirna_locus l
LEFT JOIN structure s ON s.mi_id = l.mi_id;

-- Arm-level view carrying the tier of its (possibly several) loci
DROP VIEW IF EXISTS v_arm_full;
CREATE VIEW v_arm_full AS
SELECT
    a.mimat_id, a.mirbase_name, a.arm, a.sequence, a.seed,
    a.mirgenedb_id, a.mirgenedb_family,
    COUNT(DISTINCT la.mi_id)                                    AS n_loci,
    GROUP_CONCAT(DISTINCT l.gencode_name)                       AS loci,
    MIN(l.confidence_tier)                                      AS best_tier,
    (SELECT COUNT(*) FROM target t WHERE t.mimat_id = a.mimat_id)     AS n_targets,
    (SELECT COUNT(DISTINCT e.tissue) FROM expression e
      WHERE e.mimat_id = a.mimat_id AND e.rpm > 0)                    AS n_tissues,
    (SELECT ROUND(AVG(e.rpm),3) FROM expression e
      WHERE e.mimat_id = a.mimat_id)                                  AS mean_rpm
FROM mature_arm a
LEFT JOIN locus_arm  la ON la.mimat_id = a.mimat_id
LEFT JOIN mirna_locus l ON l.mi_id     = la.mi_id
GROUP BY a.mimat_id;

-- Multi-locus miRNAs — the cases that broke the flat-file approach
DROP VIEW IF EXISTS v_multilocus;
CREATE VIEW v_multilocus AS
SELECT
    a.mimat_id, a.mirbase_name,
    COUNT(la.mi_id)                       AS n_loci,
    GROUP_CONCAT(l.gencode_name, ', ')    AS loci,
    GROUP_CONCAT(l.confidence_tier, ', ') AS tiers
FROM mature_arm a
JOIN locus_arm  la ON la.mimat_id = a.mimat_id
JOIN mirna_locus l ON l.mi_id     = la.mi_id
GROUP BY a.mimat_id
HAVING COUNT(la.mi_id) > 1;

-- Tier summary
DROP VIEW IF EXISTS v_tier_summary;
CREATE VIEW v_tier_summary AS
SELECT
    confidence_tier,
    COUNT(*)                       AS n_loci,
    ROUND(AVG(length), 1)          AS mean_length,
    (SELECT ROUND(AVG(s.mfe), 2) FROM structure s
      JOIN mirna_locus l2 ON l2.mi_id = s.mi_id
      WHERE l2.confidence_tier = l.confidence_tier)  AS mean_mfe
FROM mirna_locus l
GROUP BY confidence_tier;
