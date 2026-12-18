-- ============================================================================
-- Migration 20261031_structure_layouts — UP
-- ============================================================================
-- Adds display layouts for precursor secondary structures and the provenance
-- of the RNAfold run that produced them. NEW tables only: `structure` and every
-- other existing table are left untouched (no ALTER, no UPDATE, no DELETE).
--
-- Reverse with 20261031_structure_layouts.down.sql.
-- Written by scripts/build_structure_layouts.py; do not apply by hand without
-- also inserting the rows that script writes.
-- ============================================================================

-- One row per folding run (tool, version, parameters, input).
CREATE TABLE fold_run (
    id                 INTEGER PRIMARY KEY,
    tool               TEXT NOT NULL,
    viennarna_version  TEXT,
    parameters         TEXT NOT NULL,      -- JSON
    input_path         TEXT,
    input_sha256       TEXT,
    run_date           TEXT,
    notes              TEXT
);

-- Which run produced each row of `structure` (structure itself is not altered).
CREATE TABLE structure_fold_run (
    mi_id        TEXT PRIMARY KEY REFERENCES structure(mi_id) ON DELETE CASCADE,
    fold_run_id  INTEGER NOT NULL REFERENCES fold_run(id)
);
CREATE INDEX idx_sfr_run ON structure_fold_run(fold_run_id);

-- Display-only layout of each precursor. Pairs, sequence and numbering are NOT
-- stored here: they come from structure.dot_bracket and mirna_locus.sequence.
CREATE TABLE structure_layout (
    mi_id             TEXT PRIMARY KEY REFERENCES structure(mi_id) ON DELETE CASCADE,
    layout_type       TEXT NOT NULL CHECK (layout_type = 'ladder' OR layout_type LIKE 'vienna_%'),
    renderer_version  TEXT NOT NULL,
    coords_json       TEXT NOT NULL,       -- {"x":[...],"y":[...]} 0-based, precursor order
    regions_json      TEXT NOT NULL,       -- per-nucleotide regions + mature list
    cut_sites_json    TEXT NOT NULL,       -- Drosha / Dicer cut positions (or null)
    arm_offsets_json  TEXT NOT NULL,       -- annotated vs genomic mature placement
    min_nt_distance   REAL NOT NULL,
    created_at        TEXT NOT NULL
);
CREATE INDEX idx_layout_type ON structure_layout(layout_type);
