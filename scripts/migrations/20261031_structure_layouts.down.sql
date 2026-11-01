-- ============================================================================
-- Migration 20261031_structure_layouts — DOWN
-- ============================================================================
-- Removes exactly what the UP migration and build_structure_layouts.py added:
-- the three new tables and the single data_source row named 'structure_layout'.
-- Existing tables and rows are not touched.
-- ============================================================================

DELETE FROM data_source WHERE name = 'structure_layout';
DROP TABLE IF EXISTS structure_layout;
DROP TABLE IF EXISTS structure_fold_run;
DROP TABLE IF EXISTS fold_run;
