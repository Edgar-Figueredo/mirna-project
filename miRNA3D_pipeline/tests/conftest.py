"""Shared pytest fixtures for the miRNA3D pipeline test suite.

Adds ``scripts/`` to ``sys.path`` so test modules can import pipeline
modules (``utils``, ``config``, ``logger``, and the numbered stage
scripts) exactly as the scripts themselves do, without packaging them.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

# A real, previously-validated MIR1-1 record used across multiple test modules.
MIR1_1_SEQUENCE = "GGGAAACAUACUUCUUUAUAUGCCCAUAUGGACCUGCUAAGCUAUGGAAUGUAAAGAAGUAUGUAUCUCA"
MIR1_1_STRUCTURE = "((((.((((((((((((((((..((((((((.....)))...))))).)))))))))))))))).))))."


@pytest.fixture
def sample_tsv(tmp_path: Path) -> Path:
    """Write a minimal, valid RNAfold TSV with a couple of precursors."""
    content = (
        "name\tlength\tsequence\tstructure\tdelta_G\n"
        f"MIR1-1\t{len(MIR1_1_SEQUENCE)}\t{MIR1_1_SEQUENCE}\t{MIR1_1_STRUCTURE}\t-29.2\n"
        "MIR100\t79\tCCTGTTGCCACAAACCCGTAGATCCGAACTTGTGGTATTAGTCCGCACAAGCTTGTATCTATAGGTATGTGTCTGTTAG\t"
        "........((((.(((.((((((.(((.((((((...........)))))).))).)))))).))).))))........\t-23.4\n"
    )
    path = tmp_path / "mirna_rnafold.tsv"
    path.write_text(content, encoding="utf-8")
    return path


@pytest.fixture
def config_yaml(tmp_path: Path, sample_tsv: Path) -> Path:
    """Write a minimal, valid config.yaml pointing at ``sample_tsv``."""
    content = f"""
paths:
  input_tsv: {sample_tsv}
  raw_dir: {tmp_path}/raw
  processed_dir: {tmp_path}/processed
  structures_dir: {tmp_path}/processed/structures
  rosetta_dir: {tmp_path}/rosetta
  pdb_dir: {tmp_path}/pdb
  png_dir: {tmp_path}/png
  logs_dir: {tmp_path}/logs
  results_dir: {tmp_path}/results
  rosetta_bin_dir: null
  pymol_executable: pymol

rosetta:
  n_decoys: 10
  cycles: 1000
  threads: 2
  max_retries: 1
  timeout_seconds: 60
  execution_mode: local

render:
  dpi: 150
  width_px: 400
  height_px: 300
  background: white
  export_formats: [png]
  ray_trace: false

colors:
  base_a: forest
  base_u: firebrick
  base_g: skyblue
  base_c: yellow
  five_prime_arm: orange
  three_prime_arm: purple
  terminal_loop: grey60
  stem: teal
  seed_region: magenta

seed_region:
  start: 2
  end: 8

random_seed: 42
"""
    path = tmp_path / "config.yaml"
    path.write_text(content, encoding="utf-8")
    return path
