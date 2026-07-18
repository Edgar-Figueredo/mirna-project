"""Integration tests for scripts/01_prepare_inputs.py."""

from __future__ import annotations

import importlib
import json
from pathlib import Path

prepare_inputs = importlib.import_module("01_prepare_inputs")


class TestMain:
    def test_end_to_end_on_sample_tsv(self, tmp_path: Path, config_yaml: Path) -> None:
        output_dir = tmp_path / "structures"
        exit_code = prepare_inputs.main(["--config", str(config_yaml), "--output-dir", str(output_dir)])
        assert exit_code == 0

        manifest_path = output_dir / "manifest.json"
        assert manifest_path.exists()
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        assert len(manifest) == 2

        for entry in manifest:
            assert Path(entry["fasta"]).exists()
            assert Path(entry["secstruct_file"]).exists()
            assert Path(entry["flags_file"]).exists()
            assert Path(entry["features_file"]).exists()
            assert "gc_content" in entry["features"]

    def test_limit_restricts_precursor_count(self, tmp_path: Path, config_yaml: Path) -> None:
        output_dir = tmp_path / "structures_limited"
        exit_code = prepare_inputs.main(
            ["--config", str(config_yaml), "--output-dir", str(output_dir), "--limit", "1"]
        )
        assert exit_code == 0
        manifest = json.loads((output_dir / "manifest.json").read_text(encoding="utf-8"))
        assert len(manifest) == 1

    def test_missing_config_returns_nonzero(self, tmp_path: Path) -> None:
        exit_code = prepare_inputs.main(["--config", str(tmp_path / "nope.yaml")])
        assert exit_code == 1
