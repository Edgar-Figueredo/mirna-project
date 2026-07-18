"""Unit tests for scripts/config.py."""

from __future__ import annotations

from pathlib import Path

import pytest

from config import ConfigError, load_config, rosetta_binary_name


class TestLoadConfig:
    def test_loads_valid_config(self, config_yaml: Path) -> None:
        cfg = load_config(config_yaml)
        assert cfg.rosetta.n_decoys == 10
        assert cfg.rosetta.threads == 2
        assert cfg.render.dpi == 150
        assert cfg.colors.base_a == "forest"
        assert cfg.seed_start == 2 and cfg.seed_end == 8

    def test_missing_file_raises(self, tmp_path: Path) -> None:
        with pytest.raises(ConfigError, match="not found"):
            load_config(tmp_path / "nope.yaml")

    def test_missing_required_section_raises(self, tmp_path: Path) -> None:
        path = tmp_path / "bad.yaml"
        path.write_text("paths:\n  input_tsv: x\n", encoding="utf-8")
        with pytest.raises(ConfigError, match="rosetta"):
            load_config(path)

    def test_invalid_n_decoys_raises(self, tmp_path: Path, config_yaml: Path) -> None:
        text = config_yaml.read_text(encoding="utf-8").replace("n_decoys: 10", "n_decoys: -5")
        path = tmp_path / "bad_decoys.yaml"
        path.write_text(text, encoding="utf-8")
        with pytest.raises(ConfigError, match="n_decoys"):
            load_config(path)

    def test_invalid_execution_mode_raises(self, tmp_path: Path, config_yaml: Path) -> None:
        text = config_yaml.read_text(encoding="utf-8").replace(
            "execution_mode: local", "execution_mode: nonsense"
        )
        path = tmp_path / "bad_mode.yaml"
        path.write_text(text, encoding="utf-8")
        with pytest.raises(ConfigError, match="execution_mode"):
            load_config(path)

    def test_auto_threads_resolves_to_positive_int(self, tmp_path: Path, config_yaml: Path) -> None:
        text = config_yaml.read_text(encoding="utf-8").replace("threads: 2", "threads: auto")
        path = tmp_path / "auto_threads.yaml"
        path.write_text(text, encoding="utf-8")
        cfg = load_config(path)
        assert cfg.rosetta.threads >= 1


class TestRosettaBinaryName:
    def test_default_variant(self) -> None:
        name = rosetta_binary_name("rna_denovo")
        assert name.startswith("rna_denovo.default.")

    def test_mpi_variant(self) -> None:
        name = rosetta_binary_name("rna_denovo", mpi=True)
        assert ".mpi." in name

    def test_platform_suffix_present(self) -> None:
        name = rosetta_binary_name("rna_denovo")
        assert name.endswith("release")
