"""Typed configuration loader for the miRNA3D pipeline.

Everything that a user might reasonably want to change (paths, resource
limits, Rosetta parameters, rendering options, colors) lives in
``config.yaml`` at the repository root and is parsed here into typed,
validated dataclasses. Scripts should never read ``config.yaml`` directly;
they should call :func:`load_config`.
"""

from __future__ import annotations

import multiprocessing
import os
import platform
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml


class ConfigError(Exception):
    """Raised when ``config.yaml`` is missing required keys or has invalid values."""


@dataclass(frozen=True)
class PathsConfig:
    """Filesystem layout used throughout the pipeline."""

    input_tsv: Path
    raw_dir: Path
    processed_dir: Path
    structures_dir: Path
    rosetta_dir: Path
    pdb_dir: Path
    png_dir: Path
    logs_dir: Path
    results_dir: Path
    rosetta_bin_dir: Path | None
    pymol_executable: str


@dataclass(frozen=True)
class RosettaConfig:
    """Parameters controlling Rosetta FARFAR2 / rna_denovo execution."""

    n_decoys: int
    cycles: int
    threads: int
    max_retries: int
    timeout_seconds: int
    execution_mode: str  # "local", "cluster"
    cluster_submit_template: str | None
    extra_flags: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class RenderConfig:
    """PyMOL rendering options."""

    dpi: int
    width_px: int
    height_px: int
    background: str
    export_formats: list[str]
    ray_trace: bool


@dataclass(frozen=True)
class ColorConfig:
    """Base and region highlight colors used by the PyMOL script generator."""

    base_a: str
    base_u: str
    base_g: str
    base_c: str
    five_prime_arm: str
    three_prime_arm: str
    terminal_loop: str
    stem: str
    seed_region: str


@dataclass(frozen=True)
class PipelineConfig:
    """Top-level configuration object returned by :func:`load_config`."""

    paths: PathsConfig
    rosetta: RosettaConfig
    render: RenderConfig
    colors: ColorConfig
    seed_start: int
    seed_end: int
    random_seed: int


def _require(mapping: dict[str, Any], key: str, section: str) -> Any:
    if key not in mapping:
        raise ConfigError(f"Missing required key '{key}' in config section '{section}'")
    return mapping[key]


def _resolve_cores(requested: int | str) -> int:
    """Resolve a core count, supporting the literal string ``"auto"``."""
    available = multiprocessing.cpu_count()
    if isinstance(requested, str) and requested.strip().lower() == "auto":
        return max(1, available)
    try:
        value = int(requested)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"Invalid core/thread count: {requested!r}") from exc
    if value <= 0:
        return max(1, available)
    return min(value, available) if value > available else value


def detect_platform() -> str:
    """Detect the current OS/architecture for Rosetta binary suffix selection.

    Returns:
        One of ``"macos_arm64"``, ``"macos_x86_64"``, ``"linux"``.
    """
    system = platform.system().lower()
    machine = platform.machine().lower()
    if system == "darwin":
        return "macos_arm64" if machine in {"arm64", "aarch64"} else "macos_x86_64"
    return "linux"


def load_config(config_path: Path | str = "config.yaml") -> PipelineConfig:
    """Load and validate ``config.yaml`` into a :class:`PipelineConfig`.

    Args:
        config_path: Path to the YAML configuration file.

    Returns:
        A fully validated, immutable :class:`PipelineConfig`.

    Raises:
        ConfigError: If the file is missing, malformed, or lacks a required key.
    """
    path = Path(config_path)
    if not path.exists():
        raise ConfigError(f"Configuration file not found: {path}")

    with path.open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}

    try:
        paths_raw = _require(raw, "paths", "root")
        rosetta_raw = _require(raw, "rosetta", "root")
        render_raw = _require(raw, "render", "root")
        colors_raw = _require(raw, "colors", "root")

        paths = PathsConfig(
            input_tsv=Path(_require(paths_raw, "input_tsv", "paths")),
            raw_dir=Path(_require(paths_raw, "raw_dir", "paths")),
            processed_dir=Path(_require(paths_raw, "processed_dir", "paths")),
            structures_dir=Path(_require(paths_raw, "structures_dir", "paths")),
            rosetta_dir=Path(_require(paths_raw, "rosetta_dir", "paths")),
            pdb_dir=Path(_require(paths_raw, "pdb_dir", "paths")),
            png_dir=Path(_require(paths_raw, "png_dir", "paths")),
            logs_dir=Path(_require(paths_raw, "logs_dir", "paths")),
            results_dir=Path(_require(paths_raw, "results_dir", "paths")),
            rosetta_bin_dir=(
                Path(paths_raw["rosetta_bin_dir"]) if paths_raw.get("rosetta_bin_dir") else None
            ),
            pymol_executable=paths_raw.get("pymol_executable", "pymol"),
        )

        rosetta = RosettaConfig(
            n_decoys=int(_require(rosetta_raw, "n_decoys", "rosetta")),
            cycles=int(rosetta_raw.get("cycles", 20000)),
            threads=_resolve_cores(rosetta_raw.get("threads", "auto")),
            max_retries=int(rosetta_raw.get("max_retries", 2)),
            timeout_seconds=int(rosetta_raw.get("timeout_seconds", 21600)),
            execution_mode=rosetta_raw.get("execution_mode", "local"),
            cluster_submit_template=rosetta_raw.get("cluster_submit_template"),
            extra_flags=list(rosetta_raw.get("extra_flags", [])),
        )
        if rosetta.n_decoys <= 0:
            raise ConfigError("rosetta.n_decoys must be a positive integer")
        if rosetta.execution_mode not in {"local", "cluster"}:
            raise ConfigError("rosetta.execution_mode must be 'local' or 'cluster'")

        render = RenderConfig(
            dpi=int(render_raw.get("dpi", 300)),
            width_px=int(render_raw.get("width_px", 1600)),
            height_px=int(render_raw.get("height_px", 1200)),
            background=render_raw.get("background", "white"),
            export_formats=list(render_raw.get("export_formats", ["png", "tiff"])),
            ray_trace=bool(render_raw.get("ray_trace", True)),
        )

        colors = ColorConfig(
            base_a=colors_raw.get("base_a", "forest"),
            base_u=colors_raw.get("base_u", "firebrick"),
            base_g=colors_raw.get("base_g", "skyblue"),
            base_c=colors_raw.get("base_c", "yellow"),
            five_prime_arm=colors_raw.get("five_prime_arm", "orange"),
            three_prime_arm=colors_raw.get("three_prime_arm", "purple"),
            terminal_loop=colors_raw.get("terminal_loop", "grey60"),
            stem=colors_raw.get("stem", "teal"),
            seed_region=colors_raw.get("seed_region", "magenta"),
        )

        seed_region = raw.get("seed_region", {})

        return PipelineConfig(
            paths=paths,
            rosetta=rosetta,
            render=render,
            colors=colors,
            seed_start=int(seed_region.get("start", 2)),
            seed_end=int(seed_region.get("end", 8)),
            random_seed=int(raw.get("random_seed", 42)),
        )
    except ConfigError:
        raise
    except (KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"Malformed config.yaml: {exc}") from exc


def rosetta_binary_name(base_name: str, mpi: bool = False) -> str:
    """Return the platform-appropriate Rosetta executable filename.

    Rosetta binaries are suffixed with the build target, e.g.
    ``rna_denovo.default.macosclangrelease`` or
    ``rna_denovo.default.linuxgccrelease``.

    Args:
        base_name: Rosetta application name, e.g. ``"rna_denovo"``.
        mpi: Whether to select the MPI-enabled build suffix.

    Returns:
        The full executable filename to look up on ``PATH`` or in
        ``rosetta_bin_dir``.
    """
    system = platform.system().lower()
    if system == "darwin":
        suffix = "macosclangrelease"
    elif system == "linux":
        suffix = "linuxgccrelease"
    else:
        raise ConfigError(f"Unsupported platform for Rosetta execution: {system}")
    variant = "mpi" if mpi else "default"
    return f"{base_name}.{variant}.{suffix}"


def available_cores() -> int:
    """Return the number of usable CPU cores, honoring ``sched_getaffinity`` on Linux."""
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return multiprocessing.cpu_count()
