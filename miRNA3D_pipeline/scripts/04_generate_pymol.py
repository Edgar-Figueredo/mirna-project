#!/usr/bin/env python3
"""Stage 04 — Generate publication-quality PyMOL scripts for each best model.

For every precursor with a selected best model (stage 03), this script
renders ``resources/templates/pymol_template.pml`` into a standalone
``<name>.pml`` script that:

* loads the model, shows cartoon + sticks on a white (or configured) background
* colors nucleotide sticks by base identity (A/U/G/C)
* colors the cartoon by secondary-structure region (5' arm / 3' arm /
  terminal loop, or a uniform stem color as a fallback)
* emphasizes the seed region (nt 2-8 by default)
* automatically orients the molecule and ray-traces a 300 dpi PNG

Stage 05 subsequently executes these scripts with PyMOL in batch mode.

Usage:
    python3 scripts/04_generate_pymol.py --config config.yaml
    python3 scripts/04_generate_pymol.py --precursor MIR29A
"""

from __future__ import annotations

import argparse
import json
import string
import sys
from pathlib import Path

from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    TextColumn,
    TimeElapsedColumn,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))

from config import ColorConfig, ConfigError, PipelineConfig, load_config  # noqa: E402
from logger import get_logger  # noqa: E402
from utils import ensure_dir  # noqa: E402

LOGGER = get_logger("04_generate_pymol")

DEFAULT_TEMPLATE_PATH = Path("resources/templates/pymol_template.pml")

# PyMOL selection aliases covering both modern PDB (A/C/G/U) and legacy
# Rosetta (RAD/RCY/RGU/URA) ribonucleotide residue names.
BASE_RESN_ALIASES = {
    "A": "A+RA+ADE+RAD",
    "U": "U+RU+URA+URI",
    "G": "G+RG+GUA+RGU",
    "C": "C+RC+CYT+RCY",
}


def compress_ranges(positions: list[int]) -> str:
    """Compress a sorted list of 1-indexed residue numbers into a PyMOL range string.

    Args:
        positions: Sorted (or unsorted) list of residue numbers.

    Returns:
        A ``resi``-compatible range string, e.g. ``[1, 2, 3, 6, 7]`` ->
        ``"1-3+6-7"``. An empty list returns ``""``.
    """
    if not positions:
        return ""
    ordered = sorted(set(positions))
    ranges: list[str] = []
    start = prev = ordered[0]
    for pos in ordered[1:]:
        if pos == prev + 1:
            prev = pos
            continue
        ranges.append(f"{start}-{prev}" if start != prev else f"{start}")
        start = prev = pos
    ranges.append(f"{start}-{prev}" if start != prev else f"{start}")
    return "+".join(ranges)


def build_region_color_commands(object_name: str, features: dict, colors: ColorConfig) -> str:
    """Build PyMOL ``color`` commands highlighting arms/loop/stem on the cartoon.

    If a terminal loop was identified, the 5' arm, 3' arm, and terminal loop
    are colored individually. Otherwise all stem (paired) positions fall
    back to a single uniform stem color.

    Args:
        object_name: PyMOL object name the model was loaded as.
        features: Structural-feature dict produced by stage 01
            (:func:`utils.analyze_secondary_structure`, JSON round-tripped).
        colors: Color configuration.

    Returns:
        Newline-joined PyMOL command block (may be empty for a precursor
        with no detected base pairs).
    """
    commands: list[str] = []
    five_prime = features.get("five_prime_arm")
    three_prime = features.get("three_prime_arm")
    loop = features.get("terminal_loop")
    stem_positions = features.get("stem_positions") or []

    if five_prime and three_prime and loop:
        arm5_range = f"{five_prime[0]}-{five_prime[1]}"
        arm3_range = f"{three_prime[0]}-{three_prime[1]}"
        loop_range = f"{loop[0]}-{loop[1]}"
        commands.append(f"color {colors.five_prime_arm}, {object_name} and resi {arm5_range}")
        commands.append(f"color {colors.three_prime_arm}, {object_name} and resi {arm3_range}")
        commands.append(f"color {colors.terminal_loop}, {object_name} and resi {loop_range}")
    elif stem_positions:
        stem_range = compress_ranges(stem_positions)
        commands.append(f"color {colors.stem}, {object_name} and resi {stem_range}")

    return "\n".join(commands)


def build_base_color_commands(object_name: str, colors: ColorConfig) -> str:
    """Build PyMOL ``color`` commands assigning per-nucleotide stick colors.

    Args:
        object_name: PyMOL object name the model was loaded as.
        colors: Color configuration (``base_a``/``base_u``/``base_g``/``base_c``).

    Returns:
        Newline-joined PyMOL command block, one line per base type.
    """
    base_to_color = {
        "A": colors.base_a,
        "U": colors.base_u,
        "G": colors.base_g,
        "C": colors.base_c,
    }
    lines = []
    for base, color in base_to_color.items():
        resn = BASE_RESN_ALIASES[base]
        lines.append(f"color {color}, {object_name} and resn {resn} and sticks")
    return "\n".join(lines)


def build_seed_highlight_commands(object_name: str, features: dict, colors: ColorConfig) -> str:
    """Build PyMOL commands emphasizing the canonical seed region.

    Args:
        object_name: PyMOL object name the model was loaded as.
        features: Structural-feature dict (must contain ``seed_region``).
        colors: Color configuration (``seed_region`` color).

    Returns:
        A PyMOL command block that recolors and thickens sticks in the
        seed region and adds a text label, or ``""`` if no seed region
        was identified.
    """
    seed = features.get("seed_region")
    if not seed:
        return ""
    seed_range = f"{seed[0]}-{seed[1]}"
    return "\n".join(
        [
            f"color {colors.seed_region}, {object_name} and resi {seed_range} and sticks",
            f"set stick_radius, 0.30, {object_name} and resi {seed_range}",
            f'label {object_name} and resi {seed[0]} and name C1\', "seed"',
            "set label_size, 18",
            "set label_color, black",
        ]
    )


def render_pml_script(
    template: string.Template,
    name: str,
    pdb_path: Path,
    features: dict,
    cfg: PipelineConfig,
    png_path: Path,
) -> str:
    """Render the full PML script content for one precursor.

    Args:
        template: Loaded ``pymol_template.pml`` as a :class:`string.Template`.
        name: Precursor name (used to derive the PyMOL object name).
        pdb_path: Path to the best-model PDB file.
        features: Structural-feature dict for this precursor.
        cfg: Loaded pipeline configuration (render options + colors).
        png_path: Destination path for the ray-traced PNG.

    Returns:
        The fully substituted PML script text.
    """
    object_name = name.replace("-", "_")
    seed = features.get("seed_region") or [cfg.seed_start, cfg.seed_end]
    return template.substitute(
        object_name=object_name,
        bg_color=cfg.render.background,
        pdb_path=str(pdb_path.resolve()),
        region_color_commands=build_region_color_commands(object_name, features, cfg.colors),
        base_color_commands=build_base_color_commands(object_name, cfg.colors),
        seed_highlight_commands=build_seed_highlight_commands(object_name, features, cfg.colors),
        seed_start=seed[0],
        seed_end=seed[1],
        width_px=cfg.render.width_px,
        height_px=cfg.render.height_px,
        dpi=cfg.render.dpi,
        ray_flag=1 if cfg.render.ray_trace else 0,
        png_path=str(png_path.resolve()),
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for stage 04.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Parsed namespace.
    """
    parser = argparse.ArgumentParser(description="Generate per-precursor PyMOL rendering scripts.")
    parser.add_argument("--config", type=Path, default=Path("config.yaml"))
    parser.add_argument(
        "--template", type=Path, default=DEFAULT_TEMPLATE_PATH, help="Path to pymol_template.pml"
    )
    parser.add_argument("--precursor", type=str, default=None, help="Only process this single precursor")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point for stage 04.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Process exit code (0 on success, 1 if inputs are missing).
    """
    args = parse_args(argv)

    try:
        cfg = load_config(args.config)
    except ConfigError as exc:
        LOGGER.error("Configuration error: %s", exc)
        return 1

    if not args.template.exists():
        LOGGER.error("PyMOL template not found: %s", args.template)
        return 1
    template = string.Template(args.template.read_text(encoding="utf-8"))

    model_selection_path = cfg.paths.results_dir / "model_selection.json"
    if not model_selection_path.exists():
        LOGGER.error("Model selection summary not found: %s. Run stage 03 first.", model_selection_path)
        return 1
    model_results = json.loads(model_selection_path.read_text(encoding="utf-8"))

    manifest_path = cfg.paths.structures_dir / "manifest.json"
    manifest = {e["name"]: e for e in json.loads(manifest_path.read_text(encoding="utf-8"))}

    if args.precursor:
        model_results = [r for r in model_results if r["name"] == args.precursor]

    with_pdb = [r for r in model_results if r.get("pdb_path")]
    if not with_pdb:
        LOGGER.warning("No precursors have an extracted PDB yet; nothing to render scripts for.")

    pml_dir = ensure_dir(cfg.paths.pdb_dir)
    ensure_dir(cfg.paths.png_dir)

    generated: list[dict] = []
    with Progress(
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
    ) as progress:
        task = progress.add_task("Generating PyMOL scripts", total=len(with_pdb))
        for result in with_pdb:
            name = result["name"]
            manifest_entry = manifest.get(name)
            if manifest_entry is None:
                LOGGER.warning("%s: not found in stage-01 manifest, skipping.", name)
                progress.advance(task)
                continue

            features_path = Path(manifest_entry["features_file"])
            features = json.loads(features_path.read_text(encoding="utf-8"))

            pdb_path = Path(result["pdb_path"])
            png_path = cfg.paths.png_dir / f"{name}.png"
            pml_path = pml_dir / f"{name}.pml"

            script_text = render_pml_script(template, name, pdb_path, features, cfg, png_path)
            pml_path.write_text(script_text, encoding="utf-8")

            generated.append({"name": name, "pml_path": str(pml_path), "png_path": str(png_path)})
            progress.advance(task)

    index_path = ensure_dir(cfg.paths.results_dir) / "pymol_scripts.json"
    index_path.write_text(json.dumps(generated, indent=2), encoding="utf-8")
    LOGGER.info("[green]Stage 04 complete[/green]: %d PyMOL script(s) generated.", len(generated))
    LOGGER.info("Index written to %s", index_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
