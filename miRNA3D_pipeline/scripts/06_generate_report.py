#!/usr/bin/env python3
"""Stage 06 — Aggregate results into summary tables, QC statistics, and reports.

Merges the outputs of stages 01-05 (structural features, Rosetta run
metadata, best-model selection, rendered images) into:

* ``results/summary.csv`` / ``results/summary.xlsx`` — one row per precursor
  (name, length, delta_G, Rosetta score, runtime, status, number of
  decoys, best model, GC%, stem/loop geometry, radius of gyration)
* ``results/statistics.json`` — run-level QC statistics
* ``results/contact_maps/<name>_contactmap.png`` — residue-residue contact
  maps computed from the best model's C1' coordinates
* ``results/reports/<name>.html`` — self-contained per-precursor HTML report
* ``results/reports/<name>.pdf`` — one-page per-precursor PDF report

Usage:
    python3 scripts/06_generate_report.py --config config.yaml
"""

from __future__ import annotations

import argparse
import base64
import json
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio.PDB import PDBParser  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from rich.progress import (  # noqa: E402
    BarColumn,
    MofNCompleteColumn,
    Progress,
    TextColumn,
    TimeElapsedColumn,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))

from config import ConfigError, load_config  # noqa: E402
from logger import get_logger  # noqa: E402
from utils import contact_map, ensure_dir, radius_of_gyration  # noqa: E402

LOGGER = get_logger("06_generate_report")

SUMMARY_COLUMNS = [
    "name",
    "length",
    "delta_G",
    "gc_content",
    "num_base_pairs",
    "stem_length",
    "loop_size",
    "longest_helix_length",
    "rosetta_score",
    "n_decoys_scored",
    "runtime_seconds",
    "radius_of_gyration_angstrom",
    "status",
    "best_model",
    "png_path",
]


def _index_by_name(entries: list[dict], key: str = "name") -> dict[str, dict]:
    """Build a ``name -> entry`` lookup dict from a list of JSON records."""
    return {e[key]: e for e in entries}


def load_pipeline_state(cfg: Any) -> dict[str, dict]:
    """Load and merge every stage's JSON output into one per-precursor dict.

    Args:
        cfg: Loaded :class:`~config.PipelineConfig`.

    Returns:
        Mapping of precursor name to a merged dict of manifest features,
        Rosetta run metadata, model-selection results, and render results.
        Missing upstream files are treated as empty (stages are optional
        to have run for a report to still be produced with partial data).
    """
    manifest_path = cfg.paths.structures_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else []

    run_summary_path = cfg.paths.rosetta_dir / "run_summary.json"
    run_summary = (
        json.loads(run_summary_path.read_text(encoding="utf-8")) if run_summary_path.exists() else []
    )

    model_selection_path = cfg.paths.results_dir / "model_selection.json"
    model_selection = (
        json.loads(model_selection_path.read_text(encoding="utf-8")) if model_selection_path.exists() else []
    )

    render_summary_path = cfg.paths.results_dir / "render_summary.json"
    render_summary = (
        json.loads(render_summary_path.read_text(encoding="utf-8")) if render_summary_path.exists() else []
    )

    manifest_by_name = _index_by_name(manifest)
    run_by_name = _index_by_name(run_summary)
    model_by_name = _index_by_name(model_selection)
    render_by_name = _index_by_name(render_summary)

    merged: dict[str, dict] = {}
    for name, entry in manifest_by_name.items():
        merged[name] = {
            "manifest": entry,
            "run": run_by_name.get(name, {}),
            "model": model_by_name.get(name, {}),
            "render": render_by_name.get(name, {}),
        }
    return merged


def compute_pdb_geometry(pdb_path: Path) -> tuple[float | None, np.ndarray | None]:
    """Compute radius of gyration and a C1'-based contact map from a PDB.

    Args:
        pdb_path: Path to a (non-empty) PDB file.

    Returns:
        Tuple of ``(radius_of_gyration_angstrom, contact_map_matrix)``.
        Either element is ``None`` if the structure could not be parsed or
        contains no usable atoms.
    """
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure(pdb_path.stem, str(pdb_path))
    except (ValueError, OSError) as exc:
        LOGGER.warning("Could not parse PDB %s: %s", pdb_path, exc)
        return None, None

    all_coords = [atom.get_coord() for atom in structure.get_atoms()]
    if not all_coords:
        return None, None
    rg = radius_of_gyration(np.array(all_coords))

    residue_coords = []
    for residue in structure.get_residues():
        atom = None
        for candidate_name in ("C1'", "C1*", "P"):
            if candidate_name in residue:
                atom = residue[candidate_name]
                break
        if atom is not None:
            residue_coords.append(atom.get_coord())

    cmap = contact_map(np.array(residue_coords)) if len(residue_coords) > 1 else None
    return rg, cmap


def save_contact_map_png(cmap: np.ndarray, name: str, out_path: Path) -> None:
    """Render a residue-residue contact map as a heatmap PNG.

    Args:
        cmap: Boolean/float contact matrix from :func:`utils.contact_map`.
        name: Precursor name, used as the plot title.
        out_path: Destination PNG path.
    """
    fig, ax = plt.subplots(figsize=(5, 5), dpi=150)
    ax.imshow(cmap.astype(float), cmap="Greys", origin="lower", interpolation="nearest")
    ax.set_title(f"{name} — contact map (10 Å cutoff)")
    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def build_summary_row(name: str, state: dict) -> dict:
    """Flatten one precursor's merged stage state into a single summary row.

    Args:
        name: Precursor name.
        state: Merged dict as produced by :func:`load_pipeline_state`.

    Returns:
        A dict with exactly :data:`SUMMARY_COLUMNS` keys.
    """
    manifest = state["manifest"]
    run = state["run"]
    model = state["model"]
    render = state["render"]
    features = manifest.get("features", {})

    if model.get("status") == "ok" and render.get("status") == "ok":
        overall_status = "complete"
    elif model.get("status") == "ok":
        overall_status = "modeled"
    elif run.get("success"):
        overall_status = "folded_no_model"
    else:
        overall_status = "pending"

    return {
        "name": name,
        "length": manifest.get("length"),
        "delta_G": manifest.get("delta_G"),
        "gc_content": features.get("gc_content"),
        "num_base_pairs": features.get("num_base_pairs"),
        "stem_length": features.get("stem_length"),
        "loop_size": features.get("loop_size"),
        "longest_helix_length": features.get("longest_helix_length"),
        "rosetta_score": model.get("best_score"),
        "n_decoys_scored": model.get("n_decoys_scored"),
        "runtime_seconds": run.get("runtime_seconds"),
        "radius_of_gyration_angstrom": None,  # filled in by caller after PDB geometry pass
        "status": overall_status,
        "best_model": model.get("pdb_path"),
        "png_path": render.get("png_path"),
    }


def build_statistics(df: pd.DataFrame) -> dict:
    """Compute run-level QC statistics from the summary DataFrame.

    Args:
        df: Summary DataFrame with :data:`SUMMARY_COLUMNS`.

    Returns:
        A JSON-serializable dict of counts and descriptive statistics.
    """

    def _stats(series: pd.Series) -> dict:
        clean = series.dropna()
        if clean.empty:
            return {"mean": None, "median": None, "min": None, "max": None, "stdev": None}
        return {
            "mean": float(clean.mean()),
            "median": float(clean.median()),
            "min": float(clean.min()),
            "max": float(clean.max()),
            "stdev": float(clean.std()) if len(clean) > 1 else 0.0,
        }

    return {
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "n_precursors": int(len(df)),
        "status_counts": df["status"].value_counts().to_dict(),
        "delta_G": _stats(df["delta_G"]),
        "gc_content": _stats(df["gc_content"]),
        "rosetta_score": _stats(df["rosetta_score"]),
        "runtime_seconds": _stats(df["runtime_seconds"]),
        "radius_of_gyration_angstrom": _stats(df["radius_of_gyration_angstrom"]),
        "stem_length": _stats(df["stem_length"]),
        "loop_size": _stats(df["loop_size"]),
    }


def _png_to_base64(png_path: Path) -> str | None:
    """Read a PNG and return it as a base64 data URI, or ``None`` if missing."""
    if not png_path.exists():
        return None
    encoded = base64.b64encode(png_path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


HTML_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{name} — pre-miRNA 3D structure report</title>
<style>
  body {{ font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 2rem; color: #1a1a1a; }}
  h1 {{ font-size: 1.4rem; }}
  table {{ border-collapse: collapse; margin: 1rem 0; }}
  td, th {{ border: 1px solid #ccc; padding: 0.35rem 0.7rem; text-align: left; font-size: 0.9rem; }}
  .seq {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; word-break: break-all; }}
  img {{ max-width: 640px; border: 1px solid #ddd; }}
</style>
</head>
<body>
<h1>{name} — pre-miRNA 3D structure report</h1>
<p class="seq"><strong>Sequence:</strong><br>{sequence}</p>
<p class="seq"><strong>Structure:</strong><br>{structure}</p>
{image_block}
<table>
<tr><th>Length (nt)</th><td>{length}</td></tr>
<tr><th>&Delta;G (kcal/mol)</th><td>{delta_g}</td></tr>
<tr><th>GC content</th><td>{gc_content}</td></tr>
<tr><th>Base pairs</th><td>{num_base_pairs}</td></tr>
<tr><th>Stem length</th><td>{stem_length}</td></tr>
<tr><th>Terminal loop size</th><td>{loop_size}</td></tr>
<tr><th>5' arm</th><td>{five_prime_arm}</td></tr>
<tr><th>3' arm</th><td>{three_prime_arm}</td></tr>
<tr><th>Seed region (2-8)</th><td>{seed_region}</td></tr>
<tr><th>Rosetta score (best)</th><td>{rosetta_score}</td></tr>
<tr><th>Decoys scored</th><td>{n_decoys}</td></tr>
<tr><th>Radius of gyration (&Aring;)</th><td>{rg}</td></tr>
<tr><th>Pipeline status</th><td>{status}</td></tr>
</table>
</body>
</html>
"""


def generate_html_report(name: str, state: dict, row: dict, out_path: Path) -> None:
    """Write a self-contained HTML report for one precursor.

    Args:
        name: Precursor name.
        state: Merged per-precursor stage state.
        row: Flattened summary row for this precursor.
        out_path: Destination ``.html`` path.
    """
    manifest = state["manifest"]
    features = manifest.get("features", {})
    png_path = Path(row["png_path"]) if row.get("png_path") else None
    data_uri = _png_to_base64(png_path) if png_path else None
    image_block = (
        f'<img src="{data_uri}" alt="{name} 3D structure">'
        if data_uri
        else "<p><em>No rendered image available.</em></p>"
    )

    html = HTML_TEMPLATE.format(
        name=name,
        sequence=_sequence_for(manifest),
        structure=_structure_for(manifest),
        image_block=image_block,
        length=row["length"],
        delta_g=row["delta_G"],
        gc_content=f"{row['gc_content']:.3f}" if row["gc_content"] is not None else "n/a",
        num_base_pairs=row["num_base_pairs"],
        stem_length=row["stem_length"],
        loop_size=row["loop_size"],
        five_prime_arm=features.get("five_prime_arm"),
        three_prime_arm=features.get("three_prime_arm"),
        seed_region=features.get("seed_region"),
        rosetta_score=row["rosetta_score"] if row["rosetta_score"] is not None else "n/a",
        n_decoys=row["n_decoys_scored"] if row["n_decoys_scored"] is not None else "n/a",
        rg=f"{row['radius_of_gyration_angstrom']:.2f}" if row["radius_of_gyration_angstrom"] else "n/a",
        status=row["status"],
    )
    out_path.write_text(html, encoding="utf-8")


def _sequence_for(manifest: dict) -> str:
    """Read a precursor's sequence back from its stage-01 FASTA file."""
    fasta_path = Path(manifest.get("fasta", ""))
    if not fasta_path.exists():
        return "n/a"
    lines = fasta_path.read_text(encoding="utf-8").splitlines()
    return "".join(line for line in lines if not line.startswith(">"))


def _structure_for(manifest: dict) -> str:
    """Read a precursor's dot-bracket structure back from its ``.secstruct`` file."""
    secstruct_path = Path(manifest.get("secstruct_file", ""))
    if not secstruct_path.exists():
        return "n/a"
    lines = secstruct_path.read_text(encoding="utf-8").splitlines()
    return lines[1] if len(lines) > 1 else "n/a"


def generate_pdf_report(name: str, state: dict, row: dict, out_path: Path) -> None:
    """Write a one-page PDF report for one precursor using matplotlib.

    Args:
        name: Precursor name.
        state: Merged per-precursor stage state.
        row: Flattened summary row for this precursor.
        out_path: Destination ``.pdf`` path.
    """
    manifest = state["manifest"]
    features = manifest.get("features", {})
    png_path = Path(row["png_path"]) if row.get("png_path") else None

    fig = plt.figure(figsize=(8.27, 11.69))  # A4 portrait
    fig.suptitle(f"{name} — pre-miRNA 3D structure report", fontsize=14, fontweight="bold")

    if png_path and png_path.exists():
        ax_img = fig.add_axes((0.1, 0.45, 0.8, 0.45))
        ax_img.imshow(plt.imread(png_path))
        ax_img.axis("off")
    else:
        ax_img = fig.add_axes((0.1, 0.45, 0.8, 0.45))
        ax_img.text(0.5, 0.5, "No rendered image available", ha="center", va="center")
        ax_img.axis("off")

    ax_text = fig.add_axes((0.08, 0.05, 0.84, 0.35))
    ax_text.axis("off")
    lines = [
        f"Length: {row['length']} nt      ΔG: {row['delta_G']} kcal/mol      GC content: {row['gc_content']}",
        f"Base pairs: {row['num_base_pairs']}   Stem length: {row['stem_length']}   Loop size: {row['loop_size']}",
        f"5' arm: {features.get('five_prime_arm')}   3' arm: {features.get('three_prime_arm')}",
        f"Seed region: {features.get('seed_region')}",
        f"Rosetta score (best): {row['rosetta_score']}   Decoys scored: {row['n_decoys_scored']}",
        f"Radius of gyration: {row['radius_of_gyration_angstrom']} Å",
        f"Pipeline status: {row['status']}",
    ]
    ax_text.text(0.0, 1.0, "\n\n".join(lines), va="top", ha="left", fontsize=10, wrap=True)

    with PdfPages(out_path) as pdf:
        pdf.savefig(fig)
    plt.close(fig)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for stage 06.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Parsed namespace.
    """
    parser = argparse.ArgumentParser(
        description="Aggregate pipeline outputs into summary tables and reports."
    )
    parser.add_argument("--config", type=Path, default=Path("config.yaml"))
    parser.add_argument("--no-pdf", action="store_true", help="Skip per-precursor PDF report generation")
    parser.add_argument("--no-html", action="store_true", help="Skip per-precursor HTML report generation")
    parser.add_argument("--no-contact-maps", action="store_true", help="Skip contact map generation")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point for stage 06.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Process exit code (0 on success, 1 if no precursor data was found).
    """
    args = parse_args(argv)

    try:
        cfg = load_config(args.config)
    except ConfigError as exc:
        LOGGER.error("Configuration error: %s", exc)
        return 1

    state_by_name = load_pipeline_state(cfg)
    if not state_by_name:
        LOGGER.error("No precursor data found. Run stages 01-05 first.")
        return 1

    results_dir = ensure_dir(cfg.paths.results_dir)
    contact_maps_dir = ensure_dir(results_dir / "contact_maps")
    reports_dir = ensure_dir(results_dir / "reports")

    rows: dict[str, dict] = {}
    with Progress(
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
    ) as progress:
        task = progress.add_task("Aggregating results", total=len(state_by_name))
        for name, state in state_by_name.items():
            row = build_summary_row(name, state)

            pdb_path_str = state["model"].get("pdb_path")
            if pdb_path_str:
                pdb_path = Path(pdb_path_str)
                if pdb_path.exists() and pdb_path.stat().st_size > 0:
                    rg, cmap = compute_pdb_geometry(pdb_path)
                    row["radius_of_gyration_angstrom"] = rg
                    if cmap is not None and not args.no_contact_maps:
                        save_contact_map_png(cmap, name, contact_maps_dir / f"{name}_contactmap.png")

            rows[name] = row

            if not args.no_html:
                generate_html_report(name, state, row, reports_dir / f"{name}.html")
            if not args.no_pdf:
                generate_pdf_report(name, state, row, reports_dir / f"{name}.pdf")

            progress.advance(task)

    df = pd.DataFrame([rows[name] for name in sorted(rows)], columns=SUMMARY_COLUMNS)

    csv_path = results_dir / "summary.csv"
    xlsx_path = results_dir / "summary.xlsx"
    stats_path = results_dir / "statistics.json"

    df.to_csv(csv_path, index=False)
    df.to_excel(xlsx_path, index=False, sheet_name="summary")
    stats_path.write_text(json.dumps(build_statistics(df), indent=2), encoding="utf-8")

    LOGGER.info("Summary CSV written to %s", csv_path)
    LOGGER.info("Summary XLSX written to %s", xlsx_path)
    LOGGER.info("Statistics written to %s", stats_path)
    LOGGER.info("[green]Stage 06 complete[/green]: %d precursor(s) summarized.", len(df))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
