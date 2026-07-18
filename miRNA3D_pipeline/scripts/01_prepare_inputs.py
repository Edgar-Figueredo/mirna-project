#!/usr/bin/env python3
"""Stage 01 — Prepare Rosetta FARFAR2 inputs from an RNAfold TSV.

Reads the RNAfold results table (``name, length, sequence, structure,
delta_G``), validates every record (alphabet, dot-bracket consistency,
duplicates, missing values), converts DNA to RNA where needed, and writes
per-precursor:

* a FASTA file (``<slug>.fasta``)
* a Rosetta secondary-structure file (``<slug>.secstruct``)
* a Rosetta ``rna_denovo`` params/flags stub (``<slug>.flags``)
* a structural-feature JSON (5'/3' arm, terminal loop, seed region, GC%, ...)

Outputs are written under ``data/processed/structures/<slug>/``.

Usage:
    python3 scripts/01_prepare_inputs.py --config config.yaml
    python3 scripts/01_prepare_inputs.py --input data/processed/rnafold/mirna_rnafold.tsv \\
        --output-dir data/processed/structures --limit 5
"""

from __future__ import annotations

import argparse
import dataclasses
import json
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

from config import ConfigError, load_config  # noqa: E402
from logger import get_logger  # noqa: E402
from utils import (  # noqa: E402
    InputTableError,
    PrecursorRecord,
    SequenceValidationError,
    analyze_secondary_structure,
    ensure_dir,
    load_precursors,
    write_fasta,
)

LOGGER = get_logger("01_prepare_inputs")


def build_secstruct_file(path: Path, record: PrecursorRecord) -> None:
    """Write a Rosetta-format secondary-structure file for ``rna_denovo``.

    Rosetta's ``rna_denovo`` expects a plain-text file with the sequence on
    the first line and the dot-bracket structure on the second line.

    Args:
        path: Destination ``.secstruct`` file path.
        record: The precursor to write.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f"{record.sequence}\n")
        fh.write(f"{record.structure}\n")


def build_flags_file(path: Path, record: PrecursorRecord, fasta_path: Path, secstruct_path: Path) -> None:
    """Write a Rosetta ``@flags`` file consumed by stage 02.

    Keeping per-precursor I/O paths in a flags file (rather than
    reconstructing them ad hoc in stage 02) makes every FARFAR2 invocation
    reproducible from a single file.

    Args:
        path: Destination ``.flags`` file path.
        record: The precursor these flags describe.
        fasta_path: Path to the precursor's FASTA file.
        secstruct_path: Path to the precursor's secondary-structure file.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f"-fasta {fasta_path}\n")
        fh.write(f"-secstruct_file {secstruct_path}\n")
        fh.write(f"-nstruct 1\n")  # noqa: F541 - overridden per-decoy at call time by stage 02
        fh.write(f"-out:file:silent {record.slug}.out\n")


def prepare_one(record: PrecursorRecord, output_dir: Path, seed_start: int, seed_end: int) -> dict:
    """Prepare all input files for a single precursor.

    Args:
        record: Validated precursor record.
        output_dir: Root directory under which ``<slug>/`` is created.
        seed_start: 1-indexed inclusive seed region start.
        seed_end: 1-indexed inclusive seed region end.

    Returns:
        A JSON-serializable manifest entry describing the generated files
        and derived structural features, for the run-level summary index.
    """
    precursor_dir = ensure_dir(output_dir / record.slug)
    fasta_path = precursor_dir / f"{record.slug}.fasta"
    secstruct_path = precursor_dir / f"{record.slug}.secstruct"
    flags_path = precursor_dir / f"{record.slug}.flags"
    features_path = precursor_dir / f"{record.slug}.features.json"

    write_fasta(fasta_path, record.name, record.sequence)
    build_secstruct_file(secstruct_path, record)
    build_flags_file(flags_path, record, fasta_path, secstruct_path)

    features = analyze_secondary_structure(
        record.sequence, record.structure, seed_start=seed_start, seed_end=seed_end
    )
    manifest_entry = {
        "name": record.name,
        "slug": record.slug,
        "length": record.length,
        "delta_G": record.delta_g,
        "fasta": str(fasta_path),
        "secstruct_file": str(secstruct_path),
        "flags_file": str(flags_path),
        "features_file": str(features_path),
        "features": dataclasses.asdict(features),
    }
    features_path.write_text(json.dumps(manifest_entry["features"], indent=2), encoding="utf-8")
    return manifest_entry


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for stage 01.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Parsed namespace with ``config``, ``input``, ``output_dir``,
        ``seed_start``, ``seed_end``, and ``limit`` attributes.
    """
    parser = argparse.ArgumentParser(
        description="Prepare Rosetta FARFAR2 inputs from an RNAfold TSV.",
    )
    parser.add_argument("--config", type=Path, default=Path("config.yaml"), help="Path to config.yaml")
    parser.add_argument("--input", type=Path, default=None, help="Override paths.input_tsv from config")
    parser.add_argument("--output-dir", type=Path, default=None, help="Override paths.structures_dir")
    parser.add_argument("--limit", type=int, default=None, help="Only process the first N precursors (debug)")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point for stage 01.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Process exit code (0 on success, 1 on any recoverable failure).
    """
    args = parse_args(argv)

    try:
        cfg = load_config(args.config)
    except ConfigError as exc:
        LOGGER.error("Configuration error: %s", exc)
        return 1

    input_tsv = args.input or cfg.paths.input_tsv
    output_dir = ensure_dir(args.output_dir or cfg.paths.structures_dir)

    LOGGER.info("Loading and validating precursors from [bold]%s[/bold]", input_tsv)
    try:
        records = load_precursors(input_tsv, seed_start=cfg.seed_start, seed_end=cfg.seed_end)
    except (InputTableError, SequenceValidationError) as exc:
        LOGGER.error("Input validation failed: %s", exc)
        return 1

    if args.limit is not None:
        records = records[: args.limit]

    LOGGER.info("Validated %d precursor(s). Writing Rosetta inputs to %s", len(records), output_dir)

    manifest: list[dict] = []
    failures: list[tuple[str, str]] = []

    with Progress(
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
    ) as progress:
        task = progress.add_task("Preparing inputs", total=len(records))
        for record in records:
            try:
                manifest.append(
                    prepare_one(record, output_dir, seed_start=cfg.seed_start, seed_end=cfg.seed_end)
                )
            except Exception as exc:  # noqa: BLE001 - record and continue
                LOGGER.error("Failed to prepare %s: %s", record.name, exc)
                failures.append((record.name, str(exc)))
            progress.advance(task)

    manifest_path = output_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    LOGGER.info("Manifest written to %s", manifest_path)

    if failures:
        LOGGER.warning("%d precursor(s) failed preparation: %s", len(failures), failures)
        return 1

    LOGGER.info("[green]Stage 01 complete[/green]: %d precursor(s) ready for Rosetta.", len(manifest))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
