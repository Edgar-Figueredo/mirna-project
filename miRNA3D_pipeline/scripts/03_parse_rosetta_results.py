#!/usr/bin/env python3
"""Stage 03 — Parse Rosetta score files and select the best-scoring model.

For every precursor with a completed FARFAR2 run (stage 02), this script:

1. Parses the Rosetta ``score.sc`` table (``SCORE:`` lines).
2. Selects the decoy with the minimum total score (Rosetta energy units;
   lower is better).
3. Extracts that decoy's coordinates from the binary silent file using
   Rosetta's ``extract_pdbs`` application.
4. Copies/renames the extracted PDB to ``data/pdb/<NAME>.pdb``.
5. Writes a per-run JSON summary consumed by stage 06.

Usage:
    python3 scripts/03_parse_rosetta_results.py --config config.yaml
    python3 scripts/03_parse_rosetta_results.py --precursor MIR29A
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd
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
from utils import ensure_dir, run_command  # noqa: E402

LOGGER = get_logger("03_parse_rosetta_results")

SCORE_LINE_PREFIX = "SCORE:"
DESCRIPTION_COLUMN = "description"
TOTAL_SCORE_COLUMN = "score"


class ScoreFileError(Exception):
    """Raised when a Rosetta ``score.sc`` file is missing, empty, or malformed."""


@dataclass
class ModelSelectionResult:
    """Outcome of best-model selection for a single precursor."""

    name: str
    slug: str
    status: str  # "ok", "no_score_file", "extraction_failed", "empty_score_file"
    n_decoys_scored: int
    best_tag: str | None
    best_score: float | None
    silent_file: str
    score_file: str
    pdb_path: str | None
    message: str = ""


def parse_score_file(path: Path) -> pd.DataFrame:
    """Parse a Rosetta ``score.sc`` file into a DataFrame.

    Rosetta score files interleave a header ``SCORE:`` line (column names)
    with data ``SCORE:`` lines, optionally preceded by a ``SEQUENCE:`` line.
    All columns except :data:`DESCRIPTION_COLUMN` are coerced to floats.

    Args:
        path: Path to the ``score.sc`` file.

    Returns:
        A DataFrame with one row per decoy and one column per Rosetta score term.

    Raises:
        ScoreFileError: If the file is missing, has no header, or no data rows.
    """
    if not path.exists():
        raise ScoreFileError(f"Score file not found: {path}")

    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip().startswith(SCORE_LINE_PREFIX)
    ]
    if not lines:
        raise ScoreFileError(f"No SCORE: lines found in {path}")

    header_tokens = lines[0].split()[1:]
    if not header_tokens or DESCRIPTION_COLUMN not in header_tokens:
        raise ScoreFileError(f"Malformed score header in {path}: {lines[0]}")

    rows = []
    for line in lines[1:]:
        tokens = line.split()[1:]
        if len(tokens) != len(header_tokens):
            LOGGER.warning("Skipping malformed score row in %s: %s", path, line)
            continue
        rows.append(tokens)

    if not rows:
        raise ScoreFileError(f"No data rows found in {path}")

    df = pd.DataFrame(rows, columns=header_tokens)
    for col in df.columns:
        if col != DESCRIPTION_COLUMN:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def select_best_model(df: pd.DataFrame, score_column: str = TOTAL_SCORE_COLUMN) -> tuple[str, float]:
    """Select the decoy with the minimum score (lower Rosetta energy is better).

    Args:
        df: Score table as returned by :func:`parse_score_file`.
        score_column: Name of the total-score column to minimize.

    Returns:
        Tuple of ``(best_tag, best_score)``.

    Raises:
        ScoreFileError: If ``score_column`` is absent or all scores are NaN.
    """
    if score_column not in df.columns:
        raise ScoreFileError(f"Score column '{score_column}' not found; available: {list(df.columns)}")
    valid = df.dropna(subset=[score_column])
    if valid.empty:
        raise ScoreFileError(f"No valid (non-NaN) values in score column '{score_column}'")
    best_row = valid.loc[valid[score_column].idxmin()]
    return str(best_row[DESCRIPTION_COLUMN]), float(best_row[score_column])


def find_extract_pdbs_executable(bin_dir: Path | None) -> Path | None:
    """Locate the Rosetta ``extract_pdbs`` application.

    Args:
        bin_dir: Optional directory configured via ``paths.rosetta_bin_dir``.

    Returns:
        Resolved path, or ``None`` if not found on ``bin_dir``, ``$PATH``,
        or ``$ROSETTA3_BIN``.
    """
    from config import rosetta_binary_name

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    # Reuse the same discovery logic as stage 02 without a circular import.
    exe_name = rosetta_binary_name("extract_pdbs")
    import os

    candidates = []
    if bin_dir is not None:
        candidates.append(Path(bin_dir) / exe_name)
    env_bin = os.environ.get("ROSETTA3_BIN")
    if env_bin:
        candidates.append(Path(env_bin) / exe_name)
    for candidate in candidates:
        if candidate.exists():
            return candidate
    on_path = shutil.which(exe_name)
    return Path(on_path) if on_path else None


def extract_pdb_from_silent(
    silent_file: Path,
    tag: str,
    extract_exe: Path,
    work_dir: Path,
    timeout_seconds: int = 3600,
) -> Path | None:
    """Extract a single decoy's coordinates from a Rosetta binary silent file.

    Args:
        silent_file: Path to the ``.out`` silent file produced by stage 02.
        tag: Decoy tag to extract (the ``description`` field, e.g. ``S_000042``).
        extract_exe: Resolved path to the ``extract_pdbs`` executable.
        work_dir: Directory to run the extraction in (Rosetta writes
            ``<tag>.pdb`` relative to the current directory).
        timeout_seconds: Wall-clock timeout for the extraction.

    Returns:
        Path to the extracted ``<tag>.pdb``, or ``None`` if extraction failed.
    """
    command = [
        str(extract_exe),
        "-in:file:silent",
        str(silent_file),
        "-in:file:tags",
        tag,
        "-out:pdb",
    ]
    result = run_command(command, cwd=work_dir, timeout_seconds=timeout_seconds)
    extracted = work_dir / f"{tag}.pdb"
    if result.returncode != 0 or not extracted.exists():
        LOGGER.error("extract_pdbs failed for tag %s: %s", tag, result.stderr[-500:])
        return None
    return extracted


def process_precursor(
    name: str,
    slug: str,
    rosetta_dir: Path,
    pdb_dir: Path,
    extract_exe: Path | None,
) -> ModelSelectionResult:
    """Select and extract the best model for a single precursor.

    Args:
        name: Precursor name (used for the final ``<NAME>.pdb`` filename).
        slug: Filesystem-safe identifier used for the job directory.
        rosetta_dir: Root directory containing per-precursor Rosetta output.
        pdb_dir: Destination directory for the final selected PDB files.
        extract_exe: Resolved ``extract_pdbs`` executable, or ``None`` if
            unavailable (extraction is then skipped and reported as such).

    Returns:
        A :class:`ModelSelectionResult` describing the outcome.
    """
    job_dir = rosetta_dir / slug
    score_file = job_dir / f"{slug}.score.sc"
    silent_file = job_dir / f"{slug}.out"

    try:
        df = parse_score_file(score_file)
    except ScoreFileError as exc:
        return ModelSelectionResult(
            name=name,
            slug=slug,
            status="no_score_file",
            n_decoys_scored=0,
            best_tag=None,
            best_score=None,
            silent_file=str(silent_file),
            score_file=str(score_file),
            pdb_path=None,
            message=str(exc),
        )

    best_tag, best_score = select_best_model(df)

    if extract_exe is None or not silent_file.exists():
        return ModelSelectionResult(
            name=name,
            slug=slug,
            status="extraction_skipped",
            n_decoys_scored=len(df),
            best_tag=best_tag,
            best_score=best_score,
            silent_file=str(silent_file),
            score_file=str(score_file),
            pdb_path=None,
            message="extract_pdbs unavailable or silent file missing",
        )

    extracted = extract_pdb_from_silent(silent_file, best_tag, extract_exe, job_dir)
    if extracted is None:
        return ModelSelectionResult(
            name=name,
            slug=slug,
            status="extraction_failed",
            n_decoys_scored=len(df),
            best_tag=best_tag,
            best_score=best_score,
            silent_file=str(silent_file),
            score_file=str(score_file),
            pdb_path=None,
        )

    final_pdb = ensure_dir(pdb_dir) / f"{name}.pdb"
    shutil.copyfile(extracted, final_pdb)

    return ModelSelectionResult(
        name=name,
        slug=slug,
        status="ok",
        n_decoys_scored=len(df),
        best_tag=best_tag,
        best_score=best_score,
        silent_file=str(silent_file),
        score_file=str(score_file),
        pdb_path=str(final_pdb),
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for stage 03.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Parsed namespace.
    """
    parser = argparse.ArgumentParser(description="Select the best Rosetta FARFAR2 model per precursor.")
    parser.add_argument("--config", type=Path, default=Path("config.yaml"))
    parser.add_argument("--manifest", type=Path, default=None, help="Override stage-01 manifest.json path")
    parser.add_argument("--precursor", type=str, default=None, help="Only process this single precursor")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point for stage 03.

    Args:
        argv: Argument vector, or ``None`` to use ``sys.argv``.

    Returns:
        Process exit code (0 on success, 1 if any precursor could not be
        fully processed — a warning either way is logged per case).
    """
    args = parse_args(argv)

    try:
        cfg = load_config(args.config)
    except ConfigError as exc:
        LOGGER.error("Configuration error: %s", exc)
        return 1

    manifest_path = args.manifest or (cfg.paths.structures_dir / "manifest.json")
    if not manifest_path.exists():
        LOGGER.error("Manifest not found: %s. Run stage 01 first.", manifest_path)
        return 1
    entries = json.loads(manifest_path.read_text(encoding="utf-8"))
    if args.precursor:
        entries = [e for e in entries if e["name"] == args.precursor]

    extract_exe = find_extract_pdbs_executable(cfg.paths.rosetta_bin_dir)
    if extract_exe is None:
        LOGGER.warning(
            "[yellow]extract_pdbs executable not found; best-model tags/scores will still be "
            "selected but PDB extraction will be skipped.[/yellow]"
        )
    else:
        LOGGER.info("Resolved extract_pdbs executable: %s", extract_exe)

    results: list[ModelSelectionResult] = []
    with Progress(
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
    ) as progress:
        task = progress.add_task("Selecting best models", total=len(entries))
        for entry in entries:
            result = process_precursor(
                entry["name"], entry["slug"], cfg.paths.rosetta_dir, cfg.paths.pdb_dir, extract_exe
            )
            results.append(result)
            if result.status == "ok":
                LOGGER.info("%s: best=%s score=%.2f", result.name, result.best_tag, result.best_score)
            else:
                LOGGER.warning("%s: %s (%s)", result.name, result.status, result.message)
            progress.advance(task)

    summary_path = ensure_dir(cfg.paths.results_dir) / "model_selection.json"
    summary_path.write_text(json.dumps([asdict(r) for r in results], indent=2), encoding="utf-8")
    LOGGER.info("Model-selection summary written to %s", summary_path)

    n_ok = sum(1 for r in results if r.status == "ok")
    LOGGER.info("[green]Stage 03 complete[/green]: %d/%d precursor(s) fully resolved.", n_ok, len(results))
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
