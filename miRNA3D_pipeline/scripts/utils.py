"""Shared, dependency-light utilities for the miRNA3D pipeline.

This module intentionally has no dependency on any single pipeline stage so
that it can be imported by ``01`` through ``06`` without creating cycles. It
covers:

* sequence / dot-bracket validation and DNA→RNA conversion
* secondary-structure feature extraction (arms, loop, stem, seed, GC%)
* small filesystem and subprocess helpers (FASTA writers, retrying runner)
* PDB geometry helpers used by the reporting stage (radius of gyration,
  contact maps) built on top of Biopython

Every public function has type hints and a docstring, per project
conventions.
"""

from __future__ import annotations

import functools
import re
import subprocess
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import TypeVar

import numpy as np
import pandas as pd

VALID_RNA_BASES = frozenset("ACGU")
DNA_TO_RNA_TABLE = str.maketrans("Tt", "Uu")
_NAME_SANITIZE_RE = re.compile(r"[^A-Za-z0-9_.\-]")

REQUIRED_COLUMNS = ("name", "length", "sequence", "structure", "delta_G")

T = TypeVar("T")


class SequenceValidationError(Exception):
    """Raised when an input sequence or dot-bracket structure is invalid."""


class InputTableError(Exception):
    """Raised when the RNAfold TSV fails schema or integrity checks."""


@dataclass(frozen=True)
class PrecursorRecord:
    """A single validated pre-miRNA record parsed from the RNAfold TSV."""

    name: str
    length: int
    sequence: str
    structure: str
    delta_g: float

    @property
    def slug(self) -> str:
        """Filesystem-safe identifier derived from :attr:`name`."""
        return sanitize_filename(self.name)


@dataclass(frozen=True)
class SecondaryStructureFeatures:
    """Derived structural regions and descriptive statistics for one precursor.

    All position tuples are ``(start, end)`` 1-indexed, inclusive, matching
    conventional biology notation (as opposed to Python's 0-indexed slicing).
    An empty region is represented as ``None``.
    """

    five_prime_arm: tuple[int, int] | None
    three_prime_arm: tuple[int, int] | None
    terminal_loop: tuple[int, int] | None
    seed_region: tuple[int, int] | None
    stem_positions: tuple[int, ...]
    base_pairs: tuple[tuple[int, int], ...]
    num_base_pairs: int
    stem_length: int
    loop_size: int
    gc_content: float
    longest_helix_length: int


def dna_to_rna(sequence: str) -> str:
    """Convert a DNA sequence to RNA by replacing ``T``/``t`` with ``U``/``u``.

    Args:
        sequence: Nucleotide sequence, DNA or RNA, any case.

    Returns:
        The sequence with thymine replaced by uracil, uppercased.
    """
    return sequence.upper().translate(DNA_TO_RNA_TABLE)


def sanitize_filename(name: str) -> str:
    """Return a filesystem-safe version of ``name`` for use in file paths.

    Args:
        name: Arbitrary precursor identifier (e.g. ``"MIR29A"``).

    Returns:
        ``name`` with any character outside ``[A-Za-z0-9_.-]`` replaced by
        an underscore.
    """
    return _NAME_SANITIZE_RE.sub("_", name.strip())


def validate_sequence(name: str, sequence: str) -> None:
    """Validate that ``sequence`` contains only unambiguous RNA bases.

    Args:
        name: Precursor identifier, used only for error messages.
        sequence: RNA sequence (already DNA→RNA converted, uppercased).

    Raises:
        SequenceValidationError: If the sequence is empty or contains
            characters outside ``{A, C, G, U}``.
    """
    if not sequence:
        raise SequenceValidationError(f"{name}: empty sequence")
    illegal = sorted(set(sequence) - VALID_RNA_BASES)
    if illegal:
        raise SequenceValidationError(
            f"{name}: illegal character(s) {illegal} in sequence "
            f"(expected only {sorted(VALID_RNA_BASES)})"
        )


def validate_dot_bracket(name: str, sequence: str, structure: str) -> None:
    """Validate dot-bracket notation against the sequence it describes.

    Args:
        name: Precursor identifier, used only for error messages.
        sequence: RNA sequence.
        structure: Dot-bracket secondary structure string.

    Raises:
        SequenceValidationError: If lengths differ, characters outside
            ``{(, ), .}`` are present, or parentheses are unbalanced.
    """
    if len(structure) != len(sequence):
        raise SequenceValidationError(
            f"{name}: structure length ({len(structure)}) != " f"sequence length ({len(sequence)})"
        )
    illegal = sorted(set(structure) - set("().{}[]<>"))
    if illegal:
        raise SequenceValidationError(f"{name}: illegal character(s) {illegal} in dot-bracket structure")
    depth = 0
    for pos, char in enumerate(structure):
        if char in "([{<":
            depth += 1
        elif char in ")]}>":
            depth -= 1
            if depth < 0:
                raise SequenceValidationError(f"{name}: unbalanced closing bracket at position {pos + 1}")
    if depth != 0:
        raise SequenceValidationError(f"{name}: unbalanced structure ({depth} unclosed)")


def load_precursors(
    tsv_path: Path | str,
    seed_start: int = 2,
    seed_end: int = 8,
) -> list[PrecursorRecord]:
    """Load, validate, and normalize precursors from an RNAfold TSV.

    Performs (in order): schema check, missing-value check, duplicate-name
    check, DNA→RNA conversion, sequence alphabet validation, and dot-bracket
    consistency validation.

    Args:
        tsv_path: Path to the RNAfold TSV (``name, length, sequence,
            structure, delta_G`` columns, tab-separated).
        seed_start: 1-indexed start of the seed region (unused here, kept
            for signature symmetry with :func:`analyze_secondary_structure`).
        seed_end: 1-indexed end of the seed region (unused here).

    Returns:
        A list of validated :class:`PrecursorRecord`, sorted by name.

    Raises:
        InputTableError: If the file is missing required columns, has
            missing values, or contains duplicate precursor names.
        SequenceValidationError: If any individual record fails sequence
            or structure validation.
    """
    del seed_start, seed_end  # reserved for future per-record seed checks
    path = Path(tsv_path)
    if not path.exists():
        raise InputTableError(f"Input TSV not found: {path}")

    df = pd.read_csv(path, sep="\t", dtype={"name": str, "sequence": str, "structure": str})

    missing_cols = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing_cols:
        raise InputTableError(f"Missing required column(s): {missing_cols}")

    if df[list(REQUIRED_COLUMNS)].isnull().any().any():
        bad_rows = df[df[list(REQUIRED_COLUMNS)].isnull().any(axis=1)]["name"].tolist()
        raise InputTableError(f"Missing values in required columns for: {bad_rows}")

    # Rows that are fully identical (e.g. a locus annotated twice with the
    # same sequence/structure/delta_G) are harmless duplication and are
    # silently collapsed; only *conflicting* duplicate names are an error.
    n_before = len(df)
    df = df.drop_duplicates(subset=list(REQUIRED_COLUMNS), keep="first").reset_index(drop=True)
    if len(df) != n_before:
        import logging

        logging.getLogger("utils").warning(
            "Dropped %d fully-duplicate row(s) from %s", n_before - len(df), path
        )

    duplicates = df["name"][df["name"].duplicated()].unique().tolist()
    if duplicates:
        raise InputTableError(f"Duplicate precursor name(s) with conflicting data found: {duplicates}")

    records: list[PrecursorRecord] = []
    for row in df.itertuples(index=False):
        name = str(row.name)
        sequence = dna_to_rna(str(row.sequence))
        structure = str(row.structure)

        validate_sequence(name, sequence)
        validate_dot_bracket(name, sequence, structure)

        declared_length = int(row.length)
        if declared_length != len(sequence):
            raise InputTableError(
                f"{name}: declared length {declared_length} != " f"actual sequence length {len(sequence)}"
            )

        records.append(
            PrecursorRecord(
                name=name,
                length=len(sequence),
                sequence=sequence,
                structure=structure,
                delta_g=float(row.delta_G),
            )
        )

    records.sort(key=lambda r: r.name)
    return records


def parse_base_pairs(structure: str) -> dict[int, int]:
    """Parse dot-bracket notation into a symmetric 0-indexed base-pair map.

    Only the primary ``(``/``)`` bracket type is supported, which matches
    ViennaRNA's ``RNA.fold`` MFE output used upstream in this pipeline.

    Args:
        structure: Dot-bracket string, already validated for balance.

    Returns:
        A dict mapping every paired position to its partner, in both
        directions (``pairs[i] == j`` and ``pairs[j] == i``).
    """
    stack: list[int] = []
    pairs: dict[int, int] = {}
    for pos, char in enumerate(structure):
        if char == "(":
            stack.append(pos)
        elif char == ")":
            if not stack:
                raise SequenceValidationError(f"Unbalanced structure: unmatched ')' at position {pos + 1}")
            partner = stack.pop()
            pairs[partner] = pos
            pairs[pos] = partner
    if stack:
        raise SequenceValidationError(
            f"Unbalanced structure: unmatched '(' at position(s) {[s + 1 for s in stack]}"
        )
    return pairs


def gc_content(sequence: str) -> float:
    """Compute the GC content of a nucleotide sequence as a fraction in [0, 1].

    Args:
        sequence: RNA or DNA sequence.

    Returns:
        ``(count(G) + count(C)) / length``, or ``0.0`` for an empty sequence.
    """
    if not sequence:
        return 0.0
    seq = sequence.upper()
    gc = seq.count("G") + seq.count("C")
    return gc / len(seq)


def _find_hairpin_loops(structure: str, pairs: dict[int, int]) -> list[tuple[int, int]]:
    """Return closing base pairs ``(i, j)`` whose enclosed region is all unpaired."""
    hairpins = []
    for i, j in pairs.items():
        if j <= i:
            continue
        enclosed = structure[i + 1 : j]
        if enclosed and all(c == "." for c in enclosed):
            hairpins.append((i, j))
    return hairpins


def _longest_helix(pairs: dict[int, int]) -> int:
    """Return the length (in consecutive stacked base pairs) of the longest helix."""
    seen: set[int] = set()
    best = 0
    for i in sorted(p for p in pairs if p < pairs[p]):
        if i in seen:
            continue
        run = 0
        a, b = i, pairs[i]
        while a in pairs and pairs[a] == b:
            seen.add(a)
            run += 1
            a += 1
            b -= 1
            if a not in pairs or pairs.get(a) != b:
                break
        best = max(best, run)
    return best


def analyze_secondary_structure(
    sequence: str,
    structure: str,
    seed_start: int = 2,
    seed_end: int = 8,
) -> SecondaryStructureFeatures:
    """Derive structural regions (arms/loop/seed) and statistics from a hairpin.

    The apical (terminal) loop is identified as the largest fully-unpaired
    hairpin closing region; positions paired upstream of it are called the
    5' arm and positions paired downstream of it the 3' arm. The seed region
    is approximated as nucleotides ``seed_start..seed_end`` (1-indexed, 5'→3')
    of the precursor, following the canonical miRNA seed convention (position
    2-8 of the mature guide strand, which for pre-miRNAs begins essentially
    at the 5' end of the hairpin).

    Args:
        sequence: RNA sequence.
        structure: Validated dot-bracket structure of the same length.
        seed_start: 1-indexed inclusive start of the seed region.
        seed_end: 1-indexed inclusive end of the seed region.

    Returns:
        A populated :class:`SecondaryStructureFeatures`.
    """
    n = len(sequence)
    pairs = parse_base_pairs(structure)
    stem_positions = tuple(sorted(pairs.keys()))
    base_pairs = tuple(sorted((i, j) for i, j in pairs.items() if i < j))

    hairpins = _find_hairpin_loops(structure, pairs)
    terminal_loop: tuple[int, int] | None = None
    five_prime_arm: tuple[int, int] | None = None
    three_prime_arm: tuple[int, int] | None = None

    if hairpins:
        # The apical loop of a single-hairpin precursor is the widest
        # fully-unpaired hairpin closing region.
        i, j = max(hairpins, key=lambda pair: pair[1] - pair[0])
        terminal_loop = (i + 2, j)  # 1-indexed, exclusive of closing pair itself

        arm5 = [p for p in stem_positions if p < i + 1]
        arm3 = [p for p in stem_positions if p > j - 1]
        if arm5:
            five_prime_arm = (min(arm5) + 1, max(arm5) + 1)
        if arm3:
            three_prime_arm = (min(arm3) + 1, max(arm3) + 1)

    seed_lo = max(1, seed_start)
    seed_hi = min(n, seed_end)
    seed_region = (seed_lo, seed_hi) if seed_lo <= seed_hi else None

    return SecondaryStructureFeatures(
        five_prime_arm=five_prime_arm,
        three_prime_arm=three_prime_arm,
        terminal_loop=terminal_loop,
        seed_region=seed_region,
        stem_positions=tuple(p + 1 for p in stem_positions),
        base_pairs=tuple((i + 1, j + 1) for i, j in base_pairs),
        num_base_pairs=len(base_pairs),
        stem_length=len(stem_positions),
        loop_size=(terminal_loop[1] - terminal_loop[0] + 1) if terminal_loop else 0,
        gc_content=gc_content(sequence),
        longest_helix_length=_longest_helix(pairs),
    )


def write_fasta(path: Path | str, name: str, sequence: str, line_width: int = 80) -> None:
    """Write a single-record FASTA file.

    Args:
        path: Destination file path. Parent directories are created.
        name: Sequence identifier (written after ``>``).
        sequence: Sequence to write, wrapped at ``line_width`` characters.
        line_width: Maximum characters per sequence line.
    """
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [sequence[i : i + line_width] for i in range(0, len(sequence), line_width)]
    with out_path.open("w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        fh.write("\n".join(lines) + "\n")


def ensure_dir(path: Path | str) -> Path:
    """Create ``path`` (and parents) if it does not exist and return it as a Path."""
    resolved = Path(path)
    resolved.mkdir(parents=True, exist_ok=True)
    return resolved


def retry(
    max_attempts: int = 3,
    delay_seconds: float = 2.0,
    backoff: float = 2.0,
    exceptions: tuple[type[BaseException], ...] = (Exception,),
) -> Callable[[Callable[..., T]], Callable[..., T]]:
    """Decorator that retries a function on failure with exponential backoff.

    Args:
        max_attempts: Total number of attempts before giving up (>= 1).
        delay_seconds: Initial delay between attempts, in seconds.
        backoff: Multiplier applied to the delay after each failed attempt.
        exceptions: Exception types that trigger a retry.

    Returns:
        A decorator wrapping the target function with retry logic.

    Raises:
        The last raised exception, once ``max_attempts`` is exhausted.
    """

    def decorator(func: Callable[..., T]) -> Callable[..., T]:
        @functools.wraps(func)
        def wrapper(*args: object, **kwargs: object) -> T:
            current_delay = delay_seconds
            last_exc: BaseException | None = None
            for attempt in range(1, max_attempts + 1):
                try:
                    return func(*args, **kwargs)
                except exceptions as exc:  # noqa: BLE001 - intentional broad retry
                    last_exc = exc
                    if attempt == max_attempts:
                        break
                    time.sleep(current_delay)
                    current_delay *= backoff
            assert last_exc is not None
            raise last_exc

        return wrapper

    return decorator


@dataclass
class CommandResult:
    """Outcome of a subprocess invocation via :func:`run_command`."""

    command: list[str]
    returncode: int
    stdout: str
    stderr: str
    runtime_seconds: float
    timed_out: bool = False


def run_command(
    command: list[str],
    cwd: Path | str | None = None,
    timeout_seconds: float | None = None,
    env: dict[str, str] | None = None,
) -> CommandResult:
    """Run a subprocess, capturing output and timing without raising on failure.

    Args:
        command: Argument vector to execute (no shell interpolation).
        cwd: Working directory for the subprocess.
        timeout_seconds: Optional wall-clock timeout.
        env: Optional environment variable overrides merged with the current
            environment.

    Returns:
        A :class:`CommandResult` describing the outcome. Non-zero return
        codes and timeouts are reported in the result rather than raised,
        so callers can implement their own retry/error policy.
    """
    import os as _os

    merged_env = {**_os.environ, **(env or {})} if env else None
    start = time.monotonic()
    timed_out = False
    try:
        completed = subprocess.run(
            command,
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
            env=merged_env,
            check=False,
        )
        stdout, stderr, returncode = completed.stdout, completed.stderr, completed.returncode
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        stdout = exc.stdout or ""
        stderr = (exc.stderr or "") + "\n[TIMEOUT] Command exceeded timeout_seconds"
        returncode = -1
    runtime = time.monotonic() - start
    return CommandResult(
        command=command,
        returncode=returncode,
        stdout=stdout if isinstance(stdout, str) else stdout.decode("utf-8", "replace"),
        stderr=stderr if isinstance(stderr, str) else stderr.decode("utf-8", "replace"),
        runtime_seconds=runtime,
        timed_out=timed_out,
    )


def radius_of_gyration(coordinates: np.ndarray) -> float:
    """Compute the radius of gyration of a point cloud (e.g. all-atom coordinates).

    Args:
        coordinates: Array of shape ``(n_atoms, 3)`` in Angstroms.

    Returns:
        Radius of gyration in Angstroms: ``sqrt(mean(||r_i - centroid||^2))``.
    """
    if coordinates.size == 0:
        return 0.0
    centroid = coordinates.mean(axis=0)
    sq_dev = np.sum((coordinates - centroid) ** 2, axis=1)
    return float(np.sqrt(np.mean(sq_dev)))


def contact_map(coordinates: np.ndarray, cutoff_angstrom: float = 10.0) -> np.ndarray:
    """Compute a binary residue-residue contact map from representative coordinates.

    Args:
        coordinates: Array of shape ``(n_residues, 3)``, one representative
            atom (e.g. C1') per residue, in Angstroms.
        cutoff_angstrom: Distance below which two residues are in contact.

    Returns:
        A boolean ``(n_residues, n_residues)`` symmetric matrix.
    """
    diff = coordinates[:, None, :] - coordinates[None, :, :]
    dist = np.sqrt(np.sum(diff**2, axis=-1))
    return dist <= cutoff_angstrom
