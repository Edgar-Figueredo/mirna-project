"""Numerical and biological annotation utilities for miRNAScope.

These functions are independent of a folding engine.  The future ViennaRNA
adapter should provide pairing-probability matrices and accessibility vectors,
then use this module to prepare the data consumed by the interface.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np
import pandas as pd
import plotly.graph_objects as go


MatrixDifferenceMode = Literal["signed", "absolute", "relative"]

_MOTIF_PATTERNS: dict[str, str] = {
    "UG basal": "UG",
    "UGU apical": "UGU",
    "CNNC 3′": "CNNC",
}


def compute_matrix_subtraction(
    wt_matrix: np.ndarray,
    mut_matrix: np.ndarray,
    mode: MatrixDifferenceMode = "signed",
) -> np.ndarray:
    """Calculate an element-wise WT-to-mutant pairing-probability difference.

    Args:
        wt_matrix: Square ``N x N`` wild-type base-pair probability matrix.
        mut_matrix: Square ``N x N`` mutant base-pair probability matrix.
        mode: ``"signed"`` returns mutant minus WT, where negative values mark
            lost pairs and positive values mark gained pairs. ``"absolute"``
            returns change magnitude. ``"relative"`` returns the signed change
            relative to WT, treating a zero WT probability as zero change.

    Returns:
        A new ``N x N`` NumPy array. It is never a view of an input matrix.

    Raises:
        ValueError: If either input is not finite, square, or the matrices have
            different shapes.
    """
    wt = _validate_pairing_matrix(wt_matrix, "wt_matrix")
    mutant = _validate_pairing_matrix(mut_matrix, "mut_matrix")
    if wt.shape != mutant.shape:
        raise ValueError(
            "wt_matrix and mut_matrix must have the same shape; "
            f"received {wt.shape} and {mutant.shape}."
        )

    difference = mutant - wt
    if mode == "signed":
        return difference
    if mode == "absolute":
        return np.abs(difference)
    if mode == "relative":
        return np.divide(difference, wt, out=np.zeros_like(difference), where=wt != 0)
    raise ValueError("mode must be one of: 'signed', 'absolute', 'relative'.")


def plot_differential_heatmap(diff_matrix: np.ndarray) -> go.Figure:
    """Build an interactive, zero-centred differential contact-map heatmap.

    Args:
        diff_matrix: Signed ``N x N`` probability difference matrix, conventionally
            returned by :func:`compute_matrix_subtraction` in ``"signed"`` mode.

    Returns:
        A Plotly figure using ``RdBu_r``: blue indicates lost mutant pairing and
        red indicates pairing gained in the mutant.

    Raises:
        ValueError: If ``diff_matrix`` is not a finite square matrix.
    """
    matrix = _validate_pairing_matrix(diff_matrix, "diff_matrix")
    bound = float(np.max(np.abs(matrix)))
    bound = bound if bound > 0 else 1.0
    positions = np.arange(1, matrix.shape[0] + 1)
    figure = go.Figure(
        go.Heatmap(
            z=matrix,
            x=positions,
            y=positions,
            colorscale="RdBu_r",
            zmid=0,
            zmin=-bound,
            zmax=bound,
            colorbar=dict(title="Δ pairing<br>probability", thickness=13),
            hovertemplate="Position %{y} ↔ %{x}<br>ΔP: %{z:.3f}<extra></extra>",
        )
    )
    figure.update_layout(
        template="plotly_white",
        height=410,
        margin=dict(l=15, r=15, t=20, b=20),
        xaxis_title="Nucleotide position",
        yaxis_title="Nucleotide position",
        font=dict(family="Manrope, sans-serif", color="#112C35"),
    )
    return figure


def plot_accessibility_profile(
    wt_p_unpaired: Sequence[float] | np.ndarray,
    mut_p_unpaired: Sequence[float] | np.ndarray,
) -> go.Figure:
    """Build a WT/mutant accessibility comparison with ΔP unpaired.

    Args:
        wt_p_unpaired: Wild-type probability of being unpaired at each base.
        mut_p_unpaired: Mutant probability of being unpaired at each base.

    Returns:
        A Plotly figure with WT and mutant profiles plus a ΔP trace on a second
        axis. Positive ΔP means increased mutant accessibility.

    Raises:
        ValueError: If inputs are empty, non-finite, non-vector, unequal in
            length, or contain values outside the inclusive [0, 1] range.
    """
    wt = _validate_probability_profile(wt_p_unpaired, "wt_p_unpaired")
    mutant = _validate_probability_profile(mut_p_unpaired, "mut_p_unpaired")
    if wt.shape != mutant.shape:
        raise ValueError(
            "wt_p_unpaired and mut_p_unpaired must have the same length; "
            f"received {wt.size} and {mutant.size}."
        )

    positions = np.arange(1, wt.size + 1)
    delta = mutant - wt
    figure = go.Figure()
    figure.add_scatter(x=positions, y=wt, name="Wild type", line=dict(color="#112C35", width=3))
    figure.add_scatter(x=positions, y=mutant, name="Mutant", line=dict(color="#E66459", width=3))
    figure.add_scatter(
        x=positions,
        y=delta,
        name="ΔP unpaired",
        yaxis="y2",
        line=dict(color="#159A93", width=2, dash="dot"),
    )
    figure.update_layout(
        template="plotly_white",
        height=410,
        margin=dict(l=15, r=15, t=20, b=20),
        xaxis_title="Nucleotide position",
        yaxis=dict(title="P<sub>unpaired</sub>", range=[0, 1]),
        yaxis2=dict(title="ΔP<sub>unpaired</sub>", overlaying="y", side="right", zeroline=True),
        legend=dict(orientation="h", y=1.14, x=0),
        font=dict(family="Manrope, sans-serif", color="#112C35"),
    )
    return figure


def annotate_motifs(
    sequence: str,
    *,
    snv_position: int | None = None,
    reference_sequence: str | None = None,
) -> pd.DataFrame:
    """Locate miRNA biogenesis motifs and assess an optional SNV's effect.

    Positions are one-based and inclusive. The function treats DNA ``T`` as RNA
    ``U`` so that FASTA inputs from either convention can be used. To determine
    whether an SNV creates, disrupts, or preserves a motif, provide the mutant
    ``sequence``, its one-based ``snv_position``, and the WT ``reference_sequence``.

    Args:
        sequence: RNA or DNA sequence to annotate; only A, C, G, U, and T are
            accepted.
        snv_position: One-based changed position in ``sequence``.
        reference_sequence: WT sequence of equal length. Required with
            ``snv_position`` to classify the motif effect.

    Returns:
        A DataFrame with motif identity, positions, matched sequence, overlap
        state, and effect classification. An empty frame retains this schema.

    Raises:
        ValueError: If the sequence is malformed, SNV context is incomplete, or
            WT and mutant sequence lengths differ.
    """
    mutant = _normalise_sequence(sequence, "sequence")
    reference: str | None = None
    if (snv_position is None) != (reference_sequence is None):
        raise ValueError("Provide both snv_position and reference_sequence to assess an SNV effect.")
    if snv_position is not None:
        reference = _normalise_sequence(reference_sequence or "", "reference_sequence")
        if len(reference) != len(mutant):
            raise ValueError("reference_sequence and sequence must have the same length.")
        if not 1 <= snv_position <= len(mutant):
            raise ValueError(f"snv_position must be between 1 and {len(mutant)}.")

    rows: list[dict[str, object]] = []
    for motif, pattern in _MOTIF_PATTERNS.items():
        for start, end, matched in _find_iupac_matches(mutant, pattern):
            overlaps_snv = snv_position is not None and start <= snv_position <= end
            rows.append(
                {
                    "motif": motif,
                    "start": start,
                    "end": end,
                    "matched_sequence": matched,
                    "overlaps_snv": overlaps_snv,
                    "effect": "not assessed" if reference is None else "preserved",
                }
            )

    if reference is not None and snv_position is not None:
        rows.extend(_created_or_destroyed_motif_rows(reference, mutant, snv_position, rows))

    columns = ["motif", "start", "end", "matched_sequence", "overlaps_snv", "effect"]
    return pd.DataFrame(rows, columns=columns).sort_values(
        ["start", "end", "motif"], kind="stable", ignore_index=True
    )


def _validate_pairing_matrix(matrix: np.ndarray, name: str) -> np.ndarray:
    """Return a validated floating-point square matrix."""
    array = np.asarray(matrix, dtype=float)
    if array.ndim != 2 or array.shape[0] != array.shape[1] or array.shape[0] == 0:
        raise ValueError(f"{name} must be a non-empty square N x N matrix.")
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must only contain finite numeric values.")
    return array


def _validate_probability_profile(profile: Sequence[float] | np.ndarray, name: str) -> np.ndarray:
    """Return a validated one-dimensional probability profile."""
    array = np.asarray(profile, dtype=float)
    if array.ndim != 1 or array.size == 0:
        raise ValueError(f"{name} must be a non-empty one-dimensional profile.")
    if not np.isfinite(array).all() or np.any((array < 0) | (array > 1)):
        raise ValueError(f"{name} must contain finite probabilities between 0 and 1.")
    return array


def _normalise_sequence(sequence: str, name: str) -> str:
    """Uppercase an RNA/DNA sequence and reject unsupported bases."""
    normalised = sequence.upper().replace("T", "U").strip()
    if not normalised or any(base not in "ACGU" for base in normalised):
        raise ValueError(f"{name} must be a non-empty RNA/DNA sequence using A, C, G, U, or T.")
    return normalised


def _find_iupac_matches(sequence: str, pattern: str) -> list[tuple[int, int, str]]:
    """Find overlapping IUPAC motif matches without regex look-aheads."""
    allowed_bases = {"N": frozenset("ACGU"), "A": frozenset("A"), "C": frozenset("C"), "G": frozenset("G"), "U": frozenset("U")}
    length = len(pattern)
    matches: list[tuple[int, int, str]] = []
    for offset in range(len(sequence) - length + 1):
        fragment = sequence[offset : offset + length]
        if all(base in allowed_bases[code] for base, code in zip(fragment, pattern)):
            matches.append((offset + 1, offset + length, fragment))
    return matches


def _created_or_destroyed_motif_rows(
    reference: str,
    mutant: str,
    snv_position: int,
    mutant_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Classify motif gains/losses in motif windows that cover the SNV."""
    mutant_keys = {(str(row["motif"]), int(row["start"]), int(row["end"])) for row in mutant_rows}
    reference_matches: dict[tuple[str, int, int], str] = {}
    for motif, pattern in _MOTIF_PATTERNS.items():
        for start, end, matched in _find_iupac_matches(reference, pattern):
            if start <= snv_position <= end:
                reference_matches[(motif, start, end)] = matched

    effect_rows: list[dict[str, object]] = []
    for row in mutant_rows:
        key = (str(row["motif"]), int(row["start"]), int(row["end"]))
        if bool(row["overlaps_snv"]):
            row["effect"] = "preserved" if key in reference_matches else "created"
    for (motif, start, end), matched in reference_matches.items():
        if (motif, start, end) not in mutant_keys:
            effect_rows.append(
                {
                    "motif": motif,
                    "start": start,
                    "end": end,
                    "matched_sequence": matched,
                    "overlaps_snv": True,
                    "effect": "destroyed",
                }
            )
    return effect_rows
