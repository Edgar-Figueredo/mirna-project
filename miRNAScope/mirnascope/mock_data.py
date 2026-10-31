"""Demonstration data only; replace with normalized pipeline results."""

from __future__ import annotations

import numpy as np
import pandas as pd
from typing import TypedDict

from mirnascope.services.structural_analysis import compute_matrix_subtraction


class StructuralDemo(TypedDict):
    """Contract used by the prototype until pipeline output is available."""

    wt_matrix: np.ndarray
    mut_matrix: np.ndarray
    contact_delta: np.ndarray
    wt_unpaired: np.ndarray
    mut_unpaired: np.ndarray
    wt_sequence: str
    mutant_sequence: str
    snv_position: int


def variants() -> pd.DataFrame:
    return pd.DataFrame(
        [
            ["hsa-miR-21-5p", "chr17:59841234", "A>G", "Stem", 2.18, -31.4, "High", "UG"],
            ["hsa-miR-155-5p", "chr21:25573912", "C>T", "Seed", 1.76, -28.7, "High", "Dicer site"],
            ["hsa-miR-146a-5p", "chr5:160485472", "G>A", "Loop", 1.24, -24.1, "High", "UGU"],
            ["hsa-miR-34a-5p", "chr1:9151678", "T>C", "Stem", 0.91, -29.9, "Moderate", "CNNC"],
            ["hsa-miR-16-5p", "chr13:50048926", "G>C", "Stem", -0.72, -26.4, "Moderate", "—"],
            ["hsa-let-7a-5p", "chr9:94175950", "A>T", "Loop", 0.63, -25.8, "Moderate", "Drosha site"],
            ["hsa-miR-10b-5p", "chr2:176150403", "C>G", "Flank", -0.34, -21.8, "Low", "—"],
            ["hsa-miR-122-5p", "chr18:56118333", "T>A", "Stem", 0.27, -27.0, "Low", "UG"],
        ],
        columns=["miRNA", "Genomic position", "SNV", "Region", "ΔΔG (kcal/mol)", "Mutant MFE", "Impact", "Motif / site"],
    )


def contact_delta(size: int = 30) -> np.ndarray:
    """Return a demo signed contact map; not an RNAfold calculation."""
    rng = np.random.default_rng(28)
    matrix = rng.normal(0, 0.06, (size, size))
    for index in range(5, 24):
        matrix[index, size - index - 1] += 0.38 * np.exp(-((index - 14) ** 2) / 45)
    return (matrix + matrix.T) / 2


def structural_demo() -> StructuralDemo:
    """Return deterministic UI-only data in the same shape as pipeline output."""
    size = 60
    rng = np.random.default_rng(28)
    wt_matrix = rng.uniform(0.0, 0.035, (size, size))
    wt_matrix = (wt_matrix + wt_matrix.T) / 2
    np.fill_diagonal(wt_matrix, 0.0)
    delta = contact_delta(size)
    mut_matrix = np.clip(wt_matrix + delta, 0.0, 1.0)
    np.fill_diagonal(mut_matrix, 0.0)

    positions = np.arange(1, size + 1)
    wt_unpaired = np.clip(
        0.12 + 0.75 * np.exp(-((positions - 31) ** 2) / 92) + 0.06 * np.sin(positions / 3),
        0.0,
        1.0,
    )
    mut_unpaired = np.clip(
        wt_unpaired + 0.26 * np.exp(-((positions - 24) ** 2) / 14) - 0.08 * np.exp(-((positions - 40) ** 2) / 18),
        0.0,
        1.0,
    )
    wt_sequence = "AUGCACUGAGUCAGUGAUGCACUGAGUCAGUGAUGCACUGAGUCAGUGAUGCACUGAGUC"
    mutant_sequence = f"{wt_sequence[:23]}G{wt_sequence[24:]}"
    return {
        "wt_matrix": wt_matrix,
        "mut_matrix": mut_matrix,
        "contact_delta": compute_matrix_subtraction(wt_matrix, mut_matrix),
        "wt_unpaired": wt_unpaired,
        "mut_unpaired": mut_unpaired,
        "wt_sequence": wt_sequence,
        "mutant_sequence": mutant_sequence,
        "snv_position": 24,
    }
