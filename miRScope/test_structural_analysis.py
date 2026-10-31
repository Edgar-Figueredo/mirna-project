"""Regression tests for engine-independent structural analysis helpers."""

from __future__ import annotations

import unittest

import numpy as np

from mirnascope.services.structural_analysis import (
    annotate_motifs,
    compute_matrix_subtraction,
    plot_accessibility_profile,
    plot_differential_heatmap,
)


class StructuralAnalysisTests(unittest.TestCase):
    """Verify numerical conventions and motif effect classification."""

    def test_matrix_subtraction_preserves_signed_direction(self) -> None:
        wt = np.array([[0.0, 0.7], [0.7, 0.0]])
        mutant = np.array([[0.0, 0.2], [0.2, 0.0]])
        np.testing.assert_allclose(
            compute_matrix_subtraction(wt, mutant),
            np.array([[0.0, -0.5], [-0.5, 0.0]]),
        )

    def test_matrix_subtraction_rejects_unequal_shapes(self) -> None:
        with self.assertRaises(ValueError):
            compute_matrix_subtraction(np.eye(2), np.eye(3))

    def test_motif_annotation_detects_snv_destruction(self) -> None:
        annotations = annotate_motifs("AC", reference_sequence="UG", snv_position=1)
        destroyed = annotations[annotations["effect"] == "destroyed"]
        self.assertEqual(destroyed.iloc[0]["motif"], "UG basal")

    def test_plot_builders_return_figures(self) -> None:
        self.assertEqual(len(plot_differential_heatmap(np.eye(3)).data), 1)
        self.assertEqual(len(plot_accessibility_profile([0.2, 0.5], [0.3, 0.4]).data), 3)


if __name__ == "__main__":
    unittest.main()
