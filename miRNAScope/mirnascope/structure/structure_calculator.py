"""Structure calculation module — computes coordinates and analysis using ViennaRNA."""

from __future__ import annotations

import numpy as np
from typing import NamedTuple
import logging

logger = logging.getLogger(__name__)

try:
    import RNA
    VIENNA_AVAILABLE = True
except ImportError:
    VIENNA_AVAILABLE = False
    logger.warning("ViennaRNA not available; structure calculations will use fallback mode.")


class StructureCoordinates(NamedTuple):
    """Computed XY coordinates and metadata for a structure."""
    nodes: list[dict]
    edges: list[dict]
    seed_region: tuple[int, int] | None
    ensemble_defect: float | None


class StructureCalculator:
    """Computes structure layouts and properties using ViennaRNA."""

    @staticmethod
    def compute_layout(sequence: str, structure: str, seed_sequence: str | None = None) -> StructureCoordinates:
        """Compute XY coordinates for an RNA secondary structure."""
        if not VIENNA_AVAILABLE:
            logger.warning("Using fallback layout (no ViennaRNA); result will be synthetic.")
            return StructureCalculator._fallback_layout(sequence, structure, seed_sequence)

        return StructureCalculator._vienna_layout(sequence, structure, seed_sequence)

    @staticmethod
    def _vienna_layout(sequence: str, structure: str, seed_sequence: str | None) -> StructureCoordinates:
        """Compute layout using ViennaRNA naview."""
        try:
            coords_array = RNA.naview_xy_coordinates(structure)
        except Exception as e:
            logger.error(f"ViennaRNA naview failed: {e}; falling back to synthetic layout.")
            return StructureCalculator._fallback_layout(sequence, structure, seed_sequence)

        nodes, edges = StructureCalculator._parse_structure(sequence, structure, coords_array)

        seed_region = None
        if seed_sequence:
            try:
                pos = sequence.find(seed_sequence)
                if pos >= 0:
                    seed_region = (pos, pos + len(seed_sequence))
            except Exception as e:
                logger.debug(f"Seed search failed: {e}")

        return StructureCoordinates(
            nodes=nodes,
            edges=edges,
            seed_region=seed_region,
            ensemble_defect=None,
        )

    @staticmethod
    def _fallback_layout(sequence: str, structure: str, seed_sequence: str | None) -> StructureCoordinates:
        """Fallback: synthetic circular layout (no ViennaRNA)."""
        n = len(sequence)
        angle_step = 2 * np.pi / n

        nodes = []
        for i, nuc in enumerate(sequence):
            angle = i * angle_step
            x = 50 + 40 * np.cos(angle)
            y = 50 + 40 * np.sin(angle)
            nodes.append({
                "id": i,
                "label": nuc,
                "x": float(x),
                "y": float(y),
                "paired": False,
                "nucleotide_type": StructureCalculator._nucleotide_class(nuc),
            })

        edges = []
        stack = []

        for i, s in enumerate(structure):
            if s == "(":
                stack.append(i)
            elif s == ")":
                if stack:
                    j = stack.pop()
                    nodes[i]["paired"] = True
                    nodes[j]["paired"] = True
                    pair_type = StructureCalculator._pair_type(sequence[j], sequence[i])
                    edges.append({
                        "source": j,
                        "target": i,
                        "type": "basepair",
                        "pair_type": pair_type,
                    })
            if i > 0:
                edges.append({
                    "source": i - 1,
                    "target": i,
                    "type": "backbone",
                })

        for node in nodes:
            node["nucleotide_type"] = StructureCalculator._nucleotide_class(node["label"])

        seed_region = None
        if seed_sequence:
            pos = sequence.find(seed_sequence)
            if pos >= 0:
                seed_region = (pos, pos + len(seed_sequence))

        return StructureCoordinates(
            nodes=nodes,
            edges=edges,
            seed_region=seed_region,
            ensemble_defect=None,
        )

    @staticmethod
    def _parse_structure(
        sequence: str,
        structure: str,
        coords_array: list[tuple[float, float]],
    ) -> tuple[list[dict], list[dict]]:
        """Parse structure and coords into node/edge lists."""
        nodes = []
        for i, nuc in enumerate(sequence):
            x, y = coords_array[i] if i < len(coords_array) else (0, 0)
            nodes.append({
                "id": i,
                "label": nuc,
                "x": float(x),
                "y": float(y),
                "paired": False,
                "nucleotide_type": StructureCalculator._nucleotide_class(nuc),
            })

        edges = []
        stack = []

        for i, s in enumerate(structure):
            if s == "(":
                stack.append(i)
            elif s == ")":
                if stack:
                    j = stack.pop()
                    nodes[i]["paired"] = True
                    nodes[j]["paired"] = True
                    pair_type = StructureCalculator._pair_type(sequence[j], sequence[i])
                    edges.append({
                        "source": j,
                        "target": i,
                        "type": "basepair",
                        "pair_type": pair_type,
                    })
            if i > 0:
                edges.append({
                    "source": i - 1,
                    "target": i,
                    "type": "backbone",
                })

        return nodes, edges

    @staticmethod
    def _nucleotide_class(nuc: str) -> str:
        """Classify nucleotide for coloring."""
        n = nuc.upper()
        if n in ("A", "a"):
            return "A"
        elif n in ("U", "u"):
            return "U"
        elif n in ("G", "g"):
            return "G"
        elif n in ("C", "c"):
            return "C"
        return "N"

    @staticmethod
    def _pair_type(a: str, b: str) -> str:
        """Determine base-pair type (Watson-Crick or wobble)."""
        # Order-independent; T is read as U (precursor sequences are stored as DNA).
        pair = "".join(sorted([a.upper().replace("T", "U"), b.upper().replace("T", "U")]))
        if pair == "CG":
            return "GC"
        elif pair == "AU":
            return "AU"
        elif pair == "GU":
            return "GU"
        else:
            return "other"
