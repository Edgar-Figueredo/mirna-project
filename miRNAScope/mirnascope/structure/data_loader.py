"""Data loading module for miRScope — reads TSVs and caches in memory."""

from __future__ import annotations

import pandas as pd
from pathlib import Path
from typing import Optional
import logging

logger = logging.getLogger(__name__)

# Repo-level processed data, resolved from this file rather than the working
# directory: miRNAScope/mirnascope/structure/ -> <repo>/data/processed
DEFAULT_DATA_ROOT = Path(__file__).resolve().parents[3] / "data" / "processed"


class miRNADataCache:
    """Loads and caches miRNA structure and metadata from TSVs."""

    def __init__(self, data_root: Path | str = DEFAULT_DATA_ROOT):
        self.data_root = Path(data_root)
        self._rnafold_df: Optional[pd.DataFrame] = None
        self._master_table_df: Optional[pd.DataFrame] = None
        self._expression_df: Optional[pd.DataFrame] = None

    def load_rnafold(self) -> pd.DataFrame:
        """Load precomputed RNAfold structures (1,852 precursors)."""
        if self._rnafold_df is None:
            path = self.data_root / "rnafold" / "rnafold_summary.tsv"
            logger.info(f"Loading rnafold from {path}")
            self._rnafold_df = pd.read_csv(path, sep="\t")
            # Ensure essential columns
            required = {"name", "length", "sequence", "structure", "delta_G", "confidence_tier"}
            if not required.issubset(self._rnafold_df.columns):
                missing = required - set(self._rnafold_df.columns)
                raise ValueError(f"rnafold_summary.tsv missing columns: {missing}")
        return self._rnafold_df

    def load_master_table(self) -> pd.DataFrame:
        """Load arm-level metadata (2,656 mature arms)."""
        if self._master_table_df is None:
            path = self.data_root / "master_table_arm_level.tsv"
            logger.info(f"Loading master table from {path}")
            self._master_table_df = pd.read_csv(path, sep="\t")
            required = {"mirbase_name", "arm", "sequence", "seed_2_8", "chrom", "start", "end", "strand", "confidence_tier"}
            if not required.issubset(self._master_table_df.columns):
                missing = required - set(self._master_table_df.columns)
                raise ValueError(f"master_table_arm_level.tsv missing columns: {missing}")
        return self._master_table_df

    def load_expression(self) -> pd.DataFrame:
        """Load expression data (tissue RPM per miRNA)."""
        if self._expression_df is None:
            path = self.data_root / "expression" / "dashr_mirna_expression.tsv"
            logger.info(f"Loading expression from {path}")
            self._expression_df = pd.read_csv(path, sep="\t")
        return self._expression_df

    def get_precursor_by_name(self, name: str) -> dict | None:
        """Fetch a single precursor by name (e.g., 'MIR21')."""
        df = self.load_rnafold()
        row = df[df["name"] == name]
        if row.empty:
            return None
        r = row.iloc[0]
        return {
            "name": r["name"],
            "length": int(r["length"]),
            "sequence": r["sequence"],
            "structure": r["structure"],
            "delta_G": float(r["delta_G"]),
            "confidence_tier": r["confidence_tier"],
        }

    def get_mature_arms_by_precursor(self, precursor_name: str) -> list[dict]:
        """Find all mature arms (3p/5p) belonging to a precursor.

        Matches the precursor's gene symbol (e.g. 'MIR21', 'MIRLET7A1') exactly
        against the master table's `gencode_match` column. A substring match on
        mirbase_name would also pick up miR-210, miR-211, ... for 'MIR21'.
        Paralogs whose shared mature miRNA is assigned to another copy
        (e.g. MIR1-2) return an empty list.
        """
        df = self.load_master_table()
        matches = df[df["gencode_match"] == precursor_name]

        result = []
        for _, row in matches.iterrows():
            result.append({
                "mirbase_name": row["mirbase_name"],
                "arm": row["arm"],
                "sequence": row["sequence"],
                "seed_2_8": row["seed_2_8"],
                "chrom": row["chrom"],
                "start": int(row["start"]),
                "end": int(row["end"]),
                "strand": row["strand"],
                "confidence_tier": row["confidence_tier"],
            })
        return result

    def search_mirnas(self, query: str, limit: int = 20) -> list[str]:
        """Search for miRNA names by substring."""
        df = self.load_rnafold()
        matches = df[df["name"].str.contains(query, case=False, na=False)]["name"].unique()
        return sorted(matches)[:limit]
