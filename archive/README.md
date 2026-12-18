# Archive

Retired scripts, kept for reference per the project's "never delete without authorization" rule,
moved out of `scripts/` so they are not mistaken for live pipeline code.

- `compare_variant_structure.py` (+ `.bak_20261001`): the predecessor to
  `scripts/run_variant_pairs.py`. Superseded 2026-10-04 when the project replaced its
  KL-divergence ("rel_entropy") metric with Jensen–Shannon divergence, specifically because the
  KL version's pseudocount made it dominated by numerical artifact (see
  `Master/Claude outputs/DECISIONES_fase1.md`, "Añadidas 2026-10-04"). Confirmed not imported or
  called by anything else in the repository as of 2026-12-14 (archived during the Phase I audit,
  per Edgar's approval of the audit's Step 0 housekeeping recommendations — see
  `audit/IMPLEMENTATION_ROADMAP.md` Step 0). It survives only as a docstring cross-reference in
  `scripts/build_pri_mirna_loci.py` ("the coordinate to give compare_variant_structure.py"), which
  was left unchanged.

- `analyze_targetscan_tiers.py`: standalone "TargetScan conservation category vs. confidence
  tier" analysis (chi-square test + 3 figures). Archived 2026-12-18 per Edgar's approval, because
  its entire logic — same input columns, same tier-derivation formula, same chi-square test, same
  three figure types — was independently re-implemented as STEP 2 of
  `scripts/build_functional_table.py`, which also runs as part of `run_all.py`'s `targets` stage.
  Both scripts wrote `data/processed/targetscan/ts_tier_match.tsv` (not the figures, which used
  different filenames and so coexisted harmlessly); whichever ran more recently silently
  overwrote the other's copy with no warning, and the two most recent runs on disk actually used
  different (one newer, one older) versions of `data/processed/mimat_crossref.tsv`, so they
  weren't even reproducing the same numbers. Not a scientific fork — the two analyses are
  identical in method — purely redundant engineering that risked silent divergence as the
  crossref format evolves. `build_functional_table.py`'s STEP 2 is kept as the one canonical
  implementation: it already runs automatically alongside the rest of the target-integration
  pipeline it shares input data with, and it guards gracefully (prints a warning and continues)
  if the TargetScan input file is missing, which the standalone script did not. See
  `audit/MISSING_COMPONENTS.md` §1 and `audit/IMPLEMENTATION_ROADMAP.md` Step 0 for the full
  write-up. Not imported or called by anything else — confirmed by grep before archiving; the
  only remaining reference is a docstring cross-mention inside `build_functional_table.py`
  itself ("combines integrate_targets · analyze_targetscan_tiers · functional annotation"), left
  unchanged as a historical note.
