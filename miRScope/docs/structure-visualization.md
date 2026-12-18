# Precursor structure visualization

The Structure view draws each pre-miRNA secondary structure from a layout
stored in `data/mirscope.db`. This document says what was added, what was not
changed, how to regenerate it, and its limits.

## What changes, and what does not

Three operations are kept apart:

| Operation | Changed here? | Source |
|---|---|---|
| Graphical layout (x, y of each nucleotide) | **Yes**, this is the only thing computed | `scripts/build_structure_layouts.py` |
| Prediction algorithm (RNAfold MFE) | No | `scripts/run_rnafold.py`, `RNA.fold(seq)` |
| RNAfold parameters | No | ViennaRNA 2.7.2 defaults |

Base pairs, sequence and numbering are read as they are from
`structure.dot_bracket` and `mirna_locus.sequence`. Nothing is refolded, and the
layout table stores no pairs. The drawing derives pairs from the dot-bracket
every time.

## Layouts

- **`ladder`**, used for the 1734 single-hairpin precursors. These are
  structures in which every `(` comes before every `)` once the dots are
  removed: the outermost pair encloses every pair and there is no multiloop.
  - Pairs are horizontal rungs.
  - Bulges and internal loops bow outward. The gap between rungs grows until no
    loop nucleotide overhangs its rungs.
  - The apical loop is an arc above the closing pair. Its radius is solved so
    that each backbone step along the arc equals the standard step. The arc runs
    from the angle of nucleotide *i* to the angle of nucleotide *j*, so the last
    loop nucleotide cannot land on the closing nucleotide.
  - The 5′ and 3′ tails diverge downward.
  - The app turns the stored vertical ladder 90° so the stem reads left to right,
    with the 5′ strand on top.
- **`vienna_puzzler`**, used for the 57 branched precursors. Coordinates come
  from RNApuzzler in ViennaRNA 2.7.2.
  - The Python API does not expose RNApuzzler directly. Its coordinates are
    obtained by setting `RNA.cvar.rna_plot_type = RNA.PLOT_TYPE_PUZZLER` and
    calling `RNA.get_xy_coordinates(structure)`.
  - Version 2.7.2 offers the simple, naview, circular, turtle and puzzler
    layouts. RNApuzzler is used because it is designed to avoid overlaps.
  - The coordinates are only scaled uniformly.

Every layout is checked so that no two nucleotide centres are closer than 16
units. Circles are drawn with radius 9, and the backbone step is 20 units.
Failures are printed by the build script and stored in `min_nt_distance`. With
the current data there are none: the minimum is 16.16.

## Regions, seeds and cut sites

Positions are 0-based in storage and 1-based in the app. They are computed from
genomic coordinates and take the strand into account:

- On the + strand, index = pos − start.
- On the − strand, index = end − pos.

The values stored for each precursor are:

- **Structure region of each nucleotide.** One of stem, apical loop (hairpin
  loop when branched), bulge, internal loop, multiloop, or unpaired end.
- **Arm.** 5p or 3p, from `locus_arm.arm_start` and `arm_end`. Arms labelled
  `unknown` and loci without arms get `null`, meaning not evaluable. They are
  never imputed.
- **Seed.** Positions 2–8 of every mature with coordinates.
- **Flank.** Nucleotides outside the two Drosha cuts.
- **Cut sites.** Stored as "cut after index k":
  - Drosha 5′: before the first nucleotide of 5p.
  - Dicer 5p: after the last nucleotide of 5p.
  - Dicer 3p: before the first nucleotide of 3p.
  - Drosha 3′: after the last nucleotide of 3p.
- **Mature placement.** `sequence[arm]` is compared with
  `mature_arm.sequence`. The result is recorded in `arm_offsets_json` and never
  corrected:

  | Status | Meaning |
  |---|---|
  | `exact` | The annotated sequence matches the GFF3 coordinates. |
  | `shifted` | The annotated sequence starts elsewhere. `offset` = found start − GFF3 start. Examples: miR-3622b-3p −7, miR-412-3p +2, miR-499b-3p +1. |
  | `length_mismatch` | Same start, different length. |
  | `not_found` | The annotated sequence does not occur in the precursor. |
  | `no_sequence` | The mature has no annotated sequence. |
  | `out_of_range` | The GFF3 coordinates fall outside the precursor. |

Curated variants are drawn on the precursor with their alleles in RNA
orientation. On the − strand the alleles are complemented. For example, MIR96
chr7:129774756 G>T is shown as C>A at position 14.

## Viewer

The Structure page draws the stored layout in an isolated viewer (`st.iframe`),
so its styles and scripts cannot affect the rest of the app.

- **Background.** On screen the SVG is transparent and sits on the app canvas.
  There is no white rectangle in the SVG, the viewer document or the page.
  Exports are a separate SVG with a white background, header and legend.
- **Size.** The drawing area takes its height from the structure's aspect ratio,
  capped by the page. Short, wide precursors leave no empty band, long ones are
  never clipped, and small ones are not enlarged beyond 2.4 px per layout unit.
- **Colour, Region mode.** Each nucleotide's fill shows its structural element:
  stem, terminal loop, internal loop, bulge, multiloop or unpaired end.
  Translucent ribbons mark the 5p and 3p mature arms, and amber marks the seed.
  Pairs differ by colour and by stroke: G–C is thick navy, A–U is medium blue
  and G·U is dotted violet. All colours are the `--struct-*` tokens in
  `tokens.css`.
- **Labels.** Cut-site arrows, numbering, 5′/3′ ends and variant labels are
  placed so that they never overlap a nucleotide. A test checks this for all
  1791 precursors.
- **Interaction.**
  - Drag to pan.
  - Ctrl/⌘ + wheel or the − and + buttons to zoom.
  - Fit, or double-click, to fit the view.
  - 1:1 for one layout unit per pixel.
  - Keys + − 0 and Esc.
- **Tooltips.** Hovering a nucleotide shows its position, base, structural
  element, arm, mature position and seed membership, its partner and pair type,
  nearby cut sites and variants.
- **Selection.** Clicking a nucleotide selects its element (stem helix or loop)
  and opens a card with positions, sequence, GC content, pair composition,
  closing pairs and seed content.
- **Highlight box.** Accepts positions and ranges such as `10-16, 42`.
- **Export menu.** SVG or PNG at 3×.
- **Side panel.** Thermodynamics (MFE, MFE/nt, shuffle z-score), composition
  (length, GC, paired fraction) and a structure summary whose colour dots match
  the drawing.

### Prepared for WT vs MT

- `StructureRecord.classify_position(k)` reports, for any position:
  - structural element
  - arm
  - seed membership
  - mature position
  - partner
  - flank
  - cut sites within 2 nt

  It answers "is this variant in a stem, loop, bulge, seed or processing
  site?".
- `StructureRecord.segments()` lists the stem helices and loops.
- In `render_svg`:
  - `pair_styles` restyles existing pairs, for example as lost.
  - `extra_pairs` draws pairs absent from the record, for example as gained.
  - `Annotation(kind="variant" | "delta_unpaired")` marks SNVs and ΔP(unpaired).
- `pair_diff()` computes the gained, lost and kept pairs.
  `render_comparison_svg()` is still a stub.

## Database tables (migration `20261031_structure_layouts`)

Only new tables are added. `structure` and every other existing table are not
altered.

- `fold_run`: tool, ViennaRNA version, parameters as JSON, input path and
  SHA-256, run date and notes.
  - The parameters were not recorded in `rnafold.log`. They are therefore
    declared as the ViennaRNA 2.7.2 defaults that `scripts/run_rnafold.py` uses
    through `RNA.fold(seq)`, with the values read from `RNA.md()`.
  - `run_date` is the modification time of `mirna_rnafold.tsv`.
- `structure_fold_run`: links each `mi_id` to its fold run. A row is written
  only when the sequence, dot-bracket and MFE match the FASTA and the raw RNAfold
  output. All 1791 match.
- `structure_layout`: one row per `mi_id`. It holds `layout_type`,
  `renderer_version`, `coords_json`, `regions_json`, `cut_sites_json`,
  `arm_offsets_json`, `min_nt_distance` and `created_at`.
- One `data_source` row named `structure_layout`.

No SVG is stored. The app draws it from the coordinates.

## Regenerate

From the repository root:

```bash
# 1. Byte-identical backup, then verify it
cp -p data/mirscope.db data/mirscope.db.bak_$(date +%Y%m%d)_pre_layouts
shasum -a 256 data/mirscope.db data/mirscope.db.bak_*_pre_layouts
sqlite3 data/mirscope.db.bak_*_pre_layouts "PRAGMA integrity_check;"

# 2. Dry run: validates, reports, rehearses up + down on an in-memory copy, writes nothing
miRNA_env/bin/python scripts/build_structure_layouts.py --dry-run

# 3. Real run: refuses unless the backup is byte-identical and passes integrity_check
miRNA_env/bin/python scripts/build_structure_layouts.py --backup data/mirscope.db.bak_YYYYMMDD_pre_layouts
```

The real run writes in a single transaction. Before committing, it checks that
the row count and checksum of every existing table are unchanged, and it rolls
back otherwise.

Undo the migration with:

```bash
sqlite3 data/mirscope.db < scripts/migrations/20261031_structure_layouts.down.sql
```

To rebuild after a change, run the DOWN migration and then the steps above. The
script refuses to run while the new tables exist.

## Tests

```bash
cd miRScope
./.venv-1/bin/python -m pytest
```

| Test file | What it checks |
|---|---|
| `tests/test_layout_algorithm.py` | Ladder geometry on synthetic structures, the 3-nt loop closure, region classification, minus-strand mapping, offsets, and that unknown arms are not imputed. |
| `tests/test_render_svg.py` | Pair typing, SVG nucleotides and pairs, the annotation interface, and that the WT-vs-MT view is a stub. |
| `tests/test_structure_layouts_db.py` | Skipped until the migration is applied. For all 1791 precursors: SVG letters equal the sequence, SVG pairs equal the dot-bracket pairs, every nucleotide has a finite coordinate, and the minimum distance holds. Also MIR96 seed UUGGCAC at positions 10–16, variant chr7:129774756 at position 14 (mature position 6), a branched case, a 3-nt loop, and existing tables identical to the pre-migration backup. |

`MIRSCOPE_DB` and `MIRSCOPE_DB_BACKUP` point the app and the tests at another
database, for example a scratch copy.

## Annotation interface

`mirscope.structure.render_svg.Annotation(pos, kind, value, label)` draws on top
of a nucleotide. The `kind` is one of:

| kind | Drawn as | value |
|---|---|---|
| `variant` | Red ring with a label | Allele text |
| `delta_unpaired` | Diverging colour ring | ΔP(unpaired) in [−1, 1] |
| `motif` | Dashed amber ring | Optional text |
| `rbp` | Purple square | Optional text |
| `cut` | Short tick, for example cut sites ±2 nt | Optional text |

The WT-vs-MT side-by-side view is prepared but not implemented. `pair_diff()`
returns the gained, lost and kept pairs, and `render_comparison_svg()` raises
`NotImplementedError`. A mutant structure is a different folding and must be
labelled as such.

## Limitations

- **Short flanks.** miRBase stem-loops carry only short flanks. MIR96 has 8 nt
  at 5′ and 5 nt at 3′. The basal junction and the full lower stem cannot be
  shown. Showing them needs the pri30 and pri60 windows used in the variant
  analysis. Those are a different folding and must be labelled as one.
- **Names without a locus.** 61 RNAfold or SVG names have no locus in the
  database. Separately, 67 loci have no GENCODE name and no structure. Neither
  group is drawn.
- **Duplicated FASTA records.** MIR3690 and MIR6089 are duplicated in the FASTA,
  so their historical SVG was overwritten. Neither has a locus in the database,
  so neither is drawn.
- **MIR320 family.** In 8 loci the folded sequence came from GENCODE and its
  length differs from the miRBase locus. Arms, seeds and cuts are marked not
  evaluable there.
- **Partial arm and cut coverage.** Many matures are labelled `unknown`, so arm
  colours and cut sites appear only where both arms are labelled: 951 loci have
  all four cuts.
- **Historical SVGs.** The SVGs in `data/processed/rnafold/svg/` are kept
  untouched as an archive. The app does not use them.
