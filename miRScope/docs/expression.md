# Expression module

The Expression page explores the DASHR 2.0 tissue expression of each
precursor's mature miRNAs. You can view one precursor, compare miRNAs, start
from a tissue, and download the data.

## What the values are

| Field | Meaning | Source |
|---|---|---|
| peak RPM | DASHR `peakRPM`: "Expression (reads per million)" of one sncRNA locus in **one sample**. It is not a tissue average. | DASHR 2.0 loci table readme (`peaks_export_readme.txt`) |
| DASHR tissue specificity score | DASHR `tissueSpecificity`, per locus and sample. DASHR gives **no formula or direction**. | same |
| Conservation | DASHR `consMean0`: "evolutionary conservation of sncRNA loci (phastCons)", per locus, 0–1 | same |

### Lineage

`data/expression/dashr_loci_hg38.csv` (DASHR) →
`scripts/analyze_dashr_expression.py` →
`data/processed/expression/dashr_mirna_expression.tsv` →
`scripts/build_database.py` → `data/mirscope.db`, table `expression`.

The page reads the database. It also reads the two files above, without
modifying them, to recover provenance.

## Findings from the data check

- **Several values per tissue.** DASHR has 42 samples across 32 tissues, and 9
  tissues have 2–3 samples (for example `liver1/2/3`). The integration step kept
  only the tissue word, and 85 mature miRNAs come from more than one DASHR locus.
  So (mature, tissue) is not unique: 5,105 extra records.
  - Every tissue value shown is an explicit **aggregate**: maximum by default,
    or median.
  - Tooltips and tables give the number of records behind each value.
  - The DASHR sample and locus of each record are recovered from the raw table
    on (mature name, tissue, peak RPM). This works for 19,065 of 19,234 records.
- **Arm not resolved by DASHR.** 169 records belong to DASHR class
  `mir-5p3pno`, meaning DASHR could not tell 5p from 3p. The integration step
  gave them a mature arm by genomic coordinate.
  - They are flagged `arm_unresolved` and excluded by default; a toggle
    includes them.
  - With them excluded, every (mature, tissue) maximum equals the integrated
    table exactly. A test checks this.
- **No zeros in the data.** DASHR lists detected peaks only. A tissue without a
  record is shown in grey as *no DASHR record*. It is NaN in matrices and empty
  in exports, never 0.
- **Not loaded.** 2,813 precursor-level records (`mir-5p3pno`, matched by
  coordinate) are not in the database.
- **Tissue code `cd`.** It is the sample `cd4plustcell1` (CD4⁺ T cells). The
  integration regex stopped at the digit 4.

## Views

| View | What it shows | Method |
|---|---|---|
| Profile | Horizontal bars per tissue and mature arm, sorted by expression | Aggregate per tissue. Log bars start at the decade below the minimum value, never at 0. |
| Heatmap | mature × tissue for one or more precursors, with arms of one precursor adjacent. Click a row to open its profile. | Colour = log2(peak RPM + 1). Grey = no record. Downloads keep the original values. |
| 5p vs 3p | Scatter of the two arms per tissue, with a y = x line and counts of tissues where one arm is ≥ 2× higher | Only tissues where both arms have a record. Tissues with a single arm are listed. A difference in abundance is not evidence of arm selection. |
| Relative expression | Each tissue's share of a miRNA's summed peak RPM, ranked | share = value_t ÷ Σ values over tissues with a record. This is relative expression, not specificity. DASHR's own score is listed but not used. τ is not computed, because it would treat missing tissues as zeros. |
| Distribution | Box plot plus one point per tissue, for each arm | log2(peak RPM + 1) |
| Compare miRNAs | 2–25 precursors: heatmap, bars, wide table, and tissues shared by all | Same aggregate and unit for every miRNA. All values come from DASHR, so no sources are mixed. |
| By tissue | Top miRNAs of 1–6 tissues, and miRNAs shared by all of them. Selecting a row opens that miRNA's profile. | Same aggregate |
| Clustering | Clustered heatmap with a row dendrogram | Average linkage (UPGMA), distance = 1 − Pearson r on log2(peak RPM + 1). Complete cases only: tissues covered by ≥ x % of candidates, then miRNAs with a record in all of them. No imputation. Colour is the row z-score (pattern) or log2 (level). Implemented in numpy. |
| Data | Every record behind the page, with its DASHR sample, locus, score, conservation and `arm_unresolved` flag | Original values |

**Controls.** Arm (both, 5p, 3p), scale (log or linear), tissue value (maximum
or median), tissue search, minimum peak RPM, arm-unresolved toggle and reset.
Values below the threshold are filtered, not zeroed. The selections are kept
for the session.

## Downloads

Every view offers a CSV and an Excel file. The full table of all 19,234 records
can be downloaded regardless of filters.

**Metadata.** The CSV starts with `# key: value` lines and the Excel file has a
`metadata` sheet. Both record:
- source and source files
- export time (UTC)
- view
- miRNA identifiers and tissues
- unit
- aggregation
- transformation
- active filters
- the meaning of empty cells

**Values.** Exports always contain the original peak RPM. A transformed sheet,
such as the heatmap's `log2_rpm_plus_1`, is named as one and listed under
"transformation".

**Chart images.** Each chart's ⋯ menu exports SVG or PNG.

## Code

| File | Role |
|---|---|
| `mirscope/expression.py` | Data access, aggregation, shares, arm comparison, clustering, export |
| `mirscope/expression_charts.py` | Altair charts, coloured with the design tokens |
| `app_pages/expression.py` | Controls, views and downloads |
| `tests/test_expression.py` | Values against the DASHR tables, absent ≠ 0, maths, clustering, export metadata |

There are no schema changes and no writes to the database. The only new
dependency is `openpyxl`, for the Excel export.
