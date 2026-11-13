# Targets module

The Targets page explores, compares, analyses and exports predicted
miRNA–mRNA interactions. It supports one mature miRNA (the focus miRNA) or a
set of up to 12 mature miRNAs.

## Diagnosis of the resources

| Resource | Content | Version / provenance | Limits |
|---|---|---|---|
| DB table `target` | Top **20** genes per mature arm and source; score and CLIP flag stored **per arm** | `build_functional_table.py` (TOP_N_TARGETS = 20) | Truncated, so it is **not used** by this module |
| `data/3UTR/hsa_ts_target_centric_MANE_overlap.csv` | 199,701 TargetScan sites on MANE 3′UTRs; 163,896 miRNA–gene pairs; 321 mature miRNAs; 11,144 genes. Fields: Ensembl gene ID, symbol, transcript, site type, context++, weighted context++, P_CT, aggregate P_CT, family conservation | TargetScanHuman; `pred_KD` and `pred_occ` columns indicate **release 8.0**. The release file is not recorded. | **Conserved families only** (158,280 broadly conserved and 41,421 conserved-in-mammals sites) |
| `data/raw/miRDB_v6.0_prediction_result.txt.gz` | 3,375,741 human pairs, 2,656 miRNAs, scores 50–100, RefSeq transcripts | miRDB v6.0 | The RefSeq→symbol cache maps 18,098 of 40,185 transcripts (**65 %** of pairs). Unmapped pairs are not shown. |
| `data/3UTR/hsa_ts_mirna_sites_MANE_overlap_CLIP.bed` | 38,330 TargetScan sites overlapping a CLIP peak (32,208 miRNA–gene pairs) | CLIP dataset **not recorded** | Binding evidence for a site, not functional validation |
| `data/processed/targets/gene_annotations_cache.json` | MyGene.info: Entrez ID, name, GO BP/MF/CC, KEGG, Reactome | Cache built for genes that appeared in a top-20 list | Covers **63 %** of the prediction universe and is biased toward frequently targeted genes |
| Experimentally validated interactions | — | — | **Not available** (e.g. miRTarBase is not integrated) |
| mRNA expression by tissue | — | — | **Not available** (e.g. GTEx v8 is not integrated) |
| 3′UTR sequences | — | — | **Not available**, so new sites for a mutant seed cannot be searched |

All files are read-only. There is no schema change and no database write.

### Identifiers

| Entity | Identifier and source |
|---|---|
| Mature miRNAs | `mimat_id` (miRBase). TargetScan carries `MIMAT_accession`; miRDB names are matched to `mature_arm.mirbase_name` (all 2,656 match). |
| Genes | HGNC symbol (as given by each source) as the join key. Ensembl gene IDs come from TargetScan and Entrez IDs from the MyGene.info cache. |
| Precursors and arms | Linked through `locus_arm` as in the rest of the app. |

## Evidence vocabulary

The three levels are never used as synonyms.

| Level | Definition |
|---|---|
| **Predicted target** | Predicted by TargetScan and/or miRDB. |
| **Binding-site support** | A TargetScan site of the pair overlaps a CLIP peak. This is experimental evidence of binding, not proof of regulation. |
| **Validated interaction** | Functional validation. It is "not available" for every pair, because no such resource is integrated. |

## Sections and methods

| Section | Content | Method notes |
|---|---|---|
| Overview | Predicted, shared, TargetScan-only, miRDB-only, binding-site support, validated (n/a), annotated genes, associated KEGG + Reactome pathways, score distributions | Each source's scores are shown on its own scale |
| Prediction | UpSet of TargetScan vs miRDB; score comparison; ranked table with search, multi-select and gene details | Scores have different meanings, so they are compared as **within-miRNA percentile ranks** (Spearman ρ shown), never raw |
| Comparison & convergence | Jaccard heatmap, miRNA grouping, UpSet across miRNAs, convergent targets (hubs) with both-source and CLIP counts | Grouping uses average linkage on 1 − Jaccard. Predicted convergence is not demonstrated co-regulation. |
| Enrichment / Pathways | GO BP/MF/CC, KEGG and Reactome; dot plot, bar plot, gene–concept network; pathway × miRNA coverage table | See below |
| Network | Bipartite miRNA–gene network; edge style by evidence; zoom, pan, search, click to highlight; GraphML, edges and nodes export | Force layout (Fruchterman–Reingold, fixed seed) per connected component, or bipartite columns. Top N genes per miRNA, ranked by sources, then binding-site support, then the best within-miRNA percentile. |
| Prioritization | Weighted components with adjustable weights and optional pathways of interest; stacked component bars | See below |
| Evidence | Evidence levels per miRNA; table of CLIP-supported pairs | — |
| Expression & variants | DASHR miRNA expression context; mRNA resource needed; seed-variant canonical-site analysis | See below |
| Export | Filtered or complete tables (CSV/XLSX), gene lists | Every export carries module, view, date, miRNAs, source versions and paths, filters, evidence vocabulary and identifiers |

### Enrichment

- **Test.** One-sided hypergeometric over-representation test, with
  Benjamini–Hochberg FDR over all tested terms.
- **Background.** TargetScan genes, TargetScan ∪ miRDB genes, or a custom list,
  always intersected with the genes annotated in the chosen ontology. The query
  genes are restricted to the same universe.
- **Term size.** Configurable; 5–500 by default.
- **Statistics shown:** k, K, n, N, gene ratio, background ratio, fold, p-value
  and FDR.
- **Status: provisional.** The annotation cache is partial and biased, and the
  page says so with its coverage. Running the annotation script below removes
  this caveat. Tests check the hypergeometric p-values against exact
  combinatorics and the BH adjustment against its definition.

### Prioritization

```
priority = Σ wᵢ·cᵢ / Σ wᵢ
```

The index lies in [0, 1]. It is a relative ranking, **not a probability**.

| Component | Value |
|---|---|
| TargetScan strength | Within-miRNA percentile of cumulative weighted context++ |
| miRDB strength | Within-miRNA percentile of the miRDB score |
| Binding | CLIP site present (0/1) |
| Conservation | TargetScan aggregate P_CT |
| Context | Gene in a chosen pathway (0/1) |

There is no separate "number of sources" term: agreement between algorithms is
already reflected by the two per-source strengths, so counting it again would
double-count the same predictions.

### Variant preparation

- **Mapping.** Curated variants of the precursor are mapped onto the mature
  miRNA, with alleles in RNA orientation.
- **Site types after a substitution.** The expected canonical TargetScan site
  type follows from the site definitions:
  - 8mer and 7mer-m8 need pairing at positions 2–8.
  - 7mer-1a needs pairing at positions 2–7.
  - A substitution at position 8 turns an 8mer into a 7mer-1a.
  - A substitution outside positions 2–8 leaves canonical sites unchanged.
- **Interpretation.** This is a computational expectation, not evidence that
  targeting changes.
- **Gained targets.** Not computed, because that needs 3′UTR sequences.
- **WT vs MT.** `analysis.site_after_variant`, `seed_variant_impact` and
  `pair_diff`-style comparisons are the hooks for the planned WT-vs-MT view.

### Expression integration

- The miRNA side uses DASHR, through the Expression module.
- The mRNA side would need, for example, GTEx v8 gene median TPM, joined on the
  Ensembl IDs that TargetScan already provides, plus a curated mapping from
  GTEx tissues to DASHR tissues.
- `analysis.mrna_expression_available()` gates the view.
- An inverse correlation would not demonstrate regulation.

## Completing the annotation (not run)

`scripts/fetch_target_annotations.py` queries MyGene.info for:
- all 11,144 TargetScan genes, plus the genes mapped from miRDB;
- all 40,185 miRDB RefSeq IDs.

That is 53 requests in total. The script writes **new** files:
- `gene_annotations_universe.json`
- `refseq_symbol_universe.json`

Each file carries a `_meta` entry with the query date. The app uses these files
automatically when they exist. Run `--dry-run` first. To undo, delete the two
files.

## Performance

| Operation | Time / size |
|---|---|
| First load, cached for the server's lifetime | About 6 s; 1.22 M pairs, about 270 MB |
| Each section | Typically 0.2–1 s |
| Enrichment results | Cached per (query, universe, ontology, size range) |

## Code

| File | Role |
|---|---|
| `mirscope/targets/sources.py` | Read-only loaders, versions, coverage |
| `mirscope/targets/analysis.py` | Pairs, overlaps, Jaccard, hubs, prioritization, enrichment, seed rules, expression gate |
| `mirscope/targets/network.py` | Graph, layout, interactive viewer, GraphML |
| `mirscope/targets/charts.py` | Altair charts |
| `app_pages/targets.py` | UI |
| `tests/test_targets.py` | Exact statistics, set logic, seed rules, prioritization, and agreement with the original TargetScan and miRDB files |
