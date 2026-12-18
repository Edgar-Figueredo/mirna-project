# Scope Decisions — 2026-12-14 (following discussion with Peng Zhang)

This document records scientific-scope decisions communicated by Edgar on 2026-12-14, relayed
from discussion with the co-advisor, Peng Zhang. It supersedes the open "FASTQ vs. VCF scope"
question raised in [IMPLEMENTATION_ROADMAP.md](IMPLEMENTATION_ROADMAP.md) Step 6.2 and adds a new
requirement (independence from VEP-based filtering) that the earlier audit pass did not raise
because nothing in the current codebase does this — it is a forward-looking design commitment,
not a bug fix. Per the brief: these are confirmed decisions to build toward, not yet started.
**No implementation proceeds beyond the approved Step 0 housekeeping until Edgar reviews this
document.**

## 1. VCF-first architecture (confirmed scientific requirement)

**Decision**: miRScope's initial release takes VCF as its only input format. FASTQ processing,
alignment and variant calling are explicitly out of scope for the initial release; the
architecture must stay extensible for a future upstream stage, but none is built now.

**Required input support**: raw VCF, "slim" VCF, `.vcf.gz` (compressed), and indexed VCF
(`.tbi`/`.csi`).

| Requirement | Existing implementation | Status |
|---|---|---|
| Plain `.vcf` | `scripts/prepare_vcf_variants.py` reads it directly | **Already implemented — now validated against real data.** `--dry-run` against `VCF/DOGA.vcf` (81,094 records, single-sample) on 2026-12-14: 17 variants kept in 19 miRNA loci. |
| `.vcf.gz` (bgzip) | Same script sniffs the gzip magic bytes and opens with `gzip.open` | **Already implemented — now validated against real data.** `--dry-run` against `VCF/AGLM.vcf.gz` (529,935 records, single-sample, GATK-called) on 2026-12-14: 63 variants kept in 82 miRNA loci. |
| Indexed VCF (`.tbi`/`.csi`) | ✅ **Done, 2026-12-14.** `prepare_vcf_variants.py`'s `open_vcf_records()` uses `pysam.TabixFile.fetch()` for a true indexed region query when `--region` is given, the file is bgzipped, a `.tbi`/`.csi` sits beside it, and `pysam` is installed — otherwise it falls back unchanged to the original sequential scan. Validated against `VCF/AGLM.vcf.gz`+`.tbi`: indexed and sequential paths produce byte-identical output for the same region. `pysam` added as an *optional* dependency (requirements.txt, env/mirscope_conda.yml) — nothing breaks without it. | Done — see MISSING_COMPONENTS.md §1 for the full write-up, including why `TabixFile` was used instead of `VariantFile` (the latter silently reformats QUAL). |
| "Slim" VCF | **Still undefined in this codebase.** Edgar corrected an earlier statement — he does have real VCF/`.vcf.gz` data (see rows above, found in a new `VCF/` folder at the project root), just not anything labeled or described as "slim." | **Still an open question for the slim-specific format itself** (not an engineering gap for VCF/`.vcf.gz`/indexed-VCF support generally, which now has real test data). Before building anything slim-specific: get the actual definition, generation method and an example from Edgar/Peng. Do not guess. |

**New finding, 2026-12-14**: the real VCF files live in a new `VCF/` folder at the project root
(`AGLM.vcf.gz` + `.tbi`, `DOGA.vcf`, `DOGA.vcf.gz`) — single-patient, immunodeficiency-cohort
calls (one sample column each; `AGLM` called with GATK, `DOGA` with bcftools/samtools, based on
their INFO-field signatures). This is real, identifiable patient genetic data. **`VCF/` was not
covered by `.gitignore`** (only `data/raw/*` and `data/processed/*` were) — added immediately on
discovery, before anything else, so this data is never committed.

**Recommendation**: add explicit VCF-format detection and provenance recording as a first-class
step of the Engine's variant-ingestion stage (extending `prepare_vcf_variants.py`), including a
field-completeness report (which of GT/QUAL/DP/AF/INFO are present) so downstream modules can
tell, per run, what evidence is actually available — rather than assuming a fixed schema.

## 2. Independence from VEP-based filtering (confirmed scientific requirement)

**Decision**: miRScope must not use VEP (or any standard consequence/impact annotation) as a
gate for which variants it analyzes or prioritizes. MODIFIER-classified variants must not be
discarded; analysis must not be restricted to HIGH/MODERATE impact; conventional protein-coding
consequence categories must not be the primary selection criterion; VEP annotations must not be
assumed to adequately characterize a miRNA variant. VEP may be supported later as an optional,
non-exclusionary, complementary annotation source.

**Current state (checked directly for this update)**: **no script anywhere in `scripts/` or
`miRScope/` references VEP, imports a VEP output format, or filters by any VEP consequence/impact
category.** `prepare_vcf_variants.py` selects variants purely by genomic reach (within the
Drosha-anchored window or inside a miRBase stem-loop), with no annotation-based filter at all.
**This requirement is already satisfied by the existing pipeline design — this is a decision to
preserve going forward, not a gap to close.** The risk this decision heads off is specific to
Phase II/III: if a future contributor adds VEP annotation as a convenience (e.g. to cross-check
against ClinVar/gnomAD consequence calls), it must be wired in as an additional, optional evidence
column, never as an inclusion/exclusion filter upstream of the miRNA-specific annotation module.
This constraint should be written into the Engine's variant-ingestion module docstring once built,
so it isn't silently violated later by someone unfamiliar with this decision.

## 3. Independent miRNA annotation module (confirmed scientific requirement)

**Decision**: a dedicated module must evaluate variant coordinates against pri-miRNA, pre-miRNA,
mature sequence, 5p/3p arms, seed, loop, structural motifs, and flanking regions, independently of
VEP, with validated coordinate transforms and explicitly documented genome assembly/annotation
versions.

**Current state**: **this module already exists and is, per SCIENTIFIC_METHODOLOGY_AUDIT.md §2,
the best-engineered part of the project**: `scripts/mirna_coords.py` (coordinate library, 6
numbering systems) + `scripts/build_pri_mirna_loci.py` (Drosha-anchored pri/pre windows, arm/seed/
loop/flank regions via `mirscope_structure.WindowGeometry`) + `scripts/mirscope_structure.py`
(structural motif scores). Genome assembly (GRCh38/hg38) and annotation versions (GENCODE v49,
miRBase, MirGeneDB 3.0 with SHA-256-verified provenance) are documented, if not yet centralized
into one manifest (see MISSING_COMPONENTS.md §2). **No new module needs to be built; Phase II's
job here is to wrap this existing code as an Engine stage (PROPOSED_ARCHITECTURE.md §2), not write
it from scratch.** The one real open item is the mature-sequence/GFF coordinate offset in 10
miRNAs (SCIENTIFIC_METHODOLOGY_AUDIT.md §3), which should be resolved as part of this wrapping
work, not left as a standing inconsistency.

## 4. Scientific prioritization stays VEP-independent and evidence-based (reaffirms existing policy)

**Decision**: prioritization must use miRScope's own multilayer evidence (annotation, structure,
conservation, known-variant evidence, SNV saturation, functional metrics), never VEP impact as a
substitute, and must not introduce arbitrary weights or unsupported pathogenicity thresholds.

**Current state**: this matches the project's existing, already-audited policy
(SCIENTIFIC_METHODOLOGY_AUDIT.md §6, "no integrated score... explicitly descriptive"), with the
one confirmed exception already flagged in §7 of that document
(`analyze_variant_regions.py`'s binary ΔΔG threshold), which Step 1 of the roadmap already
proposes fixing. No new finding here beyond what the methodology audit already covers.

## 5. Single-cell small-RNA expression — explicit future research extension, not in the core

**Decision**: single-cell small-RNA expression analysis stays outside the initial miRScope core.
A future layer integrating independent expression datasets may be considered later, but only once
its scientific requirements and data availability are established — it is not to be implemented
now.

**Important distinction for the existing codebase**: this is **not** the same thing as the
DASHR2 bulk-tissue expression integration that already exists and is fully implemented
(`scripts/analyze_dashr_expression.py`, Layer 6 of EXISTING_PIPELINE_MAP.md, and the app's
Expression page). DASHR2 tissue-level expression stays in scope and in the core as it already is
today. The deferred item is specifically **single-cell** small-RNA expression, a different,
unstarted, and explicitly future-only data layer. `MISSING_COMPONENTS.md` should not list this as
a current gap to close — it is recorded here as a deliberately deferred extension.

## 6. Summary table (as requested: confirmed requirements vs. existing vs. missing vs. future)

| Item | Confirmed requirement | Exists today | Missing | Future extension (not now) |
|---|---|---|---|---|
| VCF (plain) input | Yes | Yes — validated against real data 2026-12-14 | — | — |
| VCF.gz input | Yes | Yes — validated against real data 2026-12-14 | — | — |
| Indexed VCF (.tbi/.csi) | Yes | Yes — built and validated 2026-12-14 against `VCF/AGLM.vcf.gz`+`.tbi` | — | — |
| "Slim" VCF support | Yes | Unknown (undefined) | Yes — needs definition + example from Edgar/Peng first (plain/gz VCF is no longer the blocker; the "slim" format specifically still is) | — |
| FASTQ/alignment/calling | No (explicitly out of scope) | No | N/A — not required for initial release | Extensibility point only |
| VEP-independent variant selection | Yes | Yes (already true) | — | — |
| VEP as optional complementary annotation | Permitted, never mandatory | No (not integrated at all) | Could be added later, strictly as optional | — |
| Independent miRNA annotation module | Yes | Yes, fully | Minor: mature/GFF offset fix | — |
| Non-arbitrary prioritization | Yes | Yes, with one fix pending (§7 of methodology audit) | — | — |
| Bulk tissue expression (DASHR2) | In scope, already core | Yes | — | — |
| Single-cell small-RNA expression | Not in initial scope | No | No (deliberately deferred) | Yes — scope and data availability TBD |

## 7. Consequence for IMPLEMENTATION_ROADMAP.md Step 6

Step 6.2 ("FASTQ entry point... needs an explicit scope conversation with Edgar") is now
**resolved**: FASTQ is out of scope for the initial release. What replaced that roadmap item is
now also done: (a) indexed-VCF (`.tbi`/`.csi`) reading was built and validated 2026-12-14 against
`VCF/AGLM.vcf.gz`+`.tbi`; (b) slim-VCF handling stays a documented interface placeholder, not
implemented, until Edgar/Peng supply the actual definition and an example — plain/`.vcf.gz`/
indexed VCF is confirmed available and working, so this is now specifically about the "slim"
variant of the format, not VCF input in general. Everything else in Step 6 (gnomAD null, MIS,
miRNA3D_pipeline integration) is unaffected by this decision and still stands as written.
