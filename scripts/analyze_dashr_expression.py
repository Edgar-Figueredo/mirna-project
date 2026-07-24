"""
analyze_dashr_expression.py
============================
Integrate DASHR2 tissue expression data with the miRNA confidence-tier
master table (Tier1 = GENCODE + miRBase + miRGeneDB, Tier2 = GENCODE + miRBase).

Question: How does expression level, tissue specificity and conservation
          relate to the confidence tier of a miRNA?

Inputs
------
  data/expression/dashr_loci_hg38.csv          — DASHR2 tissue expression loci
  data/processed/master_table_arm_level.tsv    — arm-level master table with confidence_tier
  data/processed/mirna_coordinates_unique.bed  — pre-miRNA locus coordinates (GENCODE names)

Outputs (data/processed/expression/)
-------
  dashr_mirna_expression.tsv        — integrated table
  fig1_rpm_by_tier.png              — boxplot of RPM by tier
  fig2_tissue_specificity_by_tier.png — tissue specificity distribution by tier
  fig3_top_tissues_tier1.png        — heatmap, top 20 Tier1 miRNAs x top 15 tissues
  fig4_conservation_vs_expression.png — consMean0 vs peakRPM scatter, colored by tier
  fig5_tissue_breadth.png           — number of tissues detected per miRNA, by tier
"""

import os, sys, re, subprocess, bisect

for pkg in ["pandas", "seaborn", "matplotlib", "numpy"]:
    try:
        __import__(pkg)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "--quiet"])

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE     = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPR_DIR = os.path.join(BASE, "data/expression")
PROC     = os.path.join(BASE, "data/processed")
OUT_DIR  = os.path.join(PROC, "expression")
os.makedirs(OUT_DIR, exist_ok=True)

DASHR_CSV    = os.path.join(EXPR_DIR, "dashr_loci_hg38.csv")
MASTER_TSV   = os.path.join(PROC, "master_table_arm_level.tsv")
BED_FILE     = os.path.join(PROC, "mirna_coordinates_unique.bed")

COORD_TOL = 2  # bp tolerance for genomic coordinate matching

# ── Style ─────────────────────────────────────────────────────────────────────
GREEN   = "#1A6B3A"   # Tier1
TEAL    = "#1A8C9C"   # Tier2
CORAL   = "#C0504D"   # Tier3
OFFWHITE = "#F4F8FB"
NAVY    = "#1B3A5C"

TIER_COLORS = {"Tier1": GREEN, "Tier2": TEAL, "Tier3": CORAL}

sns.set_theme(style="whitegrid", font="DejaVu Sans")
plt.rcParams.update({
    "figure.dpi": 150,
    "figure.facecolor": OFFWHITE,
    "axes.facecolor": OFFWHITE,
    "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})

RELEVANT_CLASSES = ["mir-5p", "mir-3p", "mir-5p3pno"]

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Load and filter DASHR2 data
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 1] Loading DASHR2 expression data...")

dashr = pd.read_csv(DASHR_CSV, low_memory=False)
print(f"  Total loci rows          : {len(dashr)}")

dashr = dashr[dashr["rnaClass"].isin(RELEVANT_CLASSES)].copy()
print(f"  Rows after class filter  : {len(dashr)}  (classes: {RELEVANT_CLASSES})")

# Clean tissue name: "liver1_GSE21279" -> "liver"
dashr["tissue_clean"] = dashr["tissue"].astype(str).apply(
    lambda t: (re.match(r"^([a-z]+)", t).group(1) if re.match(r"^([a-z]+)", t) else t)
)

# miRBase mature name embedded in rnaID, e.g. "chr1:1167123:1167145:+:hsa-miR-200b-5p"
dashr["mirbase_name_raw"] = dashr["rnaID"].astype(str).apply(lambda s: s.split(":")[-1])

# Coerce numeric columns that may arrive as strings
for col in ["peakRPM", "tissueSpecificity", "consMean0", "consMin", "consMax"]:
    dashr[col] = pd.to_numeric(dashr[col], errors="coerce")

print(f"  Unique tissues (clean)   : {dashr['tissue_clean'].nunique()}")
print("[INFO] Sample cleaned tissue names:", sorted(dashr['tissue_clean'].unique())[:8])

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Load master table and BED coordinates
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 2] Loading master table and BED coordinates...")

master = pd.read_csv(MASTER_TSV, sep="\t")
master["confidence_tier"] = master["confidence_tier"].astype(str)
print(f"  Master table rows       : {len(master)}")
print(f"  Tier distribution       : {master['confidence_tier'].value_counts().to_dict()}")

bed = pd.read_csv(BED_FILE, sep="\t", header=None,
                   names=["chrom", "start", "end", "gene", "score", "strand"])
print(f"  BED intervals           : {len(bed)}")

# gencode gene -> best confidence tier (Tier1 wins if a gene has arms in different tiers)
TIER_RANK = {"Tier1": 0, "Tier2": 1, "Tier3": 2}
gene_tier = (master.dropna(subset=["gencode_match"])
                    .assign(_rank=lambda d: d["confidence_tier"].map(TIER_RANK))
                    .sort_values("_rank")
                    .drop_duplicates(subset="gencode_match", keep="first")
                    .set_index("gencode_match")["confidence_tier"]
                    .to_dict())

# Fast lookup: mirbase_name (exact, arm-suffixed) -> confidence_tier
name_tier = master.set_index("mirbase_name")["confidence_tier"].to_dict()
name_coords = master.set_index("mirbase_name")[["chrom", "start", "end"]].to_dict("index")

# Bed intervals grouped per chromosome, sorted by start, for containment lookup
bed_by_chrom = {}
for chrom, grp in bed.groupby("chrom"):
    grp_sorted = grp.sort_values("start")
    bed_by_chrom[chrom] = (grp_sorted["start"].to_numpy(),
                            grp_sorted["end"].to_numpy(),
                            grp_sorted["gene"].to_numpy())


def find_bed_gene(chrom, start, end, tol=COORD_TOL):
    """Return the BED gene whose interval contains [start,end] within tolerance, or None."""
    if chrom not in bed_by_chrom:
        return None
    starts, ends, genes = bed_by_chrom[chrom]
    i = bisect.bisect_right(starts, end + tol)
    for j in range(i - 1, -1, -1):
        if starts[j] > end + tol:
            continue
        if starts[j] - tol <= start and end <= ends[j] + tol:
            return genes[j]
        if starts[j] < start - 200:
            break
    return None


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — Join: primary by miRBase name, fallback by genomic coordinates
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 3] Matching DASHR loci to confidence tiers...")

tiers, matched_names, match_methods = [], [], []

for row in dashr.itertuples(index=False):
    raw_name = row.mirbase_name_raw
    rclass = row.rnaClass
    tier = None
    final_name = raw_name
    method = "none"

    if rclass in ("mir-5p", "mir-3p"):
        tier = name_tier.get(raw_name)
        if tier is not None:
            method = "name"
    elif rclass == "mir-5p3pno":
        cand5, cand3 = raw_name + "-5p", raw_name + "-3p"
        has5, has3 = cand5 in name_tier, cand3 in name_tier
        if has5 and has3:
            c5, c3 = name_coords[cand5], name_coords[cand3]
            d5 = abs(c5["start"] - row.annotChrStart) + abs(c5["end"] - row.annotChrEnd)
            d3 = abs(c3["start"] - row.annotChrStart) + abs(c3["end"] - row.annotChrEnd)
            final_name = cand5 if d5 <= d3 else cand3
            tier = name_tier[final_name]
            method = "name+coord_disambig"
        elif has5:
            final_name, tier, method = cand5, name_tier[cand5], "name"
        elif has3:
            final_name, tier, method = cand3, name_tier[cand3], "name"

    if tier is None:
        gene = find_bed_gene(row.annotChr, row.annotChrStart, row.annotChrEnd)
        if gene is not None and gene in gene_tier:
            tier = gene_tier[gene]
            final_name = gene
            method = "coordinate"

    tiers.append(tier)
    matched_names.append(final_name)
    match_methods.append(method)

dashr["confidence_tier"] = tiers
dashr["matched_mirna"] = matched_names
dashr["match_method"] = match_methods

matched = dashr[dashr["confidence_tier"].notna()].copy()
print(f"  Rows matched to a tier   : {len(matched)} / {len(dashr)} "
      f"({100*len(matched)/len(dashr):.1f}%)")
print(f"  Match method breakdown   : {dashr['match_method'].value_counts().to_dict()}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4 — Build integrated table and save
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 4] Building integrated table...")

integrated = matched[[
    "matched_mirna", "confidence_tier", "tissue_clean", "peakRPM",
    "tissueSpecificity", "consMean0", "rnaClass", "match_method"
]].rename(columns={
    "matched_mirna": "mirna_name",
    "tissue_clean": "tissue",
})

out_tsv = os.path.join(OUT_DIR, "dashr_mirna_expression.tsv")
integrated.to_csv(out_tsv, sep="\t", index=False)
print(f"[DONE] Saved: {out_tsv}  ({len(integrated)} rows)")

tier1_2 = integrated[integrated["confidence_tier"].isin(["Tier1", "Tier2"])].copy()

# ══════════════════════════════════════════════════════════════════════════════
# FIG 1 — RPM by tier (boxplot)
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 1] RPM by tier...")

fig, ax = plt.subplots(figsize=(7, 5.5))
order = [t for t in ["Tier1", "Tier2"] if t in tier1_2["confidence_tier"].unique()]
sns.boxplot(data=tier1_2, x="confidence_tier", y="peakRPM", order=order,
            hue="confidence_tier", palette=TIER_COLORS, legend=False,
            linewidth=0.8, fliersize=2, ax=ax)
ax.set_yscale("log")
ax.set_xlabel("Confidence Tier")
ax.set_ylabel("Peak expression (RPM, log scale)")
ax.set_title("miRNA Expression Level by Confidence Tier", color=NAVY)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig1_rpm_by_tier.png"),
            dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close()
print("[DONE] Saved fig1_rpm_by_tier.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 2 — Tissue specificity by tier
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 2] Tissue specificity by tier...")

fig, ax = plt.subplots(figsize=(7, 5.5))
sns.violinplot(data=tier1_2, x="confidence_tier", y="tissueSpecificity", order=order,
                hue="confidence_tier", palette=TIER_COLORS, legend=False,
                inner="quartile", linewidth=0.8, ax=ax)
ax.set_xlabel("Confidence Tier")
ax.set_ylabel("Tissue specificity score")
ax.set_title("Tissue Specificity Distribution by Confidence Tier", color=NAVY)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig2_tissue_specificity_by_tier.png"),
            dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close()
print("[DONE] Saved fig2_tissue_specificity_by_tier.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 3 — Heatmap: top 20 Tier1 miRNAs x top 15 tissues (mean RPM)
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 3] Top Tier1 miRNAs x tissues heatmap...")

tier1 = integrated[integrated["confidence_tier"] == "Tier1"]
top_mirnas = (tier1.groupby("mirna_name")["peakRPM"].mean()
                    .sort_values(ascending=False).head(20).index)
top_tissues = (tier1.groupby("tissue")["peakRPM"].mean()
                     .sort_values(ascending=False).head(15).index)

pivot = (tier1[tier1["mirna_name"].isin(top_mirnas) & tier1["tissue"].isin(top_tissues)]
         .pivot_table(index="mirna_name", columns="tissue", values="peakRPM", aggfunc="mean")
         .reindex(index=top_mirnas, columns=top_tissues))

fig, ax = plt.subplots(figsize=(12, 8))
sns.heatmap(np.log1p(pivot), cmap="Greens", linewidths=0.5, linecolor="white",
            cbar_kws={"label": "log1p(mean RPM)"}, ax=ax)
ax.set_xlabel("Tissue")
ax.set_ylabel("miRNA (Tier1)")
ax.set_title("Top 20 Tier1 miRNAs Across Top 15 Tissues (mean RPM)", color=NAVY, pad=10)
plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig3_top_tissues_tier1.png"),
            dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close()
print("[DONE] Saved fig3_top_tissues_tier1.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 4 — Conservation vs expression scatter
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 4] Conservation vs expression...")

fig, ax = plt.subplots(figsize=(7.5, 6))
for tier in ["Tier1", "Tier2"]:
    sub = tier1_2[tier1_2["confidence_tier"] == tier]
    ax.scatter(sub["consMean0"], sub["peakRPM"], s=8, alpha=0.4,
               color=TIER_COLORS[tier], label=tier, edgecolors="none")
ax.set_yscale("log")
ax.set_xlabel("Mean conservation score (consMean0)")
ax.set_ylabel("Peak expression (RPM, log scale)")
ax.set_title("Conservation vs Expression Level by Tier", color=NAVY)
ax.legend(title="Tier")
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig4_conservation_vs_expression.png"),
            dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close()
print("[DONE] Saved fig4_conservation_vs_expression.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 5 — Tissue breadth by tier
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 5] Tissue breadth by tier...")

breadth = (integrated.groupby(["mirna_name", "confidence_tier"])["tissue"]
                      .nunique().reset_index(name="n_tissues"))
breadth = breadth[breadth["confidence_tier"].isin(["Tier1", "Tier2"])]

fig, ax = plt.subplots(figsize=(7, 5.5))
sns.boxplot(data=breadth, x="confidence_tier", y="n_tissues", order=order,
            hue="confidence_tier", palette=TIER_COLORS, legend=False,
            linewidth=0.8, fliersize=2, ax=ax)
sns.stripplot(data=breadth, x="confidence_tier", y="n_tissues", order=order,
              color="black", size=2, alpha=0.3, jitter=0.2, ax=ax)
ax.set_xlabel("Confidence Tier")
ax.set_ylabel("Number of tissues with detection")
ax.set_title("Tissue Breadth per miRNA by Confidence Tier", color=NAVY)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig5_tissue_breadth.png"),
            dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close()
print("[DONE] Saved fig5_tissue_breadth.png")

# ══════════════════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 65)
print("[RESULTS] DASHR2 expression x confidence tier summary")
print("=" * 65)

n_mirnas = integrated["mirna_name"].nunique()
print(f"\n  Total miRNAs matched     : {n_mirnas}")
print(f"  Tier distribution (rows) : {integrated['confidence_tier'].value_counts().to_dict()}")
print(f"  Tier distribution (miRNAs): "
      f"{integrated.groupby('confidence_tier')['mirna_name'].nunique().to_dict()}")

print("\n  Top 10 most expressed miRNAs (by peak RPM):")
top10 = integrated.sort_values("peakRPM", ascending=False).head(10)
for r in top10.itertuples(index=False):
    print(f"    {r.mirna_name:<20s} tier={r.confidence_tier:<6s} "
          f"tissue={r.tissue:<15s} RPM={r.peakRPM:.1f}")

print("\n  Top 5 tissues most represented in Tier1 (by number of rows):")
top_tissues_t1 = (integrated[integrated["confidence_tier"] == "Tier1"]["tissue"]
                            .value_counts().head(5))
for tissue, count in top_tissues_t1.items():
    print(f"    {tissue:<20s} n={count}")

print(f"\n  Output files in: {OUT_DIR}/")
