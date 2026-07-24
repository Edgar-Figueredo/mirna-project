"""
analyze_rnafold.py
==================
Parse and visualize RNAfold secondary structure predictions for pre-miRNA sequences.

Inputs
------
  data/processed/rnafold/mirna_rnafold.tsv   — parsed RNAfold output
  data/processed/master_table_arm_level.tsv  — confidence + chromosome + family info
  data/processed/mirna_coordinates_unique.bed — chromosomal coordinates

Outputs (data/processed/rnafold/)
-------
  rnafold_summary.tsv          — merged table with ΔG + metadata
  fig1_dg_distribution.png     — global ΔG distribution
  fig2_dg_by_chromosome.png    — ΔG boxplot per chromosome
  fig3_dg_by_tier.png          — ΔG by confidence tier
  fig4_dg_vs_length.png        — ΔG vs sequence length scatter
  fig5_dg_top_families.png     — ΔG for top 15 seed families
  fig6_dg_chr19_highlight.png  — chr19 vs others (density highlight)
"""

import os, re, sys
import subprocess

# ── Auto-install dependencies ─────────────────────────────────────────────────
for pkg in ["pandas", "seaborn", "matplotlib", "scipy"]:
    try:
        __import__(pkg)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "--quiet"])

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy import stats
import numpy as np

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RFD     = os.path.join(BASE, "data/processed/rnafold")
PROC    = os.path.join(BASE, "data/processed")

RNAfold_TSV = os.path.join(RFD,  "mirna_rnafold.tsv")
MASTER_TSV  = os.path.join(PROC, "master_table_arm_level.tsv")
BED_FILE    = os.path.join(PROC, "mirna_coordinates_unique.bed")
SUMMARY_TSV = os.path.join(RFD,  "rnafold_summary.tsv")

os.makedirs(RFD, exist_ok=True)

# ── Style ─────────────────────────────────────────────────────────────────────
NAVY   = "#1B3A5C"
TEAL   = "#1A8C9C"
CORAL  = "#C0504D"
GREEN  = "#1A6B3A"
ORANGE = "#D4703E"
LGRAY  = "#EAF2F8"

PALETTE_TIER = {
    "Tier1": GREEN,
    "Tier2": TEAL,
    "Tier3": CORAL,
}

sns.set_theme(style="whitegrid", font="DejaVu Sans")
plt.rcParams.update({
    "figure.dpi": 150,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Load and merge data
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 1] Loading data...")

# RNAfold results
rf = pd.read_csv(RNAfold_TSV, sep="\t")
rf["delta_G"] = rf["delta_G"].astype(float)
rf["length"]  = rf["length"].astype(int)
# Compute MFE density (ΔG per nucleotide)
rf["mfe_density"] = rf["delta_G"] / rf["length"]

print(f"  RNAfold records : {len(rf)}")

# BED file → chromosome map (gene name → chrom)
chr_map = {}
with open(BED_FILE) as fh:
    for line in fh:
        cols = line.strip().split("\t")
        if len(cols) < 4:
            continue
        chrom, name = cols[0], cols[3]
        if name.startswith("MIR") or name.startswith("LET"):
            chr_map[name] = chrom

rf["chrom"] = rf["name"].map(chr_map)
rf["chrom_label"] = rf["chrom"].str.replace("chr", "", regex=False)

# Master table → confidence tier + seed family
# Use mimat_crossref.tsv as the primary source — it has more reliable
# gencode_norm_match values and direct miRGeneDB validation status.
# Fallback to master_table for seed info.

CROSSREF_TSV = os.path.join(PROC, "mimat_crossref.tsv")
GENCODE_NORM = os.path.join(PROC, "gencode_norm.txt")

if os.path.exists(CROSSREF_TSV):
    crossref = pd.read_csv(CROSSREF_TSV, sep="\t")

    # Derive tier from crossref fields
    crossref["tier"] = crossref.apply(
        lambda r: "Tier1" if (pd.notna(r["mirgenedb_id"]) and r["mirgenedb_id"] != ""
                              and pd.notna(r["gencode_norm_match"]) and r["gencode_norm_match"] != "")
                  else "Tier2",
        axis=1
    )

    # Build best-tier lookup per gencode name (Tier1 takes priority)
    gc_tier = {}
    gc_seed  = {}
    for _, row in crossref.iterrows():
        gc = str(row.get("gencode_norm_match", "")).strip()
        if not gc:
            continue
        tier = row["tier"]
        seed = str(row.get("seed_2_8", ""))
        if gc not in gc_tier or tier == "Tier1":
            gc_tier[gc] = tier
            gc_seed[gc]  = seed

    # Build root lookups (strip trailing locus numbers in two styles):
    #   MIR1-1  → MIR1      (hyphen-separated locus)
    #   MIR103B1 → MIR103B  (direct suffix digit)
    gc_root_tier = {}
    gc_root_seed  = {}
    for gc, tier in gc_tier.items():
        for root in [re.sub(r'-\d+$', '', gc),          # MIR1-1  → MIR1
                     re.sub(r'[A-Z]?\d+$', '', gc),     # MIR103B1 → MIR103
                     re.sub(r'\d+[A-Z]?\d*$', '', gc)]: # fallback
            if root and root != gc:
                if root not in gc_root_tier or tier == "Tier1":
                    gc_root_tier[root] = tier
                    gc_root_seed[root]  = gc_seed.get(gc, "")

    def lookup_tier(name):
        """Try direct match, then root variants."""
        if name in gc_tier:
            return gc_tier[name], gc_seed.get(name, "")
        root1 = re.sub(r'-\d+$', '', name)          # MIR1-1  → MIR1
        if root1 in gc_root_tier:
            return gc_root_tier[root1], gc_root_seed.get(root1, "")
        root2 = re.sub(r'[A-Z]?\d+$', '', name)     # MIR103B1 → MIR103B
        if root2 in gc_root_tier:
            return gc_root_tier[root2], gc_root_seed.get(root2, "")
        root3 = re.sub(r'\d+$', '', name)            # MIR103B1 → MIR103B (no letter)
        if root3 in gc_root_tier:
            return gc_root_tier[root3], gc_root_seed.get(root3, "")
        return None, ""

    rf[["confidence_tier","seed_2_8"]] = pd.DataFrame(
        rf["name"].apply(lookup_tier).tolist(),
        index=rf.index
    )

    n_matched = rf["confidence_tier"].notna().sum()
    print(f"  Merged (crossref) — total matched : {n_matched}")
    print(f"           Tier1                    : {(rf['confidence_tier']=='Tier1').sum()}")
    print(f"           Tier2                    : {(rf['confidence_tier']=='Tier2').sum()}")
    print(f"           unresolved               : {rf['confidence_tier'].isna().sum()}")
    if rf["confidence_tier"].isna().sum() > 0:
        print(f"           unresolved ex: "
              f"{rf[rf['confidence_tier'].isna()]['name'].tolist()[:8]}")

        # ── Fallback for remaining unresolved entries ───────────────────────
        # These are GENCODE loci where find_gencode() had a prefix-match bug
        # (e.g. MIR1 matched MIR10 instead of MIR1-1). Since they are in the
        # FASTA they are guaranteed to be in GENCODE → minimum Tier2.
        # Check miRGeneDB separately via the GFF.
        mgd_gff = os.path.join(os.path.dirname(PROC), "data/raw/hsa.gff")
        mgd_genes = set()
        if os.path.exists(mgd_gff):
            import re as _re
            with open(mgd_gff) as fh:
                for line in fh:
                    if "_pre" not in line:
                        continue
                    m = _re.search(r'ID=(Hsa-[^;]+)', line)
                    if m:
                        raw = m.group(1)
                        raw = _re.sub(r'_(pre|pri).*', '', raw)
                        raw = raw.replace("Hsa-", "")
                        raw = _re.sub(r'-P\d+[A-Za-z]*\d*(-V\d+)?$', '', raw)
                        raw = raw.upper().replace("MIR-", "MIR").replace("LET-", "LET")
                        mgd_genes.add(raw)

        unresolved_mask = rf["confidence_tier"].isna()
        for idx in rf[unresolved_mask].index:
            name = rf.at[idx, "name"]
            # Strip locus: MIR1-1 → MIR1, MIR9-2 → MIR9
            base = re.sub(r'-\d+$', '', name)
            # Check miRGeneDB membership for Tier1 vs Tier2
            in_mgd = any(g.startswith(base) or g == name for g in mgd_genes)
            rf.at[idx, "confidence_tier"] = "Tier1" if in_mgd else "Tier2"

        print(f"  After fallback — unresolved: {rf['confidence_tier'].isna().sum()}")
        print(f"           Tier1 total: {(rf['confidence_tier']=='Tier1').sum()}")
        print(f"           Tier2 total: {(rf['confidence_tier']=='Tier2').sum()}")

elif os.path.exists(MASTER_TSV):
    master = pd.read_csv(MASTER_TSV, sep="\t",
                         usecols=["gencode_match","confidence_tier","seed_2_8"])
    master_gc = (master[master["gencode_match"].notna() & (master["gencode_match"] != "")]
                 .rename(columns={"gencode_match":"name"})
                 .groupby("name").first().reset_index())
    rf = rf.merge(master_gc[["name","confidence_tier","seed_2_8"]],
                  on="name", how="left")
    print(f"  Merged (master) — matched: {rf['confidence_tier'].notna().sum()}")
else:
    rf["confidence_tier"] = "Unknown"
    rf["seed_2_8"]        = None
    print("  [WARN] No annotation source found")

# Save merged summary
rf.to_csv(SUMMARY_TSV, sep="\t", index=False)
print(f"  Summary saved → {SUMMARY_TSV}")

# ── Print quick stats ──────────────────────────────────────────────────────────
print("\n[SUMMARY] ΔG statistics (kcal/mol):")
print(rf["delta_G"].describe().round(2).to_string())
print(f"\n  MFE density mean : {rf['mfe_density'].mean():.4f} kcal/mol/nt")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 1 — Global ΔG distribution
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 1] Global ΔG distribution...")

fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# Histogram
ax = axes[0]
ax.hist(rf["delta_G"], bins=50, color=TEAL, edgecolor="white", linewidth=0.4, alpha=0.85)
ax.axvline(rf["delta_G"].mean(),   color=NAVY,   linestyle="--", lw=1.5,
           label=f"Mean: {rf['delta_G'].mean():.1f}")
ax.axvline(rf["delta_G"].median(), color=CORAL,  linestyle=":",  lw=1.5,
           label=f"Median: {rf['delta_G'].median():.1f}")
ax.set_xlabel("Minimum Free Energy ΔG (kcal/mol)")
ax.set_ylabel("Count")
ax.set_title("Global ΔG Distribution\n(1,852 pre-miRNA sequences)")
ax.legend(fontsize=10)

# KDE of MFE density
ax2 = axes[1]
sns.kdeplot(rf["mfe_density"], ax=ax2, color=NAVY, fill=True, alpha=0.3, lw=2)
ax2.axvline(rf["mfe_density"].mean(), color=CORAL, linestyle="--", lw=1.5,
            label=f"Mean: {rf['mfe_density'].mean():.4f} kcal/mol/nt")
ax2.set_xlabel("MFE Density (ΔG / length, kcal/mol/nt)")
ax2.set_ylabel("Density")
ax2.set_title("MFE Density Distribution\n(length-normalized ΔG)")
ax2.legend(fontsize=10)

fig.suptitle("RNAfold — Secondary Structure Stability of pre-miRNAs",
             fontsize=14, fontweight="bold", color=NAVY, y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(RFD, "fig1_dg_distribution.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig1_dg_distribution.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 2 — ΔG by chromosome
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 2] ΔG by chromosome...")

CHR_ORDER = [str(i) for i in range(1, 23)] + ["X", "Y"]
rf_chr = rf[rf["chrom_label"].isin(CHR_ORDER)].copy()
rf_chr["chrom_label"] = pd.Categorical(rf_chr["chrom_label"],
                                        categories=CHR_ORDER, ordered=True)
rf_chr = rf_chr.sort_values("chrom_label")

# Compute per-chromosome median for color coding
med_by_chr = rf_chr.groupby("chrom_label")["delta_G"].median()
palette    = {c: (CORAL if c == "19" else TEAL) for c in CHR_ORDER}

fig, ax = plt.subplots(figsize=(16, 6))
sns.boxplot(data=rf_chr, x="chrom_label", y="delta_G",
            order=CHR_ORDER, palette=palette,
            fliersize=2, linewidth=0.8, ax=ax)
ax.axhline(rf["delta_G"].median(), color=NAVY, linestyle="--",
           lw=1.2, alpha=0.6, label=f"Overall median: {rf['delta_G'].median():.1f}")
ax.set_xlabel("Chromosome")
ax.set_ylabel("ΔG (kcal/mol)")
ax.set_title("Minimum Free Energy per Chromosome\nGENCODE v49 | GRCh38",
             fontweight="bold", color=NAVY)
ax.legend(fontsize=10)

# Annotate chr19
idx19 = CHR_ORDER.index("19")
ax.annotate("chr19\n(gene-dense)",
            xy=(idx19, med_by_chr.get("19", -30)),
            xytext=(idx19 + 1.5, med_by_chr.get("19", -30) - 10),
            fontsize=9, color=CORAL, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=CORAL, lw=1))

fig.tight_layout()
fig.savefig(os.path.join(RFD, "fig2_dg_by_chromosome.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig2_dg_by_chromosome.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 3 — ΔG by confidence tier
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 3] ΔG by confidence tier...")

rf_tier = rf[rf["confidence_tier"].notna()].copy()

if len(rf_tier) > 0:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    # Violin
    ax = axes[0]
    tier_order = ["Tier1", "Tier2", "Tier3"]
    tier_order = [t for t in tier_order if t in rf_tier["confidence_tier"].unique()]
    sns.violinplot(data=rf_tier, x="confidence_tier", y="delta_G",
                   order=tier_order, palette=PALETTE_TIER,
                   inner="box", linewidth=0.8, ax=ax)
    ax.set_xlabel("Confidence Tier")
    ax.set_ylabel("ΔG (kcal/mol)")
    ax.set_title("ΔG Distribution by Confidence Tier")

    # Annotate n per tier
    for i, tier in enumerate(tier_order):
        n = (rf_tier["confidence_tier"] == tier).sum()
        ax.text(i, rf_tier["delta_G"].min() - 2, f"n={n}",
                ha="center", fontsize=9, color=PALETTE_TIER.get(tier, NAVY))

    # KDE overlay
    ax2 = axes[1]
    for tier in tier_order:
        sub = rf_tier[rf_tier["confidence_tier"] == tier]["delta_G"]
        if len(sub) > 5:
            sns.kdeplot(sub, ax=ax2, label=f"{tier} (n={len(sub)})",
                        color=PALETTE_TIER.get(tier, NAVY), fill=True,
                        alpha=0.25, lw=1.8)
    ax2.set_xlabel("ΔG (kcal/mol)")
    ax2.set_ylabel("Density")
    ax2.set_title("ΔG Density by Confidence Tier")
    ax2.legend(fontsize=10)

    # Stats test (Tier1 vs Tier2)
    if "Tier1" in tier_order and "Tier2" in tier_order:
        t1 = rf_tier[rf_tier["confidence_tier"] == "Tier1"]["delta_G"]
        t2 = rf_tier[rf_tier["confidence_tier"] == "Tier2"]["delta_G"]
        stat, pval = stats.mannwhitneyu(t1, t2, alternative="two-sided")
        ax2.text(0.05, 0.95,
                 f"Tier1 vs Tier2: p={pval:.3e}\n(Mann-Whitney U)",
                 transform=ax2.transAxes, fontsize=9,
                 color=NAVY, va="top",
                 bbox=dict(boxstyle="round,pad=0.3", fc=LGRAY, ec=NAVY, alpha=0.8))

    fig.suptitle("ΔG vs Confidence Tier", fontsize=14,
                 fontweight="bold", color=NAVY, y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(RFD, "fig3_dg_by_tier.png"),
                dpi=300, bbox_inches="tight", facecolor="white")
    plt.close()
    print("  Saved fig3_dg_by_tier.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 4 — ΔG vs sequence length scatter
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 4] ΔG vs sequence length...")

fig, ax = plt.subplots(figsize=(10, 6))

# Color by tier if available
if "confidence_tier" in rf.columns and rf["confidence_tier"].notna().any():
    for tier, color in PALETTE_TIER.items():
        sub = rf[rf["confidence_tier"] == tier]
        ax.scatter(sub["length"], sub["delta_G"], c=color, alpha=0.45,
                   s=18, label=tier, linewidths=0)
    ax.legend(title="Tier", fontsize=10)
else:
    ax.scatter(rf["length"], rf["delta_G"], c=TEAL, alpha=0.45, s=18, linewidths=0)

# Regression line
slope, intercept, r, p, _ = stats.linregress(rf["length"], rf["delta_G"])
x_range = np.linspace(rf["length"].min(), rf["length"].max(), 200)
ax.plot(x_range, slope * x_range + intercept, color=NAVY,
        lw=1.8, linestyle="--",
        label=f"r={r:.3f}  p={p:.1e}")
ax.legend(fontsize=10)

ax.set_xlabel("Sequence Length (nt)")
ax.set_ylabel("ΔG (kcal/mol)")
ax.set_title("ΔG vs Sequence Length\nExpected: longer precursors → more negative ΔG",
             fontweight="bold", color=NAVY)

fig.tight_layout()
fig.savefig(os.path.join(RFD, "fig4_dg_vs_length.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig4_dg_vs_length.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 5 — ΔG for top seed families
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 5] ΔG by top seed families...")

if "seed_2_8" in rf.columns and rf["seed_2_8"].notna().any():
    # Get top 15 seed families by count
    top_seeds = (rf["seed_2_8"].value_counts().head(15).index.tolist())
    rf_seeds  = rf[rf["seed_2_8"].isin(top_seeds)].copy()

    # Order by median ΔG
    order = (rf_seeds.groupby("seed_2_8")["delta_G"]
             .median().sort_values().index.tolist())

    fig, ax = plt.subplots(figsize=(14, 6))
    sns.boxplot(data=rf_seeds, y="seed_2_8", x="delta_G",
                order=order, color=TEAL, linewidth=0.8, fliersize=2, ax=ax)
    ax.axvline(rf["delta_G"].median(), color=CORAL, linestyle="--",
               lw=1.3, label=f"Global median: {rf['delta_G'].median():.1f}")
    ax.set_ylabel("Seed sequence (pos 2–8)")
    ax.set_xlabel("ΔG (kcal/mol)")
    ax.set_title("ΔG for Top 15 Seed Families\n(ranked by family size)",
                 fontweight="bold", color=NAVY)
    ax.legend(fontsize=10)

    # Annotate known families
    family_labels = {
        "GAGGTAG": "let-7",
        "AAAGTGC": "miR-17",
        "AGCAGCA": "miR-15/16",
        "GTAAACA": "miR-30",
        "ATTGCAC": "miR-25/92",
    }
    for seed, label in family_labels.items():
        if seed in order:
            yi = order.index(seed)
            xval = rf_seeds[rf_seeds["seed_2_8"] == seed]["delta_G"].median()
            ax.annotate(label, xy=(xval, yi), xytext=(xval - 5, yi - 0.3),
                        fontsize=8, color=NAVY, fontweight="bold",
                        arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.8))

    fig.tight_layout()
    fig.savefig(os.path.join(RFD, "fig5_dg_top_families.png"),
                dpi=300, bbox_inches="tight", facecolor="white")
    plt.close()
    print("  Saved fig5_dg_top_families.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 6 — chr19 highlighted vs genome
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 6] chr19 vs rest...")

if rf_chr is not None and "chrom_label" in rf.columns:
    rf["is_chr19"] = rf["chrom_label"].eq("19")
    fig, ax = plt.subplots(figsize=(10, 5))

    for label, color, ls in [
        ("Other chromosomes", TEAL,  "-"),
        ("chr19 (gene-dense)", CORAL, "-"),
    ]:
        sub = rf[rf["is_chr19"] == (label == "chr19 (gene-dense)")]
        if len(sub) > 5:
            sns.kdeplot(sub["delta_G"], ax=ax, label=f"{label} (n={len(sub)})",
                        color=color, fill=True, alpha=0.3, lw=2, linestyle=ls)

    # Stats test
    chr19 = rf[rf["is_chr19"]]["delta_G"]
    other = rf[~rf["is_chr19"]]["delta_G"]
    if len(chr19) > 5:
        stat, pval = stats.mannwhitneyu(chr19, other, alternative="two-sided")
        ax.text(0.65, 0.92,
                f"chr19 vs rest\np={pval:.3e} (Mann-Whitney U)\n"
                f"chr19 median: {chr19.median():.1f}\n"
                f"other median: {other.median():.1f}",
                transform=ax.transAxes, fontsize=9, color=NAVY,
                va="top", bbox=dict(boxstyle="round,pad=0.3",
                                    fc=LGRAY, ec=NAVY, alpha=0.85))

    ax.set_xlabel("ΔG (kcal/mol)")
    ax.set_ylabel("Density")
    ax.set_title("chr19 pre-miRNA Stability vs Other Chromosomes\n"
                 "chr19 is the most gene-dense human chromosome",
                 fontweight="bold", color=NAVY)
    ax.legend(fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(RFD, "fig6_dg_chr19_highlight.png"),
                dpi=300, bbox_inches="tight", facecolor="white")
    plt.close()
    print("  Saved fig6_dg_chr19_highlight.png")

# ══════════════════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("[ANALYSIS COMPLETE]")
print("="*60)
print(f"\n  Sequences analyzed     : {len(rf)}")
print(f"  ΔG mean ± SD           : {rf['delta_G'].mean():.2f} ± {rf['delta_G'].std():.2f} kcal/mol")
print(f"  ΔG range               : {rf['delta_G'].min():.2f}  to  {rf['delta_G'].max():.2f}")
print(f"  MFE density mean       : {rf['mfe_density'].mean():.4f} kcal/mol/nt")

if "confidence_tier" in rf.columns:
    for tier in ["Tier1", "Tier2", "Tier3"]:
        sub = rf[rf["confidence_tier"] == tier]["delta_G"]
        if len(sub) > 0:
            print(f"  {tier} median ΔG       : {sub.median():.2f} (n={len(sub)})")

print(f"\n  Output figures in      : {RFD}/")
print("  Summary table          : rnafold_summary.tsv")
print("\n  Figures generated:")
for f in sorted(os.listdir(RFD)):
    if f.endswith(".png"):
        print(f"    {f}")