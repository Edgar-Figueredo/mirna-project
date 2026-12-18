"""
analyze_targetscan_tiers.py
===========================
Match TargetScan conserved miRNAs against our confidence tier system
(Tier1 = GENCODE + miRBase + miRGeneDB, Tier2 = GENCODE + miRBase).

Question: Do TargetScan "broadly conserved" miRNAs correspond mainly
          to Tier 1 and/or Tier 2?

Inputs
------
  data/3UTR/hsa_ts_mirna_centric_v2.csv   — TargetScan miRNA-centric table
  data/processed/mimat_crossref.tsv        — MIMAT ID cross-reference with tiers

Outputs (data/processed/targetscan/)
-------
  ts_tier_match.tsv            — merged table
  fig1_conservation_vs_tier.png — stacked bar: TS conservation × tier
  fig2_targets_by_tier.png      — target count and context score by tier
  fig3_sankey_summary.png       — summary heatmap / contingency
"""

import os, sys, subprocess

for pkg in ["pandas", "seaborn", "matplotlib", "scipy"]:
    try:
        __import__(pkg)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "--quiet"])

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
from scipy import stats
from scipy.stats import chi2_contingency

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UTR_DIR = os.path.join(BASE, "data/3UTR")
PROC    = os.path.join(BASE, "data/processed")
OUT_DIR = os.path.join(PROC, "targetscan")
os.makedirs(OUT_DIR, exist_ok=True)

TS_CSV       = os.path.join(UTR_DIR, "hsa_ts_mirna_centric_v2.csv")
CROSSREF_TSV = os.path.join(PROC,    "mimat_crossref.tsv")

# ── Style ─────────────────────────────────────────────────────────────────────
NAVY    = "#1B3A5C"
TEAL    = "#1A8C9C"
CORAL   = "#C0504D"
GREEN   = "#1A6B3A"
ORANGE  = "#D4703E"
LGRAY   = "#EAF2F8"

TIER_COLORS = {"Tier1": GREEN, "Tier2": TEAL, "Tier3": CORAL, "No match": "#AAAAAA"}
CONS_ORDER  = ["broadly conserved", "conserved", "poorly conserved"]
CONS_COLORS = {"broadly conserved": NAVY, "conserved": TEAL, "poorly conserved": CORAL}

sns.set_theme(style="whitegrid", font="DejaVu Sans")
plt.rcParams.update({
    "figure.dpi": 150,
    "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Load and merge
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 1] Loading data...")

# TargetScan
ts = pd.read_csv(TS_CSV, usecols=[
    "MIMAT_accession", "mature_ID", "arm", "ts_family",
    "ts_family_conservation", "high_confidence",
    "n_targets_total", "n_targets_PCT_gt0",
    "n_sites_total", "n_sites_8mer",
    "mean_ctx_score", "mean_wt_ctx_score"
])
ts = ts.rename(columns={"MIMAT_accession": "mimat_id"})
ts["ts_family_conservation"] = ts["ts_family_conservation"].str.strip().str.lower()
print(f"  TargetScan entries      : {len(ts)}")
print(f"  Conservation categories : {ts['ts_family_conservation'].value_counts().to_dict()}")

# Cross-reference (tier info)
crossref = pd.read_csv(CROSSREF_TSV, sep="\t",
                       usecols=["mimat_id","mirbase_name","mirgenedb_id",
                                "gencode_norm_match","seed_2_8"])
crossref["confidence_tier"] = crossref.apply(
    lambda r: "Tier1" if (pd.notna(r["mirgenedb_id"]) and r["mirgenedb_id"] != ""
                          and pd.notna(r["gencode_norm_match"]) and r["gencode_norm_match"] != "")
              else ("Tier2" if (pd.notna(r["gencode_norm_match"]) and r["gencode_norm_match"] != "")
                   else "Tier3"),
    axis=1
)
print(f"  Crossref entries        : {len(crossref)}")
print(f"  Tier distribution       : {crossref['confidence_tier'].value_counts().to_dict()}")

# Merge on MIMAT ID
merged = ts.merge(crossref[["mimat_id","mirbase_name","confidence_tier","mirgenedb_id"]],
                  on="mimat_id", how="left")
merged["confidence_tier"] = merged["confidence_tier"].fillna("No match")

print(f"\n  Merged rows             : {len(merged)}")
print(f"  Matched to crossref     : {(merged['confidence_tier'] != 'No match').sum()}")
print(f"\n  Tier × Conservation breakdown:")
ct = pd.crosstab(merged["ts_family_conservation"], merged["confidence_tier"])
print(ct.to_string())

# Save merged table
merged.to_csv(os.path.join(OUT_DIR, "ts_tier_match.tsv"), sep="\t", index=False)
print(f"\n  Saved: ts_tier_match.tsv")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 1 — Stacked bar: TS conservation category × Tier
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FIG 1] Conservation category vs Tier...")

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# ── Panel A: Absolute counts stacked bar ──────────────────────────────────────
ax = axes[0]
cons_present = [c for c in CONS_ORDER if c in merged["ts_family_conservation"].values]
tier_order   = ["Tier1", "Tier2", "Tier3", "No match"]
tier_order   = [t for t in tier_order if t in merged["confidence_tier"].unique()]

ct_abs = pd.crosstab(merged["ts_family_conservation"],
                     merged["confidence_tier"]).reindex(cons_present).fillna(0)
# Only keep tier columns that actually exist in the data
tier_order = [t for t in ["Tier1", "Tier2", "Tier3", "No match"]
              if t in ct_abs.columns]
ct_abs = ct_abs[tier_order]

bottom = np.zeros(len(cons_present))
for tier in tier_order:
    vals = ct_abs[tier].values
    bars = ax.bar(cons_present, vals, bottom=bottom,
                  color=TIER_COLORS.get(tier, "#888"), label=tier,
                  edgecolor="white", linewidth=0.5)
    # Label inside bar if large enough
    for i, (val, bot) in enumerate(zip(vals, bottom)):
        if val > 20:
            ax.text(i, bot + val/2, str(int(val)),
                    ha="center", va="center", fontsize=9,
                    fontweight="bold", color="white")
    bottom += vals

ax.set_xlabel("TargetScan Conservation Category")
ax.set_ylabel("Number of mature miRNAs")
ax.set_title("Absolute counts")
ax.legend(title="Confidence Tier", fontsize=9, title_fontsize=9)
ax.set_xticklabels([c.replace(" ", "\n") for c in cons_present])

# ── Panel B: Percentage stacked bar ───────────────────────────────────────────
ax2 = axes[1]
ct_pct = ct_abs.div(ct_abs.sum(axis=1), axis=0) * 100

bottom2 = np.zeros(len(cons_present))
for tier in tier_order:
    vals2 = ct_pct[tier].values
    ax2.bar(cons_present, vals2, bottom=bottom2,
            color=TIER_COLORS.get(tier, "#888"), label=tier,
            edgecolor="white", linewidth=0.5)
    for i, (val, bot) in enumerate(zip(vals2, bottom2)):
        if val > 5:
            ax2.text(i, bot + val/2, f"{val:.0f}%",
                     ha="center", va="center", fontsize=9,
                     fontweight="bold", color="white")
    bottom2 += vals2

ax2.set_xlabel("TargetScan Conservation Category")
ax2.set_ylabel("Percentage (%)")
ax2.set_title("Proportions")
ax2.set_ylim(0, 100)
ax2.legend(title="Confidence Tier", fontsize=9, title_fontsize=9)
ax2.set_xticklabels([c.replace(" ", "\n") for c in cons_present])

fig.suptitle(
    "TargetScan Conservation Category vs Confidence Tier\n"
    "Do broadly conserved TargetScan miRNAs correspond to Tier 1?",
    fontsize=13, fontweight="bold", color=NAVY, y=1.02
)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig1_conservation_vs_tier.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig1_conservation_vs_tier.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 2 — Target count and context score by Tier × Conservation
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 2] Target count and context score by tier...")

df_plot = merged[merged["confidence_tier"].isin(["Tier1","Tier2","Tier3"])].copy()
df_plot = df_plot[df_plot["ts_family_conservation"].isin(cons_present)]

fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# N targets
ax = axes[0]
sns.boxplot(data=df_plot, x="ts_family_conservation", y="n_targets_total",
            hue="confidence_tier", order=cons_present,
            hue_order=["Tier1","Tier2","Tier3"],
            palette=TIER_COLORS, linewidth=0.7, fliersize=2, ax=ax)
ax.set_xlabel("TargetScan Conservation")
ax.set_ylabel("Total predicted targets (n)")
ax.set_title("Number of predicted target genes")
ax.set_xticklabels([c.replace(" ", "\n") for c in cons_present])
ax.legend(title="Tier", fontsize=9)

# Context score
ax2 = axes[1]
sns.boxplot(data=df_plot, x="ts_family_conservation", y="mean_wt_ctx_score",
            hue="confidence_tier", order=cons_present,
            hue_order=["Tier1","Tier2","Tier3"],
            palette=TIER_COLORS, linewidth=0.7, fliersize=2, ax=ax2)
ax2.set_xlabel("TargetScan Conservation")
ax2.set_ylabel("Mean weighted context score")
ax2.set_title("Target repression potential\n(more negative = stronger repression)")
ax2.set_xticklabels([c.replace(" ", "\n") for c in cons_present])
ax2.legend(title="Tier", fontsize=9)

fig.suptitle("Target Landscape by Conservation Category and Confidence Tier",
             fontsize=13, fontweight="bold", color=NAVY, y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig2_targets_by_tier.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig2_targets_by_tier.png")

# ══════════════════════════════════════════════════════════════════════════════
# FIG 3 — Heatmap: % of each TS conservation category in each tier
# ══════════════════════════════════════════════════════════════════════════════
print("[FIG 3] Heatmap summary...")

hm_data = ct_pct[["Tier1","Tier2","Tier3"]].copy() if "Tier3" in ct_pct.columns else ct_pct[["Tier1","Tier2"]]

fig, ax = plt.subplots(figsize=(8, 4))
sns.heatmap(hm_data, annot=True, fmt=".1f", cmap="Blues",
            linewidths=0.5, linecolor="white",
            ax=ax, cbar_kws={"label": "% of category"})
ax.set_xlabel("Confidence Tier")
ax.set_ylabel("TargetScan Conservation")
ax.set_title("% Distribution of Tiers within each TargetScan Conservation Category",
             fontweight="bold", color=NAVY, pad=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "fig3_heatmap_summary.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print("  Saved fig3_heatmap_summary.png")

# ══════════════════════════════════════════════════════════════════════════════
# STATISTICAL TEST — Chi-square on conservation × tier
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STATS] Chi-square test: conservation × tier...")
ct_test = pd.crosstab(merged["ts_family_conservation"],
                      merged["confidence_tier"])
chi2, p, dof, expected = chi2_contingency(ct_test)
print(f"  Chi2 = {chi2:.2f}   df = {dof}   p = {p:.2e}")
if p < 0.05:
    print("  → SIGNIFICANT association between TS conservation and tier (p<0.05)")

# ══════════════════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "="*65)
print("[RESULTS] TargetScan conservation × confidence tier")
print("="*65)

for cons in cons_present:
    sub = merged[merged["ts_family_conservation"] == cons]
    n   = len(sub)
    t1  = (sub["confidence_tier"] == "Tier1").sum()
    t2  = (sub["confidence_tier"] == "Tier2").sum()
    t3  = (sub["confidence_tier"] == "Tier3").sum()
    nm  = (sub["confidence_tier"] == "No match").sum()
    print(f"\n  {cons.upper()}  (n={n})")
    print(f"    Tier1 : {t1:4d}  ({100*t1/n:.1f}%)")
    print(f"    Tier2 : {t2:4d}  ({100*t2/n:.1f}%)")
    print(f"    Tier3 : {t3:4d}  ({100*t3/n:.1f}%)")
    print(f"    No match: {nm:3d}  ({100*nm/n:.1f}%)")

print(f"\n  Chi2 association test: p = {p:.2e}")
print(f"\n  Output files in: {OUT_DIR}/")
