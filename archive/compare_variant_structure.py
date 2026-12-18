"""
compare_variant_structure.py
============================
Wild-type vs variant structural comparison for a pre-miRNA, using
ensemble-based metrics rather than ΔΔG alone.

Why this exists
---------------
ΔΔG summarises a variant's effect as a single number and misses structural
REDISTRIBUTION: a mutation can leave the free energy almost unchanged while
relocating the apical loop, shifting the pairing register, or exposing a
region that was buried. The metrics below capture that.

Metrics computed
----------------
Global (RNAfold -p equivalent):
  ddG_mfe          MFE(mut) − MFE(wt)                      [the classical number]
  ddG_ensemble     G_ens(mut) − G_ens(wt)
  bpp_euclidean    Euclidean distance between base-pair probability matrices
                   (the RNAsnp approach)
  bpp_pearson      correlation between the two matrices
  rel_entropy      position-wise marginal Kullback-Leibler divergence between
                   the WT and mutant pairing distributions
                   (a remuRNA-style measure; see the note below)
  pairs_lost / pairs_gained   base pairs with p > 0.5 in one but not the other

Local accessibility (RNAplfold equivalent, W and L configurable):
  max_dP_unpaired  largest position-wise change in unpaired probability
  mean_abs_dP      mean |ΔP_unpaired| across the precursor
  seed_dP          mean ΔP_unpaired over the seed region, when given

Note on relative entropy
------------------------
remuRNA computes the relative entropy between the full Boltzmann ensembles by
dynamic programming. Here it is computed on the POSITION-WISE MARGINALS: for
each nucleotide, the distribution over its possible partners (plus "unpaired")
is compared between WT and mutant, and the divergences are summed. This is a
close, cheap proxy that captures the same signal and is reported as such — it
is not identical to the remuRNA value and should not be labelled as one.

Shared parameters with the 3'UTR work
-------------------------------------
RNAplfold is run with W = 80 and L = 40 by default. These are the values agreed
for compatibility with the 3'UTR accessibility pipeline, so that P_unpaired
profiles from both sides are directly comparable.

Usage
-----
  # from the pipeline data, by miRNA name
  python3 scripts/compare_variant_structure.py --mirna MIR125A --variant 35:G>U

  # from a raw sequence
  python3 scripts/compare_variant_structure.py \
      --sequence GCUCCCC... --variant 35:G>U --name demo

  # tune the local-folding window
  python3 scripts/compare_variant_structure.py --mirna MIR16-1 \
      --variant 20:A>G --window 80 --span 40
"""

import os, sys, re, csv, argparse, subprocess

for pkg in ["numpy", "matplotlib", "pandas"]:
    try:
        __import__(pkg)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "--quiet"])

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

try:
    import RNA
except ImportError:
    print("[ERROR] ViennaRNA not available. pip install ViennaRNA")
    sys.exit(1)

# ── Args ──────────────────────────────────────────────────────────────────────
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--mirna", help="Precursor name as it appears in rnafold_summary.tsv")
ap.add_argument("--sequence", help="Raw precursor sequence (alternative to --mirna)")
ap.add_argument("--name", default=None, help="Label when using --sequence")
ap.add_argument("--variant", required=True, help="POS:REF>ALT, 1-based within the precursor (e.g. 35:G>U)")
ap.add_argument("--local", action="store_true",
                help="Use RNAplfold LOCAL folding (for long RNAs such as 3'UTRs). "
                     "Default is GLOBAL folding, which is correct for pre-miRNAs.")
ap.add_argument("--window", type=int, default=80, help="RNAplfold W, only with --local (default 80)")
ap.add_argument("--span",   type=int, default=40, help="RNAplfold L, only with --local (default 40)")
ap.add_argument("--seed",   default=None, help="Seed region as START-END, 1-based (optional)")
ap.add_argument("--shuffles", type=int, default=300,
                help="Dinucleotide shuffles per allele for the z-score decomposition "
                     "(default 300; set 0 to skip)")
ap.add_argument("--outdir", default="data/processed/variants")
args = ap.parse_args()

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT  = os.path.join(BASE, args.outdir)
os.makedirs(OUT, exist_ok=True)

# ── Style ─────────────────────────────────────────────────────────────────────
NAVY, OFFWHITE, GRAY = "#1B3A5C", "#F4F8FB", "#64748B"
WT_C, MUT_C = "#1A6B3A", "#E07B39"
RED, BLUE   = "#C0504D", "#2A6496"
plt.rcParams.update({"figure.facecolor": OFFWHITE, "axes.facecolor": OFFWHITE,
                     "font.family": "DejaVu Sans"})


# ══════════════════════════════════════════════════════════════════════════════
# Load the sequence
# ══════════════════════════════════════════════════════════════════════════════
def load_sequence():
    if args.sequence:
        return (args.name or "custom"), args.sequence.upper().replace("T", "U")
    if not args.mirna:
        print("[ERROR] Provide --mirna or --sequence")
        sys.exit(1)
    tsv = os.path.join(BASE, "data/processed/rnafold/rnafold_summary.tsv")
    if not os.path.exists(tsv):
        print(f"[ERROR] Not found: {tsv}")
        sys.exit(1)
    with open(tsv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["name"] == args.mirna:
                return args.mirna, row["sequence"].upper().replace("T", "U")
    print(f"[ERROR] '{args.mirna}' not found in rnafold_summary.tsv")
    sys.exit(1)


name, wt_seq = load_sequence()
n = len(wt_seq)

m = re.match(r"^(\d+):([ACGUT])>([ACGUT])$", args.variant.upper())
if not m:
    print("[ERROR] --variant must look like 35:G>U")
    sys.exit(1)
pos, ref, alt = int(m.group(1)), m.group(2).replace("T", "U"), m.group(3).replace("T", "U")

if not (1 <= pos <= n):
    print(f"[ERROR] Position {pos} outside the precursor (length {n})")
    sys.exit(1)

observed = wt_seq[pos - 1]
if observed != ref:
    print(f"[ERROR] Reference mismatch: position {pos} is '{observed}', not '{ref}'")
    print("        Check the coordinate is relative to the precursor, and that")
    print("        the strand has been handled (REF/ALT must be complemented on '-').")
    sys.exit(1)

mut_seq = wt_seq[:pos - 1] + alt + wt_seq[pos:]

print("=" * 70)
print(f"  {name}   {ref}{pos}{alt}")
print("=" * 70)
print(f"  Length         : {n} nt")
if args.local:
    print(f"  Accessibility  : LOCAL  (RNAplfold W = {args.window}, L = {args.span})")
    if args.span < n:
        print(f"  [WARN] L = {args.span} < length {n}: base pairs spanning more than")
        print(f"         {args.span} nt cannot form. For a pre-miRNA hairpin this")
        print(f"         distorts accessibility badly. Drop --local for precursors.")
else:
    print(f"  Accessibility  : GLOBAL (partition function) — correct for pre-miRNAs")


# ══════════════════════════════════════════════════════════════════════════════
# Dinucleotide-preserving shuffle (Altschul & Erikson 1985)
# ══════════════════════════════════════════════════════════════════════════════
def dinuc_shuffle(seq, rng, max_attempts=100):
    """Shuffle preserving length, mononucleotide AND dinucleotide frequencies."""
    n = len(seq)
    if n < 4:
        return seq
    edges = defaultdict(list)
    for i in range(n - 1):
        edges[seq[i]].append(seq[i + 1])
    first_char, last_char = seq[0], seq[-1]
    verts = list(edges.keys())
    for _ in range(max_attempts):
        new_edges = {v: list(e) for v, e in edges.items()}
        for v in new_edges:
            rng.shuffle(new_edges[v])
        last_edge = {v: new_edges[v][-1] for v in verts if v != last_char}
        ok = True
        for v in last_edge:
            seen, cur = set(), v
            while cur != last_char:
                if cur in seen or cur not in last_edge:
                    ok = False; break
                seen.add(cur); cur = last_edge[cur]
            if not ok: break
        if not ok:
            continue
        idx = {v: 0 for v in verts}
        out, cur, good = [first_char], first_char, True
        for _ in range(n - 1):
            if cur not in new_edges or idx[cur] >= len(new_edges[cur]):
                good = False; break
            nxt = new_edges[cur][idx[cur]]; idx[cur] += 1
            out.append(nxt); cur = nxt
        if good and len(out) == n:
            return "".join(out)
    return None


def gc_of(seq):
    return (seq.count("G") + seq.count("C")) / max(len(seq), 1)


def shuffle_null(seq, n_shuf, seed):
    """Fold n_shuf dinucleotide shuffles; return (mean, sd, n)."""
    rng = np.random.default_rng(seed)
    dgs = []
    for _ in range(n_shuf):
        sh = dinuc_shuffle(seq, rng)
        if sh is None:
            continue
        _, dg = RNA.fold(sh)
        dgs.append(dg)
    if len(dgs) < 10:
        return (np.nan, np.nan, len(dgs))
    a = np.array(dgs)
    return (float(a.mean()), float(a.std(ddof=1)), len(a))


# ══════════════════════════════════════════════════════════════════════════════
# Folding
# ══════════════════════════════════════════════════════════════════════════════
def fold_global(seq):
    """MFE + partition function + full base-pair probability matrix."""
    fc = RNA.fold_compound(seq)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, ens = fc.pf()
    raw = fc.bpp()
    N = len(seq)
    M = np.zeros((N + 1, N + 1))
    for i in range(1, N + 1):
        for j in range(i + 1, N + 1):
            p = raw[i][j]
            if p > 0:
                M[i, j] = M[j, i] = p
    return dict(seq=seq, ss=ss, mfe=mfe, ens=ens, bpp=M)


def accessibility(seq, W, L, local=False, bpp=None):
    """
    Position-wise P(unpaired).

    GLOBAL (default): derived from the full partition-function base-pair
    probability matrix. Correct for pre-miRNAs, whose defining stem spans
    the whole molecule.

    LOCAL (--local): RNAplfold with window W and max pair span L. Correct for
    long RNAs such as 3'UTRs, where only local structure is relevant. Do NOT
    use L < precursor length on a hairpin: pairs longer than L cannot form,
    and the resulting profile is badly wrong (r~0.1 vs global for miR-125a).
    """
    if not local:
        return 1.0 - bpp[1:, 1:].sum(axis=1)
    up = RNA.pfl_fold_up(seq, 1, W, L)
    N = len(seq)
    prof = np.zeros(N)
    for i in range(1, N + 1):
        try:
            prof[i - 1] = up[i][1]
        except Exception:
            prof[i - 1] = np.nan
    return prof


print("\n[STEP 1] Folding wild type and variant...")
wt  = fold_global(wt_seq)
mut = fold_global(mut_seq)
wt_acc  = accessibility(wt_seq,  args.window, args.span, args.local, wt["bpp"])
mut_acc = accessibility(mut_seq, args.window, args.span, args.local, mut["bpp"])
print("  done")


# ══════════════════════════════════════════════════════════════════════════════
# Metrics
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 2] Structural distance metrics")

ddg_mfe = mut["mfe"] - wt["mfe"]
ddg_ens = mut["ens"] - wt["ens"]

A, B = wt["bpp"][1:, 1:], mut["bpp"][1:, 1:]
diff = B - A
bpp_euclid = float(np.sqrt(np.sum(diff ** 2)))
flatA, flatB = A[np.triu_indices(n, 1)], B[np.triu_indices(n, 1)]
bpp_pearson = float(np.corrcoef(flatA, flatB)[0, 1]) if flatA.std() and flatB.std() else np.nan


def marginal_kl(A, B, eps=1e-10):
    """
    Position-wise marginal relative entropy.
    For each nucleotide, the distribution over partners (plus 'unpaired') is
    compared between WT and mutant; the divergences are summed.
    """
    total, per_pos = 0.0, np.zeros(A.shape[0])
    for i in range(A.shape[0]):
        pa = np.append(A[i], max(0.0, 1.0 - A[i].sum()))
        pb = np.append(B[i], max(0.0, 1.0 - B[i].sum()))
        pa = np.clip(pa, eps, None); pa /= pa.sum()
        pb = np.clip(pb, eps, None); pb /= pb.sum()
        k = float(np.sum(pa * np.log(pa / pb)))
        per_pos[i] = k
        total += k
    return total, per_pos


rel_ent, kl_pos = marginal_kl(A, B)

wt_pairs  = {(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0.5}
mut_pairs = {(i, j) for i in range(n) for j in range(i + 1, n) if B[i, j] > 0.5}
lost, gained = wt_pairs - mut_pairs, mut_pairs - wt_pairs

d_acc = mut_acc - wt_acc
imax = int(np.nanargmax(np.abs(d_acc)))
max_dP, mean_abs_dP = float(d_acc[imax]), float(np.nanmean(np.abs(d_acc)))

# ── z-score decomposition: how much of ΔΔG is composition? ───────────────────
z_wt = z_mut = dz = np.nan
mu_wt = sd_wt = mu_mut = sd_mut = np.nan
ddg_comp = ddg_struct = pct_comp = np.nan
if args.shuffles > 0:
    print(f"\n[STEP 2b] z-score decomposition ({args.shuffles} shuffles per allele)")
    mu_wt,  sd_wt,  n_wt  = shuffle_null(wt_seq,  args.shuffles, 11)
    mu_mut, sd_mut, n_mut = shuffle_null(mut_seq, args.shuffles, 11)
    if not (np.isnan(sd_wt) or np.isnan(sd_mut)):
        z_wt  = (wt["mfe"]  - mu_wt)  / sd_wt
        z_mut = (mut["mfe"] - mu_mut) / sd_mut
        dz    = z_mut - z_wt
        # the null shifts because the mutation changed composition
        ddg_comp   = mu_mut - mu_wt
        ddg_struct = ddg_mfe - ddg_comp
        if abs(ddg_mfe) > 0.05:
            pct_comp = 100.0 * ddg_comp / ddg_mfe
        print(f"  WT   ΔG={wt['mfe']:7.2f}  null mean={mu_wt:7.2f}  SD={sd_wt:5.2f}  z={z_wt:+7.3f}  GC={gc_of(wt_seq):.4f}")
        print(f"  MUT  ΔG={mut['mfe']:7.2f}  null mean={mu_mut:7.2f}  SD={sd_mut:5.2f}  z={z_mut:+7.3f}  GC={gc_of(mut_seq):.4f}")
        print(f"  Δz                   : {dz:+.3f}  (SDs of its own null)")
        print(f"  ΔΔG from composition : {ddg_comp:+.2f} kcal/mol"
              + (f"   ({pct_comp:.0f}% of ΔΔG)" if not np.isnan(pct_comp) else ""))
        print(f"  ΔΔG from restructuring: {ddg_struct:+.2f} kcal/mol"
              + (f"   ({100-pct_comp:.0f}% of ΔΔG)" if not np.isnan(pct_comp) else ""))
        print("  (the null shifts because changing a nucleotide changes composition;")
        print("   only the remainder is genuine structural reorganisation)")

seed_dP = np.nan
seed_rng = None
if args.seed:
    s0, s1 = [int(x) for x in args.seed.split("-")]
    seed_rng = (s0, s1)
    seed_dP = float(np.nanmean(d_acc[s0 - 1:s1]))

print(f"  ΔΔG (MFE)            : {ddg_mfe:+.2f} kcal/mol      <- the classical metric")
print(f"  ΔΔG (ensemble)       : {ddg_ens:+.2f} kcal/mol")
print(f"  bpp Euclidean dist.  : {bpp_euclid:.4f}             <- RNAsnp-style")
print(f"  bpp Pearson r        : {bpp_pearson:.4f}")
print(f"  Relative entropy     : {rel_ent:.4f}                <- remuRNA-style (marginal)")
print(f"  Base pairs lost      : {len(lost)}")
print(f"  Base pairs gained    : {len(gained)}")
print(f"  max ΔP_unpaired      : {max_dP:+.4f} at position {imax+1}")
print(f"  mean |ΔP_unpaired|   : {mean_abs_dP:.4f}")
if seed_rng:
    print(f"  seed ΔP_unpaired     : {seed_dP:+.4f}  (positions {seed_rng[0]}-{seed_rng[1]})")

print(f"\n  WT  {wt['ss']}")
print(f"  MUT {mut['ss']}")
changed = "".join("^" if a != b else " " for a, b in zip(wt["ss"], mut["ss"]))
print(f"      {changed}")
print(f"  Structure positions changed: {changed.count('^')} / {n}")

# ══════════════════════════════════════════════════════════════════════════════
# Figures
# ══════════════════════════════════════════════════════════════════════════════
print("\n[STEP 3] Figures")
tag = f"{name}_{ref}{pos}{alt}"
MODE = (f"RNAplfold W={args.window}, L={args.span}" if args.local
        else "global partition function")

# ── Fig 1: differential dot plot + accessibility ──────────────────────────────
fig = plt.figure(figsize=(17, 9.5), facecolor=OFFWHITE)
gs = fig.add_gridspec(3, 2, height_ratios=[2.1, 0.85, 0.85],
                      width_ratios=[1, 1], hspace=0.42, wspace=0.22)
fig.suptitle(f"{name}   {ref}{pos}{alt}   —   Wild type vs variant\n"
             f"Ensemble base-pairing and accessibility ({MODE})",
             fontsize=15, fontweight="bold", color=NAVY, y=0.97)

# 1a. split dot plot: upper = WT, lower = mutant
ax = fig.add_subplot(gs[0, 0])
split = np.zeros_like(A)
iu = np.triu_indices(n, 1)
il = np.tril_indices(n, -1)
split[iu] = A[iu]
split[il] = B[il]
ax.imshow(split, cmap="Greys", vmin=0, vmax=1, origin="upper")
ax.plot([0, n - 1], [0, n - 1], color=NAVY, lw=0.8)
ax.axvline(pos - 1, color=RED, lw=0.9, alpha=0.75)
ax.axhline(pos - 1, color=RED, lw=0.9, alpha=0.75)
ax.text(0.97, 0.05, "WT", transform=ax.transAxes, ha="right", fontsize=13,
        fontweight="bold", color=WT_C)
ax.text(0.03, 0.95, "MUT", transform=ax.transAxes, va="top", fontsize=13,
        fontweight="bold", color=MUT_C)
ax.set_xlabel("Position j", fontsize=10); ax.set_ylabel("Position i", fontsize=10)
ax.set_title("Base-pair probability matrix\nupper = WT · lower = variant",
             fontweight="bold", color=NAVY, fontsize=12)

# 1b. difference heatmap
ax = fig.add_subplot(gs[0, 1])
vmax = max(float(np.abs(diff).max()), 1e-6)
im = ax.imshow(diff, cmap="RdBu_r", norm=TwoSlopeNorm(0, -vmax, vmax), origin="upper")
ax.axvline(pos - 1, color="#222222", lw=0.9, ls="--", alpha=0.8)
ax.axhline(pos - 1, color="#222222", lw=0.9, ls="--", alpha=0.8)
ax.set_xlabel("Position j", fontsize=10); ax.set_ylabel("Position i", fontsize=10)
ax.set_title("Differential dot plot   (variant − WT)\n"
             "red = pairing gained · blue = pairing lost",
             fontweight="bold", color=NAVY, fontsize=12)
cb = plt.colorbar(im, ax=ax, fraction=0.045)
cb.set_label("Δ pairing probability", fontsize=9)

# 1c. accessibility profiles
ax = fig.add_subplot(gs[1, :])
x = np.arange(1, n + 1)
ax.plot(x, wt_acc,  color=WT_C,  lw=1.7, label="WT")
ax.plot(x, mut_acc, color=MUT_C, lw=1.7, label="variant")
ax.axvline(pos, color=RED, lw=1.2, ls="--")
if seed_rng:
    ax.axvspan(seed_rng[0], seed_rng[1], color="#FFD700", alpha=0.25, label="seed")
ax.set_ylabel("P(unpaired)", fontsize=10)
ax.set_xlim(1, n)
ax.set_title(f"Position-wise accessibility  ({MODE})",
             fontweight="bold", color=NAVY, fontsize=11)
ax.legend(fontsize=9, ncol=3); ax.spines[["top", "right"]].set_visible(False)

# 1d. differential accessibility
ax = fig.add_subplot(gs[2, :])
ax.bar(x, d_acc, color=[RED if v > 0 else BLUE for v in d_acc], width=0.9)
ax.axhline(0, color="#333333", lw=0.8)
ax.axvline(pos, color=RED, lw=1.2, ls="--")
if seed_rng:
    ax.axvspan(seed_rng[0], seed_rng[1], color="#FFD700", alpha=0.25)
ax.annotate(f"max Δ = {max_dP:+.3f}", xy=(imax + 1, d_acc[imax]),
            xytext=(imax + 1, d_acc[imax] * 1.45 if d_acc[imax] else 0.05),
            fontsize=9, color=NAVY, ha="center",
            arrowprops=dict(arrowstyle="->", color=NAVY, lw=1))
ax.set_xlabel("Position in precursor (nt)", fontsize=10)
ax.set_ylabel("Δ P(unpaired)\nvariant − WT", fontsize=9)
ax.set_xlim(1, n)
ax.set_title("Differential accessibility   red = more exposed · blue = more buried",
             fontweight="bold", color=NAVY, fontsize=11)
ax.spines[["top", "right"]].set_visible(False)

f1 = os.path.join(OUT, f"fig_{tag}_ensemble.png")
fig.savefig(f1, dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close(fig)
print(f"  Saved {os.path.basename(f1)}")

# ── Fig 2: why ΔΔG alone is not enough ────────────────────────────────────────
fig, axes = plt.subplots(1, 4, figsize=(21, 5.2), facecolor=OFFWHITE)
fig.suptitle("Beyond ΔΔG — what the ensemble metrics add",
             fontsize=15, fontweight="bold", color=NAVY, y=1.0)

ax = axes[0]
bars = ax.bar(["WT", "variant"], [wt["mfe"], mut["mfe"]],
              color=[WT_C, MUT_C], width=0.55, edgecolor="white")
span = min(wt["mfe"], mut["mfe"])
for b, v in zip(bars, [wt["mfe"], mut["mfe"]]):
    ax.text(b.get_x() + b.get_width() / 2, v * 0.5, f"{v:.1f}",
            ha="center", va="center", fontsize=13, fontweight="bold", color="white")
if not np.isnan(mu_wt):
    ax.plot([-0.4, 0.4], [mu_wt, mu_wt], color=GRAY, ls="--", lw=1.6)
    ax.plot([0.6, 1.4], [mu_mut, mu_mut], color=GRAY, ls="--", lw=1.6)
    ax.text(1.42, mu_mut, " shuffled\n null", fontsize=8, color=GRAY, va="center")
ax.set_ylim(span * 1.12, 0)
ax.set_ylabel("MFE ΔG (kcal/mol)", fontsize=10)
ax.set_title(f"A · The classical view\nΔΔG = {ddg_mfe:+.2f} kcal/mol",
             fontweight="bold", color=NAVY, fontsize=12)
ax.spines[["top", "right"]].set_visible(False)

# ── new panel: where does ΔΔG come from? ────────────────────────────────────
axd = axes[1]
if not np.isnan(ddg_comp):
    axd.bar(["ΔΔG"], [ddg_comp], color=GRAY, width=0.5,
            edgecolor="white", label=f"composition  {ddg_comp:+.2f}")
    axd.bar(["ΔΔG"], [ddg_struct], bottom=[ddg_comp], color=MUT_C, width=0.5,
            edgecolor="white", label=f"restructuring  {ddg_struct:+.2f}")
    axd.axhline(0, color="#333333", lw=0.9)
    axd.text(0, ddg_comp / 2, f"{abs(pct_comp):.0f}%", ha="center", va="center",
             fontsize=11, fontweight="bold", color="white")
    axd.text(0, ddg_comp + ddg_struct / 2, f"{abs(100-pct_comp):.0f}%", ha="center",
             va="center", fontsize=12, fontweight="bold", color="white")
    axd.set_ylabel("kcal/mol", fontsize=10)
    axd.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False)
    axd.set_title(f"B · Where ΔΔG comes from\nΔz = {dz:+.3f}",
                  fontweight="bold", color=NAVY, fontsize=12)
else:
    axd.text(0.5, 0.5, "run without --shuffles 0\nto get this panel",
             ha="center", va="center", transform=axd.transAxes, color=GRAY, fontsize=10)
    axd.set_title("B · ΔΔG decomposition", fontweight="bold", color=NAVY, fontsize=12)
axd.spines[["top", "right"]].set_visible(False)
axd.set_xticks([])

ax = axes[2]
ax.plot(x, kl_pos, color=NAVY, lw=1.5)
ax.fill_between(x, kl_pos, color=NAVY, alpha=0.25)
ax.axvline(pos, color=RED, lw=1.2, ls="--")
if seed_rng:
    ax.axvspan(seed_rng[0], seed_rng[1], color="#FFD700", alpha=0.25)
ax.set_xlabel("Position (nt)", fontsize=10)
ax.set_ylabel("KL divergence", fontsize=10)
ax.set_xlim(1, n)
ax.set_title(f"C · Where the ensemble changed\ntotal relative entropy = {rel_ent:.3f}",
             fontweight="bold", color=NAVY, fontsize=12)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[3]
# structure-change map: paired/unpaired state per position in each molecule
wt_p  = np.array([0 if c == "." else 1 for c in wt["ss"]])
mut_p = np.array([0 if c == "." else 1 for c in mut["ss"]])
STATE_COL = {
    "paired in both":   "#9BB8CC",
    "unpaired in both": "#E8EEF4",
    "pairing lost":     BLUE,
    "pairing gained":   RED,
}
cols = []
for a_, b_ in zip(wt_p, mut_p):
    if a_ and b_:       cols.append(STATE_COL["paired in both"])
    elif a_ and not b_: cols.append(STATE_COL["pairing lost"])
    elif b_ and not a_: cols.append(STATE_COL["pairing gained"])
    else:               cols.append(STATE_COL["unpaired in both"])

ax.bar(x, np.ones(n), width=1.0, color=cols, linewidth=0)
ax.axvline(pos, color="#111111", lw=1.6, zorder=5)
ax.text(pos, 1.05, f"{ref}{pos}{alt}", ha="center", fontsize=9,
        fontweight="bold", color=NAVY)
if seed_rng:
    ax.plot([seed_rng[0], seed_rng[1]], [-0.07, -0.07], lw=5,
            color="#FFD700", solid_capstyle="butt", clip_on=False)
    ax.text((seed_rng[0] + seed_rng[1]) / 2, -0.16, "seed", ha="center",
            fontsize=8.5, color="#9A7B00", fontweight="bold")
ax.set_xlim(0.5, n + 0.5); ax.set_ylim(-0.22, 1.35)
ax.set_yticks([])
ax.set_xlabel("Position in precursor (nt)", fontsize=10)
ax.set_title(f"D · Structure-change map\n{changed.count('^')} of {n} positions changed state",
             fontweight="bold", color=NAVY, fontsize=12)
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in STATE_COL.values()]
ax.legend(handles, list(STATE_COL.keys()), fontsize=7.5, ncol=2,
          loc="upper center", bbox_to_anchor=(0.5, 1.02), frameon=False,
          handlelength=1.1, columnspacing=1.0)
for sp in ax.spines.values():
    sp.set_visible(False)

plt.tight_layout(rect=[0, 0, 1, 0.88])
f2 = os.path.join(OUT, f"fig_{tag}_metrics.png")
fig.savefig(f2, dpi=300, bbox_inches="tight", facecolor=OFFWHITE)
plt.close(fig)
print(f"  Saved {os.path.basename(f2)}")

# ══════════════════════════════════════════════════════════════════════════════
# Output table
# ══════════════════════════════════════════════════════════════════════════════
row = {
    "name": name, "variant": f"{ref}{pos}{alt}", "length": n,
    "accessibility_mode": "local" if args.local else "global",
    "plfold_W": args.window if args.local else "",
    "plfold_L": args.span if args.local else "",
    "wt_mfe": round(wt["mfe"], 2), "mut_mfe": round(mut["mfe"], 2),
    "ddG_mfe": round(ddg_mfe, 3),
    "wt_ensemble_dg": round(wt["ens"], 2), "mut_ensemble_dg": round(mut["ens"], 2),
    "ddG_ensemble": round(ddg_ens, 3),
    "bpp_euclidean": round(bpp_euclid, 4),
    "bpp_pearson": round(bpp_pearson, 4),
    "rel_entropy_marginal": round(rel_ent, 4),
    "pairs_lost": len(lost), "pairs_gained": len(gained),
    "struct_positions_changed": changed.count("^"),
    "z_wt":  round(z_wt, 3)  if not np.isnan(z_wt)  else "",
    "z_mut": round(z_mut, 3) if not np.isnan(z_mut) else "",
    "delta_z": round(dz, 3)  if not np.isnan(dz)    else "",
    "dg_null_wt":  round(mu_wt, 2)  if not np.isnan(mu_wt)  else "",
    "dg_null_mut": round(mu_mut, 2) if not np.isnan(mu_mut) else "",
    "ddG_composition": round(ddg_comp, 3)   if not np.isnan(ddg_comp)   else "",
    "ddG_structural":  round(ddg_struct, 3) if not np.isnan(ddg_struct) else "",
    "pct_ddG_composition": round(pct_comp, 1) if not np.isnan(pct_comp) else "",
    "gc_wt":  round(gc_of(wt_seq), 4),
    "gc_mut": round(gc_of(mut_seq), 4),
    "n_shuffles": args.shuffles,
    "max_dP_unpaired": round(max_dP, 4),
    "max_dP_position": imax + 1,
    "mean_abs_dP_unpaired": round(mean_abs_dP, 4),
    "seed_dP_unpaired": round(seed_dP, 4) if not np.isnan(seed_dP) else "",
    "wt_structure": wt["ss"], "mut_structure": mut["ss"],
}
out_tsv = os.path.join(OUT, "variant_structure_comparison.tsv")
write_header = not os.path.exists(out_tsv)
if not write_header:
    # Guard against schema drift: never append rows whose columns do not
    # match the existing header (that silently misaligns the table).
    with open(out_tsv, newline="", encoding="utf-8") as fh:
        existing_header = fh.readline().rstrip("\r\n").split("\t")
    if existing_header != list(row.keys()):
        print(f"[ERROR] {out_tsv} has a different header than this version writes.")
        print("        Archive or rename that file, then re-run. Nothing was appended.")
        sys.exit(1)
    # Skip exact duplicates of an already recorded name + variant + settings
    key_cols = ["name", "variant", "length", "plfold_W", "plfold_L"]
    with open(out_tsv, newline="", encoding="utf-8") as fh:
        for prev in csv.DictReader(fh, delimiter="\t"):
            if all(str(prev.get(k, "")) == str(row.get(k, "")) for k in key_cols):
                print(f"[INFO] {name} {ref}{pos}{alt} already in {out_tsv}; row not appended.")
                break
        else:
            prev = None
    if prev is not None:
        row = None
if row is not None:
    with open(out_tsv, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
        if write_header:
            w.writeheader()
        w.writerow(row)

# also save the profiles for downstream / exchange with the 3'UTR pipeline
prof = pd.DataFrame({
    "position": x, "nucleotide": list(wt_seq),
    "wt_P_unpaired": np.round(wt_acc, 5),
    "mut_P_unpaired": np.round(mut_acc, 5),
    "delta_P_unpaired": np.round(d_acc, 5),
    "kl_divergence": np.round(kl_pos, 6),
})
prof_path = os.path.join(OUT, f"profile_{tag}.tsv")
prof.to_csv(prof_path, sep="\t", index=False)

print(f"\n[OUTPUT]")
print(f"  {out_tsv}")
print(f"  {prof_path}")
print(f"  {f1}")
print(f"  {f2}")
print("\n  The profile file is the exchange format: position, nucleotide,")
print("  P_unpaired for WT and variant, and their difference — the same columns")
print("  the 3'UTR pipeline produces. NOTE: the metric is shared, but the folding")
print("  MODE is not — global for pre-miRNAs, local (W=80, L=40) for 3'UTRs.")
