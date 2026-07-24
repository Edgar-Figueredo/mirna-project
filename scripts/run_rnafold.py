#!/usr/bin/env python3
"""
run_rnafold.py
==============
Batch secondary structure prediction for pre-miRNA sequences
using the ViennaRNA Python API (no binary required).

Input  : data/processed/mirna_sequences.fa
Outputs: data/processed/rnafold/
           mirna_rnafold.tsv   — name, length, sequence, structure, delta_G
           rnafold.log         — summary log

Usage:
    python3 scripts/run_rnafold.py
    python3 scripts/run_rnafold.py --jobs 8   # parallel threads
"""

import os
import sys
import re
import time
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

# ── Check ViennaRNA ───────────────────────────────────────────────────────────
try:
    import RNA
except ImportError:
    print("[ERROR] ViennaRNA Python package not found.")
    print("        Install with: pip install ViennaRNA")
    sys.exit(1)

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FASTA   = os.path.join(BASE, "data/processed/mirna_sequences.fa")
OUT_DIR = os.path.join(BASE, "data/processed/rnafold")
TSV_OUT = os.path.join(OUT_DIR, "mirna_rnafold.tsv")
LOG_OUT = os.path.join(OUT_DIR, "rnafold.log")

# ── Args ──────────────────────────────────────────────────────────────────────
parser = argparse.ArgumentParser()
parser.add_argument("--jobs", type=int, default=4,
                    help="Number of parallel threads (default: 4)")
args = parser.parse_args()

os.makedirs(OUT_DIR, exist_ok=True)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Parse FASTA
# ══════════════════════════════════════════════════════════════════════════════
print("=" * 60)
print(" RNAfold Batch Prediction — ViennaRNA Python API")
print(f" ViennaRNA version: {RNA.__version__}")
print("=" * 60)

sequences = []   # list of (name, sequence)
name = seq_lines = None

with open(FASTA) as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            if name and seq_lines:
                sequences.append((name, "".join(seq_lines).upper()))
            # Strip bedtools strand suffix: MIR21(+) → MIR21
            name      = line.lstrip(">").replace("(+)","").replace("(-)","").strip()
            seq_lines = []
        elif name:
            seq_lines.append(line)

if name and seq_lines:
    sequences.append((name, "".join(seq_lines).upper()))

print(f"\n[INFO] Sequences loaded : {len(sequences)}")
print(f"[INFO] Parallel jobs    : {args.jobs}")
print(f"[INFO] Output           : {TSV_OUT}\n")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Fold each sequence
# ══════════════════════════════════════════════════════════════════════════════
def fold_one(item):
    name, seq = item
    # RNA.fold() returns (dot-bracket structure, MFE in kcal/mol)
    structure, mfe = RNA.fold(seq)
    return (name, len(seq), seq, structure, round(mfe, 2))

print("[STEP 2] Running secondary structure prediction...")
t0      = time.time()
results = []
done    = 0
total   = len(sequences)

with ThreadPoolExecutor(max_workers=args.jobs) as pool:
    futures = {pool.submit(fold_one, s): s[0] for s in sequences}
    for future in as_completed(futures):
        try:
            results.append(future.result())
        except Exception as e:
            print(f"  [WARN] Failed: {futures[future]} — {e}")
        done += 1
        if done % 100 == 0 or done == total:
            elapsed = time.time() - t0
            pct     = done / total * 100
            eta     = (elapsed / done) * (total - done)
            print(f"  {done}/{total}  ({pct:.0f}%)  "
                  f"elapsed {elapsed:.0f}s  ETA {eta:.0f}s")

elapsed = time.time() - t0
print(f"\n[DONE] Folded {len(results)} sequences in {elapsed:.1f}s")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — Write TSV
# ══════════════════════════════════════════════════════════════════════════════
# Sort by name for reproducibility
results.sort(key=lambda r: r[0])

with open(TSV_OUT, "w") as fh:
    fh.write("name\tlength\tsequence\tstructure\tdelta_G\n")
    for name, length, seq, struct, mfe in results:
        fh.write(f"{name}\t{length}\t{seq}\t{struct}\t{mfe}\n")

print(f"[OUTPUT] Saved to: {TSV_OUT}")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4 — Quick summary
# ══════════════════════════════════════════════════════════════════════════════
dgs     = [r[4] for r in results]
lengths = [r[1] for r in results]

summary = (
    f"RNAfold summary — {len(results)} pre-miRNA sequences\n"
    f"ViennaRNA version : {RNA.__version__}\n"
    f"Runtime           : {elapsed:.1f}s  ({args.jobs} threads)\n"
    f"\nΔG (kcal/mol)\n"
    f"  Mean   : {sum(dgs)/len(dgs):.2f}\n"
    f"  Median : {sorted(dgs)[len(dgs)//2]:.2f}\n"
    f"  Min    : {min(dgs):.2f}\n"
    f"  Max    : {max(dgs):.2f}\n"
    f"\nLength (nt)\n"
    f"  Mean   : {sum(lengths)/len(lengths):.1f}\n"
    f"  Min    : {min(lengths)}\n"
    f"  Max    : {max(lengths)}\n"
)

print("\n" + summary)

with open(LOG_OUT, "w") as fh:
    fh.write(summary)

print(f"[LOG] Saved to: {LOG_OUT}")
print("\nNext step: python3 scripts/analyze_rnafold.py")