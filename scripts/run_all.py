"""
run_all.py
==========
Runs the whole miRScope analysis pipeline in dependency order.

Each stage declares the files it needs and the files it produces, so the
runner can skip stages whose outputs are already newer than their inputs.
That means you can re-run this safely after changing one script without
recomputing everything.

Usage
-----
  python3 scripts/run_all.py                     # run what needs running
  python3 scripts/run_all.py --dry-run           # show the plan only
  python3 scripts/run_all.py --force             # recompute everything
  python3 scripts/run_all.py --from ensemble     # start at a stage
  python3 scripts/run_all.py --only rnafold ensemble
  python3 scripts/run_all.py --skip zscore       # skip the slow one
  python3 scripts/run_all.py --fast              # skip all slow stages
  python3 scripts/run_all.py --list              # list stage keys

Notes
-----
  * Stages whose script file does not exist are reported and skipped.
  * By default the runner stops at the first failure; use --keep-going
    to continue with the remaining stages.
"""

import os, sys, time, argparse, subprocess, shutil

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(BASE, "scripts")
PROC    = os.path.join(BASE, "data/processed")
RAW     = os.path.join(BASE, "data/raw")

PY = sys.executable

# ══════════════════════════════════════════════════════════════════════════════
# PIPELINE DEFINITION
# ══════════════════════════════════════════════════════════════════════════════
# requires / produces are paths relative to the project root.
STAGES = [
    {
        "key": "crossref",
        "desc": "Rebuild cross-reference + master tables",
        "script": "regenerate_crossref.py",
        "args": [],
        "requires": ["data/raw/hsa.gff", "data/raw/mature.fa",
                     "data/processed/gencode_norm.txt"],
        "produces": ["data/processed/mimat_crossref.tsv",
                     "data/processed/master_table_arm_level.tsv",
                     "data/processed/master_table_gene_level.tsv"],
        "slow": False,
    },
    {
        "key": "rnafold",
        "desc": "Fold precursors (RNAfold MFE)",
        "script": "run_rnafold.py",
        "args": [],
        "requires": ["data/processed/mirna_sequences.fa"],
        "produces": ["data/processed/rnafold/mirna_rnafold.tsv"],
        "slow": False,
    },
    {
        "key": "dg",
        "desc": "ΔG analysis + tier merge (6 figures)",
        "script": "analyze_rnafold.py",
        "args": [],
        "requires": ["data/processed/rnafold/mirna_rnafold.tsv",
                     "data/processed/mimat_crossref.tsv"],
        "produces": ["data/processed/rnafold/rnafold_summary.tsv"],
        "slow": False,
    },
    {
        "key": "ensemble",
        "desc": "Boltzmann-ensemble metrics (partition function)",
        "script": "analyze_ensemble_metrics.py",
        "args": [],
        "requires": ["data/processed/rnafold/rnafold_summary.tsv"],
        "produces": ["data/processed/rnafold/ensemble_metrics.tsv"],
        "slow": True,
    },
    {
        "key": "lengthctrl",
        "desc": "Length-controlled reanalysis of ensemble metrics",
        "script": "analyze_ensemble_length_controlled.py",
        "args": [],
        "requires": ["data/processed/rnafold/ensemble_metrics.tsv"],
        "produces": ["data/processed/rnafold/ensemble_length_controlled.tsv"],
        "slow": False,
    },
    {
        "key": "zscore",
        "desc": "Dinucleotide-shuffle z-score (negative control)",
        "script": "analyze_shuffle_zscore.py",
        "args": ["--shuffles", "100"],
        "requires": ["data/processed/rnafold/rnafold_summary.tsv"],
        "produces": ["data/processed/rnafold/shuffle_zscore.tsv"],
        "slow": True,
    },
    {
        "key": "zscore_gc_controlled",
        "desc": "GC-controlled z-score adjustment",
        "script": "analyze_gc_controlled_zscore.py",
        "args": [],
        "requires": ["data/processed/rnafold/shuffle_zscore.tsv"],
        "produces": ["data/processed/rnafold/zscore_gc_controlled.tsv"],
        "slow": False,
    },
    {
        "key": "structfig",
        "desc": "Structure showcase + structural feature figures",
        "script": "visualize_rnafold.py",
        "args": [],
        "requires": ["data/processed/rnafold/rnafold_summary.tsv"],
        "produces": ["data/processed/rnafold/fig_structure_showcase.png"],
        "slow": False,
    },
    {
        "key": "structhtml",
        "desc": "Interactive HTML structure report",
        "script": "rna_structure_report.py",
        "args": ["--tier", "Tier1", "--top", "50"],
        "requires": ["data/processed/rnafold/rnafold_summary.tsv"],
        "produces": ["data/processed/rnafold/mirna_structures.html"],
        "slow": False,
    },
    {
        "key": "targets",
        "desc": "Target integration + gene-level collapse + TargetScan-conservation-vs-tier + "
                "functional annotation (TargetScan + miRDB + MyGene.info)",
        "script": "build_functional_table.py",
        "args": [],
        "requires": ["data/processed/master_table_arm_level.tsv", "data/processed/mimat_crossref.tsv"],
        "produces": [
            "data/processed/master_table_arm_with_targets.tsv",
            "data/processed/mirna_gene_functional.tsv",
            "data/processed/mirna_target_functional.tsv",
            "data/processed/target_integration_summary.tsv",
            "data/processed/targetscan/ts_tier_match.tsv",
        ],
        "slow": True,
    },
    {
        "key": "expression",
        "desc": "DASHR2 tissue expression integration",
        "script": "analyze_dashr_expression.py",
        "args": [],
        "requires": ["data/expression/dashr_loci_hg38.csv",
                     "data/processed/master_table_arm_level.tsv"],
        "produces": ["data/processed/expression/dashr_mirna_expression.tsv"],
        "slow": True,
    },
    {
        "key": "donut",
        "desc": "Functionally validated miRNAs donut",
        "script": "fig_validated_donut.py",
        "args": [],
        "requires": [],
        "produces": ["data/processed/hgmd/fig_validated_donut.png"],
        "slow": False,
    },
]

# ══════════════════════════════════════════════════════════════════════════════
# CLI
# ══════════════════════════════════════════════════════════════════════════════
ap = argparse.ArgumentParser()
ap.add_argument("--dry-run", action="store_true")
ap.add_argument("--force", action="store_true", help="Ignore up-to-date checks")
ap.add_argument("--fast", action="store_true", help="Skip stages marked slow")
ap.add_argument("--only", nargs="+", metavar="KEY")
ap.add_argument("--skip", nargs="+", metavar="KEY", default=[])
ap.add_argument("--from", dest="start_at", metavar="KEY")
ap.add_argument("--keep-going", action="store_true",
                help="Continue after a stage fails")
ap.add_argument("--list", action="store_true", help="List stage keys and exit")
args = ap.parse_args()

if args.list:
    print(f"\n{'key':<14}{'slow':<6}description")
    print("-" * 68)
    for s in STAGES:
        print(f"{s['key']:<14}{'yes' if s['slow'] else '':<6}{s['desc']}")
    sys.exit(0)


# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
def abspath(rel):
    return os.path.join(BASE, rel)


def newest_mtime(paths):
    times = [os.path.getmtime(abspath(p)) for p in paths if os.path.exists(abspath(p))]
    return max(times) if times else None


def oldest_mtime(paths):
    times = [os.path.getmtime(abspath(p)) for p in paths if os.path.exists(abspath(p))]
    return min(times) if times else None


def stage_status(st):
    """Return (action, reason)."""
    spath = os.path.join(SCRIPTS, st["script"])
    if not os.path.exists(spath):
        return ("missing", f"script not found: {st['script']}")

    missing_in = [p for p in st["requires"] if not os.path.exists(abspath(p))]
    if missing_in:
        return ("blocked", f"missing input: {os.path.basename(missing_in[0])}")

    if args.force:
        return ("run", "forced")

    out_t = oldest_mtime(st["produces"])
    if out_t is None:
        return ("run", "output missing")

    in_t = newest_mtime(st["requires"] + [os.path.join("scripts", st["script"])])
    if in_t is not None and in_t > out_t:
        return ("run", "inputs newer than outputs")

    return ("skip", "up to date")


def fmt_time(sec):
    if sec < 60:
        return f"{sec:.0f}s"
    m, s = divmod(int(sec), 60)
    return f"{m}m{s:02d}s"


# ══════════════════════════════════════════════════════════════════════════════
# SELECT STAGES
# ══════════════════════════════════════════════════════════════════════════════
selected = STAGES
if args.only:
    unknown = set(args.only) - {s["key"] for s in STAGES}
    if unknown:
        print(f"[ERROR] Unknown stage key(s): {', '.join(sorted(unknown))}")
        sys.exit(1)
    selected = [s for s in STAGES if s["key"] in args.only]
elif args.start_at:
    keys = [s["key"] for s in STAGES]
    if args.start_at not in keys:
        print(f"[ERROR] Unknown stage key: {args.start_at}")
        sys.exit(1)
    selected = STAGES[keys.index(args.start_at):]

selected = [s for s in selected if s["key"] not in args.skip]
if args.fast:
    selected = [s for s in selected if not s["slow"]]

# ══════════════════════════════════════════════════════════════════════════════
# PLAN
# ══════════════════════════════════════════════════════════════════════════════
print("=" * 74)
print("  miRScope pipeline")
print("=" * 74)
print(f"  Project : {BASE}")
print(f"  Python  : {PY}")
print(f"  Stages  : {len(selected)} selected of {len(STAGES)}")
print()

plan = []
for st in selected:
    action, reason = stage_status(st)
    plan.append((st, action, reason))

print(f"  {'stage':<14}{'action':<10}{'reason':<32}slow")
print("  " + "-" * 66)
for st, action, reason in plan:
    mark = {"run": "RUN", "skip": "skip", "blocked": "BLOCKED",
            "missing": "MISSING"}[action]
    short = reason if len(reason) <= 30 else reason[:27] + "..."
    print(f"  {st['key']:<14}{mark:<10}{short:<32}{'yes' if st['slow'] else ''}")

to_run = [p for p in plan if p[1] == "run"]
print(f"\n  -> {len(to_run)} stage(s) to execute")

if args.dry_run:
    print("\n[DRY RUN] Nothing was executed.")
    sys.exit(0)

if not to_run:
    print("\n[DONE] Everything is up to date.")
    sys.exit(0)

# ══════════════════════════════════════════════════════════════════════════════
# EXECUTE
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 74)
results = []
t_start = time.time()

for st, action, reason in plan:
    if action != "run":
        if action in ("blocked", "missing"):
            results.append((st["key"], action.upper(), 0.0))
        continue

    print(f"\n{'─' * 74}")
    print(f"▶  {st['key']}  —  {st['desc']}")
    print(f"   {st['script']} {' '.join(st['args'])}")
    print(f"{'─' * 74}")

    cmd = [PY, os.path.join(SCRIPTS, st["script"])] + st["args"]
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, cwd=BASE)
        dt = time.time() - t0
        if proc.returncode == 0:
            print(f"\n✓  {st['key']} finished in {fmt_time(dt)}")
            results.append((st["key"], "OK", dt))
        else:
            print(f"\n✗  {st['key']} FAILED (exit {proc.returncode}) "
                  f"after {fmt_time(dt)}")
            results.append((st["key"], "FAILED", dt))
            if not args.keep_going:
                print("\n[STOP] Use --keep-going to continue past failures.")
                break
    except KeyboardInterrupt:
        print(f"\n[INTERRUPTED] during {st['key']}")
        results.append((st["key"], "INTERRUPTED", time.time() - t0))
        break
    except Exception as e:
        dt = time.time() - t0
        print(f"\n✗  {st['key']} ERROR: {e}")
        results.append((st["key"], "ERROR", dt))
        if not args.keep_going:
            break

total = time.time() - t_start

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 74)
print("  SUMMARY")
print("=" * 74)
print(f"  {'stage':<16}{'status':<14}time")
print("  " + "-" * 46)
for key, status, dt in results:
    print(f"  {key:<16}{status:<14}{fmt_time(dt) if dt else ''}")

ok      = sum(1 for _, s, _ in results if s == "OK")
failed  = [k for k, s, _ in results if s in ("FAILED", "ERROR")]
blocked = [k for k, s, _ in results if s in ("BLOCKED", "MISSING")]

print(f"\n  Completed : {ok}")
if blocked:
    print(f"  Skipped   : {', '.join(blocked)}  (missing scripts or inputs)")
if failed:
    print(f"  Failed    : {', '.join(failed)}")
print(f"  Total time: {fmt_time(total)}")

sys.exit(1 if failed else 0)
