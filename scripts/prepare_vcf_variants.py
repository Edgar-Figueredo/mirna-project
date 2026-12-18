#!/usr/bin/env python3
"""
prepare_vcf_variants.py
=======================
Turn a cohort or patient VCF into the variant table that the miRScope stages
read (one row per chrom:pos:REF>ALT), keeping only variants that can reach a
miRNA locus, plus de-identified cohort counts. Standard library only.

Scope filter (the same reach as stage 1, so nothing stage 1 could analyse is
dropped here):
  - within 60 nt of a curated Drosha anchor (MirGeneDB _pre, or miRBase 5p..3p
    arms), on either strand, or
  - inside a miRBase stem-loop (miRNA_primary_transcript).

What it does with each VCF record:
  - Splits multi-allelic sites into one row per ALT allele.
  - Keeps FILTER = PASS or '.' (use --keep-filtered to keep all).
  - Classifies SNV / indel / other; stage 1 analyses SNVs and reports the rest
    as excluded_non_snv (phase 1 decision).
  - Counts genotypes per ALT allele when the VCF has samples: carriers,
    heterozygous, homozygous, AC, AN, AF in the cohort. Without samples, it
    takes AC / AN / AF from INFO when present.
  - Normalises chromosome names to the 'chr' style of the annotations
    ('19' -> 'chr19'; 'MT' -> 'chrM').

No sample identifiers are written unless --carriers-out is given (they are
patient data: keep that file inside the secure environment).

Indexed VCF (--region with a bgzip file that has a sibling .tbi/.csi):
  Uses pysam's indexed fetch() to read only the matching region instead of
  scanning the whole file, when pysam is installed and an index exists next
  to the file. Optional: with no index, or without pysam, or without
  --region, this falls back unchanged to the plain sequential scan (the
  original, standard-library-only behaviour) -- same output either way.

Outputs (--outdir, default data/processed/vcf):
  vcf_variants.tsv     input for build_pri_mirna_loci.py --variants
  vcf_cohort_counts.tsv  mut_id -> carriers, het, hom, AC, AN, AF, FILTER, QUAL
  vcf_inventory.txt    what was read, kept and dropped, and why

Typical run (chromosome 19 pilot):
  python3 scripts/prepare_vcf_variants.py --vcf <cohort>.vcf.gz --region chr19 \\
          --outdir data/processed/chr19 --dry-run
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from build_pri_mirna_loci import load_mirbase, load_mirgenedb_pre  # noqa: E402

REACH = 60          # nt around a curated pre (= stage 1 sensitivity window)
COLS = ["mut_id", "gene", "confidence_tier", "chrom", "pos", "ref", "alt",
        "variant_class", "region", "disease", "pmid1", "rsids",
        "n_carriers", "af_cohort"]
COUNT_COLS = ["mut_id", "n_carriers", "n_het", "n_hom", "ac", "an", "af_cohort",
              "filter", "qual", "source"]


# ──────────────────────────────────────────────────────────────────────────────
# Pure helpers (unit-tested)
# ──────────────────────────────────────────────────────────────────────────────
def norm_chrom(c: str) -> str:
    c = c.strip()
    if c.startswith("chr"):
        return c
    if c in ("MT", "M"):
        return "chrM"
    return "chr" + c


def parse_region(text):
    """'chr19' or 'chr19:1000-2000' (1-based, inclusive) -> (chrom, start1, end1)."""
    if not text:
        return None
    m = re.match(r"^([^:]+)(?::(\d[\d,]*)-(\d[\d,]*))?$", text.strip())
    if not m:
        raise ValueError(f"bad region: {text}")
    c = norm_chrom(m.group(1))
    if m.group(2):
        return c, int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
    return c, None, None


def variant_class(ref: str, alt: str) -> str:
    if re.fullmatch(r"[ACGT]", ref) and re.fullmatch(r"[ACGT]", alt):
        return "SNV"
    if alt in ("*", ".") or alt.startswith("<") or "[" in alt or "]" in alt:
        return "other"
    if re.fullmatch(r"[ACGTN]+", ref) and re.fullmatch(r"[ACGTN]+", alt):
        return "indel" if len(ref) != len(alt) else "mnv"
    return "other"


def parse_info(info: str) -> dict:
    out = {}
    if info in ("", "."):
        return out
    for kv in info.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
        else:
            out[kv] = True
    return out


def count_genotypes(fmt: str, samples: list[str], allele: int):
    """(carriers, het, hom, ac, an) for ALT allele index `allele` (1-based)."""
    keys = fmt.split(":")
    if "GT" not in keys:
        return None
    gi = keys.index("GT")
    carriers = het = hom = ac = an = 0
    for s in samples:
        f = s.split(":")
        gt = f[gi] if gi < len(f) else "."
        alleles = [a for a in re.split(r"[/|]", gt) if a not in ("", ".")]
        if not alleles:
            continue
        an += len(alleles)
        k = sum(1 for a in alleles if a == str(allele))
        ac += k
        if k:
            carriers += 1
            if k == len(alleles) and len(alleles) > 1:
                hom += 1
            else:
                het += 1
    return carriers, het, hom, ac, an


class Reach:
    """Merged genomic intervals (any strand) where a variant can reach a miRNA locus."""

    def __init__(self, intervals):
        by = defaultdict(list)
        for c, s0, e, name in intervals:
            by[c].append((s0, e, name))
        self.iv = {}
        for c, lst in by.items():
            lst.sort()
            self.iv[c] = (lst, [x[0] for x in lst])
        self.maxlen = max((e - s for lst in by.values() for s, e, _ in lst), default=0)

    def names(self, chrom, pos1):
        if chrom not in self.iv:
            return []
        lst, starts = self.iv[chrom]
        i = bisect.bisect_right(starts, pos1 - 1)
        out = []
        j = i - 1
        while j >= 0 and lst[j][0] > pos1 - 1 - self.maxlen - 1:
            s, e, n = lst[j]
            if s <= pos1 - 1 < e:
                out.append(n)
            j -= 1
        return sorted(set(out))


def build_reach(base):
    raw = os.path.join(base, "data", "raw")
    pre, _ = load_mirgenedb_pre(os.path.join(raw, "mirgenedb.bed"))
    l2, stemloops = load_mirbase(os.path.join(raw, "hsa_mirbase.gff3"))
    iv = []
    for a in list(pre.values()) + list(l2.values()):
        name = a.get("anchor_name") or a["anchor_id"]
        iv.append((a["chrom"], max(0, a["start0"] - REACH), a["end"] + REACH, name))
    for sl in stemloops.values():
        iv.append((sl["chrom"], sl["start0"], sl["end"], sl["Name"]))
    return Reach(iv)


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def _read_samples(path):
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    return []


def _sequential_lines(path):
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                yield line


def open_vcf_records(path, region):
    """(samples, used_index, lines): `lines` yields raw VCF data-record text,
    one record per line, each ending in '\\n' -- header lines excluded.

    Uses pysam.TabixFile's indexed fetch() when `region` is given, `path` is
    bgzipped with a sibling `.tbi`/`.csi` index, and pysam is installed;
    otherwise returns the plain sequential scan (unchanged original
    behaviour). TabixFile is used instead of VariantFile deliberately: it
    returns each matching line exactly as stored on disk, with no VCF-level
    reparsing/reserialization -- VariantFile's str(record) was tried first
    and rejected because it silently reformats QUAL (e.g. "186.90" ->
    "186.9"), which this project's reproducibility rules do not allow.
    """
    index_path = None
    if region:
        for ext in (".tbi", ".csi"):
            if os.path.exists(path + ext):
                index_path = path + ext
                break
    if index_path:
        try:
            import pysam
        except ImportError:
            index_path = None

    if index_path:
        tf = pysam.TabixFile(path)
        samples = []
        for h in tf.header:
            if h.startswith("#CHROM"):
                samples = h.split("\t")[9:]
                break
        chrom, start1, end1 = region
        contigs = set(tf.contigs)
        fetch_chrom = (chrom if chrom in contigs
                        else chrom[3:] if chrom.startswith("chr") and chrom[3:] in contigs
                        else None)
        if fetch_chrom is not None:
            start0 = (start1 - 1) if start1 else None
            stop0 = end1 if end1 else None

            def _indexed_lines(tf=tf, fetch_chrom=fetch_chrom, start0=start0, stop0=stop0):
                try:
                    for line in tf.fetch(fetch_chrom, start0, stop0):
                        yield line + "\n"
                finally:
                    tf.close()

            return samples, True, _indexed_lines()
        tf.close()  # contig name in the index doesn't match the region; fall through

    return _read_samples(path), False, _sequential_lines(path)


# ──────────────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--base", default=os.path.dirname(HERE), help="project root")
    ap.add_argument("--vcf", required=True, help="VCF or VCF.gz (bgzip is fine)")
    ap.add_argument("--region", default=None, help="e.g. chr19 or chr19:1-5000000")
    ap.add_argument("--outdir", default=None, help="default <base>/data/processed/vcf")
    ap.add_argument("--keep-filtered", action="store_true", help="keep FILTER other than PASS/.")
    ap.add_argument("--carriers-out", default=None,
                    help="optional file with sample IDs per variant (patient data)")
    ap.add_argument("--dry-run", action="store_true", help="read and report; write nothing")
    args = ap.parse_args(argv)

    base = args.base
    out = args.outdir or os.path.join(base, "data", "processed", "vcf")
    region = parse_region(args.region)
    reach = build_reach(base)

    inv = Counter()
    chrom_seen = Counter()
    rows, counts, carriers = {}, {}, {}
    samples, used_index, vcf_lines = open_vcf_records(args.vcf, region)
    for line in vcf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            inv["malformed line"] += 1
            continue
        chrom = norm_chrom(f[0])
        chrom_seen[f[0]] += 1
        pos = int(f[1])
        if region and (chrom != region[0] or (region[1] and not region[1] <= pos <= region[2])):
            continue
        inv["records in region"] += 1
        filt, qual = f[6], f[5]
        if filt not in ("PASS", ".") and not args.keep_filtered:
            inv["dropped: FILTER not PASS"] += 1
            continue
        names = reach.names(chrom, pos)
        if not names:
            inv["dropped: outside miRNA reach"] += 1
            continue
        ref = f[3].upper()
        info = parse_info(f[7])
        rsid = f[2] if f[2] not in ("", ".") else ""
        for k, alt in enumerate(f[4].upper().split(","), start=1):
            cls = variant_class(ref, alt)
            if cls == "other" and alt in ("*", "."):
                inv["dropped: spanning/empty ALT"] += 1
                continue
            key = f"{chrom}:{pos}:{ref}>{alt}"
            if key in rows:
                inv["duplicate record merged"] += 1
                continue
            g = count_genotypes(f[8], f[9:], k) if len(f) > 9 and samples else None
            if g:
                c, het, hom, ac, an = g
                src = "genotypes"
                if ac == 0:
                    inv["dropped: no carrier in the samples"] += 1
                    continue
            else:
                def pick(name):
                    v = info.get(name)
                    if v in (None, True):
                        return ""
                    parts = str(v).split(",")
                    return parts[k - 1] if len(parts) >= k else parts[0]
                c = het = hom = ""
                ac, an = pick("AC"), info.get("AN", "") if info.get("AN") is not True else ""
                src = "INFO" if ac != "" else "none"
            af = ""
            try:
                af = f"{int(ac) / int(an):.6g}" if an not in ("", 0, "0") else ""
            except (TypeError, ValueError):
                pass
            if af == "" and not g:
                v = info.get("AF")
                if v not in (None, True):
                    parts = str(v).split(",")
                    af = parts[k - 1] if len(parts) >= k else parts[0]
            inv[f"kept: {cls}"] += 1
            rows[key] = dict(mut_id=key, gene=" | ".join(names), confidence_tier="",
                             chrom=chrom, pos=pos, ref=ref, alt=alt, variant_class=cls,
                             region="", disease="", pmid1="", rsids=rsid,
                             n_carriers=c, af_cohort=af)
            counts[key] = dict(mut_id=key, n_carriers=c, n_het=het, n_hom=hom, ac=ac,
                               an=an, af_cohort=af, filter=filt, qual=qual, source=src)
            if args.carriers_out and g:
                gi = f[8].split(":").index("GT")
                carriers[key] = [samples[i] for i, s in enumerate(f[9:])
                                 if str(k) in re.split(r"[/|]", s.split(":")[gi])]

    print(f"[VCF] {args.vcf}")
    print(f"  samples: {len(samples)}; region: {args.region or 'all'}")
    print(f"  indexed access: {'yes (tabix/csi fetch)' if used_index else 'no (sequential scan)'}")
    if region and inv["records in region"] == 0:
        print(f"  [WARNING] no record in {region[0]}; chromosomes seen: "
              f"{', '.join(c for c, _ in chrom_seen.most_common(5))}")
    for k, v in sorted(inv.items()):
        print(f"  {k}: {v}")
    loci = Counter(n for r in rows.values() for n in r["gene"].split(" | "))
    print(f"  variants kept: {len(rows)} in {len(loci)} miRNA loci")
    if args.dry_run:
        print(f"[DRY-RUN] nothing written. Would write {out}/vcf_variants.tsv, "
              f"vcf_cohort_counts.tsv, vcf_inventory.txt"
              + (" [WARNING] outdir exists: files would be overwritten"
                 if os.path.exists(os.path.join(out, "vcf_variants.tsv")) else ""))
        return 0

    os.makedirs(out, exist_ok=True)
    srt = sorted(rows, key=lambda k: (rows[k]["chrom"], int(rows[k]["pos"]), k))
    for name, cols, data in (("vcf_variants.tsv", COLS, rows),
                             ("vcf_cohort_counts.tsv", COUNT_COLS, counts)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(data[k] for k in srt)
    with open(os.path.join(out, "vcf_inventory.txt"), "w") as fh:
        fh.write(f"vcf: {args.vcf}\nregion: {args.region or 'all'}\nsamples: {len(samples)}\n")
        fh.write(f"reach: within {REACH} nt of a curated pre (MirGeneDB/miRBase arms) "
                 f"or inside a miRBase stem-loop, either strand\n")
        for k, v in sorted(inv.items()):
            fh.write(f"{k}: {v}\n")
        fh.write(f"variants kept: {len(rows)} in {len(loci)} miRNA loci\n")
    if args.carriers_out:
        with open(args.carriers_out, "w") as fh:
            fh.write("mut_id\tsamples\n")
            for k in srt:
                if k in carriers:
                    fh.write(f"{k}\t{','.join(carriers[k])}\n")
    print(f"[OUTPUT] {out}/vcf_variants.tsv, vcf_cohort_counts.tsv, vcf_inventory.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
