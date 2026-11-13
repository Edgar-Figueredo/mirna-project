#!/usr/bin/env python3
"""
fetch_target_annotations.py
===========================
Complete the gene annotation and RefSeq->symbol mapping used by the miRNAScope
Targets module, for the WHOLE prediction universe instead of only the genes that
appeared in a top-20 list (gene_annotations_cache.json covers ~63 % of it, and
refseq_symbol_cache.json maps ~45 % of miRDB's RefSeq transcripts).

Source: MyGene.info v3 (the same service scripts/build_functional_table.py used).
Writes NEW files only; the existing caches are never modified:
  data/processed/targets/gene_annotations_universe.json
  data/processed/targets/refseq_symbol_universe.json
Each file carries a "_meta" entry (source, query date, fields, counts).
The app prefers these files when they exist (mirscope/targets/sources.py).

Usage
-----
  miRNA_env/bin/python scripts/fetch_target_annotations.py --dry-run   # counts only, no network
  miRNA_env/bin/python scripts/fetch_target_annotations.py             # fetch (network)
Undo: delete the two *_universe.json files.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from datetime import datetime, timezone
from urllib import request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TS = os.path.join(BASE, "data/3UTR/hsa_ts_target_centric_MANE_overlap.csv")
MIRDB = os.path.join(BASE, "data/raw/miRDB_v6.0_prediction_result.txt.gz")
OUT_DIR = os.path.join(BASE, "data/processed/targets")
OUT_ANN = os.path.join(OUT_DIR, "gene_annotations_universe.json")
OUT_REF = os.path.join(OUT_DIR, "refseq_symbol_universe.json")
URL = "https://mygene.info/v3/query"
FIELDS = "symbol,name,entrezgene,go.BP.term,go.MF.term,go.CC.term,pathway.kegg.name,pathway.reactome.name"
BATCH = 1000


def post(q: list[str], scopes: str, fields: str) -> list[dict]:
    body = f"q={','.join(q)}&scopes={scopes}&fields={fields}&species=human".encode()
    req = request.Request(URL, data=body, headers={"Content-Type": "application/x-www-form-urlencoded",
                                                   "User-Agent": "miRNAScope-annotation-fetch"})
    with request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def terms(v, key="term") -> str:
    if v is None:
        return ""
    v = v if isinstance(v, list) else [v]
    return ";".join(sorted({x.get(key, "") for x in v if isinstance(x, dict) and x.get(key)}))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    symbols = set()
    with open(TS, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split(",")
        i = header.index("Gene_Symbol")
        for line in fh:
            symbols.add(line.split(",")[i])
    refseq = set()
    with gzip.open(MIRDB, "rt") as fh:
        for line in fh:
            if line.startswith("hsa-"):
                refseq.add(line.split("\t")[1])
    n_req = -(-len(symbols) // BATCH) + -(-len(refseq) // BATCH)
    print(f"TargetScan symbols : {len(symbols):,}")
    print(f"miRDB RefSeq IDs   : {len(refseq):,}")
    print(f"MyGene.info POSTs  : {n_req} (batches of {BATCH})")
    print(f"Would write        : {OUT_REF}\n                     {OUT_ANN}")
    for p in (OUT_ANN, OUT_REF):
        if os.path.exists(p):
            print(f"[ERROR] {p} exists; delete it first to refetch.")
            return 1
    if a.dry_run:
        print("[DRY RUN] No network request was made and nothing was written.")
        return 0

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    ref_map = {}
    ids = sorted(refseq)
    for k in range(0, len(ids), BATCH):
        for hit in post(ids[k:k + BATCH], "refseq", "symbol"):
            if hit.get("symbol") and not hit.get("notfound"):
                ref_map.setdefault(hit["query"], hit["symbol"])
        time.sleep(0.5)
    symbols |= set(ref_map.values())
    ann = {}
    syms = sorted(symbols)
    for k in range(0, len(syms), BATCH):
        for hit in post(syms[k:k + BATCH], "symbol", FIELDS):
            if hit.get("notfound") or hit["query"] in ann:
                continue
            go = hit.get("go") or {}
            pw = hit.get("pathway") or {}
            ann[hit["query"]] = {
                "entrez_id": str(hit.get("entrezgene", "")), "gene_name": hit.get("name", ""),
                "go_bp": terms(go.get("BP")), "go_mf": terms(go.get("MF")), "go_cc": terms(go.get("CC")),
                "kegg_pathway": terms(pw.get("kegg"), "name"), "reactome": terms(pw.get("reactome"), "name"),
            }
        time.sleep(0.5)
    meta = {"source": URL, "queried_at": now, "fields": FIELDS, "species": "human"}
    with open(OUT_REF, "w") as fh:
        json.dump({**ref_map, "_meta": {**meta, "n": len(ref_map), "queried": len(ids)}}, fh)
    with open(OUT_ANN, "w") as fh:
        json.dump({**ann, "_meta": {**meta, "n": len(ann), "queried": len(syms)}}, fh)
    print(f"[DONE] RefSeq mapped {len(ref_map):,}/{len(ids):,}; genes annotated {len(ann):,}/{len(syms):,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
