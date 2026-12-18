#!/usr/bin/env python3
"""
find_il12_ifng_mirnas.py

Cruza las tablas ya anotadas (mirna_target_functional.tsv, mirna_gene_functional.tsv)
contra:
  (A) una lista curada de genes "core" del eje IL-12/IFN-gamma y genes MSMD conocidos
      (mencionados en los Specific Aims: TYK2, ITK, LY9, PDCD1, TNF, + eje canonico)
  (B) terminos GO/KEGG/Reactome relacionados a IL-12, IFN-gamma, activacion de
      macrofagos, Jak-STAT, tuberculosis (busqueda de texto sobre las columnas
      go_bp / go_mf / kegg_pathway / reactome ya anotadas en la tabla de targets)

Salidas (en data/processed/il12_ifng_candidates/):
  - direct_core_axis_hits.tsv       : filas target-level, target_gene en lista core
  - pathway_annotated_hits.tsv      : filas target-level, anotacion GO/KEGG/Reactome coincide
  - mirna_summary_il12_ifng.tsv     : 1 fila por miRNA con conteos agregados y evidencia
  - README_methodology.md           : que se hizo y como se definieron las listas
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parents[1] / "data" / "processed"
TARGET_TABLE = BASE / "mirna_target_functional.tsv"
GENE_TABLE = BASE / "mirna_gene_functional.tsv"
OUTDIR = BASE / "il12_ifng_candidates"
OUTDIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# (A) Lista curada de genes "core" del eje IL-12/IFN-gamma + genes MSMD conocidos
#     mencionados explicitamente en los Specific Aims.
# ---------------------------------------------------------------------------
CORE_AXIS_GENES = {
    # IL-12 / IL-23 y receptores
    "IL12A", "IL12B", "IL23A", "IL12RB1", "IL12RB2", "IL23R",
    # IL-18 (co-estimula produccion de IFN-gamma via NK/T)
    "IL18", "IL18R1", "IL18RAP",
    # IFN-gamma y receptor / senalizacion JAK-STAT
    "IFNG", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "TYK2",
    "STAT1", "STAT4", "STAT3",
    "IRF1", "IRF8", "IRF9",
    # Reguladores negativos de la via
    "SOCS1", "SOCS3", "PIAS1",
    # Efectores antimicobacterianos dependientes de IFN-gamma (activacion de macrofagos)
    "NOS2", "CYBB", "NCF1", "NCF2", "NCF4", "CYBA",
    "GBP1", "GBP2", "GBP5", "IRGM",
    # NF-kB / senalizacion innata rio abajo, relevante para produccion de IFN-gamma
    "IKBKG", "NFKB1", "NFKB2", "RELA", "REL", "MYD88", "IRAK4",
    "TLR2", "TLR4", "TLR9",
    "CD40", "CD40LG",
    # Diferenciacion Th1
    "TBX21", "RORC", "GATA3", "IL10",
    # Genes MSMD conocidos citados explicitamente en los Specific Aims
    "TYK2", "ITK", "LY9", "PDCD1", "TNF", "TNFRSF1A", "TNFRSF1B",
}

# ---------------------------------------------------------------------------
# (B) Terminos GO/KEGG/Reactome (busqueda amplia, insensible a mayus/minus)
#     sobre las columnas de anotacion funcional ya presentes en la tabla.
# ---------------------------------------------------------------------------
PATHWAY_PATTERNS = [
    r"interferon-gamma",
    r"interferon gamma",
    r"type ii interferon",
    r"interleukin-12",
    r"il-12",
    r"jak-stat signaling",
    r"tuberculosis",
    r"macrophage activation",
    r"t-helper 1",
    r"th1",
    r"toll-like receptor signaling",
    r"nod-like receptor signaling",
    r"natural killer cell mediated cytotoxicity",
    r"defense response to bacterium",
    r"antigen processing and presentation",
    r"cytokine-cytokine receptor interaction",
]
PATHWAY_RE = re.compile("|".join(PATHWAY_PATTERNS), re.IGNORECASE)

ANNOT_COLS = ["go_bp", "go_mf", "go_cc", "kegg_pathway", "reactome"]


def matched_terms(row):
    hits = set()
    for col in ANNOT_COLS:
        val = row.get(col, "") or ""
        for part in val.split(";"):
            part = part.strip()
            if part and PATHWAY_RE.search(part):
                hits.add(f"{col}:{part}")
    return hits


direct_rows = []
pathway_rows = []

# per-miRNA aggregation
agg = defaultdict(lambda: {
    "confidence_tier": None,
    "mirbase_5p": None, "mirbase_3p": None,
    "chrom": None, "strand": None,
    "core_targets": set(),
    "pathway_targets": set(),
    "pathway_terms": set(),
    "clip_support_core": False,
    "clip_support_pathway": False,
})

with open(TARGET_TABLE, newline="", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        mirna = row["mirna_name"]
        target = (row.get("target_gene") or "").strip()
        a = agg[mirna]
        a["confidence_tier"] = row.get("confidence_tier")
        a["mirbase_5p"] = row.get("mirbase_5p")
        a["mirbase_3p"] = row.get("mirbase_3p")
        a["chrom"] = row.get("chrom")
        a["strand"] = row.get("strand")

        is_core = target.upper() in CORE_AXIS_GENES
        terms = matched_terms(row)

        if is_core:
            direct_rows.append(row)
            a["core_targets"].add(target)
            if str(row.get("has_CLIP_support")).strip().lower() == "true":
                a["clip_support_core"] = True

        if terms:
            pathway_rows.append(row)
            a["pathway_targets"].add(target)
            a["pathway_terms"] |= terms
            if str(row.get("has_CLIP_support")).strip().lower() == "true":
                a["clip_support_pathway"] = True

# Write direct core-axis hits (target-level detail)
if direct_rows:
    fieldnames = list(direct_rows[0].keys())
    with open(OUTDIR / "direct_core_axis_hits.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(direct_rows)

# Write pathway-annotated hits (target-level detail)
if pathway_rows:
    fieldnames = list(pathway_rows[0].keys())
    with open(OUTDIR / "pathway_annotated_hits.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(pathway_rows)

# Write per-miRNA summary, sorted by strength of evidence
summary_rows = []
for mirna, a in agg.items():
    if not a["core_targets"] and not a["pathway_targets"]:
        continue
    summary_rows.append({
        "mirna_name": mirna,
        "confidence_tier": a["confidence_tier"],
        "mirbase_5p": a["mirbase_5p"],
        "mirbase_3p": a["mirbase_3p"],
        "chrom": a["chrom"],
        "strand": a["strand"],
        "n_core_axis_targets": len(a["core_targets"]),
        "core_axis_targets_hit": ";".join(sorted(a["core_targets"])),
        "clip_support_core_targets": a["clip_support_core"],
        "n_pathway_annotated_targets": len(a["pathway_targets"]),
        "pathway_evidence_terms": ";".join(sorted(a["pathway_terms"]))[:2000],
        "clip_support_pathway_targets": a["clip_support_pathway"],
    })

summary_rows.sort(key=lambda r: (-r["n_core_axis_targets"], -r["n_pathway_annotated_targets"]))

with open(OUTDIR / "mirna_summary_il12_ifng.tsv", "w", newline="", encoding="utf-8") as out:
    fieldnames = list(summary_rows[0].keys()) if summary_rows else []
    w = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
    w.writeheader()
    w.writerows(summary_rows)

n_core_mirnas = sum(1 for r in summary_rows if r["n_core_axis_targets"] > 0)
n_pathway_mirnas = sum(1 for r in summary_rows if r["n_pathway_annotated_targets"] > 0)

readme = f"""# Metodologia: miRNAs asociados a la via IL-12/IFN-gamma

Generado por scripts/find_il12_ifng_mirnas.py a partir de las tablas ya anotadas:
- data/processed/mirna_target_functional.tsv (nivel target, {sum(1 for _ in open(TARGET_TABLE))-1} filas)
- data/processed/mirna_gene_functional.tsv (nivel miRNA)

## (A) Genes "core" del eje IL-12/IFN-gamma (busqueda directa de targets)
Lista curada manualmente combinando (1) el eje canonico IL-12 -> IFN-gamma -> JAK/STAT
-> activacion de macrofagos, y (2) los genes MSMD ya conocidos citados en los
Specific Aims (TYK2, ITK, LY9, PDCD1, TNF):

{sorted(CORE_AXIS_GENES)}

## (B) Busqueda por anotacion funcional (GO/KEGG/Reactome), mas amplia
Se buscaron estos patrones (insensible a mayusculas) en las columnas go_bp, go_mf,
go_cc, kegg_pathway y reactome que ya vienen anotadas por target en la tabla:

{PATHWAY_PATTERNS}

## Resultados
- miRNAs con >=1 target directo en la lista core: {n_core_mirnas}
- miRNAs con >=1 target anotado a una via/termino GO-KEGG-Reactome relevante: {n_pathway_mirnas}

## Archivos de salida
- direct_core_axis_hits.tsv: cada fila = 1 par miRNA-target donde target_gene esta en
  la lista core (A). Nivel de detalle target-level, con toda la anotacion funcional
  original de la tabla.
- pathway_annotated_hits.tsv: cada fila = 1 par miRNA-target cuya anotacion GO/KEGG/
  Reactome coincide con alguno de los patrones (B). Puede incluir genes fuera de la
  lista core pero funcionalmente conectados a la via.
- mirna_summary_il12_ifng.tsv: 1 fila por miRNA, con conteos agregados de targets
  core y pathway, lista de genes/terminos, y soporte CLIP (evidencia experimental
  de union AGO/miRNA, cuando esta disponible).

## Limitaciones / proximos pasos sugeridos
- Esta es una anotacion in-silico basada en predicciones de targets (TargetScan/miRDB)
  y ontologias existentes; no implica validacion funcional.
- Se recomienda priorizar miRNAs con: (i) target directo en genes core, (ii) soporte
  CLIP (union AGO confirmada experimentalmente), y (iii) confidence_tier alto
  (Tier1/miRGeneDB) para el siguiente paso de asociacion con variantes geneticas
  de los pacientes MSMD.
- Un miRNA puede regular varios nodos de la via simultaneamente (p.ej. STAT1 +
  SOCS1): estos son candidatos de mayor interes por el potencial de desregular
  multiples puntos de control a la vez, como plantea la hipotesis del proyecto.
"""
(OUTDIR / "README_methodology.md").write_text(readme, encoding="utf-8")

print(f"OK. miRNAs con hit directo en genes core: {n_core_mirnas}")
print(f"OK. miRNAs con hit por anotacion GO/KEGG/Reactome: {n_pathway_mirnas}")
print(f"Filas direct_core_axis_hits.tsv: {len(direct_rows)}")
print(f"Filas pathway_annotated_hits.tsv: {len(pathway_rows)}")
print(f"Filas mirna_summary_il12_ifng.tsv: {len(summary_rows)}")
