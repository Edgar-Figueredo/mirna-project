"""Draw a StructureRecord as a self-contained SVG from its STORED coordinates.

No layout or folding happens here. Every nucleotide is a <g class="nt ..."> with
data-pos (1-based), data-pair (1-based partner, 0 if unpaired), a circle, its
letter and a <title>. Every base pair is a <line class="bp bp-gc|bp-au|bp-gu|bp-other">
with data-i/data-j (1-based). The SVG carries its own <style>, so an exported
file looks the same as on screen.

Annotations (variants, ΔP(unpaired), motifs, RBP sites, extra cut marks) are
drawn on top through the `Annotation` interface. A WT-vs-MT side-by-side view is
prepared (`pair_diff`, `render_comparison_svg`) but not implemented yet.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from html import escape
from typing import Iterable, Literal, Sequence

from mirscope.structure.model import REGION_LABELS, StructureRecord

NT_R = 9.0
HEADER_H = 58.0
LEGEND_H = 64.0
MARGIN = 46.0

NUC_FILL = {"A": "#fde68a", "C": "#bfdbfe", "G": "#bbf7d0", "U": "#fecaca", "N": "#e5e7eb"}
REGION_FILL = {
    "seed": "#0f766e", "5p": "#99f6e4", "3p": "#c7d2fe",
    "apical_loop": "#fef3c7", "hairpin_loop": "#fef3c7", "bulge": "#ffedd5",
    "internal_loop": "#ffedd5", "multiloop": "#f3e8ff", "stem": "#f8fafc", "exterior": "#ffffff",
}
PAIR_FILL = {"GC": "#93c5fd", "AU": "#fcd34d", "GU": "#f9a8d4", "other": "#d1d5db", None: "#ffffff"}
CUT_STYLE = {"drosha": ("#7c3aed", "Drosha"), "dicer": ("#db2777", "Dicer")}

ColorMode = Literal["region", "nucleotide", "pair_type"]
AnnotationKind = Literal["variant", "delta_unpaired", "motif", "rbp", "cut"]


@dataclass(frozen=True)
class Annotation:
    """Something drawn on top of one nucleotide.

    pos   0-based precursor index
    kind  variant | delta_unpaired | motif | rbp | cut
    value variant: allele text ("C>U"); delta_unpaired: float in [-1, 1];
          motif / rbp / cut: optional free text
    label short text shown next to the mark and in its tooltip
    """
    pos: int
    kind: AnnotationKind
    value: float | str | None = None
    label: str = ""


def pair_type(a: str, b: str) -> str:
    """GC | AU | GU | other. Order-independent; DNA T is read as U."""
    pair = "".join(sorted([a.upper().replace("T", "U"), b.upper().replace("T", "U")]))
    return {"CG": "GC", "AU": "AU", "GU": "GU"}.get(pair, "other")


def nucleotide_class(n: str) -> str:
    n = n.upper().replace("T", "U")
    return n if n in ("A", "C", "G", "U") else "N"


def pair_diff(wt_pairs: Iterable[tuple[int, int]], mt_pairs: Iterable[tuple[int, int]]) -> dict[str, set]:
    """Pairs gained, lost and kept from WT to MT (for the planned WT-vs-MT view)."""
    wt, mt = set(wt_pairs), set(mt_pairs)
    return {"gained": mt - wt, "lost": wt - mt, "kept": wt & mt}


def render_comparison_svg(wt: StructureRecord, mt: StructureRecord, **kwargs) -> str:
    """WT vs MT side by side, gained pairs green and lost pairs red. Not implemented yet.

    Planned contract: same layout engine output for both (stored coordinates),
    pairs from each dot-bracket, differences from pair_diff(). MT structures are
    a different folding and must be labelled as such.
    """
    raise NotImplementedError("WT-vs-MT comparison view is planned, not implemented")


# ──────────────────────────────────────────────────────────────────────────────
# Geometry helpers (screen space, y down)
# ──────────────────────────────────────────────────────────────────────────────
def _screen_coords(rec: StructureRecord, orientation: str) -> tuple[list[float], list[float]]:
    if orientation == "auto":
        orientation = "horizontal" if rec.layout_type == "ladder" else "vertical"
    if orientation == "horizontal":
        # 90° rotation of the stored (y-up) ladder: stem runs left to right,
        # apical loop on the right, 5' strand on top (miRBase convention).
        return list(rec.y), list(rec.x)
    return list(rec.x), [-v for v in rec.y]


def _outward(xs, ys, k, partner, cx, cy) -> tuple[float, float]:
    n = len(xs)
    a, b = max(k - 1, 0), min(k + 1, n - 1)
    tx, ty = xs[b] - xs[a], ys[b] - ys[a]
    norm = math.hypot(tx, ty) or 1.0
    nx, ny = -ty / norm, tx / norm
    if partner[k] >= 0:
        ref = (xs[partner[k]], ys[partner[k]])           # away from the pairing partner
    else:
        # on a curved loop, away from the local centre of curvature; on a
        # straight run (local mean ~ the point itself), away from the drawing centre
        lo, hi = max(k - 3, 0), min(k + 3, n - 1)
        lx = sum(xs[lo:hi + 1]) / (hi - lo + 1)
        ly = sum(ys[lo:hi + 1]) / (hi - lo + 1)
        ref = (lx, ly) if math.hypot(xs[k] - lx, ys[k] - ly) > 2.0 else (cx, cy)
    if nx * (xs[k] - ref[0]) + ny * (ys[k] - ref[1]) < 0:
        nx, ny = -nx, -ny
    return nx, ny


def _fmt(v: float) -> str:
    return f"{v:.1f}"


# ──────────────────────────────────────────────────────────────────────────────
# Main renderer
# ──────────────────────────────────────────────────────────────────────────────
def render_svg(
    rec: StructureRecord,
    *,
    color_mode: ColorMode = "region",
    orientation: Literal["auto", "horizontal", "vertical"] = "auto",
    annotations: Sequence[Annotation] = (),
    highlight: Iterable[int] = (),
    show_header: bool = True,
    show_legend: bool = True,
) -> str:
    n = rec.length
    xs, ys = _screen_coords(rec, orientation)
    partner = rec.partner
    cx, cy = sum(xs) / n, sum(ys) / n
    normals = [_outward(xs, ys, k, partner, cx, cy) for k in range(n)]
    hl = set(highlight)

    minx, maxx = min(xs) - MARGIN, max(xs) + MARGIN
    miny, maxy = min(ys) - MARGIN, max(ys) + MARGIN
    top = miny - (HEADER_H if show_header else 0)
    bottom = maxy + (LEGEND_H if show_legend else 0)
    width = max(maxx - minx, 560.0)
    if width > maxx - minx:                       # centre narrow drawings
        pad = (width - (maxx - minx)) / 2
        minx -= pad
    height = bottom - top

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" class="mirscope-structure" '
        f'viewBox="{_fmt(minx)} {_fmt(top)} {_fmt(width)} {_fmt(height)}" '
        f'width="{_fmt(width)}" height="{_fmt(height)}" data-mi-id="{escape(rec.mi_id)}" '
        f'data-layout="{escape(rec.layout_type)}" font-family="Inter, Helvetica, Arial, sans-serif">',
        f"<style>{_CSS}</style>",
        f'<rect x="{_fmt(minx)}" y="{_fmt(top)}" width="{_fmt(width)}" height="{_fmt(height)}" fill="#ffffff"/>',
    ]

    if show_header:
        fold = (f"RNAfold {rec.viennarna_version}, default parameters"
                if rec.viennarna_version else "RNAfold (version not recorded)")
        mfe = f"MFE {rec.mfe:.1f} kcal/mol" if rec.mfe is not None else "MFE n/a"
        out.append(f'<g class="hdr" data-h="{_fmt(HEADER_H)}">')
        out.append(f'<text class="hdr1" x="{_fmt(minx + 14)}" y="{_fmt(top + 24)}">'
                   f'{escape(rec.name)} · {escape(rec.mi_id)} · {mfe} · {n} nt</text>')
        out.append(f'<text class="hdr2" x="{_fmt(minx + 14)}" y="{_fmt(top + 44)}">'
                   f'{escape(fold)} · layout: {escape(rec.layout_type)} (display only)</text>')
        out.append('</g>')

    # backbone
    out.append('<g class="backbone">')
    for k in range(n - 1):
        out.append(f'<line x1="{_fmt(xs[k])}" y1="{_fmt(ys[k])}" x2="{_fmt(xs[k + 1])}" y2="{_fmt(ys[k + 1])}"/>')
    out.append("</g>")

    # base pairs
    out.append('<g class="pairs">')
    for i, j in rec.pairs:
        t = pair_type(rec.sequence[i], rec.sequence[j])
        out.append(f'<line class="bp bp-{t.lower()}" data-i="{i + 1}" data-j="{j + 1}" '
                   f'x1="{_fmt(xs[i])}" y1="{_fmt(ys[i])}" x2="{_fmt(xs[j])}" y2="{_fmt(ys[j])}"/>')
    out.append("</g>")

    # cut sites (stored as "cut after index k")
    out.append('<g class="cuts">')
    for key, (enzyme, side) in {"drosha_5p": ("drosha", "5′"), "drosha_3p": ("drosha", "3′"),
                                "dicer_5p": ("dicer", "5p"), "dicer_3p": ("dicer", "3p")}.items():
        k = rec.cuts.get(key) if rec.cuts else None
        if k is None or not (0 <= k < n - 1):
            continue
        out.append(_cut_arrow(xs, ys, normals, partner, k, enzyme, f"{CUT_STYLE[enzyme][1]} {side}"))
    out.append("</g>")

    # nucleotides
    out.append('<g class="nts">')
    for k in range(n):
        base = rec.sequence[k]
        p = partner[k]
        region = rec.struct_regions[k]
        arm = rec.arm[k]
        seed = rec.seed[k]
        fill = _fill(rec, k, color_mode)
        dark = color_mode == "region" and seed is not None
        classes = ["nt", f"reg-{region}", f"nuc-{nucleotide_class(base)}"]
        if arm:
            classes.append(f"arm-{arm}")
        if seed is not None:
            classes.append("seed")
        if rec.flank[k]:
            classes.append("flank")
        if k in hl:
            classes.append("hl")
        if dark:
            classes.append("on-dark")
        tip = [f"{k + 1} {base}", REGION_LABELS.get(region, region)]
        if arm:
            tip.append(f"{arm} arm")
        in_mature = [m for m in rec.matures if m.start is not None and m.start <= k <= m.end]
        for m in in_mature:
            tip.append(f"{m.name} position {k - m.start + 1}" + (" (seed)" if m.seed_start <= k <= m.seed_end else ""))
        if rec.flank[k]:
            tip.append("flank (outside Drosha cuts)")
        tip.append(f"paired with {p + 1} {rec.sequence[p]} ({pair_type(base, rec.sequence[p])})" if p >= 0 else "unpaired")
        out.append(
            f'<g class="{" ".join(classes)}" data-pos="{k + 1}" data-pair="{p + 1 if p >= 0 else 0}" '
            f'data-region="{region}"><title>{escape(" · ".join(tip))}</title>'
            f'<circle cx="{_fmt(xs[k])}" cy="{_fmt(ys[k])}" r="{NT_R}" fill="{fill}"/>'
            f'<text x="{_fmt(xs[k])}" y="{_fmt(ys[k])}">{escape(base)}</text></g>')
    out.append("</g>")

    # numbering every 10 and 5'/3' ends
    out.append('<g class="numbers">')
    for k in range(9, n, 10):
        nx, ny = normals[k]
        out.append(f'<line x1="{_fmt(xs[k] + nx * 11)}" y1="{_fmt(ys[k] + ny * 11)}" '
                   f'x2="{_fmt(xs[k] + nx * 16)}" y2="{_fmt(ys[k] + ny * 16)}"/>'
                   f'<text x="{_fmt(xs[k] + nx * 25)}" y="{_fmt(ys[k] + ny * 25)}">{k + 1}</text>')
    for k, nb, label in ((0, 1, "5′"), (n - 1, n - 2, "3′")):
        dx, dy = xs[k] - xs[nb], ys[k] - ys[nb]
        d = math.hypot(dx, dy) or 1.0
        out.append(f'<text class="end" x="{_fmt(xs[k] + dx / d * 24)}" y="{_fmt(ys[k] + dy / d * 24)}">{label}</text>')
    out.append("</g>")

    if annotations:
        out.append(_annotations(rec, xs, ys, normals, annotations))

    if show_legend:
        out.append(_legend(rec, color_mode, minx + 14, maxy + 22))

    out.append("</svg>")
    return "".join(out)


def _fill(rec: StructureRecord, k: int, mode: str) -> str:
    if mode == "nucleotide":
        return NUC_FILL[nucleotide_class(rec.sequence[k])]
    if mode == "pair_type":
        p = rec.partner[k]
        return PAIR_FILL[pair_type(rec.sequence[k], rec.sequence[p]) if p >= 0 else None]
    if rec.seed[k] is not None:
        return REGION_FILL["seed"]
    if rec.arm[k]:
        return REGION_FILL[rec.arm[k]]
    return REGION_FILL.get(rec.struct_regions[k], "#ffffff")


def _cut_arrow(xs, ys, normals, partner, k, enzyme, label) -> str:
    color = CUT_STYLE[enzyme][0]
    mx, my = (xs[k] + xs[k + 1]) / 2, (ys[k] + ys[k + 1]) / 2
    # a paired neighbour's normal (away from its partner) is the reliable "outside"
    paired = [m for m in (k, k + 1) if partner[m] >= 0]
    use = paired if len(paired) == 1 else [k, k + 1]
    nx, ny = sum(normals[m][0] for m in use), sum(normals[m][1] for m in use)
    d = math.hypot(nx, ny) or 1.0
    nx, ny = nx / d, ny / d
    tip = (mx + nx * 11, my + ny * 11)
    tail = (mx + nx * 36, my + ny * 36)
    px, py = -ny, nx
    head = (f"{_fmt(tip[0])},{_fmt(tip[1])} "
            f"{_fmt(tip[0] + nx * 8 + px * 4.5)},{_fmt(tip[1] + ny * 8 + py * 4.5)} "
            f"{_fmt(tip[0] + nx * 8 - px * 4.5)},{_fmt(tip[1] + ny * 8 - py * 4.5)}")
    return (f'<g class="cut cut-{enzyme}" data-after="{k + 1}"><title>{escape(label)} cut between {k + 1} and {k + 2}</title>'
            f'<line x1="{_fmt(tail[0])}" y1="{_fmt(tail[1])}" x2="{_fmt(tip[0] + nx * 6)}" y2="{_fmt(tip[1] + ny * 6)}" '
            f'stroke="{color}"/><polygon points="{head}" fill="{color}"/>'
            f'<text x="{_fmt(mx + nx * 46)}" y="{_fmt(my + ny * 46)}" fill="{color}">{escape(label)}</text></g>')


def _annotations(rec, xs, ys, normals, annotations: Sequence[Annotation]) -> str:
    out = ['<g class="annotations">']
    # stagger labels of nearby marks so they do not overlap
    label_dist, last = {}, []
    for a in sorted(annotations, key=lambda a: a.pos):
        level = sum(1 for p in last if abs(p - a.pos) <= 3)
        label_dist[id(a)] = 34 + 15 * level
        last = [p for p in last if a.pos - p <= 3] + [a.pos]
    for a in annotations:
        if not 0 <= a.pos < rec.length:
            raise ValueError(f"annotation position {a.pos} outside 0..{rec.length - 1}")
        x, y = xs[a.pos], ys[a.pos]
        nx, ny = normals[a.pos]
        tip = escape(f"{a.pos + 1} · {a.kind}" + (f" · {a.value}" if a.value is not None else "") + (f" · {a.label}" if a.label else ""))
        if a.kind == "variant":
            body = (f'<circle cx="{_fmt(x)}" cy="{_fmt(y)}" r="13.5" class="ann-variant"/>'
                    f'<text class="ann-label" x="{_fmt(x + nx * label_dist[id(a)])}" y="{_fmt(y + ny * label_dist[id(a)])}">{escape(a.label or str(a.value or ""))}</text>')
        elif a.kind == "delta_unpaired":
            v = max(-1.0, min(1.0, float(a.value or 0.0)))
            col = _diverging(v)
            body = f'<circle cx="{_fmt(x)}" cy="{_fmt(y)}" r="12.5" class="ann-dp" stroke="{col}"/>'
        elif a.kind == "motif":
            body = f'<circle cx="{_fmt(x)}" cy="{_fmt(y)}" r="12.5" class="ann-motif"/>'
        elif a.kind == "rbp":
            body = f'<rect x="{_fmt(x - 12)}" y="{_fmt(y - 12)}" width="24" height="24" rx="3" class="ann-rbp"/>'
        elif a.kind == "cut":
            body = (f'<line x1="{_fmt(x + nx * 12)}" y1="{_fmt(y + ny * 12)}" x2="{_fmt(x + nx * 28)}" '
                    f'y2="{_fmt(y + ny * 28)}" class="ann-cut"/>')
        else:
            raise ValueError(f"unknown annotation kind {a.kind!r}")
        out.append(f'<g class="ann ann-{a.kind}-g" data-pos="{a.pos + 1}"><title>{tip}</title>{body}</g>')
    out.append("</g>")
    return "".join(out)


def _diverging(v: float) -> str:
    """-1 blue … 0 light grey … +1 red."""
    lo, mid, hi = (37, 99, 235), (226, 232, 240), (220, 38, 38)
    a, b, t = (mid, hi, v) if v >= 0 else (mid, lo, -v)
    return "#" + "".join(f"{round(a[i] + (b[i] - a[i]) * t):02x}" for i in range(3))


def _legend(rec, mode, x0, y0) -> str:
    if mode == "nucleotide":
        items = [(NUC_FILL[b], b) for b in "ACGU"]
    elif mode == "pair_type":
        items = [(PAIR_FILL["GC"], "G–C"), (PAIR_FILL["AU"], "A–U"), (PAIR_FILL["GU"], "G·U"), (PAIR_FILL[None], "unpaired")]
    else:
        items = [(REGION_FILL["seed"], "seed (nt 2–8)"), (REGION_FILL["5p"], "5p arm"), (REGION_FILL["3p"], "3p arm"),
                 (REGION_FILL["apical_loop"], "loop"), (REGION_FILL["bulge"], "bulge / internal loop"),
                 (REGION_FILL["stem"], "stem")]
    out = ['<g class="legend">']
    x = x0
    for fill, label in items:
        out.append(f'<circle cx="{_fmt(x + 7)}" cy="{_fmt(y0)}" r="7" fill="{fill}" stroke="#64748b" stroke-width="0.8"/>'
                   f'<text x="{_fmt(x + 19)}" y="{_fmt(y0 + 4)}">{escape(label)}</text>')
        x += 26 + 7.2 * len(label)
    y1 = y0 + 22
    x = x0
    for cls, label in (("bp-gc", "G–C"), ("bp-au", "A–U"), ("bp-gu", "G·U")):
        out.append(f'<line class="bp {cls}" x1="{_fmt(x)}" y1="{_fmt(y1)}" x2="{_fmt(x + 22)}" y2="{_fmt(y1)}"/>'
                   f'<text x="{_fmt(x + 28)}" y="{_fmt(y1 + 4)}">{label}</text>')
        x += 70
    for enzyme in ("drosha", "dicer"):
        color, name = CUT_STYLE[enzyme]
        out.append(f'<polygon points="{_fmt(x)},{_fmt(y1 - 4)} {_fmt(x)},{_fmt(y1 + 4)} {_fmt(x + 8)},{_fmt(y1)}" fill="{color}"/>'
                   f'<text x="{_fmt(x + 13)}" y="{_fmt(y1 + 4)}">{name} cut</text>')
        x += 92
    if rec.coord_mapping != "ok":
        out.append(f'<text class="warn" x="{_fmt(x0)}" y="{_fmt(y1 + 22)}">Arms, seeds and cuts not shown: '
                   f'{escape(rec.coord_mapping.replace("not_evaluable: ", ""))}</text>')
    elif not any(a in ("5p", "3p") for a in rec.arm):
        out.append(f'<text class="warn" x="{_fmt(x0)}" y="{_fmt(y1 + 22)}">'
                   f'Arm labels not evaluable (mature arms annotated as unknown or absent)</text>')
    out.append("</g>")
    return "".join(out)


_CSS = """
.mirscope-structure .backbone line{stroke:#94a3b8;stroke-width:1.6}
.mirscope-structure .bp{stroke-linecap:round}
.mirscope-structure .bp-gc{stroke:#1e3a8a;stroke-width:3.4}
.mirscope-structure .bp-au{stroke:#1e3a8a;stroke-width:1.9}
.mirscope-structure .bp-gu{stroke:#1e3a8a;stroke-width:1.9;stroke-dasharray:1.5 3.5}
.mirscope-structure .bp-other{stroke:#9ca3af;stroke-width:1.2}
.mirscope-structure .nt circle{stroke:#334155;stroke-width:1}
.mirscope-structure .nt text{font-size:10.5px;font-weight:700;fill:#0f172a;text-anchor:middle;dominant-baseline:central;pointer-events:none}
.mirscope-structure .nt.seed circle{stroke:#0f766e;stroke-width:1.6}
.mirscope-structure .nt.on-dark text{fill:#ffffff}
.mirscope-structure .nt.flank circle{stroke-dasharray:2 2}
.mirscope-structure .nt.hl circle,.mirscope-structure .nt.hover circle,.mirscope-structure .nt.partner circle{stroke:#f97316;stroke-width:3}
.mirscope-structure .bp.hover{stroke:#f97316}
.mirscope-structure .numbers text{font-size:10px;fill:#475569;text-anchor:middle;dominant-baseline:central}
.mirscope-structure .numbers line{stroke:#94a3b8;stroke-width:1}
.mirscope-structure .numbers .end{font-size:13px;font-weight:700;fill:#0f172a}
.mirscope-structure .cut line{stroke-width:2}
.mirscope-structure .cut text{font-size:10px;font-weight:700;text-anchor:middle;dominant-baseline:central}
.mirscope-structure .hdr1{font-size:15px;font-weight:800;fill:#0f172a}
.mirscope-structure .hdr2{font-size:11.5px;fill:#475569}
.mirscope-structure .legend text{font-size:11px;fill:#334155}
.mirscope-structure .legend .warn{fill:#b45309;font-weight:600}
.mirscope-structure .ann-variant{fill:none;stroke:#dc2626;stroke-width:2.6}
.mirscope-structure .ann-label{font-size:10.5px;font-weight:700;fill:#dc2626;text-anchor:middle;dominant-baseline:central}
.mirscope-structure .ann-dp{fill:none;stroke-width:4;opacity:.9}
.mirscope-structure .ann-motif{fill:none;stroke:#d97706;stroke-width:2;stroke-dasharray:3 2}
.mirscope-structure .ann-rbp{fill:none;stroke:#7c3aed;stroke-width:2}
.mirscope-structure .ann-cut{stroke:#111827;stroke-width:2}
"""
