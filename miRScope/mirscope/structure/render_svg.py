"""Draw a StructureRecord as a self-contained SVG from its STORED coordinates.

No layout or folding happens here: positions, pairs and numbering are the
record's. Every nucleotide is a <g class="nt ..."> with data-pos (1-based),
data-pair (1-based partner, 0 if unpaired), data-region and data-seg, a circle,
its letter and a <title>. Every base pair is a <line class="bp bp-gc|bp-au|bp-gu|bp-other">
with data-i/data-j (1-based).

On screen the SVG is transparent (background=None) and has no header or legend:
the viewer draws those around it. Exports pass background="#ffffff",
show_header=True and show_legend=True so the file stands on its own.

Colours come from STRUCT_PALETTE, which mirrors the "RNA structure" tokens in
mirscope/theme/tokens.css (a test keeps the two in sync).

Annotations (variants, ΔP(unpaired), motifs, RBP sites, extra cut marks) are
drawn on top through `Annotation`. For the planned WT-vs-MT view, `pair_styles`
restyles existing pairs (e.g. "lost") and `extra_pairs` draws pairs that are not
in the record (e.g. "gained" in the mutant); `render_comparison_svg` is a stub.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from html import escape
from typing import Iterable, Literal, Mapping, Sequence

from mirscope.structure.model import REGION_LABELS, StructureRecord

NT_R = 9.0
HEADER_H = 58.0
LEGEND_H = 70.0
MARGIN = 30.0

ColorMode = Literal["region", "nucleotide", "pair_type"]
AnnotationKind = Literal["variant", "delta_unpaired", "motif", "rbp", "cut"]


def _mix(hex_color: str, t: float, base: str = "#ffffff") -> str:
    """Tint: t=1 keeps the colour, t=0 gives `base`."""
    a = [int(hex_color[k:k + 2], 16) for k in (1, 3, 5)]
    b = [int(base[k:k + 2], 16) for k in (1, 3, 5)]
    return "#" + "".join(f"{round(b[i] + (a[i] - b[i]) * t):02x}" for i in range(3))


# Primitives (tokens.css) used by the structure palette
_P = {
    "navy": "#0b1f3a", "teal": "#159a9c", "indigo": "#4b35a8", "cyan": "#4bafc2",
    "blue": "#3b82f6", "violet": "#a78bfa", "seed": "#f59e0b", "red": "#ef4444",
    "gray-900": "#0f172a", "gray-500": "#64748b", "gray-200": "#dfe7ee", "gray-100": "#f8fafc",
    "viz-teal": "#1baf7a", "viz-blue": "#2a78d6", "viz-magenta": "#e87ba4", "gold": "#fbbf24",
}

# Mirrors tokens.css "RNA STRUCTURE" block. Keys are the token names without "--".
STRUCT_PALETTE = {
    "struct-stem":          _mix(_P["blue"], 0.10),
    "struct-terminal-loop": _mix(_P["violet"], 0.55),
    "struct-internal-loop": _mix(_P["violet"], 0.30),
    "struct-bulge":         _mix(_P["cyan"], 0.40),
    "struct-multiloop":     _mix(_P["indigo"], 0.25),
    "struct-unpaired":      _P["gray-100"],
    "struct-arm-5p":        _P["teal"],
    "struct-arm-3p":        _P["indigo"],
    "struct-seed":          _P["seed"],
    "struct-variant":       _P["red"],
    "struct-nt-stroke":     _P["gray-500"],
    "struct-backbone":      "#94a3b8",
    "struct-pair-gc":       _P["navy"],
    "struct-pair-au":       _P["blue"],
    "struct-pair-gu":       "#8b5cf6",
    "struct-pair-other":    "#9ca3af",
    "struct-drosha":        _P["indigo"],
    "struct-dicer":         "#c2519e",
    "struct-nt-a":          _mix(_P["viz-teal"], 0.35),
    "struct-nt-c":          _mix(_P["viz-blue"], 0.30),
    "struct-nt-g":          _mix(_P["gold"], 0.45),
    "struct-nt-u":          _mix(_P["viz-magenta"], 0.35),
}
S = STRUCT_PALETTE

REGION_FILL = {
    "stem": S["struct-stem"], "apical_loop": S["struct-terminal-loop"], "hairpin_loop": S["struct-terminal-loop"],
    "internal_loop": S["struct-internal-loop"], "bulge": S["struct-bulge"], "multiloop": S["struct-multiloop"],
    "exterior": S["struct-unpaired"],
}
NUC_FILL = {"A": S["struct-nt-a"], "C": S["struct-nt-c"], "G": S["struct-nt-g"], "U": S["struct-nt-u"], "N": "#e5e7eb"}
PAIR_FILL = {"GC": _mix(_P["navy"], 0.22), "AU": _mix(_P["blue"], 0.28), "GU": _mix("#8b5cf6", 0.30),
             "other": "#e5e7eb", None: "#ffffff"}
CUT_STYLE = {"drosha": (S["struct-drosha"], "Drosha"), "dicer": (S["struct-dicer"], "Dicer")}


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
    """WT vs MT side by side. Not implemented yet.

    Planned contract: two render_svg() calls on stored layouts; pairs from each
    dot-bracket; pair_diff() feeds pair_styles={p: "lost"} on the WT drawing and
    extra_pairs=[(i, j, "gained")] or pair_styles on the MT drawing; the SNV is an
    Annotation(kind="variant"). An MT structure is a different folding and must
    be labelled as such.
    """
    raise NotImplementedError("WT-vs-MT comparison view is planned, not implemented")


# ──────────────────────────────────────────────────────────────────────────────
# Geometry
# ──────────────────────────────────────────────────────────────────────────────
def screen_coords(rec: StructureRecord, orientation: str = "auto") -> tuple[list[float], list[float]]:
    """Stored (y-up) coordinates rotated/flipped to screen space. A rotation only."""
    if orientation == "auto":
        orientation = "horizontal" if rec.layout_type == "ladder" else "vertical"
    if orientation == "horizontal":
        # 90° rotation of the stored ladder: stem left to right, apical loop on the
        # right, 5' strand on top (miRBase convention).
        return list(rec.y), list(rec.x)
    return list(rec.x), [-v for v in rec.y]


def _outward(xs, ys, k, partner, cx, cy) -> tuple[float, float]:
    n = len(xs)
    a, b = max(k - 1, 0), min(k + 1, n - 1)
    tx, ty = xs[b] - xs[a], ys[b] - ys[a]
    norm = math.hypot(tx, ty) or 1.0
    nx, ny = -ty / norm, tx / norm
    if partner[k] >= 0:
        ref = (xs[partner[k]], ys[partner[k]])             # away from the pairing partner
    else:
        lo, hi = max(k - 3, 0), min(k + 3, n - 1)
        lx = sum(xs[lo:hi + 1]) / (hi - lo + 1)
        ly = sum(ys[lo:hi + 1]) / (hi - lo + 1)
        ref = (lx, ly) if math.hypot(xs[k] - lx, ys[k] - ly) > 2.0 else (cx, cy)
    if nx * (xs[k] - ref[0]) + ny * (ys[k] - ref[1]) < 0:
        nx, ny = -nx, -ny
    return nx, ny


class _Occupancy:
    """Keeps labels off nucleotides and off each other."""

    def __init__(self, xs, ys, r):
        self.circles = [(x, y, r + 2.0) for x, y in zip(xs, ys)]
        self.boxes: list[tuple[float, float, float, float]] = []

    def free(self, box) -> bool:
        x0, y0, x1, y1 = box
        for cx, cy, r in self.circles:
            dx = max(x0 - cx, 0, cx - x1)
            dy = max(y0 - cy, 0, cy - y1)
            if dx * dx + dy * dy < r * r:
                return False
        return all(x1 <= b0 or x0 >= b2 or y1 <= b1 or y0 >= b3 for b0, b1, b2, b3 in self.boxes)

    def clearance(self, box) -> float:
        """Smallest gap between the box and any nucleotide circle (negative = overlap)."""
        x0, y0, x1, y1 = box
        best = math.inf
        for cx, cy, r in self.circles:
            dx = max(x0 - cx, 0, cx - x1)
            dy = max(y0 - cy, 0, cy - y1)
            best = min(best, math.hypot(dx, dy) - r)
        return best

    def add(self, box) -> None:
        self.boxes.append(box)


def _text_box(x, y, text, size=10.0, pad=2.0):
    w = len(text) * size * 0.6 + pad * 2
    h = size * 1.25 + pad
    return (x - w / 2, y - h / 2, x + w / 2, y + h / 2)


def _fmt(v: float) -> str:
    return f"{v:.1f}"


# ──────────────────────────────────────────────────────────────────────────────
# Renderer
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
    background: str | None = None,
    pair_styles: Mapping[tuple[int, int], str] | None = None,
    extra_pairs: Iterable[tuple[int, int, str]] = (),
) -> str:
    n = rec.length
    xs, ys = screen_coords(rec, orientation)
    partner = rec.partner
    cx, cy = sum(xs) / n, sum(ys) / n
    normals = [_outward(xs, ys, k, partner, cx, cy) for k in range(n)]
    hl = set(highlight)
    seg_of = [0] * n
    for sg in rec.segments():
        for p in sg["positions"]:
            seg_of[p] = sg["id"]
    occ = _Occupancy(xs, ys, NT_R)
    pair_styles = pair_styles or {}

    # ── overlay labels first (they decide the drawing bounds) ───────────────
    cut_svgs = []
    for key, (enzyme, side) in {"drosha_5p": ("drosha", "5′"), "drosha_3p": ("drosha", "3′"),
                                "dicer_5p": ("dicer", "5p"), "dicer_3p": ("dicer", "3p")}.items():
        k = rec.cuts.get(key) if rec.cuts else None
        if k is None or not (0 <= k < n - 1):
            continue
        cut_svgs.append(_cut_arrow(xs, ys, normals, partner, k, enzyme, f"{CUT_STYLE[enzyme][1]} {side}", occ))
    ann_svg = _annotations(rec, xs, ys, normals, annotations, occ) if annotations else ""
    ends = []
    for k, nb, label in ((0, 1, "5′"), (n - 1, n - 2, "3′")):
        dx, dy = xs[k] - xs[nb], ys[k] - ys[nb]
        d = math.hypot(dx, dy) or 1.0
        for dist in (22, 30, 40):
            px, py = xs[k] + dx / d * dist, ys[k] + dy / d * dist
            box = _text_box(px, py, label, 13)
            if occ.free(box):
                break
        occ.add(box)
        ends.append(f'<text class="end" x="{_fmt(px)}" y="{_fmt(py)}">{label}</text>')
    numbers = []
    for k in range(9, n, 10):
        nx, ny = normals[k]
        for dist in (24, 31, 38):
            px, py = xs[k] + nx * dist, ys[k] + ny * dist
            box = _text_box(px, py, str(k + 1))
            if occ.free(box):
                occ.add(box)
                numbers.append(f'<line x1="{_fmt(xs[k] + nx * 11)}" y1="{_fmt(ys[k] + ny * 11)}" '
                               f'x2="{_fmt(xs[k] + nx * (dist - 8))}" y2="{_fmt(ys[k] + ny * (dist - 8))}"/>'
                               f'<text x="{_fmt(px)}" y="{_fmt(py)}">{k + 1}</text>')
                break

    # ── bounds: nucleotides + every placed label ─────────────────────────────
    bx0 = min([x - NT_R for x in xs] + [b[0] for b in occ.boxes]) - MARGIN
    bx1 = max([x + NT_R for x in xs] + [b[2] for b in occ.boxes]) + MARGIN
    by0 = min([y - NT_R for y in ys] + [b[1] for b in occ.boxes]) - MARGIN
    by1 = max([y + NT_R for y in ys] + [b[3] for b in occ.boxes]) + MARGIN
    top = by0 - (HEADER_H if show_header else 0)
    bottom = by1 + (LEGEND_H if show_legend else 0)
    width = bx1 - bx0
    if (show_header or show_legend) and width < 640:            # room for header/legend text
        pad = (640 - width) / 2
        bx0 -= pad
        width = 640.0
    height = bottom - top

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" class="mirscope-structure" '
        f'viewBox="{_fmt(bx0)} {_fmt(top)} {_fmt(width)} {_fmt(height)}" '
        f'width="{_fmt(width)}" height="{_fmt(height)}" data-mi-id="{escape(rec.mi_id)}" '
        f'data-layout="{escape(rec.layout_type)}" data-content="{_fmt(bx0)} {_fmt(by0)} {_fmt(width)} {_fmt(by1 - by0)}" '
        f'font-family="Inter, Helvetica, Arial, sans-serif">',
        f"<style>{_CSS}</style>",
    ]
    if background:
        out.append(f'<rect class="bg" x="{_fmt(bx0)}" y="{_fmt(top)}" width="{_fmt(width)}" height="{_fmt(height)}" fill="{background}"/>')

    if show_header:
        fold = (f"RNAfold {rec.viennarna_version}, default parameters"
                if rec.viennarna_version else "RNAfold (version not recorded)")
        mfe = f"MFE {rec.mfe:.1f} kcal/mol" if rec.mfe is not None else "MFE n/a"
        out.append(f'<text class="hdr1" x="{_fmt(bx0 + 14)}" y="{_fmt(top + 24)}">'
                   f'{escape(rec.name)} · {escape(rec.mi_id)} · {mfe} · {n} nt</text>')
        out.append(f'<text class="hdr2" x="{_fmt(bx0 + 14)}" y="{_fmt(top + 44)}">'
                   f'{escape(fold)} · layout: {escape(rec.layout_type)} (display only)</text>')

    # arm bands (under everything): 5p / 3p mature arms as translucent ribbons
    if color_mode == "region":
        out.append('<g class="arm-bands">')
        for arm in ("5p", "3p"):
            run: list[int] = []
            for k in range(n + 1):
                if k < n and rec.arm[k] == arm:
                    run.append(k)
                    continue
                if run:
                    pts = " ".join(f"{_fmt(xs[p])},{_fmt(ys[p])}" for p in run)
                    out.append(f'<polyline class="band band-{arm}" points="{pts}"/>')
                    run = []
        out.append("</g>")

    # backbone
    out.append('<g class="backbone">')
    for k in range(n - 1):
        out.append(f'<line x1="{_fmt(xs[k])}" y1="{_fmt(ys[k])}" x2="{_fmt(xs[k + 1])}" y2="{_fmt(ys[k + 1])}"/>')
    out.append("</g>")

    # base pairs (from the record), optional restyling and extra pairs
    out.append('<g class="pairs">')
    for i, j in rec.pairs:
        t = pair_type(rec.sequence[i], rec.sequence[j])
        extra = f" bp-{pair_styles[(i, j)]}" if (i, j) in pair_styles else ""
        out.append(f'<line class="bp bp-{t.lower()}{extra}" data-i="{i + 1}" data-j="{j + 1}" '
                   f'x1="{_fmt(xs[i])}" y1="{_fmt(ys[i])}" x2="{_fmt(xs[j])}" y2="{_fmt(ys[j])}"/>')
    for i, j, cls in extra_pairs:
        out.append(f'<line class="bp-extra bp-{escape(cls)}" data-i="{i + 1}" data-j="{j + 1}" '
                   f'x1="{_fmt(xs[i])}" y1="{_fmt(ys[i])}" x2="{_fmt(xs[j])}" y2="{_fmt(ys[j])}"/>')
    out.append("</g>")

    out.append('<g class="cuts">' + "".join(cut_svgs) + "</g>")

    # nucleotides
    out.append('<g class="nts">')
    for k in range(n):
        base = rec.sequence[k]
        p = partner[k]
        region = rec.struct_regions[k]
        arm = rec.arm[k]
        seed = rec.seed[k]
        classes = ["nt", f"reg-{region}", f"nuc-{nucleotide_class(base)}"]
        if arm:
            classes.append(f"arm-{arm}")
        if seed is not None:
            classes.append("seed")
        if rec.flank[k]:
            classes.append("flank")
        if k in hl:
            classes.append("hl")
        tip = [f"{k + 1} {base}", REGION_LABELS.get(region, region)]
        if arm:
            tip.append(f"{arm} arm")
        for m in rec.matures:
            if m.start is not None and m.start <= k <= m.end:
                tip.append(f"{m.name} position {k - m.start + 1}" + (" (seed)" if m.seed_start <= k <= m.seed_end else ""))
        if rec.flank[k]:
            tip.append("flank (outside Drosha cuts)")
        tip.append(f"paired with {p + 1} {rec.sequence[p]} ({pair_type(base, rec.sequence[p])})" if p >= 0 else "unpaired")
        out.append(
            f'<g class="{" ".join(classes)}" data-pos="{k + 1}" data-pair="{p + 1 if p >= 0 else 0}" '
            f'data-region="{region}" data-seg="{seg_of[k]}"><title>{escape(" · ".join(tip))}</title>'
            f'<circle cx="{_fmt(xs[k])}" cy="{_fmt(ys[k])}" r="{NT_R}" fill="{_fill(rec, k, color_mode)}"/>'
            f'<text x="{_fmt(xs[k])}" y="{_fmt(ys[k])}">{escape(base)}</text></g>')
    out.append("</g>")

    out.append('<g class="numbers">' + "".join(numbers) + "".join(ends) + "</g>")
    if ann_svg:
        out.append(ann_svg)
    if show_legend:
        out.append(_legend(rec, color_mode, bx0 + 14, by1 + 20))
    out.append("</svg>")
    return "".join(out)


def _fill(rec: StructureRecord, k: int, mode: str) -> str:
    if mode == "nucleotide":
        return NUC_FILL[nucleotide_class(rec.sequence[k])]
    if mode == "pair_type":
        p = rec.partner[k]
        return PAIR_FILL[pair_type(rec.sequence[k], rec.sequence[p]) if p >= 0 else None]
    if rec.seed[k] is not None:
        return S["struct-seed"]
    return REGION_FILL.get(rec.struct_regions[k], "#ffffff")


def _cut_arrow(xs, ys, normals, partner, k, enzyme, label, occ: _Occupancy) -> str:
    color = CUT_STYLE[enzyme][0]
    mx, my = (xs[k] + xs[k + 1]) / 2, (ys[k] + ys[k + 1]) / 2
    # Perpendicular to the cut backbone segment, pointing away from the nucleotides
    # around it (the opposite strand in a stem, the inside of a loop).
    tx, ty = xs[k + 1] - xs[k], ys[k + 1] - ys[k]
    d = math.hypot(tx, ty) or 1.0
    nx, ny = -ty / d, tx / d
    near = [(x, y) for i, (x, y) in enumerate(zip(xs, ys))
            if i not in (k, k + 1) and math.hypot(x - mx, y - my) < 70]
    if near:
        lx0 = sum(p[0] for p in near) / len(near)
        ly0 = sum(p[1] for p in near) / len(near)
        if nx * (mx - lx0) + ny * (my - ly0) < 0:
            nx, ny = -nx, -ny
    chosen, fallback, fallback_gap = None, None, -math.inf
    base = (nx, ny)
    # search outward first, then tilted up to ±50°, for a free arrow + label slot
    for ang in (0, 20, -20, 35, -35, 50, -50, 65, -65, 80, -80):
        ca, sa = math.cos(math.radians(ang)), math.sin(math.radians(ang))
        dx, dy = base[0] * ca - base[1] * sa, base[0] * sa + base[1] * ca
        # keep the label clear of its own arrow: push it out by half its width when
        # the arrow runs sideways
        lab_off = 10 + abs(dx) * (len(label) * 3.0 + 2)
        for length in (34, 46, 58, 70, 84, 100, 120, 145, 170):
            lx, ly = mx + dx * (length + lab_off), my + dy * (length + lab_off)
            box = _text_box(lx, ly, label, 10, 3)
            shaft = [_text_box(mx + dx * t, my + dy * t, "", 4, 3) for t in range(18, length + 1, 8)]
            if occ.free(box) and all(occ.free(b) for b in shaft):
                chosen = (length, lx, ly, box, shaft, dx, dy)
                break
            gap = occ.clearance(box)
            if gap > fallback_gap:
                fallback, fallback_gap = (length, lx, ly, box, shaft, dx, dy), gap
        if chosen:
            break
    if chosen is None:                      # crowded (e.g. long unpaired tails): the slot with most clearance
        chosen = fallback
    length, lx, ly, box, shaft, nx, ny = chosen
    tip = (mx + nx * 11, my + ny * 11)
    occ.add(box)
    for b in shaft:
        occ.add(b)
    tail = (mx + nx * length, my + ny * length)
    px, py = -ny, nx
    head = (f"{_fmt(tip[0])},{_fmt(tip[1])} "
            f"{_fmt(tip[0] + nx * 8 + px * 4.5)},{_fmt(tip[1] + ny * 8 + py * 4.5)} "
            f"{_fmt(tip[0] + nx * 8 - px * 4.5)},{_fmt(tip[1] + ny * 8 - py * 4.5)}")
    return (f'<g class="cut cut-{enzyme}" data-after="{k + 1}"><title>{escape(label)} cut between {k + 1} and {k + 2}</title>'
            f'<line x1="{_fmt(tail[0])}" y1="{_fmt(tail[1])}" x2="{_fmt(tip[0] + nx * 6)}" y2="{_fmt(tip[1] + ny * 6)}" '
            f'stroke="{color}"/><polygon points="{head}" fill="{color}"/>'
            f'<text x="{_fmt(lx)}" y="{_fmt(ly)}" fill="{color}">{escape(label)}</text></g>')


def _annotations(rec, xs, ys, normals, annotations: Sequence[Annotation], occ: _Occupancy) -> str:
    out = ['<g class="annotations">']
    for a in annotations:
        if not 0 <= a.pos < rec.length:
            raise ValueError(f"annotation position {a.pos} outside 0..{rec.length - 1}")
        x, y = xs[a.pos], ys[a.pos]
        nx, ny = normals[a.pos]
        tip = escape(f"{a.pos + 1} · {a.kind}" + (f" · {a.value}" if a.value is not None else "") + (f" · {a.label}" if a.label else ""))
        if a.kind == "variant":
            text = a.label or str(a.value or "")
            for dist in (30, 44, 58, 72, 86):
                lx, ly = x + nx * dist, y + ny * dist
                box = _text_box(lx, ly, text, 10.5, 3)
                if occ.free(box):
                    break
            occ.add(box)
            body = (f'<circle cx="{_fmt(x)}" cy="{_fmt(y)}" r="13.5" class="ann-variant"/>'
                    f'<line class="ann-leader" x1="{_fmt(x + nx * 14)}" y1="{_fmt(y + ny * 14)}" '
                    f'x2="{_fmt(lx - nx * 7)}" y2="{_fmt(ly - ny * 7)}"/>'
                    f'<text class="ann-label" x="{_fmt(lx)}" y="{_fmt(ly)}">{escape(text)}</text>')
        elif a.kind == "delta_unpaired":
            v = max(-1.0, min(1.0, float(a.value or 0.0)))
            body = f'<circle cx="{_fmt(x)}" cy="{_fmt(y)}" r="12.5" class="ann-dp" stroke="{_diverging(v)}"/>'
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
    """-1 blue … 0 light grey … +1 red (ΔΔG / ΔP polarity tokens)."""
    lo, mid, hi = (12, 74, 110), (230, 235, 238), (127, 29, 29)
    a, b, t = (mid, hi, v) if v >= 0 else (mid, lo, -v)
    return "#" + "".join(f"{round(a[i] + (b[i] - a[i]) * t):02x}" for i in range(3))


def legend_items(rec: StructureRecord, mode: str) -> list[tuple[str, str, str]]:
    """(kind, colour, label) for the current colour mode. Shared by the SVG legend and the viewer."""
    if mode == "nucleotide":
        return [("dot", NUC_FILL[b], b) for b in "ACGU"]
    if mode == "pair_type":
        return [("dot", PAIR_FILL["GC"], "G–C"), ("dot", PAIR_FILL["AU"], "A–U"),
                ("dot", PAIR_FILL["GU"], "G·U"), ("dot", PAIR_FILL[None], "Unpaired")]
    items = [("band", S["struct-arm-5p"], "5p arm"), ("band", S["struct-arm-3p"], "3p arm"),
             ("dot", S["struct-seed"], "Seed (2–8)"), ("dot", S["struct-stem"], "Stem"),
             ("dot", S["struct-terminal-loop"], "Terminal loop"), ("dot", S["struct-internal-loop"], "Internal loop"),
             ("dot", S["struct-bulge"], "Bulge")]
    if "multiloop" in rec.struct_regions:
        items.append(("dot", S["struct-multiloop"], "Multiloop"))
    items.append(("dash", S["struct-unpaired"], "Unpaired end"))
    return items


def _legend(rec, mode, x0, y0) -> str:
    out = ['<g class="legend">']
    x = x0
    for kind, fill, label in legend_items(rec, mode):
        if kind == "band":
            out.append(f'<line x1="{_fmt(x)}" y1="{_fmt(y0)}" x2="{_fmt(x + 16)}" y2="{_fmt(y0)}" stroke="{fill}" '
                       f'stroke-width="9" stroke-linecap="round" opacity=".3"/>')
        else:
            dash = ' stroke-dasharray="2 2"' if kind == "dash" else ""
            out.append(f'<circle cx="{_fmt(x + 8)}" cy="{_fmt(y0)}" r="6.5" fill="{fill}" stroke="{S["struct-nt-stroke"]}" stroke-width="0.8"{dash}/>')
        out.append(f'<text x="{_fmt(x + 21)}" y="{_fmt(y0 + 4)}">{escape(label)}</text>')
        x += 30 + 6.4 * len(label)
    y1 = y0 + 22
    x = x0
    for cls, label in (("bp-gc", "G–C"), ("bp-au", "A–U"), ("bp-gu", "G·U wobble")):
        out.append(f'<line class="bp {cls}" x1="{_fmt(x)}" y1="{_fmt(y1)}" x2="{_fmt(x + 22)}" y2="{_fmt(y1)}"/>'
                   f'<text x="{_fmt(x + 28)}" y="{_fmt(y1 + 4)}">{label}</text>')
        x += 46 + 6.4 * len(label)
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


_CSS = f"""
.mirscope-structure .band{{fill:none;stroke-width:25;stroke-linecap:round;stroke-linejoin:round}}
.mirscope-structure .band-5p{{stroke:{S["struct-arm-5p"]};opacity:.17}}
.mirscope-structure .band-3p{{stroke:{S["struct-arm-3p"]};opacity:.15}}
.mirscope-structure .backbone line{{stroke:{S["struct-backbone"]};stroke-width:1.7}}
.mirscope-structure .bp{{stroke-linecap:round}}
.mirscope-structure .bp-gc{{stroke:{S["struct-pair-gc"]};stroke-width:3.6}}
.mirscope-structure .bp-au{{stroke:{S["struct-pair-au"]};stroke-width:2.3}}
.mirscope-structure .bp-gu{{stroke:{S["struct-pair-gu"]};stroke-width:2.3;stroke-dasharray:1.2 3.6}}
.mirscope-structure .bp-other{{stroke:{S["struct-pair-other"]};stroke-width:1.4;stroke-dasharray:4 3}}
.mirscope-structure .bp-lost{{stroke:{S["struct-variant"]} !important;stroke-dasharray:5 4}}
.mirscope-structure .bp-extra{{stroke-width:2.6;stroke-dasharray:5 4;stroke-linecap:round}}
.mirscope-structure .bp-gained{{stroke:#047857}}
.mirscope-structure .nt circle{{stroke:{S["struct-nt-stroke"]};stroke-width:1}}
.mirscope-structure .nt text{{font-size:10.5px;font-weight:700;fill:#0f172a;text-anchor:middle;dominant-baseline:central;pointer-events:none}}
.mirscope-structure .nt.seed circle{{stroke:#b45309;stroke-width:1.6}}
.mirscope-structure .nt.reg-exterior circle{{stroke-dasharray:2 2}}
.mirscope-structure .nt.hl circle,.mirscope-structure .nt.hover circle,.mirscope-structure .nt.partner circle,
.mirscope-structure .nt.sel circle{{stroke:#0d9488;stroke-width:3}}
.mirscope-structure .bp.hover{{stroke:#0d9488}}
.mirscope-structure.dimmed .nt:not(.sel){{opacity:.28}}
.mirscope-structure.dimmed .bp{{opacity:.3}}
.mirscope-structure .numbers text{{font-size:10px;fill:#475569;text-anchor:middle;dominant-baseline:central}}
.mirscope-structure .numbers line{{stroke:#94a3b8;stroke-width:1}}
.mirscope-structure .numbers .end{{font-size:13px;font-weight:700;fill:#0f172a}}
.mirscope-structure .cut line{{stroke-width:2}}
.mirscope-structure .cut text{{font-size:10px;font-weight:700;text-anchor:middle;dominant-baseline:central}}
.mirscope-structure .hdr1{{font-size:15px;font-weight:800;fill:#0f172a}}
.mirscope-structure .hdr2{{font-size:11.5px;fill:#475569}}
.mirscope-structure .legend text{{font-size:11px;fill:#334155}}
.mirscope-structure .legend .warn{{fill:#b45309;font-weight:600}}
.mirscope-structure .ann-variant{{fill:none;stroke:{S["struct-variant"]};stroke-width:2.6}}
.mirscope-structure .ann-leader{{stroke:{S["struct-variant"]};stroke-width:1}}
.mirscope-structure .ann-label{{font-size:10.5px;font-weight:700;fill:#b91c1c;text-anchor:middle;dominant-baseline:central}}
.mirscope-structure .ann-dp{{fill:none;stroke-width:4;opacity:.9}}
.mirscope-structure .ann-motif{{fill:none;stroke:#b45309;stroke-width:2;stroke-dasharray:3 2}}
.mirscope-structure .ann-rbp{{fill:none;stroke:{S["struct-arm-3p"]};stroke-width:2}}
.mirscope-structure .ann-cut{{stroke:#111827;stroke-width:2}}
"""
