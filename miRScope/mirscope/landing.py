"""Full-screen landing view of miRNAScope (shown before entering the platform).

The illustration on the right is a REAL precursor structure: hsa-mir-122 as
stored in data/mirscope.db (RNAfold MFE dot-bracket + its ladder layout). For a
livelier composition the stored ladder is bent along a gentle arc; that is a
display transform only: every nucleotide, pair, loop and bulge is the stored
one. Colours follow the brand's scientific palette (stem, mature, seed, loop,
variant). Nothing is folded or computed here.
"""

from __future__ import annotations

import math
from html import escape

import streamlit as st

from mirscope import data
from mirscope.structure.model import StructureRecord, layouts_available, load_structure

APP_NAME = ("miRNA", "Scope")          # wordmark: navy part, teal part
NAVY, TEAL, PURPLE, CYAN = "#0B1F3A", "#159A9C", "#4B35A8", "#4BAFC2"
# brand board, "colores científicos / biológicos"
SCI = {"mature": "#10B981", "seed": "#F59E0B", "variant": "#EF4444", "loop": "#A78BFA", "stem": "#3B82F6",
       "flank": "#94A3B8"}
# Precursor drawn on the landing page: miR-122, liver-specific and widely studied,
# with a canonical pre-miRNA shape (symmetric loops, 12-nt apical loop, both arms).
SHOWCASE = "MIR122"
BEND_DEG = 75.0                       # total bend of the stem axis, display only
ROTATE_DEG = -22.0                    # whole-drawing rotation, display only

ENTERED_KEY = "entered_platform"
GO_LANDING_KEY = "_go_landing"


# ──────────────────────────────────────────────────────────────────────────────
# Session flags used by app.py
# ──────────────────────────────────────────────────────────────────────────────
def enter_platform() -> None:
    st.session_state[ENTERED_KEY] = True


def back_to_landing() -> None:
    st.session_state[ENTERED_KEY] = False
    st.session_state[GO_LANDING_KEY] = True


# ──────────────────────────────────────────────────────────────────────────────
# Brand mark
# ──────────────────────────────────────────────────────────────────────────────
def logo_svg(size: int = 64) -> str:
    """Magnifying glass with a small hairpin inside (brand mark)."""
    beads = []
    for k in range(9):
        a = math.radians(200 - k * 27.5)
        beads.append((32 + 8.5 * math.cos(a), 22 - 8.5 * math.sin(a), PURPLE if k % 2 else CYAN))
    rungs = []
    for k in range(4):
        y = 31 + k * 5.2
        rungs.append(f'<line x1="27.5" y1="{y:.1f}" x2="36.5" y2="{y:.1f}" stroke="{TEAL}" stroke-width="1.6"/>')
        beads += [(27.5, y, TEAL if k % 2 else SCI["stem"]), (36.5, y, SCI["stem"] if k % 2 else TEAL)]
    dots = "".join(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.1" fill="{c}"/>' for x, y, c in beads)
    return (f'<svg width="{size}" height="{size}" viewBox="0 0 64 64" aria-hidden="true">'
            f'<path d="M44 44 L57 57" stroke="{TEAL}" stroke-width="7" stroke-linecap="round"/>'
            f'<circle cx="32" cy="30" r="19" fill="#ffffff" stroke="{NAVY}" stroke-width="4.5"/>'
            f'<line x1="27.5" y1="31" x2="27.5" y2="46.6" stroke="{TEAL}" stroke-width="1.2"/>'
            f'<line x1="36.5" y1="31" x2="36.5" y2="46.6" stroke="{TEAL}" stroke-width="1.2"/>'
            f'{"".join(rungs)}{dots}</svg>')


# ──────────────────────────────────────────────────────────────────────────────
# Showcase structure (real data, bent for display)
# ──────────────────────────────────────────────────────────────────────────────
def bend(x: float, y: float, length: float, deg: float = BEND_DEG) -> tuple[float, float]:
    """Map a point of the vertical ladder (x across, y along the stem, y up) onto
    an arc whose axis turns by `deg` over `length`. Distances across the stem are
    kept, so pairs stay pairs and loops keep their shape."""
    if deg == 0:
        return x, y
    r = length / math.radians(deg)
    a = y / r
    return r - (r - x) * math.cos(a), (r - x) * math.sin(a)


def nucleotide_role(rec: StructureRecord, k: int, variant_idx: set[int]) -> str:
    if k in variant_idx:
        return "variant"
    if rec.seed[k] is not None:
        return "seed"
    if any(m.start is not None and m.start <= k <= m.end for m in rec.matures):
        return "mature"
    region = rec.struct_regions[k]
    if region in ("apical_loop", "hairpin_loop", "bulge", "internal_loop", "multiloop"):
        return "loop"
    if region == "exterior":
        return "flank"
    return "stem"


def showcase_svg(rec: StructureRecord, variant_idx: set[int]) -> str:
    ys = rec.y
    length = max(ys) - min(0.0, min(ys))
    rot = math.radians(ROTATE_DEG)
    pts = []
    for x, y in zip(rec.x, rec.y):
        bx, by = bend(x, y, length)
        pts.append((bx * math.cos(rot) - by * math.sin(rot), bx * math.sin(rot) + by * math.cos(rot)))
    sx = [p[0] for p in pts]
    sy = [-p[1] for p in pts]                 # SVG y grows downwards
    pad = 34.0
    minx, maxx, miny, maxy = min(sx) - pad, max(sx) + pad, min(sy) - pad, max(sy) + pad
    roles = [nucleotide_role(rec, k, variant_idx) for k in range(rec.length)]

    out = [f'<svg class="landing-rna" viewBox="{minx:.1f} {miny:.1f} {maxx - minx:.1f} {maxy - miny:.1f}" '
           f'role="img" aria-label="{escape(rec.mirbase_name)} precursor secondary structure">']
    out.append("<defs>")
    for role, col in SCI.items():
        out.append(f'<radialGradient id="bead-{role}" cx="35%" cy="30%" r="72%">'
                   f'<stop offset="0" stop-color="#ffffff" stop-opacity=".95"/><stop offset=".38" stop-color="{col}"/>'
                   f'<stop offset="1" stop-color="{col}"/></radialGradient>')
    out.append('<radialGradient id="landing-glow" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#c7d2fe" stop-opacity=".6"/>'
               '<stop offset="1" stop-color="#c7d2fe" stop-opacity="0"/></radialGradient></defs>')
    cx, cy = (minx + maxx) / 2, (miny + maxy) / 2
    out.append(f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="{(maxx - minx) * .48:.1f}" ry="{(maxy - miny) * .46:.1f}" fill="url(#landing-glow)"/>')
    # base pairs (rungs) from the dot-bracket, then the backbone, then beads on top
    for i, j in rec.pairs:
        gc = {rec.sequence[i], rec.sequence[j]} == {"G", "C"}
        out.append(f'<line x1="{sx[i]:.1f}" y1="{sy[i]:.1f}" x2="{sx[j]:.1f}" y2="{sy[j]:.1f}" class="rung{" gc" if gc else ""}"/>')
    path = " ".join(f"{'M' if k == 0 else 'L'}{sx[k]:.1f},{sy[k]:.1f}" for k in range(rec.length))
    out.append(f'<path d="{path}" class="backbone"/>')
    for k in range(rec.length):
        r = 10.4 if roles[k] in ("seed", "variant") else 9.2
        p = rec.partner[k]
        tip = f"{k + 1} {rec.sequence[k]}" + (f" – {p + 1} {rec.sequence[p]}" if p >= 0 else " (unpaired)")
        out.append(f'<circle cx="{sx[k]:.1f}" cy="{sy[k]:.1f}" r="{r}" fill="url(#bead-{roles[k]})" '
                   f'class="bead {roles[k]}"><title>{escape(tip)}</title></circle>')
    for k, label in ((0, "5′"), (rec.length - 1, "3′")):
        nb = 1 if k == 0 else rec.length - 2
        dx, dy = sx[k] - sx[nb], sy[k] - sy[nb]
        d = math.hypot(dx, dy) or 1.0
        out.append(f'<text x="{sx[k] + dx / d * 24:.1f}" y="{sy[k] + dy / d * 24:.1f}" class="end">{label}</text>')
    out.append("</svg>")
    return "".join(out)


@st.cache_data(show_spinner=False)
def _showcase(version: float) -> tuple[str, str] | None:
    if not layouts_available(data.DB_PATH):
        return None
    rec = load_structure(data.DB_PATH, SHOWCASE)
    if rec is None:
        return None
    var_idx = set()
    for v in data.variants_for(SHOWCASE).itertuples():
        if v.pos == v.pos and v.pos is not None:
            idx = rec.genomic_to_index(int(v.pos))
            if idx is not None:
                var_idx.add(idx)
    fold = f"ViennaRNA {rec.viennarna_version}" if rec.viennarna_version else "RNAfold"
    caption = (f"{rec.mirbase_name} precursor · RNAfold MFE structure ({fold}), {rec.length} nt · "
               + (f"{len(var_idx)} curated disease variants" if var_idx else "mature arms and seeds from miRBase"))
    return showcase_svg(rec, var_idx), caption


@st.cache_data(show_spinner=False)
def _facts(version: float) -> list[tuple[str, str]]:
    return [
        (f"{len(data.precursors()):,}", "pre-miRNA structures"),
        (f"{len(data.arms()):,}", "mature miRNAs"),
        (f"{data.expression()['tissue'].nunique():,}", "tissues"),
        (f"{len(data.variants()):,}", "curated variants"),
    ]


# ──────────────────────────────────────────────────────────────────────────────
# Render
# ──────────────────────────────────────────────────────────────────────────────
def render_landing() -> None:
    # Scoped to this view: the <style> element lives in the landing's DOM and is
    # removed by Streamlit as soon as another page is shown.
    st.markdown(f"<style>{_CSS}</style>", unsafe_allow_html=True)
    version = data.DB_PATH.stat().st_mtime if data.DB_PATH.exists() else 0.0
    navy, teal = APP_NAME
    with st.container(key="landing"):
        left, right = st.columns([1, 1.05], gap="large", vertical_alignment="center")
        with left:
            facts = "" if data.missing_files() else "".join(
                f'<div class="fact"><b>{v}</b><span>{escape(l)}</span></div>' for v, l in _facts(version))
            st.markdown(
                f"""
                <div class="landing-copy">
                  <div class="landing-brand">{logo_svg(84)}
                    <h1 class="landing-wordmark"><span class="navy">{navy}</span><span class="teal">{teal}</span></h1>
                  </div>
                  <p class="landing-eyebrow">Explore · Annotate · Interpret</p>
                  <h2 class="landing-headline">From precursor structure to variant interpretation.</h2>
                  <p class="landing-lead">miRNAScope brings together the annotation, RNAfold secondary structure,
                  tissue expression, predicted targets and curated disease variants of every human pre-miRNA,
                  so each locus can be read as one coherent story.</p>
                  <div class="landing-facts">{facts}</div>
                </div>
                """,
                unsafe_allow_html=True,
            )
            with st.container(key="landing_cta"):
                # The flag is set here, not in an on_click callback: a callback would run
                # before app.py and app.py would see "entered" while still on the landing.
                if st.button("Explore miRNAScope", type="primary", icon=":material/arrow_forward:",
                             icon_position="right", key="landing_enter"):
                    enter_platform()
                    st.switch_page("app_pages/dashboard.py")
        with right:
            show = _showcase(version)
            if show is None:
                st.markdown(f'<div class="landing-art landing-art-empty">{logo_svg(220)}</div>', unsafe_allow_html=True)
            else:
                svg, caption = show
                keys = [("stem", "Stem"), ("mature", "Mature"), ("seed", "Seed"), ("loop", "Loop / bulge")]
                if 'class="bead variant"' in svg:
                    keys.append(("variant", "Variant"))
                legend = "".join(f'<span><i style="background:{SCI[k]}"></i>{lbl}</span>' for k, lbl in keys)
                st.markdown(
                    f'<figure class="landing-art">{svg}<figcaption><div class="legend">{legend}</div>'
                    f'<div>{escape(caption)}</div></figcaption></figure>',
                    unsafe_allow_html=True,
                )


_CSS = f"""
/* Landing only: this <style> lives in the landing page's DOM and is removed with it. */
[data-testid="stHeader"], [data-testid="stSidebarCollapsedControl"], [data-testid="stToolbar"],
[data-testid="stSidebar"] {{ display: none !important; }}
[data-testid="stAppViewContainer"] > section, [data-testid="stMain"] {{ overflow: hidden; }}
[data-testid="stMainBlockContainer"] {{ padding: 0 !important; max-width: 100% !important; }}
[data-testid="stMainBlockContainer"] > div {{ gap: 0 !important; }}
[data-testid="stMainBlockContainer"] [data-testid="stElementContainer"]:has(> div > div > style) {{ display: none; }}
.stApp {{ background: #f6f8fd; }}
.st-key-landing {{
  min-height: 100vh; flex: 0 0 auto; width: 100%; box-sizing: border-box;
  display: flex; flex-direction: column; justify-content: center;
  padding: clamp(1.5rem, 4vh, 3.5rem) clamp(1.5rem, 6vw, 7rem);
  background:
    radial-gradient(circle at 74% 46%, rgba(199,210,254,.55), rgba(255,255,255,0) 44%),
    radial-gradient(rgba(148,163,184,.22) 1px, transparent 1.2px) 0 0 / 22px 22px,
    linear-gradient(135deg, #ffffff 0%, #f6f8fd 55%, #eef3fb 100%);
  overflow: hidden;
}}
.st-key-landing [data-testid="stHorizontalBlock"] {{ align-items: center; }}
.landing-copy {{ max-width: 38rem; }}
.landing-brand {{ display:flex; align-items:center; gap:1rem; margin-bottom: clamp(1rem, 3vh, 2rem); }}
.landing-brand svg {{ flex: 0 0 auto; }}
.st-key-landing h1.landing-wordmark {{ margin:0 !important; padding:0 !important; font-size: clamp(2.8rem, 5.2vw, 5rem) !important;
  font-weight: 800 !important; letter-spacing: -.045em; line-height: 1 !important; }}
.landing-wordmark .navy {{ color: {NAVY}; }} .landing-wordmark .teal {{ color: {TEAL}; }}
.st-key-landing p.landing-eyebrow {{ margin: 0 0 .6rem !important; font-size: .82rem !important; font-weight: 700;
  letter-spacing: .16em; text-transform: uppercase; color: {TEAL}; }}
.st-key-landing h2.landing-headline {{ margin: 0 0 1rem !important; padding: 0 !important; color: {NAVY};
  font-size: clamp(1.6rem, 2.5vw, 2.35rem) !important; font-weight: 700 !important; line-height: 1.15 !important;
  letter-spacing: -.02em; }}
.st-key-landing p.landing-lead {{ margin: 0 0 1.6rem !important; font-size: clamp(1rem, 1.15vw, 1.14rem) !important;
  line-height: 1.65 !important; color: #334155; }}
.landing-facts {{ display:flex; flex-wrap:wrap; gap: .6rem 1.8rem; margin: 0 0 1.9rem; }}
.landing-facts .fact {{ display:flex; flex-direction:column; }}
.landing-facts b {{ font-size: 1.4rem; color: {NAVY}; letter-spacing: -.02em; line-height: 1.1; }}
.landing-facts span {{ font-size: .8rem; color: #64748b; }}
.st-key-landing_cta button {{
  background: #2E2A85 !important; color: #fff !important; border: 0 !important;
  border-radius: 12px !important; padding: .85rem 1.7rem !important; font-weight: 600 !important;
  box-shadow: 0 10px 24px rgba(46,42,133,.28); transition: transform .15s, box-shadow .15s;
}}
.st-key-landing_cta button:hover {{ transform: translateY(-1px); box-shadow: 0 14px 30px rgba(46,42,133,.34); filter:none !important; }}
.st-key-landing_cta button p {{ font-size: 1.05rem !important; }}
.landing-art {{ margin: 0; display:flex; flex-direction:column; align-items:center; }}
.landing-art svg.landing-rna {{ width: 100%; height: auto; max-height: 68vh; display:block; }}
.landing-rna .backbone {{ fill:none; stroke:#9fb3d9; stroke-width:3; stroke-linejoin:round; }}
.landing-rna .rung {{ stroke:#b9c6ee; stroke-width:4.5; stroke-linecap:round; }}
.landing-rna .rung.gc {{ stroke:#93a7e6; stroke-width:6; }}
.landing-rna .bead {{ stroke: rgba(255,255,255,.75); stroke-width: 1.2; }}
.landing-rna .bead.variant {{ stroke:#ffffff; stroke-width:2.2; }}
.landing-rna .end {{ font: 700 15px Inter, sans-serif; fill: {NAVY}; text-anchor: middle; dominant-baseline: central; }}
.landing-art figcaption {{ margin-top: .4rem; text-align:center; font-size: .78rem; color:#64748b; line-height:1.5; }}
.landing-art .legend {{ display:flex; flex-wrap:wrap; justify-content:center; gap:.3rem 1rem; margin-bottom:.2rem; color:#334155; }}
.landing-art .legend i {{ display:inline-block; width:10px; height:10px; border-radius:50%; margin-right:.35rem; vertical-align:-1px; }}
@media (max-width: 900px) {{
  [data-testid="stAppViewContainer"] > section, [data-testid="stMain"] {{ overflow: auto; }}
  .st-key-landing {{ min-height: 100vh; padding: 1.6rem 1.2rem; }}
  .landing-art svg.landing-rna {{ max-height: 52vh; }}
}}
"""
