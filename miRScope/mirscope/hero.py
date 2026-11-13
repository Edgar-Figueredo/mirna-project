"""Dashboard landing hero: logo, tagline, working CTA, feature strip, scroll cue.

The hairpin on the right is a decorative illustration generated as SVG (a
stylised RNA hairpin with a side branch). It is NOT a predicted structure; real
structures are drawn by mirscope.structure from the database.
"""

from __future__ import annotations

import math
from functools import lru_cache
from html import escape

import streamlit as st

APP_NAME = ("miR", "Scope")          # wordmark: navy part, teal part
NAVY, TEAL, PURPLE, CYAN = "#0B1F3A", "#159A9C", "#4B35A8", "#4BAFC2"
DASHBOARD_ANCHOR = "dashboard-overview"

FEATURES = [
    ("annotation", "Annotation", "Integrated data from GENCODE, miRBase and MirGeneDB"),
    ("structure", "Structure", "Secondary structure prediction and structural metrics"),
    ("expression", "Expression", "Expression across tissues and conditions"),
    ("targets", "Targets", "Predicted and validated targets (TargetScan, miRDB)"),
    ("variants", "Variants", "Genomic variants, functional evidence and interpretation"),
]


# ──────────────────────────────────────────────────────────────────────────────
# Icons
# ──────────────────────────────────────────────────────────────────────────────
def logo_svg(size: int = 64) -> str:
    """Magnifying glass with a small hairpin inside (brand mark)."""
    beads = []
    # loop
    for k in range(9):
        a = math.radians(200 - k * 27.5)
        beads.append((32 + 8.5 * math.cos(a), 22 - 8.5 * math.sin(a), PURPLE if k % 2 else CYAN))
    # stem rungs
    rungs = []
    for k in range(4):
        y = 31 + k * 5.2
        rungs.append(f'<line x1="27.5" y1="{y:.1f}" x2="36.5" y2="{y:.1f}" stroke="{TEAL}" stroke-width="1.6"/>')
        beads += [(27.5, y, TEAL if k % 2 else "#3B82F6"), (36.5, y, "#3B82F6" if k % 2 else TEAL)]
    dots = "".join(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.1" fill="{c}"/>' for x, y, c in beads)
    return (f'<svg width="{size}" height="{size}" viewBox="0 0 64 64" aria-hidden="true">'
            f'<path d="M44 44 L57 57" stroke="{TEAL}" stroke-width="7" stroke-linecap="round"/>'
            f'<circle cx="32" cy="30" r="19" fill="#ffffff" stroke="{NAVY}" stroke-width="4.5"/>'
            f'<line x1="27.5" y1="31" x2="27.5" y2="46.6" stroke="{TEAL}" stroke-width="1.2"/>'
            f'<line x1="36.5" y1="31" x2="36.5" y2="46.6" stroke="{TEAL}" stroke-width="1.2"/>'
            f'{"".join(rungs)}{dots}</svg>')


_ICON_PATHS = {
    "annotation": '<rect x="7" y="4" width="18" height="24" rx="3"/><path d="M11 11h10M11 16h10M11 21h6"/>',
    "structure": '<circle cx="16" cy="7" r="3.2"/><circle cx="8" cy="22" r="3.2"/><circle cx="24" cy="22" r="3.2"/>'
                 '<circle cx="16" cy="16" r="2.2"/><path d="M16 10.2v3.6M14.3 17.6l-4.2 2.6M17.7 17.6l4.2 2.6"/>',
    "expression": '<path d="M5 27h22"/><rect x="7" y="16" width="3.5" height="8" rx="1"/><rect x="12.5" y="10" width="3.5" height="14" rx="1"/>'
                  '<rect x="18" y="13" width="3.5" height="11" rx="1"/><rect x="23.5" y="6" width="3.5" height="18" rx="1"/>',
    "targets": '<circle cx="16" cy="16" r="11"/><circle cx="16" cy="16" r="6"/><circle cx="16" cy="16" r="1.8"/>'
               '<path d="M16 2v5M16 25v5M2 16h5M25 16h5"/>',
    "variants": '<path d="M9 4c0 8 14 8 14 16s-14 4-14 8M23 4c0 8-14 8-14 16s14 4 14 8"/><path d="M11 9h10M11 23h10"/>',
}


def feature_icon(key: str) -> str:
    color = PURPLE if key in ("targets", "expression") else TEAL
    if key == "annotation":
        color = "#3B5BDB"
    return (f'<svg width="34" height="34" viewBox="0 0 32 32" fill="none" stroke="{color}" stroke-width="1.8" '
            f'stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">{_ICON_PATHS[key]}</svg>')


# ──────────────────────────────────────────────────────────────────────────────
# Decorative hairpin illustration
# ──────────────────────────────────────────────────────────────────────────────
_PALETTE = ["#4B35A8", "#4C5FD7", "#3B82F6", "#38A3E0", "#4BAFC2", "#22B5A8", "#159A9C"]


def _mix(t: float) -> str:
    """Colour along the molecule, 0 = purple base … 1 = teal."""
    t = max(0.0, min(1.0, t)) * (len(_PALETTE) - 1)
    i = min(int(t), len(_PALETTE) - 2)
    f = t - i
    a, b = _PALETTE[i], _PALETTE[i + 1]
    ch = [round(int(a[k:k + 2], 16) * (1 - f) + int(b[k:k + 2], 16) * f) for k in (1, 3, 5)]
    return "#" + "".join(f"{c:02x}" for c in ch)


def _bezier(p0, p1, p2, t):
    x = (1 - t) ** 2 * p0[0] + 2 * (1 - t) * t * p1[0] + t ** 2 * p2[0]
    y = (1 - t) ** 2 * p0[1] + 2 * (1 - t) * t * p1[1] + t ** 2 * p2[1]
    dx = 2 * (1 - t) * (p1[0] - p0[0]) + 2 * t * (p2[0] - p1[0])
    dy = 2 * (1 - t) * (p1[1] - p0[1]) + 2 * t * (p2[1] - p1[1])
    d = math.hypot(dx, dy) or 1.0
    return x, y, dx / d, dy / d


def _helix(p0, p1, p2, rungs, width, turns, c0, c1, r0):
    """Beads of a twisted double strand along a Bezier; returns beads, rungs, strand ends."""
    beads, links, ends, starts = [], [], None, None
    prev = None
    for k in range(rungs):
        t = k / (rungs - 1)
        x, y, tx, ty = _bezier(p0, p1, p2, t)
        nx, ny = -ty, tx
        ph = t * turns * 2 * math.pi
        off = width * math.cos(ph)
        za, zb = math.sin(ph), -math.sin(ph)
        a = (x + nx * off, y + ny * off, za)
        b = (x - nx * off, y - ny * off, zb)
        col = _mix(c0 + (c1 - c0) * t)
        beads += [(a[0], a[1], a[2], col, r0), (b[0], b[1], b[2], _mix(c0 + (c1 - c0) * t + 0.08), r0)]
        links.append((a, b, (za + zb) / 2 - 0.2, "#c7d2fe"))
        if prev:
            links.append((prev[0], a, (prev[0][2] + a[2]) / 2 - 0.1, col))
            links.append((prev[1], b, (prev[1][2] + b[2]) / 2 - 0.1, col))
        prev = (a, b)
        ends = (a, b)
        starts = starts or (a, b)
    return beads, links, ends, starts


def _loop(a, b, center, radius, n, c, r0):
    """Beads on an arc from strand end a, round the far side, to strand end b."""
    aa = math.atan2(a[1] - center[1], a[0] - center[0])
    ab = math.atan2(b[1] - center[1], b[0] - center[0])
    span = (ab - aa) % (2 * math.pi)
    if span < math.pi:                      # go the long way round, away from the stem
        span -= 2 * math.pi
    pts = [(center[0] + radius * math.cos(aa + span * k / (n + 1)),
            center[1] + radius * math.sin(aa + span * k / (n + 1)), 0.6 * math.sin(math.pi * k / (n + 1)))
           for k in range(1, n + 1)]
    beads = [(x, y, z, _mix(c + 0.04 * (k % 3)), r0) for k, (x, y, z) in enumerate(pts)]
    chain = [a, *pts, b]
    links = [(chain[k], chain[k + 1], 0.0, _mix(c)) for k in range(len(chain) - 1)]
    return beads, links


@lru_cache(maxsize=1)
def hairpin_illustration() -> str:
    beads, links = [], []
    # main stem: bottom (purple) to apical loop (teal), gently curved
    b, l, (ea, eb), (sa, sb) = _helix((235, 430), (330, 300), (318, 150), 17, 15, 1.5, 0.05, 0.85, 8.2)
    beads += b; links += l
    lb, ll = _loop(ea, eb, (322, 98), 50, 15, 0.92, 7.6)
    beads += lb; links += ll
    # side branch to the lower left with its own small loop
    b, l, (fa, fb), _ = _helix((226, 412), (165, 380), (112, 352), 8, 11, 1.0, 0.2, 0.55, 6.6)
    beads += b; links += l
    lb, ll = _loop(fa, fb, (82, 337), 30, 9, 0.62, 6.2)
    beads += lb; links += ll
    # short 5'/3' tails
    # 5'/3' tails leave the two strand ends and diverge downwards (left one left, right one right)
    left, right = sorted((sa, sb), key=lambda p: p[0])
    for (sx, sy, _), dx, c in ((left, -1, 0.1), (right, 1, 0.15)):
        pts = [(sx + dx * 9 * k, sy + 10 * k, -0.2) for k in range(1, 6)]
        links.append(((sx, sy, 0), pts[0], -0.3, _mix(c)))
        beads += [(x, y, z, _mix(c), 6.0) for x, y, z in pts]
        links += [(pts[k], pts[k + 1], -0.3, _mix(c)) for k in range(len(pts) - 1)]

    els = []
    for p, q, z, col in links:
        op = 0.35 + 0.35 * (z + 1) / 2
        rung = col == "#c7d2fe"
        els.append((z - 0.05, f'<line x1="{p[0]:.1f}" y1="{p[1]:.1f}" x2="{q[0]:.1f}" y2="{q[1]:.1f}" '
                              f'stroke="{"#8fa6e8" if rung else col}" stroke-width="{5.2 if rung else 3.2}" '
                              f'stroke-linecap="round" opacity="{0.75 if rung else op:.2f}"/>'))
    grads, gid = {}, 0
    for x, y, z, col, r0 in beads:
        if col not in grads:
            grads[col] = f"g{gid}"; gid += 1
        r = r0 * (0.82 + 0.22 * (z + 1) / 2)
        op = 0.62 + 0.38 * (z + 1) / 2
        els.append((z, f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="url(#{grads[col]})" opacity="{op:.2f}"/>'))
    els.sort(key=lambda e: e[0])
    defs = "".join(
        f'<radialGradient id="{g}" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff" stop-opacity=".95"/>'
        f'<stop offset=".35" stop-color="{c}"/><stop offset="1" stop-color="{c}" stop-opacity=".95"/></radialGradient>'
        for c, g in grads.items())
    return (
        '<svg class="hero-hairpin" viewBox="20 20 400 470" role="img" aria-label="Decorative RNA hairpin illustration">'
        f'<defs>{defs}<radialGradient id="glow" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#c7d2fe" stop-opacity=".55"/>'
        '<stop offset="1" stop-color="#c7d2fe" stop-opacity="0"/></radialGradient></defs>'
        '<ellipse cx="250" cy="250" rx="190" ry="210" fill="url(#glow)"/>'
        + "".join(e for _, e in els) + "</svg>"
    )


# ──────────────────────────────────────────────────────────────────────────────
# Render
# ──────────────────────────────────────────────────────────────────────────────
def render_hero(selected: str | None = None) -> None:
    """Landing hero. The CTA opens Browse; feature cards open their sections;
    the scroll cue jumps to the dashboard content below (id=DASHBOARD_ANCHOR)."""
    st.markdown(f"<style>{_CSS}</style>", unsafe_allow_html=True)
    navy, teal = APP_NAME
    with st.container(key="mirscope_hero"):
        left, right = st.columns([1.12, 1], gap="large", vertical_alignment="center")
        with left:
            st.markdown(
                f"""
                <div class="hero-brand">{logo_svg(78)}
                  <h1 class="hero-wordmark"><span class="navy">{navy}</span><span class="teal">{teal}</span></h1></div>
                <p class="hero-tagline">Explore. Annotate. Interpret.</p>
                <p class="hero-lead">A comprehensive platform for microRNA annotation, structural analysis,
                expression, targets and variant interpretation.</p>
                """,
                unsafe_allow_html=True,
            )
            with st.container(key="hero_cta"):
                if st.button("Explore miRNAs", type="primary", key="hero_explore"):
                    st.switch_page("app_pages/browse.py")
        with right:
            st.markdown(f'<div class="hero-art">{hairpin_illustration()}</div>', unsafe_allow_html=True)

        query = f"?mirna={escape(selected)}" if selected else ""
        cards = "".join(
            f'<a class="hero-feature" href="{slug}{query}" target="_self">{feature_icon(slug)}'
            f'<span><b>{title}</b><small>{escape(desc)}</small></span></a>'
            for slug, title, desc in FEATURES)
        st.markdown(
            f'<nav class="hero-features" aria-label="Sections">{cards}</nav>'
            f'<a class="hero-scroll" href="#{DASHBOARD_ANCHOR}" target="_self" aria-label="Scroll down to the dashboard">'
            f'<span class="mouse"><span class="wheel"></span></span><span>Scroll to the dashboard</span></a>',
            unsafe_allow_html=True,
        )
    st.markdown(f'<div id="{DASHBOARD_ANCHOR}" class="dashboard-anchor"></div>', unsafe_allow_html=True)


_CSS = f"""
[data-testid="stMain"], [data-testid="stAppViewContainer"] {{ scroll-behavior: smooth; }}
[data-testid="stMainBlockContainer"] {{ padding-top: 2.2rem; }}
.st-key-mirscope_hero {{
  position: relative;
  min-height: calc(100vh - 4.6rem);
  display: flex; flex-direction: column; justify-content: center;
  padding: 2.2rem 2.4rem 1.2rem;
  border-radius: 26px;
  border: 1px solid #e2e8f0;
  background:
    radial-gradient(circle at 78% 38%, rgba(199,210,254,.55), rgba(255,255,255,0) 46%),
    radial-gradient(rgba(148,163,184,.22) 1px, transparent 1.2px) 0 0 / 22px 22px,
    linear-gradient(135deg, #ffffff 0%, #f6f8fd 55%, #eef3fb 100%);
  box-shadow: 0 18px 50px rgba(11,31,58,.06);
  overflow: hidden;
}}
.hero-brand {{ display:flex; align-items:center; gap:.8rem; margin-bottom:1.4rem; }}
.hero-brand svg {{ flex: 0 0 auto; }}
.hero-wordmark {{ margin:0 !important; padding:0 !important; font-size: clamp(2.6rem, 5.4vw, 4.6rem) !important;
  font-weight: 800 !important; letter-spacing: -.045em; line-height: 1 !important; }}
.hero-wordmark .navy {{ color: {NAVY}; }} .hero-wordmark .teal {{ color: {TEAL}; }}
.st-key-mirscope_hero p.hero-tagline {{ font-size: 1.5rem !important; font-weight: 500; color: {NAVY}; margin: 0 0 1rem !important; letter-spacing: -.01em; line-height: 1.3; }}
.st-key-mirscope_hero p.hero-lead {{ font-size: 1.12rem !important; line-height: 1.6 !important; color: #334155; max-width: 34rem; margin: 0 0 1.4rem !important; }}
.st-key-hero_cta button {{
  background: #2E2A85 !important; color: #fff !important; border: 0 !important;
  border-radius: 12px !important; padding: .78rem 1.6rem !important; font-weight: 600 !important;
  font-size: 1rem !important; box-shadow: 0 10px 24px rgba(46,42,133,.28); transition: transform .15s, box-shadow .15s;
}}
.st-key-hero_cta button:hover {{ transform: translateY(-1px); box-shadow: 0 14px 30px rgba(46,42,133,.34); filter:none !important; }}
.st-key-hero_cta button p {{ font-size: 1rem !important; }}
.hero-art svg {{ width: 100%; max-height: 52vh; display:block; margin: 0 auto; }}
.hero-features {{
  display:grid; grid-template-columns: repeat(5, minmax(0,1fr)); gap: .4rem;
  margin-top: 1.6rem; padding: 1rem 1.1rem; background: rgba(255,255,255,.82);
  border: 1px solid #e2e8f0; border-radius: 18px; box-shadow: 0 8px 26px rgba(11,31,58,.05);
  backdrop-filter: blur(6px);
}}
.hero-feature {{ display:flex; gap:.7rem; align-items:flex-start; padding:.55rem .6rem; border-radius:12px;
  text-decoration:none !important; color: inherit !important; transition: background .15s, transform .15s; }}
.hero-feature:hover {{ background: #f1f5fb; transform: translateY(-2px); }}
.hero-feature svg {{ flex: 0 0 auto; margin-top: 2px; }}
.hero-feature b {{ display:block; color:{NAVY}; font-size:1.02rem; margin-bottom:.2rem; }}
.hero-feature small {{ display:block; color:#475569; font-size:.84rem; line-height:1.4; }}
.hero-scroll {{ display:flex; flex-direction:column; align-items:center; gap:.35rem; margin: 1.1rem auto 0;
  color:#64748b !important; text-decoration:none !important; font-size:.8rem; letter-spacing:.02em; width:max-content; }}
.hero-scroll:hover {{ color:{TEAL} !important; }}
.hero-scroll .mouse {{ width:24px; height:38px; border:2px solid currentColor; border-radius:14px; position:relative; }}
.hero-scroll .wheel {{ position:absolute; left:50%; top:7px; width:4px; height:8px; margin-left:-2px; border-radius:2px;
  background: currentColor; animation: hero-wheel 1.6s ease-in-out infinite; }}
@keyframes hero-wheel {{ 0% {{opacity:0; transform:translateY(0)}} 30% {{opacity:1}} 100% {{opacity:0; transform:translateY(12px)}} }}
@media (prefers-reduced-motion: reduce) {{ .hero-scroll .wheel {{ animation:none; }} [data-testid="stMain"] {{ scroll-behavior:auto; }} }}
.dashboard-anchor {{ scroll-margin-top: 4rem; height: 1px; }}
@media (max-width: 1100px) {{ .hero-features {{ grid-template-columns: repeat(2, minmax(0,1fr)); }} }}
@media (max-width: 640px) {{
  .st-key-mirscope_hero {{ padding: 1.4rem 1rem 1rem; min-height: auto; }}
  .hero-features {{ grid-template-columns: 1fr; }}
  .hero-brand svg {{ width: 54px; height: 54px; }}
}}
"""
