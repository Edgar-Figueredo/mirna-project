"""Streamlit view of a precursor's secondary structure.

Draws the STORED layout from data/mirscope.db (table structure_layout). There
is no ViennaRNA dependency at run time and no fallback drawing: when a
precursor has no stored layout, the view says so instead of inventing one.

The viewer runs in an isolated iframe (st.iframe) so its CSS/JS cannot leak
into the app, and several viewers can share a page. On screen the SVG is
transparent and sits directly on the app background; exports are a separate,
self-contained SVG with a white background, header and legend.
"""

from __future__ import annotations

import json
import re
import uuid
from html import escape

import streamlit as st

from mirscope import data
from mirscope.structure.model import StructureRecord, layouts_available, load_structure
from mirscope.structure.render_svg import (S, Annotation, legend_items, pair_type, render_svg)

_COMPLEMENT = str.maketrans("ACGTU", "UGCAA")
TOOLBAR_H, LEGEND_H = 46, 36


def _db_version() -> float:
    return data.DB_PATH.stat().st_mtime


@st.cache_data(max_entries=512, show_spinner=False)
def _record(key: str, version: float) -> StructureRecord | None:
    return load_structure(data.DB_PATH, key)


@st.cache_data(show_spinner=False)
def _layouts_ready(version: float) -> bool:
    return layouts_available(data.DB_PATH)


def get_record(name: str) -> StructureRecord | None:
    return _record(name, _db_version())


def variant_annotations(rec: StructureRecord) -> tuple[Annotation, ...]:
    """Curated variants of this locus as annotations, alleles in RNA orientation."""
    out = []
    for v in data.variants_for(rec.name).itertuples():
        if v.pos != v.pos or v.pos is None or not isinstance(v.ref, str) or not isinstance(v.alt, str):
            continue                                  # no coordinate (e.g. whole-gene deletion)
        idx = rec.genomic_to_index(int(v.pos))
        if idx is None:
            continue
        ref, alt = v.ref.upper(), v.alt.upper()
        if rec.strand == "-":
            ref, alt = ref.translate(_COMPLEMENT)[::-1], alt.translate(_COMPLEMENT)[::-1]
        else:
            ref, alt = ref.replace("T", "U"), alt.replace("T", "U")
        out.append(Annotation(idx, "variant", f"{ref}>{alt}", f"{ref}>{alt}"))
    return tuple(out)


# ──────────────────────────────────────────────────────────────────────────────
# Viewer payload
# ──────────────────────────────────────────────────────────────────────────────
def _runs(positions: list[int]) -> list[list[int]]:
    runs: list[list[int]] = []
    for p in positions:
        if runs and p == runs[-1][-1] + 1:
            runs[-1].append(p)
        else:
            runs.append([p])
    return runs


def _viewer_meta(rec: StructureRecord, annotations: tuple[Annotation, ...]) -> dict:
    """Per-nucleotide facts and selectable segments for tooltips and selection."""
    segs = rec.segments()
    seg_of = {p: sg["id"] for sg in segs for p in sg["positions"]}
    variants = {}
    for a in annotations:
        if a.kind == "variant":
            variants.setdefault(a.pos, []).append(a.label or str(a.value))
    nts = []
    for k in range(rec.length):
        c = rec.classify_position(k)
        if c["partner"]:
            c["pair_type"] = pair_type(c["base"], c["partner_base"])
        c["seg"] = seg_of[k]
        c["variants"] = variants.get(k, [])
        nts.append(c)
    seg_out = []
    for sg in segs:
        pos = sg["positions"]
        seq = "".join(rec.sequence[p] for p in pos)
        info = {
            "id": sg["id"], "type": sg["type"], "label": sg["label"], "n": len(pos),
            "runs": [[r[0] + 1, r[-1] + 1, "".join(rec.sequence[p] for p in r)] for r in _runs(pos)],
            "gc": round(100 * sum(b in "GC" for b in seq) / len(seq)) if seq else 0,
            "closing": [[i + 1, j + 1] for i, j in sg["closing_pairs"]],
        }
        if sg["type"] == "helix":
            pairs = [(p, rec.partner[p]) for p in pos if rec.partner[p] > p]
            kinds = [pair_type(rec.sequence[i], rec.sequence[j]) for i, j in pairs]
            info["pairs"] = {"total": len(pairs), "GC": kinds.count("GC"), "AU": kinds.count("AU"), "GU": kinds.count("GU")}
        in_seed = sorted({m["name"] for p in pos for m in nts[p]["matures"] if m["seed"]})
        if in_seed:
            info["seed_of"] = in_seed
        seg_out.append(info)
    fold = f"RNAfold {rec.viennarna_version}, default parameters" if rec.viennarna_version else "RNAfold"
    return {"nts": nts, "segs": seg_out, "provenance": f"{fold} · layout: {rec.layout_type} (display only)"}


@st.cache_data(max_entries=512, show_spinner=False)
def _payload(key: str, color_mode: str, annotations: tuple[Annotation, ...], version: float) -> tuple[str, str, dict]:
    rec = _record(key, version)
    screen = render_svg(rec, color_mode=color_mode, annotations=annotations,
                        show_header=False, show_legend=False, background=None)
    export = render_svg(rec, color_mode=color_mode, annotations=annotations,
                        show_header=True, show_legend=True, background="#ffffff")
    return screen, export, _viewer_meta(rec, annotations)


def _stage_height(svg: str, est_width: int, max_h: int, min_h: int = 200) -> int:
    m = re.search(r'viewBox="[-\d.]+ [-\d.]+ ([\d.]+) ([\d.]+)"', svg)
    w, h = (float(m.group(1)), float(m.group(2))) if m else (1.0, 1.0)
    # never enlarge beyond 2.4 px per layout unit (the viewer's fit cap)
    return int(max(min_h, min(max_h, est_width * h / w, h * 2.4)))


# ──────────────────────────────────────────────────────────────────────────────
# HTML / JS
# ──────────────────────────────────────────────────────────────────────────────
_COMPACT_KEYS = {"5p arm", "3p arm", "Seed (2–8)", "Terminal loop", "A", "C", "G", "U", "G–C", "A–U", "G·U"}


def _legend_html(rec: StructureRecord, color_mode: str, has_variants: bool, compact: bool = False) -> str:
    chips = []
    for kind, color, label in legend_items(rec, color_mode):
        if compact and label not in _COMPACT_KEYS:
            continue
        if kind == "band":
            sw = f'<i class="sw band" style="background:{color}"></i>'
        else:
            dash = " dash" if kind == "dash" else ""
            sw = f'<i class="sw dot{dash}" style="background:{color}"></i>'
        chips.append(f"<span>{sw}{escape(label)}</span>")
    pairs = (f'<span><i class="ln" style="border-top:3.4px solid {S["struct-pair-gc"]}"></i>G–C</span>'
             f'<span><i class="ln" style="border-top:2.2px solid {S["struct-pair-au"]}"></i>A–U</span>'
             f'<span><i class="ln" style="border-top:2.4px dotted {S["struct-pair-gu"]}"></i>G·U</span>')
    cuts = (f'<span><i class="tri" style="border-left-color:{S["struct-drosha"]}"></i>Drosha</span>'
            f'<span><i class="tri" style="border-left-color:{S["struct-dicer"]}"></i>Dicer</span>')
    var = (f'<span><i class="sw ring" style="border-color:{S["struct-variant"]}"></i>Variant</span>' if has_variants else "")
    if compact:
        return "".join(chips) + var
    return "".join(chips) + '<b class="sep"></b>' + pairs + '<b class="sep"></b>' + cuts + var


def _js(value) -> str:
    """JSON for an inline <script>; '</' is escaped so no string can close the tag."""
    return json.dumps(value, separators=(",", ":")).replace("</", "<\\/")


def _html(screen: str, export: str, meta: dict, legend: str, stage_h: int, filename: str, compact: bool) -> str:
    uid = "v" + uuid.uuid4().hex[:8]
    tools_extra = "" if compact else f"""
      <input id="{uid}-q" class="hl" placeholder="Highlight positions: 10-16, 42" aria-label="Highlight positions"
             title="Comma-separated positions or ranges (1-based)">
      <div class="grp right">
        <details class="menu"><summary title="Download the structure with header, legend and white background">
          <svg viewBox="0 0 24 24"><path d="M12 4v11m0 0-4-4m4 4 4-4M5 19h14"/></svg>Export</summary>
          <div class="pop"><button data-x="svg">SVG (vector)</button><button data-x="png">PNG (3×)</button></div>
        </details>
      </div>"""
    return f"""<!doctype html><html><head><meta charset="utf-8"><style>
:root{{color-scheme:light}}
html,body{{margin:0;background:transparent;font-family:Inter,-apple-system,"Segoe UI",sans-serif;color:#0f172a}}
.bar{{display:flex;align-items:center;gap:8px;height:{TOOLBAR_H - 8}px;margin-bottom:8px;font-size:13px}}
.grp{{display:flex;align-items:center;gap:2px;background:rgba(255,255,255,.7);border:1px solid #dfe7ee;border-radius:10px;padding:2px}}
.grp.right{{margin-left:auto;background:none;border:0;padding:0}}
.grp button,.menu summary{{display:inline-flex;align-items:center;gap:4px;height:28px;min-width:30px;justify-content:center;
  padding:0 8px;border:0;border-radius:8px;background:transparent;color:#334155;font:600 12.5px Inter,sans-serif;cursor:pointer}}
.grp button:hover,.menu summary:hover{{background:#e2e8f0}}
.grp button:focus-visible,.menu summary:focus-visible,input:focus-visible,.stage:focus-visible{{outline:2px solid #0d9488;outline-offset:1px}}
.grp svg,.menu svg{{width:16px;height:16px;fill:none;stroke:currentColor;stroke-width:2;stroke-linecap:round;stroke-linejoin:round}}
.zoomlvl{{min-width:44px;text-align:center;color:#64748b;font:500 12px Inter,sans-serif}}
input.hl{{flex:1;min-width:120px;max-width:300px;height:30px;padding:0 10px;border:1px solid #dfe7ee;border-radius:10px;
  background:rgba(255,255,255,.7);font:13px Inter,sans-serif;color:#0f172a}}
.menu{{position:relative}} .menu summary{{list-style:none;border:1px solid #dfe7ee;background:#fff}} .menu summary::-webkit-details-marker{{display:none}}
.menu .pop{{position:absolute;right:0;top:34px;z-index:5;background:#fff;border:1px solid #dfe7ee;border-radius:10px;
  box-shadow:0 8px 24px rgba(15,23,42,.08);padding:4px;display:flex;flex-direction:column;min-width:140px}}
.menu .pop button{{text-align:left;padding:7px 10px;border:0;background:none;border-radius:7px;font:13px Inter,sans-serif;cursor:pointer}}
.menu .pop button:hover{{background:#f1f5f9}}
.msg{{color:#b45309;font-size:12px}}
.stage{{position:relative;height:{stage_h}px;overflow:hidden;cursor:grab;touch-action:none;border-radius:12px}}
.stage.panning{{cursor:grabbing}}
.stage svg{{width:100%;height:100%;display:block}}
.stage .nt{{cursor:pointer}}
.tip{{position:absolute;pointer-events:none;z-index:6;max-width:260px;background:#0f172a;color:#f8fafc;border-radius:9px;
  padding:8px 10px;font-size:12px;line-height:1.45;box-shadow:0 6px 18px rgba(15,23,42,.25);display:none}}
.tip b{{font-size:13px}} .tip .k{{color:#94a3b8}} .tip .v{{color:#fca5a5;font-weight:700}}
.card{{position:absolute;z-index:4;max-width:320px;background:rgba(255,255,255,.94);border:1px solid #dfe7ee;
  border-radius:12px;padding:10px 12px;font-size:12.5px;line-height:1.5;box-shadow:0 8px 22px rgba(15,23,42,.08);display:none}}
.card h4{{margin:0 0 4px;font-size:13.5px}} .card .x{{position:absolute;right:6px;top:4px;border:0;background:none;cursor:pointer;color:#64748b;font-size:15px}}
.card code{{font:600 12px ui-monospace,Menlo,monospace;letter-spacing:.04em;color:#0f172a}} .card .muted{{color:#64748b}}
.legend{{display:flex;flex-wrap:wrap;align-items:center;gap:4px 14px;min-height:{LEGEND_H - 8}px;margin-top:6px;font-size:11.5px;color:#475569}}
.legend span{{display:inline-flex;align-items:center;gap:6px;white-space:nowrap}}
.legend .sw{{display:inline-block;width:11px;height:11px;border-radius:50%;border:1px solid #64748b}}
.legend .sw.band{{width:18px;height:9px;border-radius:5px;border:0;opacity:.35}}
.legend .sw.dash{{border-style:dashed}} .legend .sw.ring{{background:none;border-width:2px}}
.legend .ln{{display:inline-block;width:18px;height:0}}
.legend .tri{{display:inline-block;width:0;height:0;border:5px solid transparent;border-left-width:8px;border-right:0}}
.legend .sep{{width:1px;height:14px;background:#dfe7ee}}
.legend .prov{{margin-left:auto;color:#94a3b8}}
.legend.compact{{flex-wrap:nowrap;overflow:hidden;min-height:0;height:18px}}
</style></head><body>
<div class="bar">
  <div class="grp" role="toolbar" aria-label="View">
    <button data-z="out" title="Zoom out (−)"><svg viewBox="0 0 24 24"><path d="M5 12h14"/></svg></button>
    <span class="zoomlvl" id="{uid}-lvl">100%</span>
    <button data-z="in" title="Zoom in (+). Ctrl/⌘ + wheel also zooms"><svg viewBox="0 0 24 24"><path d="M12 5v14M5 12h14"/></svg></button>
    <button data-z="fit" title="Fit to view (0 or double-click)"><svg viewBox="0 0 24 24"><path d="M4 9V4h5M20 9V4h-5M4 15v5h5M20 15v5h-5"/></svg>Fit</button>
    <button data-z="one" title="Original scale: one layout unit per screen pixel">1:1</button>
  </div>{tools_extra}
  <span class="msg" id="{uid}-msg"></span>
</div>
<div class="stage" id="{uid}" tabindex="0" aria-label="Secondary structure. Drag to pan, Ctrl/⌘ + wheel to zoom, click a nucleotide to select its element">
  {screen}
  <div class="tip" id="{uid}-tip"></div>
  <div class="card" id="{uid}-card" role="status"></div>
</div>
<div class="legend{' compact' if compact else ''}" title="{escape(meta["provenance"])}">{legend}{'' if compact else '<span class="prov">' + escape(meta["provenance"]) + '</span>'}</div>
<script>
(function(){{
const META={_js(meta)};
const EXPORT_SVG={_js(export)};
const stage=document.getElementById({json.dumps(uid)}), svg=stage.querySelector('svg');
const tip=document.getElementById({json.dumps(uid + "-tip")}), card=document.getElementById({json.dumps(uid + "-card")});
const lvl=document.getElementById({json.dumps(uid + "-lvl")}), msg=document.getElementById({json.dumps(uid + "-msg")});
svg.querySelectorAll('title').forEach(t=>t.remove());           // custom tooltip replaces native titles
const byPos={{}}; svg.querySelectorAll('.nt').forEach(g=>byPos[g.dataset.pos]=g);
const C=svg.dataset.content.split(' ').map(Number), content={{x:C[0],y:C[1],w:C[2],h:C[3]}};
let vb=null, fitted=true; const MAXFIT=2.4, MIN=0.15, MAX=10;
function scaleOf(v){{return stage.clientWidth/v.w}}
function apply(){{svg.setAttribute('viewBox',[vb.x,vb.y,vb.w,vb.h].map(n=>n.toFixed(2)).join(' '));
  svg.setAttribute('preserveAspectRatio','xMidYMid meet'); lvl.textContent=Math.round(scaleOf(vb)*100)+'%';}}
function fit(){{const W=stage.clientWidth||1,H=stage.clientHeight||1,p=8;
  const s=Math.min((W-2*p)/content.w,(H-2*p)/content.h,MAXFIT);
  const w=W/s,h=H/s; vb={{x:content.x+content.w/2-w/2,y:content.y+content.h/2-h/2,w,h}}; fitted=true; apply();}}
function zoomAt(f,px,py){{const s=scaleOf(vb), ns=Math.min(MAX,Math.max(MIN,s*f)); f=ns/s;
  const r=stage.getBoundingClientRect(); const fx=(px-r.left)/r.width, fy=(py-r.top)/r.height;
  const ux=vb.x+fx*vb.w, uy=vb.y+fy*vb.h; vb={{x:ux-fx*vb.w/f,y:uy-fy*vb.h/f,w:vb.w/f,h:vb.h/f}}; fitted=false; apply();}}
function zoomCenter(f){{const r=stage.getBoundingClientRect(); zoomAt(f,r.left+r.width/2,r.top+r.height/2);}}
function oneToOne(){{const cx=vb.x+vb.w/2, cy=vb.y+vb.h/2, W=stage.clientWidth, H=stage.clientHeight;
  vb={{x:cx-W/2,y:cy-H/2,w:W,h:H}}; fitted=false; apply();}}
document.querySelectorAll('[data-z]').forEach(b=>b.addEventListener('click',()=>{{const z=b.dataset.z;
  if(z==='in')zoomCenter(1.25); else if(z==='out')zoomCenter(0.8); else if(z==='fit')fit(); else oneToOne();}}));
new ResizeObserver(()=>{{ if(fitted||!vb) fit(); else {{const s=scaleOf(vb); apply();}} }}).observe(stage);
stage.addEventListener('wheel',e=>{{ if(!(e.ctrlKey||e.metaKey)) return; e.preventDefault(); zoomAt(Math.exp(-e.deltaY*0.0018),e.clientX,e.clientY); }},{{passive:false}});
stage.addEventListener('dblclick',e=>{{e.preventDefault(); fit();}});
stage.addEventListener('keydown',e=>{{ if(e.key==='+'||e.key==='=')zoomCenter(1.25); else if(e.key==='-')zoomCenter(0.8);
  else if(e.key==='0')fit(); else if(e.key==='Escape')clearSel(); }});
// pan
let drag=null;
stage.addEventListener('pointerdown',e=>{{ if(e.button!==0||e.target.closest('.card'))return; drag={{x:e.clientX,y:e.clientY,vb:{{...vb}},moved:false}}; try{{stage.setPointerCapture(e.pointerId);}}catch(_){{}} }});
stage.addEventListener('pointermove',e=>{{ if(drag){{const dx=e.clientX-drag.x, dy=e.clientY-drag.y;
    if(!drag.moved && Math.hypot(dx,dy)>3){{drag.moved=true; stage.classList.add('panning'); hideTip();}}
    if(drag.moved){{const s=scaleOf(drag.vb); vb={{...drag.vb,x:drag.vb.x-dx/s,y:drag.vb.y-dy/s}}; fitted=false; apply();}} return;}}
  const g=e.target.closest&&e.target.closest('.nt'); if(g) showTip(g,e); else hideTip(); }});
stage.addEventListener('pointerup',e=>{{ if(!drag)return; const moved=drag.moved; drag=null; stage.classList.remove('panning');
  if(moved)return; const g=document.elementFromPoint(e.clientX,e.clientY); const nt=g&&g.closest&&g.closest('.nt');
  if(nt) select(+nt.dataset.seg); else if(!(g&&g.closest&&g.closest('.card'))) clearSel(); }});
stage.addEventListener('pointerleave',hideTip);
// hover partner
function setHover(g,on){{ g.classList.toggle('hover',on); const p=g.dataset.pair;
  if(p!=='0'&&byPos[p]) byPos[p].classList.toggle('partner',on);
  const a=+g.dataset.pos,b=+p,lo=Math.min(a,b),hi=Math.max(a,b); const bp=svg.querySelector('.bp[data-i="'+lo+'"][data-j="'+hi+'"]'); if(bp)bp.classList.toggle('hover',on); }}
let hovered=null;
function showTip(g,e){{ if(hovered!==g){{ if(hovered)setHover(hovered,false); hovered=g; setHover(g,true); tip.innerHTML=tipHtml(META.nts[+g.dataset.pos-1]); tip.style.display='block'; }}
  const r=stage.getBoundingClientRect(); let x=e.clientX-r.left+14, y=e.clientY-r.top+14;
  if(x+tip.offsetWidth>r.width-4)x=e.clientX-r.left-tip.offsetWidth-14; if(y+tip.offsetHeight>r.height-4)y=e.clientY-r.top-tip.offsetHeight-14;
  tip.style.left=Math.max(4,x)+'px'; tip.style.top=Math.max(4,y)+'px'; }}
function hideTip(){{ if(hovered){{setHover(hovered,false); hovered=null;}} tip.style.display='none'; }}
const esc=s=>String(s).replace(/[&<>"]/g,c=>({{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}}[c]));
function tipHtml(n){{ const L=[`<b>${{n.position}} · ${{esc(n.base)}}</b> <span class="k">${{esc(n.region_label)}}${{n.arm?' · '+n.arm+' arm':''}}</span>`];
  L.push(n.partner?`Paired with ${{n.partner}} ${{esc(n.partner_base)}} <span class="k">(${{({{GC:'G–C',AU:'A–U',GU:'G·U wobble'}})[n.pair_type]||'non-canonical'}})</span>`:'<span class="k">Unpaired</span>');
  n.matures.forEach(m=>L.push(`${{esc(m.name)}} position ${{m.position}}${{m.seed?' · <b>seed</b>':''}}`));
  n.near_cut.forEach(c=>L.push(`<span class="k">${{esc(c.site)}} cut ${{c.distance===0?'adjacent':c.distance+' nt away'}}</span>`));
  if(n.flank)L.push('<span class="k">Flank (outside Drosha cuts)</span>');
  n.variants.forEach(v=>L.push(`<span class="v">Variant ${{esc(v)}}</span>`));
  return L.join('<br>'); }}
// selection of a structural element
function clearSel(){{ svg.querySelectorAll('.nt.sel').forEach(g=>g.classList.remove('sel')); svg.classList.remove('dimmed'); card.style.display='none'; }}
function select(id){{ clearSel(); const s=META.segs[id]; if(!s)return;
  s.runs.forEach(r=>{{for(let k=r[0];k<=r[1];k++) if(byPos[k]) byPos[k].classList.add('sel');}}); svg.classList.add('dimmed');
  const runs=s.runs.map(r=>`<div>${{r[0]===r[1]?r[0]:r[0]+'–'+r[1]}} <code>${{esc(r[2])}}</code></div>`).join('');
  let extra=''; if(s.pairs) extra+=`<div class="muted">${{s.pairs.total}} pairs · G–C ${{s.pairs.GC}} · A–U ${{s.pairs.AU}} · G·U ${{s.pairs.GU}}</div>`;
  if(s.closing.length && s.type!=='helix') extra+=`<div class="muted">Closed by ${{s.closing.map(c=>c[0]+'–'+c[1]).join(', ')}}</div>`;
  if(s.seed_of) extra+=`<div class="muted">Contains seed of ${{s.seed_of.map(esc).join(', ')}}</div>`;
  card.innerHTML=`<button class="x" aria-label="Clear selection">×</button><h4>${{esc(s.label)}}</h4>${{runs}}<div class="muted">${{s.n}} nt · GC ${{s.gc}}%</div>${{extra}}`;
  card.style.display='block'; card.querySelector('.x').onclick=clearSel; placeCard(); }}
// put the card in the stage corner farthest from the selected nucleotides
function placeCard(){{ const st=stage.getBoundingClientRect(); let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  svg.querySelectorAll('.nt.sel circle').forEach(c=>{{const r=c.getBoundingClientRect(); x0=Math.min(x0,r.left);y0=Math.min(y0,r.top);x1=Math.max(x1,r.right);y1=Math.max(y1,r.bottom);}});
  const w=card.offsetWidth,h=card.offsetHeight,m=10, sel={{l:x0-st.left,t:y0-st.top,r:x1-st.left,b:y1-st.top}};
  const corners=[[m,st.height-h-m],[st.width-w-m,st.height-h-m],[m,m],[st.width-w-m,m]];
  const overlap=([x,y])=>Math.max(0,Math.min(x+w,sel.r)-Math.max(x,sel.l))*Math.max(0,Math.min(y+h,sel.b)-Math.max(y,sel.t));
  let best=corners[0],bo=Infinity; corners.forEach(c=>{{const o=overlap(c); if(o<bo){{bo=o;best=c;}}}});
  card.style.left=Math.max(4,best[0])+'px'; card.style.top=Math.max(4,best[1])+'px'; }}
// highlight positions
const q=document.getElementById({json.dumps(uid + "-q")});
if(q) q.addEventListener('input',()=>{{ Object.values(byPos).forEach(g=>g.classList.remove('hl')); msg.textContent='';
  const n=Object.keys(byPos).length, bad=[];
  q.value.split(/[,;\\s]+/).filter(Boolean).forEach(tok=>{{ const m=tok.match(/^(\\d+)(?:-(\\d+))?$/); if(!m){{bad.push(tok);return;}}
    let a=+m[1],b=m[2]?+m[2]:a; if(a>b)[a,b]=[b,a]; for(let k=a;k<=b;k++){{ if(byPos[k])byPos[k].classList.add('hl'); else bad.push(String(k)); }} }});
  if(bad.length) msg.textContent='Not in 1–'+n+': '+bad.slice(0,4).join(', '); }});
// export (publication version: white background, header, legend)
function exportSvg(){{ return EXPORT_SVG; }}
function download(blob,name){{ const a=document.createElement('a'); a.href=URL.createObjectURL(blob); a.download=name; document.body.appendChild(a); a.click(); setTimeout(()=>{{URL.revokeObjectURL(a.href);a.remove();}},800); }}
document.querySelectorAll('[data-x]').forEach(b=>b.addEventListener('click',()=>{{ b.closest('details').open=false;
  const s=exportSvg();
  if(b.dataset.x==='svg') return download(new Blob([s],{{type:'image/svg+xml'}}),{json.dumps(filename + ".svg")});
  const m=s.match(/viewBox="([^"]+)"/)[1].split(' ').map(Number), scale=3, img=new Image();
  img.onload=()=>{{ const cv=document.createElement('canvas'); cv.width=m[2]*scale; cv.height=m[3]*scale; const ctx=cv.getContext('2d');
    ctx.fillStyle='#fff'; ctx.fillRect(0,0,cv.width,cv.height); ctx.drawImage(img,0,0,cv.width,cv.height); cv.toBlob(bl=>download(bl,{json.dumps(filename + ".png")}),'image/png'); }};
  img.onerror=()=>{{msg.textContent='PNG export failed in this browser; use SVG.';}};
  img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(s); }}));
document.addEventListener('click',e=>{{ document.querySelectorAll('details.menu[open]').forEach(d=>{{ if(!d.contains(e.target)) d.open=false; }}); }});
fit();
}})();
</script></body></html>"""


# ──────────────────────────────────────────────────────────────────────────────
# Public view
# ──────────────────────────────────────────────────────────────────────────────
def render_structure_view(
    name: str,
    color_mode: str = "nucleotide",
    height: int = 420,
    show_details: bool = True,
    annotations: tuple[Annotation, ...] = (),
    est_width: int | None = None,
) -> None:
    """Draw the stored layout of one precursor (signature kept for existing pages).

    height is the maximum height of the drawing area; it shrinks to the
    structure's aspect ratio so short wide precursors leave no empty band.
    est_width is the expected width of the drawing in pixels (defaults suit the
    Structure page and a half-width card); narrow columns should pass theirs.
    """
    version = _db_version()
    if not _layouts_ready(version):
        st.warning(
            "Structure layouts are not in the database yet. Build them with "
            "`scripts/build_structure_layouts.py` (see docs/structure-visualization.md).",
            icon=":material/warning:",
        )
        return
    rec = _record(name, version)
    if rec is None:
        st.warning(f"No stored structure layout for **{name}**. Nothing is drawn rather than an invented structure.",
                   icon=":material/warning:")
        return

    annotations = tuple(annotations)
    screen, export, meta = _payload(name, color_mode, annotations, version)
    has_var = any(a.kind == "variant" for a in annotations)
    filename = f"{rec.name}_{rec.mi_id}"

    if not show_details:
        legend = _legend_html(rec, color_mode, has_var, compact=True)
        stage_h = _stage_height(screen, est_width or 600, max(height - TOOLBAR_H - 26, 120), min_h=120)
        st.iframe(_html(screen, export, meta, legend, stage_h, filename, compact=True),
                  height=stage_h + TOOLBAR_H + 26 + 10)
        return
    legend = _legend_html(rec, color_mode, has_var)

    left, right = st.columns([2.55, 1], gap="medium")
    with left:
        stage_h = _stage_height(screen, est_width or 860, height)
        st.iframe(_html(screen, export, meta, legend, stage_h, filename, compact=False),
                  height=stage_h + TOOLBAR_H + LEGEND_H + 14)
    with right:
        st.markdown(details_panel_html(rec), unsafe_allow_html=True)
        _details_expanders(rec)


# ──────────────────────────────────────────────────────────────────────────────
# Side panel
# ──────────────────────────────────────────────────────────────────────────────
def _num(v, spec: str) -> str:
    return "n/a" if v is None or v != v else format(v, spec)


def details_panel_html(rec: StructureRecord) -> str:
    s = rec.region_summary()
    gc = rec.gc_content
    gc_txt = "n/a" if gc is None or gc != gc else (f"{gc * 100:.1f}" if gc <= 1 else f"{gc:.1f}")
    z = rec.z_score
    if z is None or z != z:
        z_note, z_cls = "not computed", ""
    elif z <= -2:
        z_note, z_cls = "more stable than shuffled", "good"
    else:
        z_note, z_cls = "within shuffled range", ""
    tier = rec.confidence_tier or "n/a"
    tier_cls = {"Tier1": "t1", "Tier2": "t2", "Tier3": "t3"}.get(tier, "")
    paired = rec.paired_fraction
    loc = f"{rec.chrom}:{rec.start:,}–{rec.end:,} ({'−' if rec.strand == '-' else rec.strand})" if rec.start else ""
    n_helix = sum(1 for sg in rec.segments() if sg["type"] == "helix")
    loops = s["hairpin_loops"]
    loop_nt = s.get("apical_loop_nt", 0) + s.get("hairpin_loop_nt", 0)

    def tile(label, value, unit="", note="", cls="", help_=""):
        return (f'<div class="sv-tile {cls}" title="{escape(help_)}"><div class="sv-l">{label}</div>'
                f'<div class="sv-v">{value}<small>{unit}</small></div>'
                + (f'<div class="sv-n">{note}</div>' if note else "") + "</div>")

    def row(color, label, value, dash=False):
        st_ = f"background:{color}" + (";border-style:dashed" if dash else "")
        return f'<div class="sv-row"><i style="{st_}"></i><span>{label}</span><b>{value}</b></div>'

    rows = [
        row(S["struct-stem"], "Stem", f"{n_helix} helices · {len(rec.pairs)} pairs"),
        row(S["struct-terminal-loop"], "Terminal loop" if loops == 1 else "Hairpin loops",
            f"{loops} · {loop_nt} nt" if loops != 1 else f"{loop_nt} nt"),
        row(S["struct-internal-loop"], "Internal loops", f"{s['internal_loops']} · {s.get('internal_loop_nt', 0)} nt"),
        row(S["struct-bulge"], "Bulges", f"{s['bulges']} · {s.get('bulge_nt', 0)} nt"),
    ]
    if s["multiloops"]:
        rows.append(row(S["struct-multiloop"], "Multiloops", f"{s['multiloops']} · {s.get('multiloop_nt', 0)} nt"))
    rows.append(row(S["struct-unpaired"], "Unpaired ends", f"{s.get('exterior_nt', 0)} nt", dash=True))

    return f"""
<style>{_PANEL_CSS}</style>
<div class="sv-panel">
  <div class="sv-head"><span class="sv-name">{escape(rec.name)}</span>
    <span class="sv-chip" title="miRBase precursor accession">{escape(rec.mi_id)}</span>
    <span class="sv-tier {tier_cls}" title="Confidence tier (GENCODE + MirGeneDB support)">{escape(tier)}</span></div>
  <div class="sv-sub">{escape(rec.mirbase_name)} · {escape(loc)}</div>
  <div class="sv-g">Thermodynamics</div>
  <div class="sv-grid">
    {tile("MFE", _num(rec.mfe, ".1f"), "", "kcal/mol", help_="Minimum free energy of the RNAfold MFE structure")}
    {tile("MFE / nt", _num(rec.mfe_density, ".3f"), "", "kcal/mol/nt", help_="MFE divided by precursor length")}
    {tile("z-score", _num(z, ".2f"), "", z_note, z_cls, "Shuffle z-score: MFE vs dinucleotide-shuffled sequences; ≤ −2 means clearly more stable than chance")}
  </div>
  <div class="sv-g">Composition</div>
  <div class="sv-grid">
    {tile("Length", rec.length, " nt")}
    {tile("GC", gc_txt, " %")}
    {tile("Paired", f"{paired:.0%}", "", f'<span class="sv-bar"><i style="width:{paired * 100:.0f}%"></i></span>', "", "2 × pairs / length, from the dot-bracket")}
  </div>
  <div class="sv-g">Structure</div>
  <div class="sv-rows">{"".join(rows)}</div>
</div>"""


def _details_expanders(rec: StructureRecord) -> None:
    with st.expander("Sequence and dot-bracket"):
        st.code(f"{rec.sequence}\n{rec.dot_bracket}", language=None)
    with st.expander("Mature arms and cut sites"):
        if rec.coord_mapping != "ok":
            st.info(rec.coord_mapping.replace("not_evaluable: ", "Not evaluable: "))
        rows = []
        for m, o in zip(rec.matures, rec.arm_offsets):
            rows.append({
                "mature": m.name, "arm": m.arm,
                "positions": f"{m.start + 1}–{m.end + 1}" if m.start is not None else "—",
                "seed": f"{m.seed_start + 1}–{m.seed_end + 1}" if m.seed_start is not None else "—",
                "annotated vs GFF3": o["status"] + (f" ({o['offset']:+d})" if o.get("offset") else ""),
            })
        if rows:
            st.dataframe(rows, hide_index=True)
        cuts = {k: v for k, v in rec.cuts.items() if k != "convention"}
        st.caption("Cuts (between positions): " + ", ".join(
            f"{k.replace('_', ' ')} {v + 1}|{v + 2}" if v is not None else f"{k.replace('_', ' ')} n/a" for k, v in cuts.items()))
    with st.expander("Provenance"):
        st.markdown(
            f"- Folding: RNAfold, ViennaRNA {rec.viennarna_version or 'not recorded'}, default parameters. "
            "Not refolded here.\n"
            f"- Layout: `{rec.layout_type}` ({rec.renderer_version}), display only. "
            f"Minimum distance between nucleotides: {rec.min_nt_distance:.1f}."
        )


_PANEL_CSS = """
.sv-panel{background:var(--color-surface,#fff);border:1px solid var(--color-border,#dfe7ee);border-radius:var(--radius-lg,14px);
  padding:16px 16px 12px;margin-bottom:10px;box-shadow:var(--shadow-sm)}
.sv-head{display:flex;align-items:center;gap:8px;flex-wrap:wrap}
.sv-name{font-size:1.25rem;font-weight:800;letter-spacing:-.02em;color:var(--color-text-primary,#0f172a)}
.sv-chip{font:600 .72rem ui-monospace,Menlo,monospace;color:var(--teal-700,#0f766e);background:var(--teal-100,#ccfbf1);border-radius:6px;padding:2px 6px}
.sv-tier{margin-left:auto;font-size:.72rem;font-weight:700;border-radius:999px;padding:2px 9px;background:#eef2f7;color:#475569}
.sv-tier.t1{background:rgba(16,185,129,.12);color:var(--green-700,#047857)}
.sv-tier.t2{background:rgba(245,158,11,.14);color:var(--amber-700,#b45309)}
.sv-sub{color:var(--color-text-muted,#64748b);font-size:.82rem;margin:3px 0 4px}
.sv-g{font-size:.68rem;font-weight:700;letter-spacing:.08em;text-transform:uppercase;color:var(--color-text-muted,#64748b);margin:12px 0 6px}
.sv-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:6px}
.sv-tile{background:var(--color-surface-elevated,#f8fafc);border:1px solid var(--color-border,#dfe7ee);border-radius:10px;padding:7px 9px;min-width:0}
.sv-l{font-size:.7rem;color:var(--color-text-muted,#64748b);white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.sv-v{font-size:1.12rem;font-weight:700;color:var(--color-text-primary,#0f172a);font-variant-numeric:tabular-nums;line-height:1.3;white-space:nowrap}
.sv-v small{font-size:.66rem;font-weight:500;color:var(--color-text-muted,#64748b)}
.sv-n{font-size:.66rem;color:var(--color-text-muted,#64748b);line-height:1.25;margin-top:1px}
.sv-tile.good .sv-v,.sv-tile.good .sv-n{color:var(--teal-700,#0f766e)}
.sv-bar{display:block;height:4px;border-radius:2px;background:var(--color-border,#dfe7ee);margin-top:4px;overflow:hidden}
.sv-bar i{display:block;height:100%;background:var(--color-primary,#14b8a6)}
.sv-rows{display:flex;flex-direction:column;gap:2px}
.sv-row{display:flex;align-items:center;gap:8px;font-size:.84rem;padding:3px 0;border-bottom:1px dashed var(--color-border,#dfe7ee)}
.sv-row:last-child{border-bottom:0}
.sv-row i{width:10px;height:10px;border-radius:50%;border:1px solid #64748b;flex:0 0 auto}
.sv-row span{color:#334155} .sv-row b{margin-left:auto;font-weight:600;font-variant-numeric:tabular-nums;color:#0f172a}
"""
