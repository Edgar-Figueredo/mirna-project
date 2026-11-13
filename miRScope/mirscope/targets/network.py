"""miRNA-target (and term-gene) networks: graph building, deterministic layout,
an interactive SVG viewer (rendered in st.iframe) and GraphML export.

Edges carry their evidence level and are drawn differently: binding-site support
(CLIP) thick solid, predicted by 2 sources solid, predicted by 1 source thin
dashed. Nothing in a network implies validated regulation.
"""

from __future__ import annotations

import json
import math
import uuid
from html import escape
from xml.sax.saxutils import escape as xml_escape

import numpy as np
import pandas as pd

EDGE_STYLE = {
    "Binding-site support (CLIP)": {"w": 2.6, "dash": "", "op": 0.9},
    "Predicted by 2 sources": {"w": 1.6, "dash": "", "op": 0.7},
    "Predicted by 1 source": {"w": 1.0, "dash": "4 3", "op": 0.45},
}
NODE_COLORS = {"mirna": "#4b35a8", "gene": "#159a9c", "hub": "#0f766e", "term": "#b45309"}


def build_graph(pairs: pd.DataFrame, max_genes_per_mirna: int = 25, min_sources: int = 1,
                clip_only: bool = False, sources: tuple[str, ...] = ("TargetScan", "miRDB")) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Nodes and edges from a pair table (one row per mature x gene), already filtered by miRNA.

    Keeps, per miRNA, the top `max_genes_per_mirna` genes by priority_index if
    present (else by number of sources, then TargetScan rank).
    """
    d = pairs.copy()
    d["gene_symbol"] = d["gene_symbol"].astype(str)
    d["mature"] = d["mature"].astype(str)
    keep_src = pd.Series(False, index=d.index)
    if "TargetScan" in sources:
        keep_src |= d["in_targetscan"]
    if "miRDB" in sources:
        keep_src |= d["in_mirdb"]
    d = d[keep_src & (d["n_sources"] >= min_sources)]
    if clip_only:
        d = d[d["clip_supported"]]
    key = "priority_index" if "priority_index" in d else "ts_rank_pct"
    d = d.sort_values([key, "n_sources"], ascending=False).groupby("mature", observed=True).head(max_genes_per_mirna)
    edges = d[["mature", "gene_symbol", "evidence_level", "n_sources", "in_targetscan", "in_mirdb", "clip_supported"]].rename(
        columns={"mature": "source", "gene_symbol": "target"})
    edges["evidence_level"] = edges["evidence_level"].astype(str)
    deg = edges.groupby("target").size()
    genes = pd.DataFrame({"id": deg.index, "kind": np.where(deg.values > 1, "hub", "gene"), "degree": deg.values})
    mirnas = edges.groupby("source").size()
    mir = pd.DataFrame({"id": mirnas.index, "kind": "mirna", "degree": mirnas.values})
    return pd.concat([mir, genes], ignore_index=True), edges.reset_index(drop=True)


def layout(nodes: pd.DataFrame, edges: pd.DataFrame, mode: str = "force", iterations: int = 300, seed: int = 7) -> dict[str, tuple[float, float]]:
    """Deterministic positions. 'bipartite': miRNAs left, genes right (sorted by degree).
    'force': Fruchterman-Reingold in numpy with a fixed seed."""
    ids = nodes["id"].tolist()
    n = len(ids)
    if n == 0:
        return {}
    if mode == "bipartite":
        left = nodes[nodes["kind"] == "mirna"]["id"].tolist()
        right = nodes[nodes["kind"] != "mirna"].sort_values("degree", ascending=False)["id"].tolist()
        pos = {}
        for col, items in ((0.0, left), (1.0, right)):
            for i, k in enumerate(items):
                pos[k] = (col * 600, (i + 0.5) * (900 / max(len(items), 1)))
        return pos
    # Connected components are laid out separately (Fruchterman-Reingold, fixed seed),
    # scaled by their size and packed left to right, so a disconnected component is
    # never pushed to the edge and shrunk.
    idx = {k: i for i, k in enumerate(ids)}
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for s_, t_ in zip(edges["source"], edges["target"]):
        parent[find(idx[s_])] = find(idx[t_])
    comps: dict[int, list[int]] = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    pos, x_off = {}, 0.0
    for members in sorted(comps.values(), key=len, reverse=True):
        local = {m: j for j, m in enumerate(members)}
        sub_e = np.array([(local[idx[s_]], local[idx[t_]]) for s_, t_ in zip(edges["source"], edges["target"])
                          if idx[s_] in local], dtype=int).reshape(-1, 2)
        p = _fr(len(members), sub_e, iterations, seed)
        size = 140 * math.sqrt(len(members))          # ~constant node density
        for m, (x, y) in zip(members, p):
            pos[ids[m]] = (x_off + float(x) * size, float(y) * size)
        x_off += size + 160
    return pos


def _fr(n: int, e: np.ndarray, iterations: int, seed: int) -> np.ndarray:
    """Fruchterman-Reingold on one component; returns positions in [0, 1]^2."""
    if n == 1:
        return np.array([[0.5, 0.5]])
    rng = np.random.default_rng(seed)
    p = rng.uniform(-1, 1, (n, 2))
    k = 1.0 / math.sqrt(n)
    t = 0.1
    for _ in range(iterations):
        delta = p[:, None, :] - p[None, :, :]
        dist = np.linalg.norm(delta, axis=2) + 1e-9
        disp = ((k * k / dist ** 2)[:, :, None] * delta).sum(axis=1)
        if len(e):
            dv = p[e[:, 0]] - p[e[:, 1]]
            dl = np.linalg.norm(dv, axis=1)[:, None] + 1e-9
            att = dv * dl / k
            np.add.at(disp, e[:, 0], -att)
            np.add.at(disp, e[:, 1], att)
        ln = np.linalg.norm(disp, axis=1)[:, None] + 1e-9
        p += disp / ln * np.minimum(ln, t)
        t *= 0.985
    p -= p.min(axis=0)
    return p / max(float(p.max()), 1e-9)


def to_graphml(nodes: pd.DataFrame, edges: pd.DataFrame, meta: dict) -> bytes:
    """GraphML (Cytoscape / Gephi / yEd) with node kind and edge evidence attributes."""
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">']
    out.append("<!-- " + xml_escape("; ".join(f"{k}: {v}" for k, v in meta.items())).replace("--", "- -") + " -->")
    for key, dom, name, typ in (("kind", "node", "kind", "string"), ("degree", "node", "degree", "int"),
                                ("evidence", "edge", "evidence_level", "string"), ("n_sources", "edge", "n_sources", "int"),
                                ("targetscan", "edge", "in_targetscan", "boolean"), ("mirdb", "edge", "in_mirdb", "boolean"),
                                ("clip", "edge", "clip_supported", "boolean")):
        out.append(f'<key id="{key}" for="{dom}" attr.name="{name}" attr.type="{typ}"/>')
    out.append('<graph edgedefault="undirected">')
    for r in nodes.itertuples():
        out.append(f'<node id="{xml_escape(str(r.id))}"><data key="kind">{r.kind}</data><data key="degree">{int(r.degree)}</data></node>')
    for i, r in enumerate(edges.itertuples()):
        out.append(f'<edge id="e{i}" source="{xml_escape(str(r.source))}" target="{xml_escape(str(r.target))}">'
                   f'<data key="evidence">{xml_escape(str(r.evidence_level))}</data><data key="n_sources">{int(r.n_sources)}</data>'
                   f'<data key="targetscan">{str(bool(r.in_targetscan)).lower()}</data><data key="mirdb">{str(bool(r.in_mirdb)).lower()}</data>'
                   f'<data key="clip">{str(bool(r.clip_supported)).lower()}</data></edge>')
    out.append("</graph></graphml>")
    return "\n".join(out).encode("utf-8")


def viewer_html(nodes: pd.DataFrame, edges: pd.DataFrame, pos: dict, height: int, info: dict[str, str],
                legend: list[tuple[str, str]] | None = None, filename: str = "network") -> str:
    """Interactive SVG: pan (drag), zoom (Ctrl/Cmd+wheel, buttons), click a node to highlight
    its neighbours and show its details, search box, export SVG/PNG."""
    uid = "n" + uuid.uuid4().hex[:8]
    xs = [p[0] for p in pos.values()] or [0]
    ys = [p[1] for p in pos.values()] or [0]
    pad = 80
    vb = (min(xs) - pad, min(ys) - pad, max(xs) - min(xs) + 2 * pad, max(ys) - min(ys) + 2 * pad)
    parts = []
    for r in edges.itertuples():
        st = EDGE_STYLE.get(r.evidence_level, EDGE_STYLE["Predicted by 1 source"])
        (x1, y1), (x2, y2) = pos[r.source], pos[r.target]
        dash = f' stroke-dasharray="{st["dash"]}"' if st["dash"] else ""
        parts.append(f'<line class="e" data-a="{escape(r.source)}" data-b="{escape(r.target)}" x1="{x1:.1f}" y1="{y1:.1f}" '
                     f'x2="{x2:.1f}" y2="{y2:.1f}" stroke-width="{st["w"]}" stroke-opacity="{st["op"]}"{dash}/>')
    for r in nodes.itertuples():
        x, y = pos[r.id]
        rad = 13 if r.kind in ("mirna", "term") else 5 + min(7, 1.6 * math.sqrt(r.degree))
        shape = (f'<rect x="{x - rad:.1f}" y="{y - rad:.1f}" width="{2 * rad:.1f}" height="{2 * rad:.1f}" rx="4"/>'
                 if r.kind in ("mirna", "term") else f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}"/>')
        label_dx = rad + 4
        parts.append(f'<g class="nd k-{r.kind}" data-id="{escape(str(r.id))}" fill="{NODE_COLORS[r.kind]}">{shape}'
                     f'<text x="{x + label_dx:.1f}" y="{y + 4:.1f}">{escape(str(r.id))}</text></g>')
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{vb[0]:.1f} {vb[1]:.1f} {vb[2]:.1f} {vb[3]:.1f}" '
           f'data-content="{vb[0]:.1f} {vb[1]:.1f} {vb[2]:.1f} {vb[3]:.1f}" font-family="Inter, Helvetica, Arial, sans-serif">'
           f'<style>.e{{stroke:#64748b}} .nd text{{font-size:11px;fill:#0f172a;paint-order:stroke;stroke:#fff;stroke-width:3px}}'
           f'.nd rect,.nd circle{{stroke:#fff;stroke-width:1.5}} .k-mirna text,.k-term text{{font-weight:700}}'
           f'.dim .e{{stroke-opacity:.06}} .dim .nd{{opacity:.15}} .dim .e.on{{stroke-opacity:.95;stroke:#0f766e}} .dim .nd.on{{opacity:1}}'
           f'.nd.hit rect,.nd.hit circle{{stroke:#f59e0b;stroke-width:3}}</style>'
           f'<g class="edges">{"".join(p for p in parts if p.startswith("<line"))}</g>'
           f'<g class="nodes">{"".join(p for p in parts if p.startswith("<g"))}</g></svg>')
    legend_html = "".join(f'<span><i style="{sty}"></i>{escape(lbl)}</span>' for sty, lbl in (legend or []))
    return f"""<!doctype html><html><head><meta charset="utf-8"><style>
html,body{{margin:0;background:transparent;font-family:Inter,-apple-system,"Segoe UI",sans-serif;color:#0f172a}}
.bar{{display:flex;gap:8px;align-items:center;margin-bottom:8px;font-size:13px}}
.grp{{display:flex;gap:2px;background:rgba(255,255,255,.75);border:1px solid #dfe7ee;border-radius:10px;padding:2px}}
button{{height:28px;padding:0 9px;border:0;border-radius:8px;background:transparent;font:600 12.5px Inter,sans-serif;color:#334155;cursor:pointer}}
button:hover{{background:#e2e8f0}} input{{height:30px;padding:0 10px;border:1px solid #dfe7ee;border-radius:10px;background:rgba(255,255,255,.75);font:13px Inter,sans-serif;min-width:200px}}
.right{{margin-left:auto}} .stage{{position:relative;height:{height}px;overflow:hidden;cursor:grab;border-radius:12px}}
.stage svg{{width:100%;height:100%}} .nd{{cursor:pointer}}
.info{{position:absolute;right:10px;top:10px;max-width:300px;background:rgba(255,255,255,.95);border:1px solid #dfe7ee;border-radius:12px;
  padding:10px 12px;font-size:12.5px;line-height:1.5;box-shadow:0 8px 22px rgba(15,23,42,.08);display:none}}
.info b{{font-size:13.5px}} .legend{{display:flex;flex-wrap:wrap;gap:4px 14px;margin-top:6px;font-size:11.5px;color:#475569}}
.legend span{{display:inline-flex;align-items:center;gap:6px}} .legend i{{display:inline-block;width:20px;height:0}}
</style></head><body>
<div class="bar"><div class="grp"><button data-z="out" title="Zoom out">−</button><button data-z="in" title="Zoom in (Ctrl/⌘ + wheel)">+</button>
<button data-z="fit" title="Fit to view">Fit</button></div>
<input id="{uid}-q" placeholder="Search node (gene, miRNA, term)">
<div class="grp right"><button data-x="svg">SVG</button><button data-x="png">PNG</button></div></div>
<div class="stage" id="{uid}">{svg}<div class="info" id="{uid}-info"></div></div>
<div class="legend">{legend_html}</div>
<script>
(function(){{
const INFO={json.dumps(info).replace("</", "<\\/")};
const stage=document.getElementById({json.dumps(uid)}), svg=stage.querySelector('svg'), box=document.getElementById({json.dumps(uid + "-info")});
const C=svg.dataset.content.split(' ').map(Number); let vb={{x:C[0],y:C[1],w:C[2],h:C[3]}};
function apply(){{svg.setAttribute('viewBox',[vb.x,vb.y,vb.w,vb.h].join(' '));}}
function fit(){{const W=stage.clientWidth,H=stage.clientHeight,s=Math.min(W/C[2],H/C[3]);vb={{x:C[0]+C[2]/2-W/s/2,y:C[1]+C[3]/2-H/s/2,w:W/s,h:H/s}};apply();}}
function zoom(f,px,py){{const r=stage.getBoundingClientRect(),fx=(px-r.left)/r.width,fy=(py-r.top)/r.height,ux=vb.x+fx*vb.w,uy=vb.y+fy*vb.h;
  vb={{x:ux-fx*vb.w/f,y:uy-fy*vb.h/f,w:vb.w/f,h:vb.h/f}};apply();}}
document.querySelectorAll('[data-z]').forEach(b=>b.onclick=()=>{{const r=stage.getBoundingClientRect();
  if(b.dataset.z==='fit')fit(); else zoom(b.dataset.z==='in'?1.25:0.8,r.left+r.width/2,r.top+r.height/2);}});
stage.addEventListener('wheel',e=>{{if(!(e.ctrlKey||e.metaKey))return;e.preventDefault();zoom(Math.exp(-e.deltaY*0.0018),e.clientX,e.clientY);}},{{passive:false}});
let drag=null; stage.addEventListener('pointerdown',e=>{{drag={{x:e.clientX,y:e.clientY,vb:{{...vb}},m:false}};}});
stage.addEventListener('pointermove',e=>{{if(!drag)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;if(Math.hypot(dx,dy)>3)drag.m=true;
  if(drag.m){{const s=stage.clientWidth/drag.vb.w;vb={{...drag.vb,x:drag.vb.x-dx/s,y:drag.vb.y-dy/s}};apply();}}}});
stage.addEventListener('pointerup',e=>{{const m=drag&&drag.m;drag=null;if(m)return;const n=e.target.closest&&e.target.closest('.nd');
  if(n)select(n.dataset.id); else clear();}});
const nodes={{}}; svg.querySelectorAll('.nd').forEach(g=>nodes[g.dataset.id]=g); const edges=[...svg.querySelectorAll('.e')];
function clear(){{svg.classList.remove('dim');svg.querySelectorAll('.on').forEach(x=>x.classList.remove('on'));box.style.display='none';}}
function select(id){{clear();svg.classList.add('dim');nodes[id].classList.add('on');let nb=[];
  edges.forEach(e=>{{if(e.dataset.a===id||e.dataset.b===id){{e.classList.add('on');const o=e.dataset.a===id?e.dataset.b:e.dataset.a;nodes[o].classList.add('on');nb.push(o);}}}});
  box.innerHTML='<b>'+id+'</b><br>'+(INFO[id]||'')+'<br><span style="color:#64748b">'+nb.length+' connection(s): '+nb.slice(0,12).join(', ')+(nb.length>12?'…':'')+'</span>';
  box.style.display='block';}}
document.getElementById({json.dumps(uid + "-q")}).addEventListener('input',e=>{{const q=e.target.value.trim().toLowerCase();
  Object.entries(nodes).forEach(([k,g])=>g.classList.toggle('hit',!!q&&k.toLowerCase().includes(q)));
  const exact=Object.keys(nodes).find(k=>k.toLowerCase()===q); if(exact)select(exact);}});
function dl(blob,name){{const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();setTimeout(()=>{{URL.revokeObjectURL(a.href);a.remove();}},800);}}
function ser(){{const c=svg.cloneNode(true);c.classList.remove('dim');c.setAttribute('viewBox',svg.dataset.content);
  const bg=document.createElementNS('http://www.w3.org/2000/svg','rect');const v=svg.dataset.content.split(' ');
  bg.setAttribute('x',v[0]);bg.setAttribute('y',v[1]);bg.setAttribute('width',v[2]);bg.setAttribute('height',v[3]);bg.setAttribute('fill','#fff');c.insertBefore(bg,c.firstChild);
  return new XMLSerializer().serializeToString(c);}}
document.querySelectorAll('[data-x]').forEach(b=>b.onclick=()=>{{const s=ser();
  if(b.dataset.x==='svg')return dl(new Blob([s],{{type:'image/svg+xml'}}),{json.dumps(filename + ".svg")});
  const v=svg.dataset.content.split(' ').map(Number),img=new Image(),k=2;img.onload=()=>{{const cv=document.createElement('canvas');cv.width=v[2]*k;cv.height=v[3]*k;
  const ctx=cv.getContext('2d');ctx.fillStyle='#fff';ctx.fillRect(0,0,cv.width,cv.height);ctx.drawImage(img,0,0,cv.width,cv.height);cv.toBlob(bl=>dl(bl,{json.dumps(filename + ".png")}),'image/png');}};
  img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(s);}});
new ResizeObserver(fit).observe(stage); fit();
}})();
</script></body></html>"""
