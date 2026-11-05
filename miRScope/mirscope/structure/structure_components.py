"""Streamlit view of a precursor's secondary structure.

Draws the STORED layout from data/mirscope.db (table structure_layout). There
is no ViennaRNA dependency at run time and no fallback drawing: when a
precursor has no stored layout, the view says so instead of inventing one.
"""

from __future__ import annotations

import json
import uuid

import streamlit as st

from mirscope import data
from mirscope.structure.model import REGION_LABELS, StructureRecord, layouts_available, load_structure
from mirscope.structure.render_svg import Annotation, render_svg

_COMPLEMENT = str.maketrans("ACGTU", "UGCAA")


def _db_version() -> float:
    return data.DB_PATH.stat().st_mtime


@st.cache_data(max_entries=512, show_spinner=False)
def _record(key: str, version: float) -> StructureRecord | None:
    return load_structure(data.DB_PATH, key)


@st.cache_data(show_spinner=False)
def _layouts_ready(version: float) -> bool:
    return layouts_available(data.DB_PATH)


@st.cache_data(max_entries=512, show_spinner=False)
def _svg(key: str, color_mode: str, annotations: tuple[Annotation, ...], version: float) -> str:
    rec = _record(key, version)
    return render_svg(rec, color_mode=color_mode, annotations=annotations)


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


def _html(svg: str, height: int, filename: str) -> str:
    uid = "s" + uuid.uuid4().hex[:8]
    return f"""<!doctype html><html><head><meta charset="utf-8"><style>
body{{margin:0;font-family:Inter,Helvetica,Arial,sans-serif;background:#fff;color:#0f172a}}
.bar{{display:flex;gap:8px;align-items:center;flex-wrap:wrap;padding:4px 2px 8px;font-size:13px}}
.bar input{{flex:1;min-width:160px;padding:6px 9px;border:1px solid #cbd5e1;border-radius:8px;font:inherit}}
.bar button{{padding:6px 11px;border:1px solid #cbd5e1;border-radius:8px;background:#f8fafc;font:inherit;cursor:pointer}}
.bar button:hover{{background:#e2e8f0}}
.bar .msg{{color:#b45309}}
#{uid} svg{{width:100%;height:auto;max-height:{height - 52}px;display:block}}
#{uid} .nt{{cursor:default}}
</style></head><body>
<div class="bar"><input id="{uid}-q" placeholder="Highlight positions, e.g. 10-16, 42" aria-label="Highlight positions">
<button id="{uid}-svg">Export SVG</button><button id="{uid}-png">Export PNG</button><span class="msg" id="{uid}-msg"></span></div>
<div id="{uid}">{svg}</div>
<script>
(function(){{
  const root=document.getElementById({json.dumps(uid)}); const svg=root.querySelector('svg');
  // The header (name, MFE, RNAfold version) repeats the page, so it is hidden here and restored on export.
  const fullVB=svg.getAttribute('viewBox'), fullH=svg.getAttribute('height'), hdr=svg.querySelector('g.hdr');
  if(hdr){{ const h=parseFloat(hdr.dataset.h)||0, v=fullVB.split(/\\s+/).map(Number);
    hdr.style.display='none'; svg.setAttribute('viewBox',[v[0],v[1]+h,v[2],v[3]-h].join(' '));
    svg.setAttribute('height',String(parseFloat(fullH)-h)); }}
  const byPos={{}}; svg.querySelectorAll('.nt').forEach(g=>byPos[g.dataset.pos]=g);
  function setHover(g,on){{
    g.classList.toggle('hover',on); const p=g.dataset.pair;
    if(p!=='0'&&byPos[p]) byPos[p].classList.toggle('partner',on);
    const a=+g.dataset.pos,b=+p; const lo=Math.min(a,b),hi=Math.max(a,b);
    const bp=svg.querySelector('.bp[data-i="'+lo+'"][data-j="'+hi+'"]'); if(bp) bp.classList.toggle('hover',on);
  }}
  svg.querySelectorAll('.nt').forEach(g=>{{g.addEventListener('mouseenter',()=>setHover(g,true));g.addEventListener('mouseleave',()=>setHover(g,false));}});
  const q=document.getElementById({json.dumps(uid + "-q")}), msg=document.getElementById({json.dumps(uid + "-msg")});
  q.addEventListener('input',()=>{{
    Object.values(byPos).forEach(g=>g.classList.remove('hl')); msg.textContent='';
    const n=Object.keys(byPos).length; let bad=[];
    q.value.split(/[,;\\s]+/).filter(Boolean).forEach(tok=>{{
      const m=tok.match(/^(\\d+)(?:-(\\d+))?$/); if(!m){{bad.push(tok);return;}}
      let a=+m[1],b=m[2]?+m[2]:a; if(a>b)[a,b]=[b,a];
      for(let k=a;k<=b;k++){{ if(byPos[k]) byPos[k].classList.add('hl'); else bad.push(String(k)); }}
    }});
    if(bad.length) msg.textContent='Not in 1–'+n+': '+bad.slice(0,5).join(', ');
  }});
  function serialize(){{ const c=svg.cloneNode(true); c.querySelectorAll('.hover,.partner').forEach(e=>e.classList.remove('hover','partner'));
    c.setAttribute('viewBox',fullVB); c.setAttribute('height',fullH); const ch=c.querySelector('g.hdr'); if(ch) ch.style.display='';
    return new XMLSerializer().serializeToString(c); }}
  function download(blob,name){{ const a=document.createElement('a'); a.href=URL.createObjectURL(blob); a.download=name; document.body.appendChild(a); a.click(); setTimeout(()=>{{URL.revokeObjectURL(a.href);a.remove();}},500); }}
  document.getElementById({json.dumps(uid + "-svg")}).onclick=()=>download(new Blob([serialize()],{{type:'image/svg+xml'}}),{json.dumps(filename + ".svg")});
  document.getElementById({json.dumps(uid + "-png")}).onclick=()=>{{
    const fv=fullVB.split(/\\s+/).map(Number), vb={{width:fv[2],height:fv[3]}}, scale=3, img=new Image();
    img.onload=()=>{{ const cv=document.createElement('canvas'); cv.width=vb.width*scale; cv.height=vb.height*scale;
      const ctx=cv.getContext('2d'); ctx.fillStyle='#fff'; ctx.fillRect(0,0,cv.width,cv.height); ctx.drawImage(img,0,0,cv.width,cv.height);
      cv.toBlob(b=>download(b,{json.dumps(filename + ".png")}),'image/png'); }};
    img.onerror=()=>{{msg.textContent='PNG export failed in this browser; use Export SVG.';}};
    img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(serialize());
  }};
}})();
</script></body></html>"""


def render_structure_view(
    name: str,
    color_mode: str = "nucleotide",
    height: int = 420,
    show_details: bool = True,
    annotations: tuple[Annotation, ...] = (),
) -> None:
    """Draw the stored layout of one precursor (signature kept for existing pages)."""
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

    svg = _svg(name, color_mode, tuple(annotations), version)
    viewer = _html(svg, height, f"{rec.name}_{rec.mi_id}")

    if not show_details:
        st.iframe(viewer, height=height)
        return

    left, right = st.columns([2.4, 1], gap="medium")
    with left:
        st.iframe(viewer, height=height)
    with right:
        _details_panel(rec)


def _fmt(v, spec: str, unit: str = "") -> str:
    return "n/a" if v is None or v != v else f"{v:{spec}}{unit}"


def _details_panel(rec: StructureRecord) -> None:
    s = rec.region_summary()
    with st.container(border=True):
        st.markdown(f"**{rec.name}** · `{rec.mi_id}`  \n{rec.mirbase_name} · {rec.chrom}:{rec.start:,}-{rec.end:,} ({rec.strand})")
        c1, c2 = st.columns(2)
        c1.metric("MFE (kcal/mol)", _fmt(rec.mfe, ".1f"))
        c2.metric("MFE / nt", _fmt(rec.mfe_density, ".3f"))
        c1.metric("Length", f"{rec.length} nt")
        gc = rec.gc_content
        c2.metric("GC", "n/a" if gc is None else (f"{gc:.1%}" if gc <= 1 else f"{gc:.1f}%"))
        c1.metric("Paired", f"{rec.paired_fraction:.0%}", help="2 × pairs / length, from the dot-bracket")
        c2.metric("Shuffle z-score", _fmt(rec.z_score, ".2f"))
        st.caption(f"Confidence: {rec.confidence_tier or 'n/a'}")
    with st.container(border=True):
        st.markdown("**Structure summary**")
        st.markdown(
            f"- Stem: {s['stem_nt']} nt in {len(rec.pairs)} pairs\n"
            f"- Hairpin loops: {s['hairpin_loops']} ({s.get('apical_loop_nt', 0) + s.get('hairpin_loop_nt', 0)} nt)\n"
            f"- Bulges: {s['bulges']} ({s.get('bulge_nt', 0)} nt)\n"
            f"- Internal loops: {s['internal_loops']} ({s.get('internal_loop_nt', 0)} nt)\n"
            + (f"- Multiloops: {s['multiloops']} ({s.get('multiloop_nt', 0)} nt)\n" if s["multiloops"] else "")
            + f"- Unpaired: {s['unpaired_nt']} nt ({s.get('exterior_nt', 0)} at the ends)"
        )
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
