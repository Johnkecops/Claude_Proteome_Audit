#!/usr/bin/env python3
"""
Module: make_viewer
Purpose: Render a backbone JSON record as a standalone rotatable C-alpha viewer.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    record   path to a JSON file written by extract_backbone.py
    --meta   optional JSON file of annotation (protein name, UniProt offset, full length)
    --outdir destination directory (default results/figures)
Notes:
    Backbone trace only. No side chains, no ligands, no glycans, no surface.
    Secondary structure is taken verbatim from the entry's HELIX and SHEET
    records rather than recomputed, so it carries the depositor's assignment.
References:
    - Kabsch W, Sander C. Dictionary of protein secondary structure.
      Biopolymers 1983;22:2577-2637. doi:10.1002/bip.360221211
"""
import argparse
import json
import os

COLORS = {"E": "#1D9E75", "H": "#D85A30", "C": "#888780"}

TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>__TITLE__</title>
<style>
body{font:14px/1.6 system-ui,sans-serif;margin:0;padding:24px;background:#fff;color:#2C2C2A}
h1{font-size:18px;font-weight:500;margin:0 0 4px}
p.sub{color:#5F5E5A;margin:0 0 16px;font-size:13px}
canvas{width:100%;height:440px;display:block;border:1px solid #D3D1C7;border-radius:12px;
 cursor:grab;touch-action:none;max-width:880px}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:13px;color:#5F5E5A;margin-bottom:8px;
 align-items:center;max-width:880px}
.dot{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px}
button{font:inherit;padding:4px 10px;border:1px solid #B4B2A9;border-radius:8px;
 background:transparent;cursor:pointer}
#info{font-size:13px;color:#5F5E5A;min-height:20px;margin-top:8px;max-width:880px}
</style></head><body>
<h1>__HEADING__</h1>
<p class="sub">__SUBTITLE__</p>
<div class="legend">
<span><span class="dot" style="background:#1D9E75"></span>Beta strand</span>
<span><span class="dot" style="background:#D85A30"></span>Alpha helix</span>
<span><span class="dot" style="background:#888780"></span>Loop</span>
<span id="gapnote"></span>
<span style="flex:1"></span><button id="spin">Pause rotation</button>
</div>
<canvas id="cv"></canvas>
<p id="info">Drag to rotate. Hover a residue to identify it.</p>
<script id="rec" type="application/json">__RECORD__</script>
<script>
const R=JSON.parse(document.getElementById("rec").textContent);
const COL=__COLORS__;
const P=R.ca_xyz.split(";").map(s=>s.split(",").map(Number));
const n=P.length;
const ctr=[0,1,2].map(k=>P.reduce((a,p)=>a+p[k],0)/n);
P.forEach(p=>{p[0]-=ctr[0];p[1]-=ctr[1];p[2]-=ctr[2];});
const NUM=[],BREAK=new Set();
let idx=0;
R.resnum_segments.forEach((sg,si)=>{
 if(si>0)BREAK.add(idx-1);
 for(let r=sg[0];r<=sg[1];r++){NUM[idx++]=r;}
});
document.getElementById("gapnote").textContent =
 BREAK.size?("Dashed: "+BREAK.size+" chain break"+(BREAK.size>1?"s":"")):"";
const inRanges=(r,rs)=>rs.some(x=>r>=x[0]&&r<=x[1]);
const ss=P.map((_,i)=>inRanges(NUM[i],R.helices)?"H":inRanges(NUM[i],R.strands)?"E":"C");
const cv=document.getElementById("cv"),ctx=cv.getContext("2d"),
 info=document.getElementById("info"),btn=document.getElementById("spin");
let ax=-0.25,ay=0.4,spin=true,drag=false,lx=0,ly=0,W=0,H=0,proj=[],hot=-1;
const ext=Math.max.apply(null,P.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1]),Math.abs(p[2]))));
function size(){const d=window.devicePixelRatio||1;W=cv.clientWidth;H=cv.clientHeight;
 cv.width=Math.round(W*d);cv.height=Math.round(H*d);ctx.setTransform(d,0,0,d,0,0);}
function draw(){
 ctx.clearRect(0,0,W,H);
 const cy=Math.cos(ay),sy=Math.sin(ay),cx=Math.cos(ax),sx=Math.sin(ax);
 const sc=Math.min(W,H)/(2.3*ext);
 proj=P.map(p=>{const x=p[0]*cy+p[2]*sy,z=-p[0]*sy+p[2]*cy;
  return [W/2+x*sc,H/2-(p[1]*cx-z*sx)*sc,p[1]*sx+z*cx];});
 const seg=[];for(let i=0;i<n-1;i++)seg.push(i);
 seg.sort((a,b)=>(proj[a][2]+proj[a+1][2])-(proj[b][2]+proj[b+1][2]));
 ctx.lineCap="round";
 seg.forEach(i=>{const a=proj[i],b=proj[i+1],g=BREAK.has(i),
  t=g?"C":(ss[i]===ss[i+1]?ss[i]:"C");
  ctx.globalAlpha=Math.max(0.3,Math.min(1,0.7+(a[2]+b[2])/(4*ext)));
  ctx.strokeStyle=COL[t];ctx.lineWidth=g?1.5:(t==="C"?2.2:5);
  ctx.setLineDash(g?[4,5]:[]);
  ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();});
 ctx.setLineDash([]);ctx.globalAlpha=1;
 if(hot>=0){const p=proj[hot];ctx.fillStyle=COL[ss[hot]];
  ctx.beginPath();ctx.arc(p[0],p[1],6,0,6.2832);ctx.fill();}
 ctx.fillStyle="#888780";ctx.font="12px system-ui,sans-serif";
 ctx.fillText("N",proj[0][0]+8,proj[0][1]);
 ctx.fillText("C",proj[n-1][0]+8,proj[n-1][1]);
}
function loop(){if(spin&&!drag){ay+=0.005;draw();}requestAnimationFrame(loop);}
cv.addEventListener("pointerdown",e=>{drag=true;lx=e.clientX;ly=e.clientY;
 cv.setPointerCapture(e.pointerId);cv.style.cursor="grabbing";});
cv.addEventListener("pointerup",()=>{drag=false;cv.style.cursor="grab";});
cv.addEventListener("pointerleave",()=>{hot=-1;if(!spin)draw();});
cv.addEventListener("pointermove",e=>{
 if(drag){ay+=(e.clientX-lx)*0.01;ax+=(e.clientY-ly)*0.01;
  lx=e.clientX;ly=e.clientY;draw();return;}
 const r=cv.getBoundingClientRect(),mx=e.clientX-r.left,my=e.clientY-r.top;
 let best=-1,bd=110;
 proj.forEach((p,i)=>{const d=(p[0]-mx)**2+(p[1]-my)**2;if(d<bd){bd=d;best=i;}});
 if(best===hot)return;
 hot=best;
 if(hot<0){info.textContent="Drag to rotate. Hover a residue to identify it.";}
 else{
  const kind=ss[hot]==="H"?"alpha helix":ss[hot]==="E"?"beta strand":"loop";
  let s=R.sequence[hot]+NUM[hot]+" in "+R.pdb_id;
  if(R.uniprot_offset!==null&&R.uniprot_offset!==undefined)
   s+=", "+(R.protein||"parent")+" residue "+(NUM[hot]+R.uniprot_offset);
  info.textContent=s+", "+kind;
 }
 if(!spin)draw();
});
btn.addEventListener("click",()=>{spin=!spin;
 btn.textContent=spin?"Pause rotation":"Resume rotation";});
window.addEventListener("resize",()=>{size();draw();});
size();draw();loop();
</script></body></html>
"""


def coverage(rec):
    """One-line statement of how much of the parent protein this entry covers."""
    full = rec.get("full_length")
    if not full:
        return ""
    pct = 100.0 * rec["n_ca"] / full
    return " Modelled residues cover {:.1f}% of the {} residue parent chain.".format(pct, full)


def render(rec):
    heading = "{} ({}, chain {})".format(rec.get("protein", rec["pdb_id"]),
                                         rec["pdb_id"], rec["chain"])
    res = rec.get("resolution")
    sub = "{}. {} C-alpha atoms.{}".format(
        rec.get("method", "unknown method").title(),
        rec["n_ca"], coverage(rec))
    if res and "NOT APPLICABLE" not in res.upper():
        sub = sub.replace(". ", ", " + res.lower() + ". ", 1)
    return (TEMPLATE
            .replace("__TITLE__", heading)
            .replace("__HEADING__", heading)
            .replace("__SUBTITLE__", sub)
            .replace("__COLORS__", json.dumps(COLORS))
            .replace("__RECORD__", json.dumps(rec)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("records", nargs="+")
    ap.add_argument("--outdir", default="results/figures")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    for path in args.records:
        with open(path, encoding="utf-8") as fh:
            rec = json.load(fh)
        dest = os.path.join(args.outdir, rec["pdb_id"].lower() + "_backbone.html")
        with open(dest, "w", encoding="utf-8") as fh:
            fh.write(render(rec))
        print("wrote", dest)


if __name__ == "__main__":
    main()
