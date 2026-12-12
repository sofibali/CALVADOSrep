#!/usr/bin/env python3
"""Single-file 3Dmol viewer of the HyRes crosslink-satisfaction states.

Reads what hyres_crosslink_states.py wrote -- the same *_states.csv and state
PDBs the PyMOL session is built from -- so the viewer and the session can never
disagree about which frame is which.

Usage:  python make_hyres_xl_viewer.py
Writes: analysis/hyres/states/hyres_crosslink_states.html
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ST = HERE / 'analysis' / 'hyres' / 'states'
OUT = ST / 'hyres_crosslink_states.html'

TAGS = [('ternary_docked', 'Ternary, docked',
         'PARP14 + PARP9 + DTX3L. PARP14 is shown but NOT scored.'),
        ('matched_docked', 'PARP9/DTX3L, docked', 'The two-chain complex.'),
        ('matched_separated', 'PARP9/DTX3L, separated',
         'Negative control: chains started apart.')]

payload = []
for tag, title, note in TAGS:
    j = ST / f'{tag}_viewer.json'
    if not j.exists():
        print('missing', j); continue
    d = json.load(open(j))
    for s in d['states']:
        p = ST / s['pdb']
        if not p.exists():
            print('missing', p); continue
        s = dict(s)
        s['pdb_text'] = p.read_text()
        s['group'] = title
        s['tag'] = tag
        s['note'] = note
        s['pct_gate'] = d['pct_gate']
        s['layout'] = d['layout']
        s['chainid'] = d['chainid']
        s['color'] = d['color']
        s['cut_nm'] = d['cut_nm']
        s['xlinks'] = d['xlinks']
        payload.append(s)

print(f'{len(payload)} scenes')

HTML = """<!doctype html>
<meta charset="utf-8">
<title>HyRes crosslink states</title>
__LIB__
<style>
 :root{--bg:#fbfbfa;--fg:#1d1d1f;--mut:#6b6b70;--line:#e3e3e0;--acc:#2e5f8a;
       --ok:#2f8f4e;--no:#b9b9bd}
 *{box-sizing:border-box}
 body{margin:0;font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
      background:var(--bg);color:var(--fg);display:flex;height:100vh;overflow:hidden}
 #side{width:310px;flex:0 0 310px;border-right:1px solid var(--line);overflow-y:auto;
       padding:16px;background:#fff}
 #side h1{font-size:15px;margin:0 0 4px}
 #side .sub{color:var(--mut);font-size:12px;margin-bottom:14px}
 .grp{font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--mut);
      margin:16px 0 6px;font-weight:600}
 .sc{padding:8px 10px;border:1px solid var(--line);border-radius:7px;margin-bottom:6px;
     cursor:pointer;background:#fff}
 .sc:hover{border-color:var(--acc)}
 .sc.on{border-color:var(--acc);background:#eef4fa}
 .sc b{font-weight:600}
 .sc .m{color:var(--mut);font-size:12px}
 #main{flex:1;display:flex;flex-direction:column;min-width:0}
 #vwrap{flex:1;position:relative;min-height:0}
 #v{position:absolute;inset:0}
 #cap{border-top:1px solid var(--line);padding:12px 18px;background:#fff;max-height:34%;
      overflow-y:auto}
 #cap h2{margin:0 0 4px;font-size:14px}
 #cap .mut{color:var(--mut);font-size:12.5px}
 .pill{display:inline-block;padding:1px 7px;border-radius:9px;font-size:11.5px;
       border:1px solid var(--line);margin:3px 4px 0 0}
 .pill.y{background:#fff6e0;border-color:#f0d79a;color:#8a6410}
 .warn{margin-top:8px;padding:8px 10px;border-left:3px solid #c98a1a;background:#fdf6e8;
       font-size:12.5px}
 #ctl{position:absolute;top:10px;right:10px;z-index:5}
 #ctl button{font:12px inherit;padding:5px 9px;margin-left:5px;border:1px solid var(--line);
   background:#fff;border-radius:6px;cursor:pointer}
</style>
<div id="side">
  <h1>Crosslink-satisfying states</h1>
  <div class="sub">HyRes, restrained. A crosslink counts as satisfied at
   C&alpha;&ndash;C&alpha; &le; 3.0&nbsp;nm (BS3).</div>
  <div id="list"></div>
</div>
<div id="main">
  <div id="vwrap"><div id="v"></div>
    <div id="ctl"><button id="bd">Solid chains</button><button id="bu">Show unsatisfied</button><button id="br">Reset view</button></div>
  </div>
  <div id="cap"></div>
</div>
<script>
const SCENES = __DATA__;
// Gold, not green: PARP9's campaign colour is #16A07B and a green dash on a
// green chain is invisible -- which is exactly how it first rendered.
const SAT_COL = '#FFC20E', UNSAT_COL = '#9aa0a6';
const viewer = $3Dmol.createViewer(document.getElementById('v'),
                                   {backgroundColor:'white'});
let cur = 0, showUnsat = false, dim = true, renderToken = 0, everDrew = false;

const list = document.getElementById('list');
let lastGroup = null;
SCENES.forEach((s,i)=>{
  if(s.group !== lastGroup){
    const g = document.createElement('div');
    g.className='grp'; g.textContent=s.group; list.appendChild(g);
    lastGroup = s.group;
  }
  const d = document.createElement('div');
  d.className='sc'; d.dataset.i=i;
  d.innerHTML = `<b>${s.state}</b> &middot; ${s.n_satisfied} of ${s.xlinks.length}` +
                `<div class="m">${s.rep} frame ${s.frame} &middot; ${s.occupancy} frames</div>`;
  d.onclick = ()=>draw(i);
  list.appendChild(d);
});

function caCoord(m, ch, resi){
  const a = m.selectedAtoms({chain:ch, resi:resi, atom:'CA'});
  return a.length ? {x:a[0].x, y:a[0].y, z:a[0].z} : null;
}

function draw(i, keepCam){
  const tok = ++renderToken;
  cur = i;
  const s = SCENES[i];
  document.querySelectorAll('.sc').forEach(e=>
     e.classList.toggle('on', +e.dataset.i===i));
  // Everything is already in the page: no await between clear() and addModel(),
  // so there is no window for a newer render to blank the canvas.
  if(tok !== renderToken) return;
  const cam = (keepCam && everDrew) ? viewer.getView() : null;
  viewer.clear();
  const m = viewer.addModel(s.pdb_text, 'pdb');
  // GLModel has no addStyle(); the third argument is how styles are appended.
  // The satisfied links sit INSIDE the PARP9-DTX3L interface. Opaque traces
  // hide them completely -- the first build looked like no links were drawn.
  const op = dim ? 0.35 : 1.0;
  m.setStyle({}, {cartoon:{color:'#cfcfcf', style:'trace', opacity:op}});
  for(const [chain] of s.layout){
    m.setStyle({chain:s.chainid[chain]},
               {cartoon:{color:s.color[chain], style:'trace', opacity:op}}, true);
  }
  const sat = new Set((s.crosslinks||'').split(';').filter(Boolean));
  let drawn=0, missed=0;
  for(const x of s.xlinks){
    const tag = 'K'+x.a+'-K'+x.b;
    const on = sat.has(tag);
    if(!on && !showUnsat) continue;
    const p = caCoord(m, s.chainid['parp9'], x.a);
    const q = caCoord(m, s.chainid['dtx3l'], x.b);
    if(!p||!q){ missed++; continue; }
    viewer.addCylinder({start:p, end:q, radius:on?0.65:0.25, dashed:true,
                        fromCap:1, toCap:1, color: on?SAT_COL:UNSAT_COL});
    if(on){
      viewer.addSphere({center:p, radius:2.8, color:SAT_COL});
      viewer.addSphere({center:q, radius:2.8, color:SAT_COL});
    }
    drawn++;
  }
  if(cam) viewer.setView(cam); else viewer.zoomTo();
  viewer.render();
  everDrew = true;
  caption(s, missed);
}

function caption(s, missed){
  const chains = s.layout.map(([c])=>
     `<span class="pill" style="border-color:${s.color[c]}">${c}</span>`).join('');
  const pills = (s.crosslinks||'').split(';').filter(Boolean)
     .map(t=>`<span class="pill y">${t}</span>`).join('');
  document.getElementById('cap').innerHTML =
   `<h2>${s.group} &mdash; ${s.state}</h2>
    <div class="mut">${s.rep}, frame ${s.frame}. This satisfaction pattern covers
      ${s.occupancy} of the gate-passing frames. ${s.pct_gate}% of frames in this
      arm passed the fold gate. ${s.note}</div>
    <div style="margin-top:6px">${chains}</div>
    <div style="margin-top:6px"><b>${s.n_satisfied}</b> of ${s.xlinks.length}
      inter-protein crosslinks satisfied:</div>
    <div>${pills || '<span class="mut">none</span>'}</div>
    ${missed?`<div class="mut">(${missed} not drawn: residue absent from this construct)</div>`:''}
    <div class="warn"><b>PARP14 carries no usable crosslinks.</b> The only
      in-house set containing it fails target&ndash;decoy FDR (0.82 / 0.91), so
      every link here is PARP9&ndash;DTX3L. In the ternary, PARP14's placement is
      unscored &mdash; these states say nothing about where it sits.</div>`;
}

document.getElementById('bu').onclick = (e)=>{
  showUnsat = !showUnsat;
  e.target.textContent = showUnsat ? 'Hide unsatisfied' : 'Show unsatisfied';
  draw(cur, true);
};
document.getElementById('bd').onclick = (e)=>{
  dim = !dim;
  e.target.textContent = dim ? 'Solid chains' : 'Fade chains';
  draw(cur, true);
};
document.getElementById('br').onclick = ()=>{ viewer.zoomTo(); viewer.render(); };
draw(0);
</script>
"""

# Vendor 3Dmol into the page: this file lives on OneDrive and gets opened on
# lab machines, and a CDN script tag makes it fail silently offline.
lib = HERE / '3Dmol-min.js'
tag = ('<script>/* 3Dmol 2.0.4, vendored */\n' + lib.read_text() + '\n</script>'
       if lib.exists() else
       '<script src="https://cdn.jsdelivr.net/npm/3dmol@2.0.4/build/3Dmol-min.js"></script>')
OUT.write_text(HTML.replace('__LIB__', tag).replace('__DATA__', json.dumps(payload)))
print('wrote', OUT, f'{OUT.stat().st_size/1e6:.1f} MB')
