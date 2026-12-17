"""Render the five Figure-5 representative models.

Figure 5, step 3: render the five representative models (env: pymol-render).
Coloured to show what the model actually restrains: the eight fold-restrained
blocks from fl_full_go/input/domains.yaml take their design-system domain
colour, everything else -- the whole KH array included -- is linker grey,
because it is simulated as free chain. The KH7a-KHb weld is drawn as a dashed
line between the two welded segments.

All five are superposed on the weld-closed core (MD1-MD3), so what moves
between panels is the tether, not the viewpoint.
"""
import os, sys, json
from pymol import cmd

B = '/home/sbali/CALVADOS/examples/PARP14_MDP'
sys.path.insert(0, B); sys.path.insert(0, os.path.join(B, 'sim_analysis'))
import json as _json
PC_ = _json.load(open(os.path.join(B, 'f4_analysis/f5_palette.json')))

SRC = os.path.join(B, 'representative_frames/2026-12-17/fl_full_go_com_pca')
OUT = os.path.join(B, 'f4_analysis/f5_models')
os.makedirs(OUT, exist_ok=True)

# fold-restrained blocks -> design-system domain colour
BLOCKS = [((6, 88), 'RRM1'), ((150, 223), 'RRM2'), ((227, 301), 'RRM3'),
          ((791, 978), 'MD1'), ((1003, 1190), 'MD2'), ((1216, 1387), 'MD3'),
          ((1523, 1601), 'WWE'), ((1605, 1801), 'ART')]
GREY = PC_['NEUTRAL']['linker']
WELD_A, WELD_B = (738, 777), (1424, 1454)
CORE = '791-1387'          # the weld-closed loop, used for superposition

info = {s['state']: s for s in json.load(
    open(os.path.join(SRC, 'state_info.json')))['states']}
# S1..S5 ordered by Rg (see f4_analysis/figures_all/stats/F5_states.csv)
ORDER = [4, 1, 3, 5, 2]

cmd.set('ray_opaque_background', 0)
cmd.set('orthoscopic', 1)
cmd.set('cartoon_trace_atoms', 1)
cmd.set('ribbon_trace_atoms', 1)
cmd.set('ray_trace_mode', 0)
cmd.set('antialias', 2)
cmd.set('depth_cue', 0)
cmd.set('specular', 0.15)

for i, orig in enumerate(ORDER):
    name = 'S%d' % (i + 1)
    cmd.load(os.path.join(SRC, 'state_%d.pdb' % orig), name)
    cmd.hide('everything', name)
    cmd.show('ribbon', name)
    cmd.set('ribbon_width', 4.0, name)
    cmd.set_color('_grey', [int(GREY[j:j+2], 16) / 255.0 for j in (1, 3, 5)])
    cmd.color('_grey', name)
    for (lo, hi), dom in BLOCKS:
        hexv = PC_['DOMAIN'][dom]
        cn = '_c_%s' % dom
        cmd.set_color(cn, [int(hexv[j:j+2], 16) / 255.0 for j in (1, 3, 5)])
        cmd.color(cn, '%s and resi %d-%d' % (name, lo, hi))

ref = 'S1'
for i in range(2, len(ORDER) + 1):
    cmd.align('S%d and resi %s' % (i, CORE), '%s and resi %s' % (ref, CORE))

# one camera, one scale, chosen on the most extended model so nothing clips
cmd.orient('S5')
cmd.zoom('all', 2)
view = cmd.get_view()

for i in range(1, len(ORDER) + 1):
    name = 'S%d' % i
    cmd.disable('all'); cmd.enable(name)
    cmd.set_view(view)
    # the weld, drawn where it actually is
    cmd.pseudoatom('_wa', pos=cmd.centerofmass('%s and resi %d-%d'
                                               % (name, *WELD_A)))
    cmd.pseudoatom('_wb', pos=cmd.centerofmass('%s and resi %d-%d'
                                               % (name, *WELD_B)))
    cmd.distance('_weld', '_wa', '_wb')
    cmd.set('dash_color', 'black', '_weld')
    cmd.set('dash_width', 5.0, '_weld')
    cmd.set('dash_radius', 0.9, '_weld')
    cmd.set('dash_gap', 0.9, '_weld')
    cmd.set('dash_length', 1.8, '_weld')
    cmd.hide('labels', '_weld')
    cmd.enable('_weld')
    cmd.set_view(view)
    p = os.path.join(OUT, '%s.png' % name)
    cmd.png(p, width=900, height=900, dpi=200, ray=1)
    print('rendered', p, info[ORDER[i-1]]['fraction'])
    cmd.delete('_wa'); cmd.delete('_wb'); cmd.delete('_weld')
print('DONE')
