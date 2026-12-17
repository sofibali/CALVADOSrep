#!/usr/bin/env python
"""Dump the design-system palette to f4_analysis/f5_palette.json.

The pymol-render env has no matplotlib, so it cannot import parp14_colors
directly. This keeps the palette single-sourced rather than retyped into the
PyMOL script. Env: miniconda3/envs/CALVADOS.
"""

import sys, os, json
B = '/home/sbali/CALVADOS/examples/PARP14_MDP'
sys.path.insert(0, B); sys.path.insert(0, os.path.join(B, 'sim_analysis'))
import parp14_colors as PC
out = os.path.join(B, 'f4_analysis/f5_palette.json')
json.dump({'DOMAIN': dict(PC.DOMAIN), 'NEUTRAL': dict(PC.NEUTRAL)},
          open(out, 'w'), indent=1)
print('wrote', out)
