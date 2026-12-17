#!/usr/bin/env python
"""Figure 5, step 4: lay the five rendered models out on a common scale.

Run AFTER figure_f5_render_models.py. Env: miniconda3/envs/CALVADOS.
"""

import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
B = '/home/sbali/CALVADOS/examples/PARP14_MDP'
sys.path.insert(0, B); sys.path.insert(0, os.path.join(B, 'sim_analysis'))
import parp14_style as ST
import parp14_colors as PC
ST.apply()

MOD = os.path.join(B, 'f4_analysis/f5_models')
st = pd.read_csv(os.path.join(B, 'f4_analysis/figures_all/stats/F5_states.csv'))
imgs = [plt.imread(os.path.join(MOD, 'S%d.png' % i)) for i in range(1, 6)]

# One crop box for all five, so the panels stay on a common scale. Taking the
# union of the five silhouettes (not each image's own box) is what makes
# "S5 is bigger" readable as size rather than as zoom.
als = [(im[..., 3] > 0.02) for im in imgs]
y0 = min(np.where(a.any(1))[0].min() for a in als)
y1 = max(np.where(a.any(1))[0].max() for a in als)
x0 = min(np.where(a.any(0))[0].min() for a in als)
x1 = max(np.where(a.any(0))[0].max() for a in als)
pad = 10
y0, x0 = max(0, y0 - pad), max(0, x0 - pad)
y1 = min(imgs[0].shape[0] - 1, y1 + pad)
x1 = min(imgs[0].shape[1] - 1, x1 + pad)
imgs = [im[y0:y1 + 1, x0:x1 + 1] for im in imgs]
h, w = imgs[0].shape[:2]

PANEL_W = 2.52                      # inches per model
fig_w = PANEL_W * 5
fig_h = PANEL_W * h / w + 0.95      # + room for titles and the key
fig, axes = plt.subplots(1, 5, figsize=(fig_w, fig_h))
for i, (ax, im) in enumerate(zip(axes, imgs)):
    ax.imshow(im); ax.set_axis_off()
    r = st.iloc[i]
    ax.set_title('%s   R$_g$ %.1f nm\n%.0f%% of frames'
                 % (r['state'], r['rg_mean_nm'], r['percent']),
                 fontsize=8.5, color=ST.INK, pad=4)

keys = ['RRM1', 'RRM2', 'RRM3', 'MD1', 'MD2', 'MD3', 'WWE', 'ART']
hh = [Line2D([], [], color=PC.DOMAIN[k], lw=4, label=k) for k in keys]
hh.append(Line2D([], [], color=PC.NEUTRAL['linker'], lw=4,
                 label='no fold restraint (KH array, linkers)'))
hh.append(Line2D([], [], color='black', lw=2.0, ls=(0, (2, 1.2)),
                 label='KH7a-KHb weld'))
fig.legend(handles=hh, loc='lower center', ncol=10, frameon=False,
           fontsize=7.2, handlelength=1.5, columnspacing=1.1,
           bbox_to_anchor=(0.5, 0.004))
top = 1 - 0.62 / fig_h
bot = 0.30 / fig_h
fig.subplots_adjust(left=0.003, right=0.997, top=top, bottom=bot, wspace=0.015)
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(B, 'f4_analysis/figures_all/F5_models.%s' % ext),
                dpi=220)
print('wrote F5_models  (panel %dx%d px, fig %.1fx%.1f in)' % (w, h, fig_w, fig_h))
