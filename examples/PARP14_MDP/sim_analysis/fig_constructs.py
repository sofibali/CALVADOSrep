"""Supplementary figure: simulation setup, the construct panel, and the two
populations visible in the Q3 accessibility figure.

Panel A  FL domain architecture reference.
Panel B  every simulated construct drawn on FL residue numbering, grouped by
         construct family; excised internal linkers are drawn as real gaps.
Panel C  per-set mean f_open for the twelve sets that carry all five catalytic
         sites, split by whether the MD2-MD3 linker was excised.

No text on the canvas beyond axis labels, tick labels and series keys.
"""
import sys, os
sys.path.insert(0, '/home/sbali/CALVADOS/examples/PARP14_MDP')
sys.path.insert(0, '/home/sbali/CALVADOS/examples/PARP14_MDP/sim_analysis')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import sim_registry as R
import fig_stats as FS

OUT = '/home/sbali/CALVADOS/examples/PARP14_MDP/f4_analysis/figures_all'
os.makedirs(os.path.join(OUT, 'stats'), exist_ok=True)
NPZ = '/home/sbali/CALVADOS/examples/PARP14_MDP/data/accessibility_stats.npz'
SITES = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
import parp14_style as ST
SITE_C = ST.SITE
SITE_MK = ST.SITE_MK
# Every domain, accessory ones included, wears its own colour from the
# project design system - the RRMs a three-step gold ramp, the KH units a
# three-step teal ramp, the five catalytic sites their role hues. Nothing
# here is a locally invented grey.
UNIT_C = {u: ST.domain_color(u) for u in R.DOMAIN_UNITS}
CTX_C = {u: c for u, c in UNIT_C.items() if u not in R.UNIT_TO_SITE}


def _label_ink(hexcolor):
    """Black on a light fill, white on a dark one - by luminance, not by
    whether the domain happens to be a catalytic site."""
    r, g, b = (int(hexcolor[i:i + 2], 16) / 255 for i in (1, 3, 5))
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
           for c in (r, g, b)]
    L = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return ST.INK if L > 0.45 else 'white'

ST.apply()
plt.rcParams.update({'ytick.labelsize': 8})


def blocks_for(s):
    u = R.SETS[s]['units']
    if set(u) == set(R.DOMAIN_UNITS.keys()):
        return [(1, 1801)], 'full'
    if s in R.CONTIGUOUS_FL_RANGE:
        return [tuple(R.CONTIGUOUS_FL_RANGE[s])], 'contiguous'
    return [tuple(b) for b in R.compute_fl_blocks(u)], 'excised'


def load_fopen():
    d = np.load(NPZ)
    out = {}
    for k in d.files:
        if not k.endswith('_fopen'):
            continue
        body = k[:-len('_fopen')]
        for s in SITES:
            if body.endswith('_' + s):
                out.setdefault(body[:-(len(s) + 1)], {})[s] = np.atleast_1d(d[k])
    return out


fop = load_fopen()
sets = [s for s in sorted(R.SETS) if s in fop]

rows = []
for s in sets:
    blk, kind = blocks_for(s)
    nres = sum(b - a + 1 for a, b in blk)
    n = len(next(iter(fop[s].values())))
    rows.append(dict(set=s, kind=kind, blocks=blk, nres=nres, nrep=n,
                     model='B' if s.endswith('_khr') else 'A',
                     nsite=len(fop[s])))

order = {'full': 0, 'contiguous': 1, 'excised': 2}
rows.sort(key=lambda r: (order[r['kind']], -r['nres'], r['set']))

fig = plt.figure(figsize=(11.5, 0.30 * len(rows) + 5.4))
gs = fig.add_gridspec(3, 1, height_ratios=[0.9, 0.30 * len(rows) + 0.6, 3.0],
                      hspace=0.32, left=0.19, right=0.975, top=0.985, bottom=0.075)

# ---- Panel A: FL architecture reference -------------------------------------
axA = fig.add_subplot(gs[0])
for u, (lo, hi) in R.DOMAIN_UNITS.items():
    axA.add_patch(plt.Rectangle((lo, 0.1), hi - lo + 1, 0.8,
                                facecolor=UNIT_C.get(u, ST.CTX['kh']),
                                edgecolor='white', linewidth=0.6))
    if hi - lo + 1 > 60:
        axA.text((lo + hi) / 2, 0.5, u.upper(), ha='center', va='center',
                 fontsize=7.5, fontweight='bold',
                 color=_label_ink(UNIT_C.get(u, '#ffffff')))
axA.set_xlim(0, 1810); axA.set_ylim(0, 1)
axA.set_yticks([]); axA.set_xlabel('PARP14 residue (full-length numbering)')
ST.panel_letter(fig, axA, 'A')
for sp in ('left', 'bottom'):
    axA.spines[sp].set_visible(False)

# ---- Panel B: construct map --------------------------------------------------
axB = fig.add_subplot(gs[1])
yt, yl = [], []
for i, r in enumerate(rows):
    y = len(rows) - i
    yt.append(y); yl.append(r['set'])
    for (lo, hi) in r['blocks']:
        axB.add_patch(plt.Rectangle((lo, y - 0.30), hi - lo + 1, 0.60,
                                    facecolor=ST.CTX['present'],
                                    edgecolor=ST.RULE,
                                    linewidth=0.4, zorder=1))
        for u, (ulo, uhi) in R.DOMAIN_UNITS.items():
            if u not in r['blocks'] and u in R.SETS[r['set']]['units']:
                a, b = max(lo, ulo), min(hi, uhi)
                if b > a:
                    axB.add_patch(plt.Rectangle((a, y - 0.30), b - a + 1, 0.60,
                                                facecolor=UNIT_C.get(u, '#ccc'),
                                                edgecolor='none', zorder=2))
    if r['kind'] == 'excised':
        for (a1, b1), (a2, _) in zip(r['blocks'][:-1], r['blocks'][1:]):
            axB.plot([(b1 + a2) / 2], [y], marker='x', color=ST.INK,
                     markersize=5.5, markeredgewidth=1.6, zorder=4)
    axB.text(1840, y, '%d' % r['nrep'], va='center', ha='left', fontsize=7.5,
             color=ST.INK_2)
    axB.text(1930, y, r['model'], va='center', ha='left', fontsize=7.5,
             color=ST.SLOT['a'] if r['model'] == 'B' else ST.INK_2,
             fontweight='bold' if r['model'] == 'B' else 'normal')
    axB.text(2010, y, '%d' % r['nsite'], va='center', ha='left', fontsize=7.5,
             color=ST.INK_2)
axB.text(1840, len(rows) + 0.95, 'reps', fontsize=7.5, color=ST.INK)
axB.text(1920, len(rows) + 0.95, 'model', fontsize=7.5, color=ST.INK)
axB.text(2005, len(rows) + 0.95, 'sites', fontsize=7.5, color=ST.INK)
axB.set_xlim(0, 2090); axB.set_xticks(list(range(0, 1801, 250))); axB.set_ylim(0.3, len(rows) + 1.4)
axB.set_yticks(yt); axB.set_yticklabels(yl, fontfamily='monospace')
axB.set_xlabel('PARP14 residue (full-length numbering)')
ST.panel_letter(fig, axB, 'B')
axB.spines['left'].set_visible(False)
axB.tick_params(axis='y', length=0)
handles = ST.site_handles(SITES, dagger=True)
handles += [Patch(facecolor=ST.domain_color('rrm2'), label='RRM1-3'),
            Patch(facecolor=ST.domain_color('kh1-kh6'), label='KH1-KH6'),
            Patch(facecolor=ST.domain_color('kh7a'), label='KH7a'),
            Patch(facecolor=ST.domain_color('khb-kh8'), label='KHb-KH8'),
            Patch(facecolor=ST.CTX['present'], edgecolor=ST.RULE,
                  label='linker, retained'),
            plt.Line2D([], [], marker='x', color=ST.INK, linestyle='none',
                       markeredgewidth=1.6, label='linker excised')]
axB.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.0, 1.005),
           ncol=6, frameon=False, handlelength=1.3, columnspacing=1.2)

# ---- Panel C: the two populations -------------------------------------------
axC = fig.add_subplot(gs[2])
five = [r for r in rows if r['nsite'] == 5]
grp = {'retained': [], 'excised': []}
csv = ['set,kind,nrep,nres,site,fopen_mean,fopen_sd,fopen_lo,fopen_hi']
for r in five:
    g = 'excised' if r['kind'] == 'excised' else 'retained'
    per = []
    for s in SITES:
        c = FS.ci(fop[r['set']][s])
        csv.append('%s,%s,%d,%d,%s,%.4f,%.4f,%.4f,%.4f'
                   % (r['set'], r['kind'], r['nrep'], r['nres'], s,
                      c['mean'], c['sd'], c['lo'], c['hi']))
        per.append(c['mean'])
    grp[g].append((r['set'], np.array(per)))

xs = {'retained': 1.0, 'excised': 2.0}
for g, items in grp.items():
    for j, (name, per) in enumerate(items):
        jit = (j - (len(items) - 1) / 2) * 0.055
        for si, s in enumerate(SITES):
            axC.plot(xs[g] + jit, per[si], linestyle='none', zorder=3,
                     **ST.site_kw(s, size=5.5))
        axC.plot([xs[g] + jit] * 5, per, color=ST.RULE, linewidth=0.7, zorder=2)
        axC.text(xs[g] + jit, 0.012, name, rotation=90, fontsize=6.5,
                 ha='center', va='bottom', color=ST.INK_2, family='monospace',
                 transform=axC.get_xaxis_transform())

means = {g: np.array([p.mean() for _, p in items]) for g, items in grp.items()}
for g in ('retained', 'excised'):
    c = FS.ci(means[g])
    axC.errorbar(xs[g] + 0.40, c['mean'], yerr=[[c['mean'] - c['lo']], [c['hi'] - c['mean']]],
                 fmt='_', color=ST.INK, markersize=26, capsize=5,
                 linewidth=1.6, zorder=5)
p, diff, mode, nsp = FS.perm(means['retained'], means['excised'])
axC.set_xticks([1.0, 2.0])
axC.set_xticklabels(['MD2-MD3 linker retained\n(n = %d sets)' % len(grp['retained']),
                     'MD2-MD3 linker excised\n(n = %d sets)' % len(grp['excised'])])
axC.set_ylabel('f_open  (mean over replicates)')
axC.set_xlim(0.55, 2.62)
axC.set_ylim(0.40, 0.99)
ST.panel_letter(fig, axC, 'C')
axC.legend(handles=ST.site_handles(SITES, dagger=True),
           loc='lower left', ncol=5, frameon=False, handlelength=1.1,
           columnspacing=1.0, bbox_to_anchor=(0.0, 1.005))

for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(OUT, 'S0_construct_panel.' + ext),
                dpi=200 if ext == 'png' else None, bbox_inches='tight')
open(os.path.join(OUT, 'stats', 'S0_construct_panel.csv'), 'w').write('\n'.join(csv) + '\n')

summ = ['group,n_sets,mean_fopen,sd,ci_lo,ci_hi']
for g in ('retained', 'excised'):
    c = FS.ci(means[g])
    summ.append('%s,%d,%.4f,%.4f,%.4f,%.4f' % (g, c['n'], c['mean'], c['sd'], c['lo'], c['hi']))
summ.append('difference,,%.4f,,,' % diff)
summ.append('perm_p,%s,%.6f,,,' % (mode, p))
summ.append('perm_splits,,%d,,,' % nsp)
open(os.path.join(OUT, 'stats', 'S0_two_populations.csv'), 'w').write('\n'.join(summ) + '\n')

print('sets drawn:', len(rows), ' five-site:', len(five))
print('retained mean %.4f (n=%d), excised mean %.4f (n=%d), diff %.4f, p=%.5f (%s, %d splits)'
      % (means['retained'].mean(), len(means['retained']),
         means['excised'].mean(), len(means['excised']), diff, p, mode, nsp))
print('floor for %d vs %d = %.5f' % (len(means['retained']), len(means['excised']),
                                     FS.perm_floor(len(means['retained']), len(means['excised']))))
for r in five:
    print('   %-20s %-10s nres=%4d nrep=%2d mean_fopen=%.4f'
          % (r['set'], r['kind'], r['nres'], r['nrep'],
             np.mean([fop[r['set']][s].mean() for s in SITES])))
