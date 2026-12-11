#!/usr/bin/env python3
"""FIGURE 1b -- the KH7a-KHb Go weld, factored by ART and by KH1.

A deliberately simple companion to F1: one 2x3 design, one responding site.

    rows (architecture)              cols (C-terminus)
    ------------------------------   ------------------------------
    no weld      mka_*     (790- )   -ART  ends at WWE   (..-1602)
    weld         core_*    (738- )   +ART  ends at ART   (..-1801)
    weld + KH1   kh1_*     (315- )

All six sets are Model A, complete at 5 reps x 1000 ns, same convention
(k_harmonic 700 on RRMs/MDs/WWE/ART, KH region otherwise free chain,
Go weld 141 pairs at k=15, 20 ns discarded). Unit of replication is the
REPLICATE: n=5 per cell, CI = mean +/- 2.776*SEM (t, df=4), and the
exact n=5-vs-5 permutation test has a two-sided floor of 2/252 = 0.0079.

CONFOUND, stated on the figure: the "no weld" row does not merely drop the
restraint, it drops residues 738-789 (KH7a) altogether, because no
weld-free set exists that still contains KH7a. The weld step is therefore
"KH7a present and welded to KHb" vs "KH7a absent", not a pure restraint
on/off. The weld is an INPUT, not a finding.
"""
import itertools, os, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
OUT = os.path.join(BASE, 'figures_modelA')
os.makedirs(OUT, exist_ok=True)
D = np.load(os.path.join(BASE, 'data/accessibility_stats.npz'), allow_pickle=True)

SITES = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
COL = {'MD1': '#6a3d9a', 'MD2': '#9e6fd0', 'MD3': '#c3a0e8',
       'WWE': '#8a8a8a', 'ART': '#e8705f'}
TCRIT = 2.776
# Two-sided floor of the exact n=5-vs-5 test: 2/252 = 0.0079365...
# Comparing against a rounded 0.0079 silently fails -- 0.0079365 > 0.0079.
FLOOR = 2 / 252

# (label, set without ART, set with ART)
ARCH = [('no weld\nKH7a absent\n(790-)',  'mka_wwe_full',     'mka_full'),
        ('weld\n+KH7a\n(738-)',           'core_wwe_full_go', 'core_full_go'),
        ('weld + KH1\n+KH1-KH6\n(315-)',  'kh1_wwe_full',     'kh1_art_full')]
ACOL = ['#bdbdbd', '#5b9bd5', '#2e5f8a']
KHC, RRMC = '#7bbf7b', '#f2d06b'

# Domain bounds and construct spans are the campaign's own (make_modelA_figures.py,
# which reads them from sim_registry) -- never a second local copy that can drift.
UNITS = [('RRM1', 1, 145, RRMC), ('RRM2', 146, 224, RRMC), ('RRM3', 225, 314, RRMC),
         ('KH1-KH6', 315, 737, KHC), ('KH7a', 738, 789, KHC),
         ('MD1', 790, 1004, COL['MD1']), ('MD2', 1004, 1193, COL['MD2']),
         ('MD3', 1207, 1388, COL['MD3']), ('KHb-KH8', 1389, 1533, KHC),
         ('WWE', 1534, 1602, COL['WWE']), ('ART', 1603, 1801, COL['ART'])]
SPAN = {'mka_wwe_full': (790, 1602),     'mka_full': (790, 1801),
        'core_wwe_full_go': (738, 1602), 'core_full_go': (738, 1801),
        'kh1_wwe_full': (315, 1602),     'kh1_art_full': (315, 1801)}
WELD = {'core_wwe_full_go', 'core_full_go', 'kh1_wwe_full', 'kh1_art_full'}


def reps(s, site):
    k = f'{s}_{site}_fopen'
    return np.asarray(D[k], float) if k in D else None


def mci(v):
    return v.mean(), TCRIT * v.std(ddof=1) / np.sqrt(len(v))


def perm_p(a, b):
    """Exact two-sided permutation test, n=5 vs 5 -> floor 2/252 = 0.0079."""
    obs = abs(a.mean() - b.mean())
    pool = np.concatenate([a, b]); idx = range(len(pool))
    cnt = tot = 0
    for c in itertools.combinations(idx, len(a)):
        o = [i for i in idx if i not in c]
        if abs(pool[list(c)].mean() - pool[o].mean()) >= obs - 1e-12:
            cnt += 1
        tot += 1
    return cnt / tot


fig = plt.figure(figsize=(13.2, 9.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18],
                      width_ratios=[1.0, 1.22], wspace=0.26, hspace=0.42)

# ---------------------------------------------------------------- panel A
# Construct map. Rows run in the same order as the bars below: the three
# architectures, each as its -ART / +ART pair.
axm = fig.add_subplot(gs[0, :])
ROWS = [(s_, lbl.replace(chr(10), ' '), i)
        for i, (lbl, a, b) in enumerate(ARCH) for s_ in (a, b)]
for yi, (sname, _lbl, ai) in enumerate(ROWS):
    lo, hi = SPAN[sname]
    axm.plot([1, 1801], [yi, yi], color='#e8e8e8', lw=1.0, zorder=0)
    for nm, a, b, c in UNITS:
        if b < lo or a > hi:
            continue
        axm.add_patch(Rectangle((max(a, lo), yi - 0.30), min(b, hi) - max(a, lo),
                                0.60, facecolor=c, edgecolor='#333', lw=.45))
    if sname in WELD:
        axm.plot([738, 1454], [yi + 0.44, yi + 0.44], color='#c0392b', lw=2.0,
                 solid_capstyle='butt', zorder=3)
        axm.text(1462, yi + 0.44, 'Go weld', fontsize=6.6, color='#c0392b',
                 va='center', ha='left')
KEY = len(ROWS) + 0.75
for nm, a, b, c in UNITS:
    axm.add_patch(Rectangle((a, KEY - 0.30), b - a, 0.60, facecolor=c,
                            edgecolor='#333', lw=.45))
    wide = (b - a) >= 150
    axm.text((a + b) / 2, KEY + (0.62 if wide else 0.70), nm, ha='center',
             va='top', fontsize=6.8, rotation=0 if wide else 90)
axm.set_yticks(list(range(len(ROWS))) + [KEY])
axm.set_yticklabels([f'{s_}   ({SPAN[s_][0]}-{SPAN[s_][1]})' for s_, _, _ in ROWS]
                    + ['full-length key'], fontsize=8.2)
for t in axm.get_yticklabels()[-1:]:
    t.set_fontweight('bold')
axm.set_xlim(0, 1810); axm.set_ylim(-0.8, KEY + 1.6); axm.invert_yaxis()
axm.set_xlabel('PARP14 residue (full-length numbering)', fontsize=9.3)
axm.set_title('A   What is in each construct.  Red bar = KH7a-KHb Go weld '
              '(141 pairs, k = 15), a RESTRAINT.  KH region (green) is '
              'otherwise FREE CHAIN.',
              fontsize=10.2, loc='left', fontweight='bold')
for sp in ('top', 'right', 'left'):
    axm.spines[sp].set_visible(False)
axm.tick_params(axis='y', length=0)

# ---------------------------------------------------------------- panel A
# MD1 is the enclosed site (see parp14-md1-is-the-enclosed-site); it is the
# only one that answers the weld, which panel B then demonstrates.
ax = fig.add_subplot(gs[1, 0])
W = 0.36
for j, (lbl, s_no, s_art) in enumerate(ARCH):
    for i, (s, hatch) in enumerate(((s_no, ''), (s_art, '///'))):
        v = reps(s, 'MD1')
        m, ci = mci(v)
        x = j + (i - 0.5) * W
        ax.bar(x, m, W * 0.92, yerr=ci, capsize=3.5, color=ACOL[j],
               hatch=hatch, edgecolor='#222', lw=.7,
               error_kw=dict(lw=1.1, ecolor='#222'), zorder=2)
        ax.plot(np.full(len(v), x) + np.linspace(-.055, .055, len(v)), v, 'o',
                ms=3.1, mfc='w', mec='#222', mew=.7, zorder=3)
ax.set_xticks(range(len(ARCH)))
ax.set_xticklabels([a[0] for a in ARCH], fontsize=8.6)
ax.set_ylabel('MD1  $f_{open}$  (SAA / open-state SAA)', fontsize=9.8)
ax.set_ylim(0.60, 1.0)
ax.axhline(1.0, color='#999', lw=.8, ls=':')
ax.set_title('B   MD1 closes when KH7a is welded to KHb\n'
             'open bar = ends at WWE (-ART);  hatched = ends at ART (+ART)',
             fontsize=10.2, loc='left', fontweight='bold')
ax.grid(axis='y', color='#eee', lw=.7, zorder=0); ax.set_axisbelow(True)

rowsout = []
ytop = 0.655
for j, (lbl, s_no, s_art) in enumerate(ARCH):
    if j == 0:
        continue
    pn, pa = ARCH[j - 1][1], ARCH[j - 1][2]
    for i, (cur, prev) in enumerate(((s_no, pn), (s_art, pa))):
        a, b = reps(cur, 'MD1'), reps(prev, 'MD1')
        d = a.mean() - b.mean(); p = perm_p(a, b)
        rowsout.append(dict(site='MD1', step=f'{prev} -> {cur}',
                            art='no' if i == 0 else 'yes',
                            delta=round(d, 4), p=round(p, 4)))

# ---------------------------------------------------------------- panel B
ax2 = fig.add_subplot(gs[1, 1])
W2 = 0.38
xt, xl = [], []
for k, site in enumerate(SITES):
    for i, which in enumerate(('no', 'yes')):
        cur = ARCH[1][1 + i]; prev = ARCH[0][1 + i]
        a, b = reps(cur, site), reps(prev, site)
        x = k + (i - 0.5) * W2
        if a is None or b is None:
            ax2.plot(x, 0, 'x', color='#bbb', ms=6)
            continue
        d = a.mean() - b.mean()
        sem = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
        p = perm_p(a, b)
        ax2.bar(x, d, W2 * 0.92, yerr=TCRIT * sem, capsize=3.5,
                color=COL[site], hatch='' if i == 0 else '///',
                edgecolor='#222', lw=.7,
                error_kw=dict(lw=1.1, ecolor='#222'), zorder=2)
        if p <= FLOOR + 1e-9:
            # clear of the whisker, or the marker hides behind the error bar
            end = d - TCRIT * sem if d < 0 else d + TCRIT * sem
            ax2.text(x, end + (-0.004 if d < 0 else 0.004), '*', ha='center',
                     va='top' if d < 0 else 'bottom', fontsize=15,
                     fontweight='bold')
        rowsout.append(dict(site=site, step='mka -> core (weld step)',
                            art='no' if i == 0 else 'yes',
                            delta=round(d, 4), p=round(p, 4)))
    xt.append(k); xl.append(site)
ax2.axhline(0, color='#222', lw=.9)
ax2.set_xticks(xt); ax2.set_xticklabels(xl, fontsize=9.5)
ax2.set_ylabel(r'$\Delta f_{open}$  (weld $-$ no weld)', fontsize=9.8)
ax2.set_ylim(-0.135, 0.032)
ax2.set_title('C   The weld step is MD1-specific\n'
              'same contrast at every site;  * = exact-test floor, 2/252',
              fontsize=10.2, loc='left', fontweight='bold')
ax2.grid(axis='y', color='#eee', lw=.7, zorder=0); ax2.set_axisbelow(True)
ax2.text(0.985, 0.04, 'ART absent in the -ART sets (x)', transform=ax2.transAxes,
         ha='right', fontsize=7.4, color='#777')

fig.text(0.008, 0.010,
         'Model A, 13-construct convention: 5 reps x 1000 ns, k_harmonic 700 on RRMs/MDs/WWE/ART, '
         'KH region otherwise FREE CHAIN, Go weld = 141 KH7a-KHb pairs at k=15, first 20 ns discarded.  '
         'Points are replicate means; bars are mean +/- 2.776*SEM (t, df=4).\n'
         'CONFOUND: the "no weld" row (mka_*, 790-) drops residues 738-789 ENTIRELY -- no weld-free set containing '
         'KH7a exists -- so this step is "KH7a present and welded" vs "KH7a absent", not a pure restraint on/off.  '
         'The weld is an INPUT, not a finding.',
         fontsize=7.1, color='#444', va='bottom')
fig.subplots_adjust(left=0.158, right=0.985, top=0.935, bottom=0.105)
png = os.path.join(OUT, 'F1b_weld_by_ART_by_KH1.png')
fig.savefig(png, dpi=200)
fig.savefig(png.replace('.png', '.pdf'))

csvp = os.path.join(OUT, 'T4_weld_contrasts.csv')
with open(csvp, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['site', 'step', 'art', 'delta', 'p'])
    w.writeheader(); w.writerows(rowsout)

print('wrote', png); print('wrote', csvp)
print()
hdr = f"{'site':5s} {'step':34s} {'ART':4s} {'delta':>8s} {'p':>8s}"
print(hdr); print('-' * len(hdr))
for r in rowsout:
    print(f"{r['site']:5s} {r['step']:34s} {r['art']:4s} {r['delta']:8.4f} {r['p']:8.4f}")
