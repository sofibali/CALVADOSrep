#!/usr/bin/env python3
"""FIGURE — normalized active-site accessibility across the Model A cohort.

Raw solid-angle accessibility is NOT comparable between the five PARP14
active sites: on the AlphaFold reference with only that site's own domain
present, the intrinsic open-state values span 1.9x (MD1 0.510, ART 0.605,
MD2 0.615, MD3 0.755, WWE 0.980). That is pocket geometry, not context.
Any cross-site ranking must therefore use

    f_open = SAA / SAA_ref            (saa_open_reference.json)

Comparing ONE site across constructs is unaffected (constant divisor) --
the normalization only matters when sites are ranked against each other.

Panel D counts, for this 13-construct Model A cohort, how often each site
is the most- and least-open among the sites a construct actually contains,
raw versus normalized.

Caveat carried onto the figure: the WWE pocket is flagged UNVERIFIED in
active_sites.yaml (aligned from RNF146 3V3L, not a PARP14 structure), and
a reference of 0.980 means it is barely a pocket in a CA representation.
Its f_open is the least trustworthy of the five.
"""
import os, csv, json, collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
OUT = os.path.join(BASE, 'figures_modelA')
os.makedirs(OUT, exist_ok=True)
D = np.load(os.path.join(BASE, 'data/accessibility_stats.npz'), allow_pickle=True)
REF = {k: v['saa_ref'] for k, v in
       json.load(open(os.path.expanduser('~/parp14_f4_analysis/saa_open_reference.json'))).items()}

SITES = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
COL = {'MD1': '#6a3d9a', 'MD2': '#9e6fd0', 'MD3': '#c3a0e8',
       'WWE': '#8a8a8a', 'ART': '#e8705f'}
COHORT = ['md1_md2', 'md2_md3', 'md3_wwe_full', 'md3_art_full', 'md2_wwe_full',
          'md2_art_full', 'mka_wwe_full', 'mka_full', 'core_wwe_full_go',
          'core_full_go', 'kh1_wwe_full', 'kh1_art_full', 'fl_wwe_full_go']
TCRIT = 2.776


def reps(s, site, kind):
    k = f'{s}_{site}_{kind}'
    return np.asarray(D[k], float) if k in D else None


fig = plt.figure(figsize=(14.6, 9.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 2.55],
                      height_ratios=[1.0, 1.0], wspace=0.20, hspace=0.46)

# ---------------------------------------------------------------- panel A
ax = fig.add_subplot(gs[0, 0])
order = sorted(SITES, key=lambda s: REF[s])
ax.bar(range(len(order)), [REF[s] for s in order],
       color=[COL[s] for s in order], edgecolor='#222', lw=.8)
for i, s in enumerate(order):
    ax.text(i, REF[s] + 0.018, f'{REF[s]:.3f}', ha='center', fontsize=8.4)
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=9.2)
ax.set_ylim(0, 1.12); ax.set_ylabel('open-state SAA reference', fontsize=9.4)
ax.set_title('A   The confound: intrinsic pocket depth\n'
             'isolated domain, AlphaFold reference — 1.9x spread',
             fontsize=10.0, loc='left', fontweight='bold')
ax.annotate('', xy=(0, 0.510), xytext=(0, 0.980),
            arrowprops=dict(arrowstyle='<->', color='#c0392b', lw=1.3))
ax.text(0.16, 0.74, '1.9x', color='#c0392b', fontsize=9.2, fontweight='bold')
ax.grid(axis='y', color='#eee', lw=.7); ax.set_axisbelow(True)


def series(axx, kind, ylab, title):
    for site in SITES:
        xs, ys, es = [], [], []
        for i, s in enumerate(COHORT):
            v = reps(s, site, kind)
            if v is None:
                continue
            xs.append(i); ys.append(v.mean())
            es.append(TCRIT * v.std(ddof=1) / np.sqrt(len(v)))
        if xs:
            axx.errorbar(xs, ys, yerr=es, marker='o', ms=4.4, lw=1.5,
                         capsize=2.6, color=COL[site], label=site,
                         mec='#222', mew=.5)
    axx.set_xticks(range(len(COHORT)))
    axx.set_xticklabels(COHORT, rotation=38, ha='right', fontsize=7.8)
    axx.set_ylabel(ylab, fontsize=9.4)
    axx.set_title(title, fontsize=10.0, loc='left', fontweight='bold')
    axx.grid(axis='y', color='#eee', lw=.7); axx.set_axisbelow(True)


lo_cnt = {k: collections.Counter() for k in ('saa', 'fopen')}
for s_ in COHORT:
    for kind in ('saa', 'fopen'):
        hv = {site: reps(s_, site, kind) for site in SITES}
        hv = {k: v.mean() for k, v in hv.items() if v is not None}
        if len(hv) >= 2:
            lo_cnt[kind][min(hv, key=hv.get)] += 1
# Denominator is the constructs that CONTAIN the site, not all 13: MD1 is
# absent from 5 of them, so "6 of 13" would understate it as "6 of 8".
PRESENT = collections.Counter()
for s_ in COHORT:
    for site in SITES:
        if reps(s_, site, 'fopen') is not None:
            PRESENT[site] += 1
MD1_LO, MD1_N = lo_cnt['fopen']['MD1'], PRESENT['MD1']

ax2 = fig.add_subplot(gs[0, 1])
series(ax2, 'saa', 'raw SAA',
       'B   RAW solid-angle accessibility — do NOT rank sites on this\n'
       'the vertical order mostly reports pocket depth, not context')
# inside the axes: an anchor below the panel lands under panel C and is
# clipped away, leaving five unlabelled series.
ax2.legend(ncol=5, fontsize=8.6, frameon=True, framealpha=.92,
           edgecolor='#ccc', loc='lower left', borderpad=.5)

ax3 = fig.add_subplot(gs[1, 1])
series(ax3, 'fopen', r'$f_{open}$  =  SAA / SAA$_{ref}$',
       'C   NORMALIZED accessibility — the comparable quantity\n'
       f'spread collapses; MD1 is least open in {MD1_LO} of the {MD1_N} '
       'constructs that contain it')
ax3.axhline(1.0, color='#999', lw=.8, ls=':')
ax3.text(len(COHORT) - 0.4, 1.005, 'fully open', fontsize=7.4, color='#777',
         ha='right', va='bottom')

# ---------------------------------------------------------------- panel D
ax4 = fig.add_subplot(gs[1, 0])
cnt = {k: collections.Counter() for k in ('saa_hi', 'fopen_hi')}
rows = []
for s in COHORT:
    for kind, key in (('saa', 'saa_hi'), ('fopen', 'fopen_hi')):
        have = {site: reps(s, site, kind) for site in SITES}
        have = {k: v.mean() for k, v in have.items() if v is not None}
        if len(have) < 2:
            continue
        cnt[key][max(have, key=have.get)] += 1
        rows.append(dict(construct=s, metric=kind,
                         most_open=max(have, key=have.get),
                         least_open=min(have, key=have.get),
                         n_sites=len(have)))
w = 0.38
for i, site in enumerate(SITES):
    ax4.bar(i - w / 2, cnt['saa_hi'][site], w, color=COL[site], alpha=.45,
            edgecolor='#222', lw=.7)
    ax4.bar(i + w / 2, cnt['fopen_hi'][site], w, color=COL[site],
            edgecolor='#222', lw=.7, hatch='//')
ax4.set_xticks(range(len(SITES))); ax4.set_xticklabels(SITES, fontsize=9.2)
ax4.set_ylabel('constructs where the site is most open', fontsize=9.0)
ax4.set_title('D   Normalization reorders the sites\n'
              'pale = raw SAA,  hatched = $f_{open}$  (13 constructs)',
              fontsize=10.0, loc='left', fontweight='bold')
ax4.grid(axis='y', color='#eee', lw=.7); ax4.set_axisbelow(True)

fig.text(0.008, 0.012,
         'Model A cohort: 13 constructs x 5 reps x 1000 ns, k_harmonic 700 on RRMs/MDs/WWE/ART, KH region free chain, '
         'first 20 ns discarded.  Error bars are mean +/- 2.776*SEM (t, df=4), n=5 REPLICATES.  '
         'SAA constants: probe 0.5 nm, max-dist 3.0 nm, 200 Fibonacci rays, seq-sep 10.\n'
         'A site is plotted only for constructs that contain it.  CAVEAT: the WWE pocket is UNVERIFIED '
         '(aligned from RNF146 3V3L, not a PARP14 structure); its reference of 0.980 means it is barely a pocket in a '
         'CA representation, so its f_open is the least trustworthy of the five.',
         fontsize=7.1, color='#444', va='bottom')
fig.subplots_adjust(left=0.065, right=0.988, top=0.915, bottom=0.135)
png = os.path.join(OUT, 'F4_normalized_active_site_accessibility.png')
fig.savefig(png, dpi=200); fig.savefig(png.replace('.png', '.pdf'))

csvp = os.path.join(OUT, 'T5_site_ranking_raw_vs_normalized.csv')
with open(csvp, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=['construct', 'metric', 'most_open',
                                        'least_open', 'n_sites'])
    wr.writeheader(); wr.writerows(rows)
print('wrote', png); print('wrote', csvp)
print('\nsite present in n constructs:', dict(PRESENT))
print('least-open counts  raw:', dict(lo_cnt['saa']))
print('least-open counts norm:', dict(lo_cnt['fopen']))
print('\nmost-open counts   raw:', dict(cnt['saa_hi']))
print('most-open counts  norm:', dict(cnt['fopen_hi']))
flips = sum(1 for s in COHORT
            if [r for r in rows if r['construct'] == s and r['metric'] == 'saa']
            and [r for r in rows if r['construct'] == s and r['metric'] == 'fopen']
            and [r for r in rows if r['construct'] == s and r['metric'] == 'saa'][0]['most_open']
            != [r for r in rows if r['construct'] == s and r['metric'] == 'fopen'][0]['most_open'])
print(f'\nconstructs whose most-open site CHANGES on normalization: {flips} of {len(COHORT)}')
