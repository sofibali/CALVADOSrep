#!/usr/bin/env python3
"""Model A results figures — the KH-UNRESTRAINED cohort (KH7a-KHb Go weld at k=15).

This is the data we have: 13 constructs on the single convention
(5 reps x 1000 ns, k_harmonic 700 on RRMs/MDs/WWE/ART, KH region free chain,
Go weld k=15 where both KH7a and KHb are present, 20 ns discarded).

Every number here is Model A. The KH-restrained (Model B) arm does not exist
yet; see REBOOT_RESTART_PLAN.md. Captions say so.

Sources: data_local/accessibility_stats.npz (f_open, 5 reps/set/site)
         data_local/face_summary.csv      (Q7 faces, 12 of 13 sets)
         data_local/tier4a_startdep.json  (start-dependence control)
"""
import json, csv, itertools, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

OUT = 'figures_modelA'
os.makedirs(OUT, exist_ok=True)
D = np.load('data_local/accessibility_stats.npz', allow_pickle=True)

SITES = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
COL = {'MD1': '#6a3d9a', 'MD2': '#9e6fd0', 'MD3': '#c3a0e8',
       'WWE': '#8a8a8a', 'ART': '#e8705f'}
KHC, RRMC = '#7bbf7b', '#f2d06b'

UNITS = [('RRM1',1,145,RRMC), ('RRM2',146,224,RRMC), ('RRM3',225,314,RRMC),
         ('KH1-KH6',315,737,KHC), ('KH7a',738,789,KHC),
         ('MD1',790,1004,COL['MD1']), ('MD2',1004,1193,COL['MD2']),
         ('MD3',1207,1388,COL['MD3']), ('KHb-KH8',1389,1533,KHC),
         ('WWE',1534,1602,COL['WWE']), ('ART',1603,1801,COL['ART'])]

SPAN = {'md1_md2':(790,1193), 'md2_md3':(1004,1388), 'md3_wwe_full':(1207,1602),
        'md2_wwe_full':(1004,1602), 'md3_art_full':(1207,1801),
        'md2_art_full':(1004,1801), 'mka_wwe_full':(790,1602),
        'mka_full':(790,1801), 'core_wwe_full_go':(738,1602),
        'core_full_go':(738,1801), 'kh1_wwe_full':(315,1602),
        'kh1_art_full':(315,1801), 'fl_wwe_full_go':(1,1602)}
GO = {'core_full_go','core_wwe_full_go','fl_wwe_full_go','kh1_art_full','kh1_wwe_full'}
# ordered by how much of PARP14 is present (N-terminal extent, then C-term)
COHORT = ['md1_md2','md2_md3','md3_wwe_full','md3_art_full','md2_wwe_full',
          'md2_art_full','mka_wwe_full','mka_full','core_wwe_full_go',
          'core_full_go','kh1_wwe_full','kh1_art_full','fl_wwe_full_go']
# the ART-terminated ladder that carries the MD1 result
LADDER = ['md1_md2','mka_full','core_full_go','kh1_art_full']
LAD_LBL = ['md1_md2\n(790-1193)','mka_full\n(790-1801)',
           'core_full_go\n(738-1801)\n+KH7a','kh1_art_full\n(315-1801)\n+KH1-KH6']
TCRIT = 2.776   # t, df = 4

def reps(s, site):
    k = '%s_%s_fopen' % (s, site)
    return np.asarray(D[k], float) if k in D else None

def mci(v):
    m = v.mean(); sem = v.std(ddof=1)/np.sqrt(len(v)); return m, TCRIT*sem

def perm_p(a, b):
    """Exact two-sided permutation test on the difference of means, n=5 vs 5.
    252 distinct splits -> two-sided floor is 2/252 = 0.0079."""
    obs = abs(a.mean() - b.mean())
    pool = np.concatenate([a, b]); idx = range(len(pool))
    cnt = tot = 0
    for c in itertools.combinations(idx, len(a)):
        o = [i for i in idx if i not in c]
        if abs(pool[list(c)].mean() - pool[o].mean()) >= obs - 1e-12:
            cnt += 1
        tot += 1
    return cnt / tot

# ======================================================================
# FIGURE 1 — architecture ladder
# ======================================================================
fig = plt.figure(figsize=(15.5, 10.5))
gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.5], hspace=0.30)

ax = fig.add_subplot(gs[0])
for yi, s in enumerate(COHORT):
    lo, hi = SPAN[s]
    ax.plot([1, 1801], [yi, yi], color='#e2e2e2', lw=1.0, zorder=0)
    for nm, a, b, c in UNITS:
        if b < lo or a > hi:
            continue
        ax.add_patch(Rectangle((max(a,lo), yi-0.30), min(b,hi)-max(a,lo), 0.60,
                               facecolor=c, edgecolor='#333', lw=.45))
    if s in GO:
        ax.plot([738, 1454], [yi+0.42, yi+0.42], color='#c0392b', lw=1.6,
                solid_capstyle='butt', zorder=3)
# full-length key strip, drawn as its own row below the constructs
KEY = len(COHORT) + 0.55
for nm, a, b, c in UNITS:
    ax.add_patch(Rectangle((a, KEY-0.30), b-a, 0.60, facecolor=c,
                           edgecolor='#333', lw=.45))
    wide = (b - a) >= 150
    ax.text((a+b)/2, KEY + (0.62 if wide else 0.70), nm, ha='center',
            va='top', fontsize=6.8, rotation=0 if wide else 90)
ax.set_yticks(list(range(len(COHORT))) + [KEY])
ax.set_yticklabels([s + ('   [Go weld]' if s in GO else '') for s in COHORT]
                   + ['full-length key'], fontsize=8.8)
for t in ax.get_yticklabels()[-1:]:
    t.set_fontweight('bold')
ax.set_xlim(0, 1810); ax.set_ylim(-0.7, KEY + 1.5); ax.invert_yaxis()
ax.set_xlabel('PARP14 residue (full-length numbering)', fontsize=9.5)
ax.set_title('A   Construct composition.  Red bar = KH7a–KHb Go weld '
             '(141 pairs, k = 15) — a RESTRAINT, not a finding.  '
             'KH region (green) is otherwise FREE CHAIN in this cohort.',
             fontsize=10.5, loc='left', fontweight='bold')

ax = fig.add_subplot(gs[1])
w = 0.16; x = np.arange(len(COHORT))
for j, site in enumerate(SITES):
    xs, ys, es = [], [], []
    for i, s in enumerate(COHORT):
        v = reps(s, site)
        if v is None:
            continue
        m, ci = mci(v)
        xs.append(x[i] + (j-2)*w); ys.append(m); es.append(ci)
    ax.bar(xs, ys, w, yerr=es, capsize=2, color=COL[site], edgecolor='k',
           lw=.4, label=site, error_kw=dict(lw=.8))
ax.axhline(1.0, ls='--', lw=.9, color='k', alpha=.45)
ax.set_xticks(x); ax.set_xticklabels(COHORT, rotation=30, ha='right', fontsize=9)
ax.set_ylabel("$f_{open}$   (fraction of the site's own open state)", fontsize=10)
# all data lie in 0.73-0.96; a 0-1 axis would spend two thirds of the panel
# on empty space and hide the between-construct differences that matter
ax.set_ylim(0.68, 1.03)
for i in range(len(COHORT) - 1):
    ax.axvline(i + 0.5, color='#eeeeee', lw=.8, zorder=0)
ax.legend(ncol=5, fontsize=9.5, frameon=False,
          loc='lower center', bbox_to_anchor=(0.5, -0.42))
ax.margins(x=0.012)
ax.set_title('B   Normalised active-site accessibility.  Error bars = 95% CI over 5 '
             'replicates (t, df = 4).\n'
             '      Invariant across every construct containing both: ART is the most '
             'open site, and MD3 < MD2.  MD1\'s rank is NOT fixed \u2014 it is '
             'mid-pack until KH7a appears, then lowest.',
             fontsize=10.5, loc='left', fontweight='bold')

fig.suptitle('PARP14 active-site accessibility — MODEL A (KH region unrestrained, '
             'Go weld k = 15)\n13 constructs, 5 reps × 1000 ns, '
             '$k_{harmonic}$ = 700 on RRMs/MDs/WWE/ART, 20 ns discarded',
             fontsize=13, y=0.985, fontweight='bold')
fig.savefig('%s/F1_architecture_ladder_modelA.png' % OUT, dpi=190, bbox_inches='tight')
plt.close(fig)
print('wrote %s/F1_architecture_ladder_modelA.png' % OUT)

# ======================================================================
# FIGURE 2 — the KH mechanism: ladder contrast + face specificity
# ======================================================================
rows = list(csv.DictReader(open('data_local/face_summary.csv')))
FA = {}
for r in rows:
    try:
        FA[(r['set'], r['domain'], r['face'])] = float(r['f_open_face'])
    except ValueError:
        pass
FACES = ['active', 'rim', 'back']
FCOL = {'active': '#c0392b', 'rim': '#e8a33d', 'back': '#4a7fb5'}

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4))

# --- A: f_open along the ART-terminated ladder, per site
ax = axes[0]
for site in SITES:
    xs, ys, es = [], [], []
    for i, s in enumerate(LADDER):
        v = reps(s, site)
        if v is None:
            continue
        m, ci = mci(v); xs.append(i); ys.append(m); es.append(ci)
    ax.errorbar(xs, ys, yerr=es, marker='o', ms=6, lw=2, capsize=3,
                color=COL[site], label=site)
ax.set_xticks(range(len(LADDER)))
ax.set_xticklabels(LAD_LBL, fontsize=7.6)
ax.set_ylabel('$f_{open}$', fontsize=10)
ax.legend(fontsize=8.5, frameon=False, ncol=2)
ax.axvspan(1.5, 2.5, color='#ffe9e9', zorder=0)
ax.set_title('A   The ART-terminated ladder\nshaded = the KH7a step',
             fontsize=10, loc='left', fontweight='bold')

# --- B: MD1 faces along the ladder
ax = axes[1]
for f in FACES:
    xs, ys = [], []
    for i, s in enumerate(LADDER):
        k = (s, 'MD1L1', f)
        if k in FA:
            xs.append(i); ys.append(FA[k])
    ax.plot(xs, ys, marker='o', ms=6, lw=2, color=FCOL[f], label=f)
ax.set_xticks(range(len(LADDER)))
ax.set_xticklabels(LAD_LBL, fontsize=7.6)
ax.set_ylabel('$f_{open}$ of the MD1 face', fontsize=10)
ax.legend(fontsize=9, frameon=False, title='MD1 face')
ax.axvspan(1.5, 2.5, color='#ffe9e9', zorder=0)
ax.set_title('B   MD1 closes on its CATALYTIC face\nactive ÷ mean(rim, back) = 1.98',
             fontsize=10, loc='left', fontweight='bold')

# --- C: the KH7a step, per domain per face
ax = axes[2]
doms = ['MD1L1', 'MD2', 'MD3', 'ART']
xw = 0.25; xx = np.arange(len(doms))
for j, f in enumerate(FACES):
    vals = []
    for d in doms:
        a = FA.get(('mka_full', d, f)); b = FA.get(('core_full_go', d, f))
        vals.append(b - a if (a is not None and b is not None) else np.nan)
    ax.bar(xx + (j-1)*xw, vals, xw, color=FCOL[f], edgecolor='k', lw=.4, label=f)
ax.axhline(0, color='k', lw=.9)
ax.set_xticks(xx)
ax.set_xticklabels(['MD1', 'MD2', 'MD3', 'ART'], fontsize=10)
ax.set_ylabel('$\\Delta f_{open}$ on adding KH7a', fontsize=10)
ax.legend(fontsize=9, frameon=False, title='face')
ax.set_title('C   52 residues of KH7a cost MD1-active −0.101\nvs ART-active −0.007',
             fontsize=10, loc='left', fontweight='bold')

fig.suptitle('The KH region selectively buries MD1 (the eraser) — MODEL A, '
             'KH as free chain\nPROVISIONAL: the KH-restrained arm that '
             'separates folded-domain packing from free-coil excluded volume has not been run',
             fontsize=12.5, y=1.06, fontweight='bold')
fig.savefig('%s/F2_kh_mechanism_modelA.png' % OUT, dpi=190, bbox_inches='tight')
plt.close(fig)
print('wrote %s/F2_kh_mechanism_modelA.png' % OUT)

# ======================================================================
# TABLE — every number, with CI and exact permutation p
# ======================================================================
with open('%s/T1_fopen_modelA.csv' % OUT, 'w', newline='') as fh:
    w_ = csv.writer(fh)
    w_.writerow(['set','site','n_rep','f_open_mean','ci95_halfwidth',
                 'ci_lo','ci_hi','sd','per_rep'])
    for s in COHORT:
        for site in SITES:
            v = reps(s, site)
            if v is None:
                continue
            m, ci = mci(v)
            w_.writerow([s, site, len(v), '%.4f'%m, '%.4f'%ci, '%.4f'%(m-ci),
                         '%.4f'%(m+ci), '%.4f'%v.std(ddof=1),
                         ';'.join('%.4f'%x for x in v)])
print('wrote %s/T1_fopen_modelA.csv' % OUT)

print('\n=== Ladder contrast  f_open(kh1_art_full) - f_open(mka_full) ===')
print('%-6s %9s %9s %9s %9s' % ('site','mka_full','kh1_art','delta','perm p'))
with open('%s/T2_contrasts_modelA.csv' % OUT, 'w', newline='') as fh:
    w_ = csv.writer(fh)
    w_.writerow(['contrast','site','mean_a','mean_b','delta','perm_p','note'])
    for site in SITES:
        a = reps('mka_full', site); b = reps('kh1_art_full', site)
        if a is None or b is None:
            continue
        p = perm_p(a, b)
        print('%-6s %9.4f %9.4f %+9.4f %9.4f' % (site, a.mean(), b.mean(),
                                                 b.mean()-a.mean(), p))
        w_.writerow(['kh1_art_full - mka_full', site, '%.4f'%a.mean(),
                     '%.4f'%b.mean(), '%+.4f'%(b.mean()-a.mean()), '%.4f'%p,
                     'exact, 252 splits; two-sided floor 0.0079'])
    for site in SITES:
        a = reps('mka_full', site); b = reps('core_full_go', site)
        if a is None or b is None:
            continue
        w_.writerow(['core_full_go - mka_full (KH7a step)', site, '%.4f'%a.mean(),
                     '%.4f'%b.mean(), '%+.4f'%(b.mean()-a.mean()),
                     '%.4f'%perm_p(a, b), 'exact, 252 splits'])
print('wrote %s/T2_contrasts_modelA.csv' % OUT)

# ======================================================================
# Ordering audit — is there a fixed accessibility hierarchy?
# ======================================================================
import itertools as _it
inv = []
for a, b in _it.combinations(SITES, 2):
    rel, n = set(), 0
    for s_ in COHORT:
        va, vb = reps(s_, a), reps(s_, b)
        if va is None or vb is None:
            continue
        rel.add(va.mean() < vb.mean()); n += 1
    if len(rel) == 1:
        inv.append((a, b, '<' if rel.pop() else '>', n))
with open('%s/T3_ordering_audit.csv' % OUT, 'w', newline='') as fh:
    w_ = csv.writer(fh)
    w_.writerow(['site_a', 'relation', 'site_b', 'n_constructs', 'invariant'])
    for a, b, r, n in inv:
        w_.writerow([a, r, b, n, 'yes'])
    # MD1's rank, construct by construct, since it is the one that moves
    w_.writerow([])
    w_.writerow(['construct', 'MD1_rank_of_sites_present', 'n_sites', 'MD1_fopen'])
    for s_ in COHORT:
        pres = [(x, reps(s_, x).mean()) for x in SITES if reps(s_, x) is not None]
        if not any(x == 'MD1' for x, _ in pres):
            continue
        pres.sort(key=lambda t: t[1])
        r = [x for x, _ in pres].index('MD1') + 1
        w_.writerow([s_, r, len(pres), '%.4f' % dict(pres)['MD1']])
print('wrote %s/T3_ordering_audit.csv' % OUT)
print('\ninvariant orderings (hold in every construct containing both):')
for a, b, r, n in inv:
    print('   %-4s %s %-4s   (%d constructs)' % (a, r, b, n))
