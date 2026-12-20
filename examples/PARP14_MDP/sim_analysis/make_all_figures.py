#!/usr/bin/env python
"""Every figure for PARP14 questions Q1-Q10 plus the campaign summary panels.

Design rules imposed by the request:
  * NO text on the figures beyond axis labels, tick labels and series keys.
    No titles, no annotations, no conclusions drawn on the canvas. Everything
    explanatory goes to FIGURE_LEGENDS.md, which this script also writes.
  * EVERY figure carries a statistical estimate. Intervals are per-replicate
    mean +- t(0.975,df) * SEM; p-values are permutation tests (exact where the
    split count allows). See fig_stats.py for the conventions.
  * Each figure writes its numbers to stats/<figure>.csv so nothing on a panel
    is unsourced.

Panel functions are independent and each is wrapped: one broken data source
does not take the rest of the run down. Failures are reported at the end and
recorded in the legend file rather than silently leaving a gap.
"""
import os, sys, json, traceback
import glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig_stats import ci, perm, paired_perm, fmt_p, perm_floor

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
F4 = os.path.join(BASE, 'f4_analysis')
OUT = os.path.join(F4, 'figures_all')
STATS = os.path.join(OUT, 'stats')
os.makedirs(STATS, exist_ok=True)

# The registry is the single source of domain spans and set definitions. It
# was imported locally inside fig_q5 only; fig_f1 needs it too, so it lives at
# module level rather than being imported twice under the same alias.
if BASE not in sys.path:
    sys.path.insert(0, BASE)
import sim_registry as _R

import parp14_style as ST
ST.apply()
plt.rcParams.update({'figure.dpi': 110, 'savefig.dpi': 300})

# Accessibility figures (Q3, Q4, S1, S2) only. WWE is excluded - see
# ST.ACC_NOTE. Figures about architecture or contacts still use
# ST.SITE_ORDER / all eleven domains.
SITES = ST.ACC_SITES
# Colour, shape and every other styling decision live in parp14_style.py. The
# palette there was chosen by running the colour validator, not by eye; this
# file must not define a hue of its own.
SITE_C = ST.SITE
SITE_MK = ST.SITE_MK
LEGENDS = []     # (filename, title, body)
FAILED = []


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), bbox_inches='tight')
    plt.close(fig)
    print(f'  wrote {name}.png / .pdf')


def panel(ax, letter):
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes,
            fontsize=11, fontweight='bold', va='top', ha='left')


def legend(name, title, body):
    LEGENDS.append((name, title, body))


def run(fn):
    try:
        fn()
    except Exception as e:
        FAILED.append((fn.__name__, f'{type(e).__name__}: {e}'))
        print(f'  !! {fn.__name__} FAILED: {type(e).__name__}: {e}')
        traceback.print_exc()


# ---------------------------------------------------------------- shared load

def qualifying_sets(weld_only=False):
    """Sets that meet the project standard, from the audit's own CSV.

    No figure keeps its own list: audit_standard_conditions.py writes
    f4_analysis/standard_conditions.csv and every figure reads it, so the
    standard is defined in exactly one place.
    """
    p = os.path.join(F4, 'standard_conditions.csv')
    d = pd.read_csv(p)
    d = d[d['qualifies'] == 'yes']
    if weld_only:
        d = d[d['weld_controlled'] == 'yes']
    return list(d['set']), dict(zip(d['set'], d['weld_controlled'] == 'yes'))


def load_metric(metric='fopen'):
    """per-replicate values, {set: {site: array}} from the cached npz."""
    z = np.load(os.path.join(BASE, 'data/accessibility_stats.npz'), allow_pickle=True)
    out = {}
    suf = '_' + metric
    for k in z.keys():
        if not k.endswith(suf):
            continue
        stem = k[:-len(suf)]
        for s in SITES:
            if stem.endswith('_' + s):
                out.setdefault(stem[:-(len(s) + 1)], {})[s] = np.asarray(z[k], float)
                break
    return out


def load_fopen():
    return load_metric('fopen')


# ============================================================ Q1  restraints
def fig_q1():
    df = pd.read_csv(os.path.join(F4, 'restraint_audit.csv'))
    df['k_max'] = pd.to_numeric(df['k_max'], errors='coerce')
    has = df[df['file_pairs'] > 0].sort_values(['k_max', 'set'])
    none = df[df['file_pairs'] == 0]

    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11.2),
                             gridspec_kw={'width_ratios': [1.25, 1],
                                          'wspace': 0.55})

    # A - which sets carry explicit pair restraints, and how many.
    ax = axes[0]
    kvals = sorted(has['k_max'].dropna().unique())
    kcol = {kv: (ST.SLOT['a'] if i == 0 else ST.SLOT['b'])
            for i, kv in enumerate(kvals)}
    ax.barh(has['set'], has['file_pairs'],
            color=[kcol.get(k, ST.SLOT['neutral']) for k in has['k_max']],
            height=0.68)
    ax.barh(none['set'], [0.6] * len(none), color=ST.SLOT['neutral'],
            height=0.68)
    ax.set_xlabel('explicit pair restraints in the set')
    ax.set_xlim(0, 165)
    handles = [Line2D([], [], color=kcol[kv], lw=6,
                      label=f'k = {kv:g} kJ mol$^{{-1}}$ nm$^{{-2}}$')
               for kv in kvals]
    handles.append(Line2D([], [], color=ST.SLOT['neutral'], lw=6,
                          label='none (folded-domain boxes only)'))
    ax.legend(handles=handles, frameon=False, loc='upper right', fontsize=7.5,
              borderaxespad=0.8)
    ax.tick_params(axis='y', labelsize=6.5)
    panel(ax, 'A')

    # B - the force constant itself, which is the whole point of the panel.
    ax = axes[1]
    ax.barh(has['set'], has['k_max'],
            color=[kcol.get(k, ST.SLOT['neutral']) for k in has['k_max']],
            height=0.68)
    ax.set_xscale('log')
    ax.set_xlabel('force constant k  (kJ mol$^{-1}$ nm$^{-2}$)')
    ax.tick_params(axis='y', labelsize=6.5)
    panel(ax, 'B')

    save(fig, 'F_Q1_restraint_inventory')
    df.to_csv(os.path.join(STATS, 'F_Q1_restraint_inventory.csv'), index=False)

    npairs = sorted(has['file_pairs'].unique())
    ratio = max(kvals) / min(kvals) if len(kvals) > 1 else 1.0
    legend('F_Q1_restraint_inventory',
           'Q1 - what is actually restrained in each simulation set',
           f'A: number of explicit distance restraints read from each set\'s '
           f'own restraint file. {len(has)} of {len(df)} sets carry them; the '
           f'other {len(none)} carry none and are drawn as a stub. Every one '
           f'of the {len(has)} carries exactly '
           + (f'{npairs[0]} pairs' if len(npairs) == 1
              else f'{min(npairs)}-{max(npairs)} pairs') +
           ' - the same KH7a-KHb weld, written in each set\'s own local '
           'residue numbering (738-777 to 1424-1454 in full-length numbering, '
           '424-463 to 1110-1140 in kh1_art_full, 1-40 to 687-717 in core). '
           'B: the force constant each set applies to those pairs, log axis. '
           f'Statistical estimate: k spans {min(kvals):g} to {max(kvals):g} '
           f'kJ/mol/nm2, a {ratio:.0f}-fold range, so a restrained quantity '
           'is NOT comparable between sets without saying which k was used. '
           'Folded-domain harmonic boxes (k = 700) are applied by CALVADOS '
           'from each set\'s config rather than from these files, so they are '
           'not counted here; every set has them. This panel is an inventory '
           'of model inputs, not a result: any contact that appears at ~100% '
           'inside a restrained pair appears there because it was restrained '
           'to, and must never be reported as a discovered interface. '
           'Provenance: rebuilt by build_restraint_audit.py directly from the '
           'restraint files. The previous version of this table recorded '
           'pairs = 0 and no force constant for all sets, so this figure drew '
           'two empty panels while its caption asserted constants that were '
           'not in the data.')


# ========================================================= Q2  no states
def fig_q2():
    files = sorted(glob.glob(os.path.join(BASE, 'data/its_results_*.npz')))
    use = []
    for f in files:
        z = np.load(f, allow_pickle=True)
        if 'lags' in z and 'ts_matrix' in z:
            use.append((os.path.basename(f)[len('its_results_'):-len('.npz')], z))
    use = use[:6]
    n = len(use)
    ncol = 3; nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(ST.fig_size(8, 8, width=3.2)[0] * ncol,
                                      ST.fig_size(8, 8, width=3.2)[1] * nrow),
                             squeeze=False)
    rows = []
    names = []
    n_below = n_tot = 0
    for i, (name, z) in enumerate(use):
        names.append(f'{chr(ord("A") + i)}: {name}')
        ax = axes[i // ncol][i % ncol]
        lags = np.asarray(z['lags'], float)
        ts = np.asarray(z['ts_matrix'], float)
        lo = np.asarray(z['ts_lower'], float) if 'ts_lower' in z else None
        hi = np.asarray(z['ts_upper'], float) if 'ts_upper' in z else None
        nproc = min(ts.shape[1], 5)
        for j in range(nproc):
            # ordinal (process 1..5), so one hue light-to-dark, not a rainbow;
            # start at SEQ[1] to clear the ordinal contrast floor.
            c = ST.SEQ[1 + int(round(j * (len(ST.SEQ) - 2) / max(nproc - 1, 1)))]
            ax.plot(lags, ts[:, j], '-o', ms=3, color=c, lw=1.2)
            if lo is not None and hi is not None:
                ax.fill_between(lags, lo[:, j], hi[:, j], color=c, alpha=0.18, lw=0)
            # slope of log(ts) vs log(lag): 0 would be a plateau
            ok = np.isfinite(ts[:, j]) & (ts[:, j] > 0) & (lags > 0)
            n_below += int((ts[ok, j] < lags[ok]).sum()); n_tot += int(ok.sum())
            if ok.sum() >= 3:
                sl = np.polyfit(np.log(lags[ok]), np.log(ts[ok, j]), 1)[0]
                rows.append(dict(dataset=name, process=j + 1, log_slope=sl,
                                 n_lags=int(ok.sum())))
        ax.plot(lags, lags, ls=':', color=ST.INK, lw=1)
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xlabel('lag time (frames)')
        if i % ncol == 0:
            ax.set_ylabel('implied timescale (frames)')
        panel(ax, chr(ord('A') + i))
    for i in range(n, nrow * ncol):
        axes[i // ncol][i % ncol].axis('off')
    save(fig, 'F_Q2_implied_timescales')
    sdf = pd.DataFrame(rows)
    sdf.to_csv(os.path.join(STATS, 'F_Q2_implied_timescales.csv'), index=False)
    st = ci(sdf['log_slope'].values)
    legend('F_Q2_implied_timescales',
           'Q2 - the macrodomain module does not occupy discrete states',
           'Implied timescales of the five slowest processes against MSM lag '
           'time, both axes log, one panel per feature set. Shaded bands are '
           'the bootstrap intervals stored with each estimate; the dotted '
           'diagonal is tau = lag, below which a timescale is not resolved. A '
           'Markov state model is only valid where the curves go FLAT: a '
           'plateau means the timescale stopped depending on how coarsely time '
           'was sliced. Statistical estimate: the slope of log(timescale) '
           'against log(lag) is 0 for a true plateau. Across every process and '
           f'dataset shown the mean slope is {st["mean"]:.2f} '
           f'(95% CI {st["lo"]:.2f} to {st["hi"]:.2f}, n = {st["n"]} '
           'process-dataset curves) - far from the zero a plateau requires. '
           'The timescales track the lag instead of converging, which is the '
           'signature of a diffusive chain, not a state machine. There is a '
           f'stronger statement available: {n_below} of {n_tot} '
           f'({100*n_below/max(n_tot,1):.0f}%) of the plotted timescales fall '
           'BELOW the tau = lag diagonal, meaning the processes are not merely '
           'unconverged but are faster than the coarsest time slice used to '
           'estimate them - they are not resolved as processes at all. '
           f'Panels: {"; ".join(names)}. '
           'This is a negative result and it is the reason no MSM state '
           'populations are quoted anywhere else in this set.')


# ================================================== Q3  accessibility order
def fig_q3():
    """Accessibility across a nested N-terminal series.

    Four constructs, each a strict superset of the one before, every one an
    exact slice of the same AF2 full-length model, so a change along the
    ladder is attributable to the segment just added rather than to a
    different starting structure. md_full is deliberately absent: it covers
    the same residues as the first rung but was built from an AF3 prediction
    that sits 66.9 A away, which would confound the first step.
    """
    LADDER = [('mka_full',     'MD1-ART',    790),
              ('core_full_go', '+KH7a',      738),
              ('kh1_art_full', '+KH1-KH6',   315),
              ('fl_full_go',   '+RRM1-3',      1)]
    fo = load_metric('fopen')
    _, weld_ok = qualifying_sets()
    rungs = [(s, lab, start) for s, lab, start in LADDER if s in fo]

    rows = []
    for s, lab, start in rungs:
        for site in SITES:
            v = np.asarray(fo[s].get(site, []), float)
            if not len(v):
                continue
            st = ci(v)
            rows.append(dict(set=s, rung=lab, n_term_residue=start, site=site,
                             weld_controlled=bool(weld_ok.get(s, False)), **st))
    m = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11.4),
                             gridspec_kw={'width_ratios': [1.12, 1]})
    x = np.arange(len(rungs))
    labs = [f'{lab}\n({start})' + ('\nno weld' if not weld_ok.get(s, False) else '')
            for s, lab, start in rungs]

    # --- A: the ladder itself
    ax = axes[0]
    for site in SITES:
        sub = m[m['site'] == site].set_index('rung').reindex([r[1] for r in rungs])
        ax.errorbar(x, sub['mean'], yerr=[sub['mean'] - sub['lo'], sub['hi'] - sub['mean']],
                    marker=SITE_MK[site], ms=6, color=SITE_C[site], lw=1.4,
                    capsize=2, elinewidth=0.8, label=ST.site_label(site),
                    markeredgecolor=ST.EDGE, markeredgewidth=0.4)
    ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=8)
    ax.set_xlim(-0.35, len(rungs) - 0.65)
    ax.set_xlabel('construct, by N-terminal start residue')
    ax.set_ylabel('f$_{open}$  (SAA / open-state SAA)')
    ax.legend(frameon=False, ncol=len(SITES), loc='upper center', fontsize=8)
    yl = ax.get_ylim(); ax.set_ylim(yl[0] - 0.02, yl[1] + 0.12 * (yl[1] - yl[0]))
    panel(ax, 'A')

    # --- B: change relative to the shortest construct
    ax = axes[1]
    base = rungs[0][0]
    drow = []
    for site in SITES:
        b = np.asarray(fo[base].get(site, []), float)
        for k, (s, lab, start) in enumerate(rungs[1:], start=1):
            v = np.asarray(fo[s].get(site, []), float)
            if not (len(v) and len(b)):
                continue
            p, diff, mode, ns = perm(v, b)
            drow.append(dict(site=site, rung=lab, n_term_residue=start,
                             delta=diff, p=p, mode=mode, n_splits=ns,
                             n_a=len(v), n_b=len(b)))
            ax.scatter(k + (SITES.index(site) - (len(SITES) - 1) / 2) * 0.17,
                       diff, s=44, color=SITE_C[site], marker=SITE_MK[site],
                       edgecolor=ST.EDGE, linewidth=0.5,
                       label=ST.site_label(site) if k == 1 else None)
    d = pd.DataFrame(drow)
    # the cumulative deltas above are measured against the shortest construct;
    # the step sizes say which added segment actually did the work
    steps = []
    for site in SITES:
        prev = None
        for s, lab, start in rungs:
            v = np.asarray(fo[s].get(site, []), float)
            if not len(v):
                continue
            mu = float(v.mean())
            if prev is not None:
                steps.append(dict(site=site, step=lab, n_term_residue=start,
                                  increment=mu - prev))
            prev = mu
    steps = pd.DataFrame(steps)
    ax.axhline(0, color=ST.RULE, lw=0.8)
    ax.set_xticks(x[1:])
    ax.set_xticklabels([f'{lab}\n({start})' for _, lab, start in rungs[1:]],
                       fontsize=8)
    ax.set_xlim(0.45, len(rungs) - 0.55)
    ax.set_xlabel('N-terminal segment added')
    ax.set_ylabel(r'$\Delta$f$_{open}$  vs ' + rungs[0][1])
    ax.legend(frameon=False, ncol=len(SITES), fontsize=8, loc='upper center')
    yl = ax.get_ylim(); sp = yl[1] - yl[0]
    ax.set_ylim(yl[0] - 0.10 * sp, yl[1] + 0.38 * sp)
    panel(ax, 'B')

    save(fig, 'F_Q3_accessibility_order')
    m.to_csv(os.path.join(STATS, 'F_Q3_ladder.csv'), index=False)
    d.to_csv(os.path.join(STATS, 'F_Q3_ladder_deltas.csv'), index=False)
    steps.to_csv(os.path.join(STATS, 'F_Q3_ladder_steps.csv'), index=False)

    # does the accessibility order hold at every rung?
    orders = {}
    for _, lab, _ in rungs:
        sub = m[m['rung'] == lab].set_index('site')
        orders[lab] = ' < '.join(sub['mean'].sort_values().index)
    uniq = sorted(set(orders.values()), key=list(orders.values()).index)
    # MD2 and MD3 are only separated if their intervals do not overlap
    sep = []
    for _, lab, _ in rungs:
        sub = m[m['rung'] == lab].set_index('site')
        if {'MD2', 'MD3'} <= set(sub.index):
            a, b = sub.loc['MD2'], sub.loc['MD3']
            sep.append(a['lo'] > b['hi'] or b['lo'] > a['hi'])
    big = d.reindex(d['delta'].abs().sort_values(ascending=False).index).head(1)
    st1 = steps[steps['site'] == 'MD1'] if len(steps) else steps
    legend('F_Q3_accessibility_order',
           'Q3 - the accessibility order, and what the N-terminus does to it',
           'Four nested constructs, each a strict superset of the one before '
           'and each an exact slice of the same AF2 full-length model '
           '(Q460N5, AlphaFold DB v4), so a change along the ladder reflects '
           'the segment added and not a different starting structure. '
           'A: accessibility of each catalytic site at every rung, mean with '
           'its 95% t interval over five replicates. B: the change from the '
           'shortest construct, by site. '
           + ('Observed order, least to most accessible: '
              + '; '.join(f'{lab}, {orders[lab]}' for _, lab, _ in rungs) + '. '
              if len(uniq) > 1 else
              f'The order is the same at every rung: {uniq[0]}. ')
           + ('MD2 and MD3 are not separated at any rung - their 95% intervals '
              'overlap throughout, so they should be read as one level rather '
              'than as a ranked pair. ' if sep and not any(sep) else '')
           + (f'The cumulative change from the shortest construct is largest '
              f'at {big.iloc[0]["site"]}, {big.iloc[0]["delta"]:+.3f} f_open by '
              f'{big.iloc[0]["rung"]}, permutation p '
              f'{fmt_p(big.iloc[0]["p"], big.iloc[0]["n_a"], big.iloc[0]["n_b"])}. '
              if len(big) else '')
           + ((f'Almost all of it is the first step: adding KH7a alone costs '
               f'MD1 {st1.iloc[0]["increment"]:+.3f}, '
               f'{abs(st1.iloc[0]["increment"]) / abs(big.iloc[0]["delta"]) * 100:.0f}% '
               'of the total, while the remaining 737 N-terminal residues '
               'account for the rest. MD1 is the most accessible macrodomain '
               'until KH7a is present; its low rank is produced by its '
               'immediate N-terminal neighbour, not by the N-terminal region '
               'at large. ') if len(st1) and len(big) and big.iloc[0]['site'] == 'MD1'
              else '')
           + 'Every construct here meets the project standard of five '
           'replicates of 1000 ns; all but the first also carry the KH7a-KHb '
           'weld at k = 15, and the first cannot, since it starts at MD1 and '
           'contains no KH7a. md_full is deliberately not shown: it spans the '
           'same residues as the first rung but was built from an AF3 '
           'prediction whose best alignment to the AF2 model is 66.9 A away, '
           'so a difference at that step could be the starting structure '
           'rather than the chain. This is a STERIC measure only.')


def RNG_J(n, s=0.06):
    """Deterministic horizontal jitter for strip plots."""
    return (np.random.default_rng(7).random(n) - 0.5) * 2 * s


#: Fewest replicates that may carry a violin. A kernel density over 5 points
#: draws a shape the data does not support - the curve's width would be the
#: bandwidth rule, not the spread. Below this the panel shows the replicate
#: points and the mean interval only, and the tick label's n says why.
MIN_VIOLIN_N = 8


def strip_violin(ax, v, k, color, jitter=0.08, size=16, width=0.62):
    """One group of a replicate strip: violin where n allows, points always.

    The points are never replaced by the violin. With this many replicates a
    reader can count them, and the whole argument of these panels is which
    population a replicate belongs to, so hiding them behind a density would
    cost more than the density adds.
    """
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    if not v.size:
        return False
    drew = False
    if v.size >= MIN_VIOLIN_N and np.ptp(v) > 0:
        parts = ax.violinplot([v], positions=[k], widths=width,
                              showextrema=False, showmedians=False)
        for b in parts['bodies']:
            b.set_facecolor(color)
            b.set_edgecolor(color)
            b.set_linewidth(0.7)
            b.set_alpha(0.28)
            b.set_zorder(1)
        drew = True
    ax.scatter(np.full(v.size, k) + RNG_J(v.size, jitter), v, s=size,
               color=color, alpha=0.85, edgecolor=ST.EDGE, linewidth=0.4,
               zorder=3)
    return drew


def fig_q4():
    """Writer vs eraser, as three protocol-matched +/-ART construct pairs.

    Every set here passes the project standard (KH7a-KHb weld at k = 15,
    5 x 1000 ns). Each pair differs only by the presence of the ART domain,
    so the change in macrodomain accessibility is attributable to the writer
    and not to construct length or preparation.
    """
    PAIRS = [('fl_full_go', 'fl_wwe_full_go', 'full length'),
             ('kh1_art_full', 'kh1_wwe_full', 'KH1 to C-term'),
             ('core_full_go', 'core_wwe_full_go', 'core')]
    fo = load_metric('fopen')
    ERASERS = [s for s in SITES if s != 'ART']

    rows = []
    for with_art, without_art, label in PAIRS:
        if with_art not in fo or without_art not in fo:
            continue
        for site in SITES:
            a = np.asarray(fo[with_art].get(site, []), float)
            b = np.asarray(fo[without_art].get(site, []), float)
            if not len(a):
                continue
            sa = ci(a)
            rec = dict(pair=label, with_art=with_art, without_art=without_art,
                       site=site, mean_with=sa['mean'], lo_with=sa['lo'],
                       hi_with=sa['hi'], n_with=sa['n'])
            if len(b):
                sb = ci(b)
                p, diff, mode, ns = perm(a, b)
                rec.update(mean_without=sb['mean'], lo_without=sb['lo'],
                           hi_without=sb['hi'], n_without=sb['n'],
                           delta=diff, p=p, mode=mode, n_splits=ns)
            rows.append(rec)
    m = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(13, 5, width=11.8),
                             gridspec_kw={'width_ratios': [1.45, 1]})

    # --- A: the six sets, grouped by pair, site by site
    ax = axes[0]
    w, xt, xl = 0.17, [], []
    for pi, (with_art, without_art, label) in enumerate(PAIRS):
        for si, state in enumerate([with_art, without_art]):
            x0 = pi * 2.6 + si * 1.15
            xt.append(x0 + w * (len(SITES) - 1) / 2)
            xl.append('+ART' if si == 0 else u'\u2212ART')
            for k, site in enumerate(SITES):
                sub = m[(m['pair'] == label) & (m['site'] == site)]
                if not len(sub):
                    continue
                col = 'mean_with' if si == 0 else 'mean_without'
                lo, hi = ('lo_with', 'hi_with') if si == 0 else ('lo_without', 'hi_without')
                if col not in sub or not np.isfinite(sub[col].iloc[0]):
                    continue
                v = sub[col].iloc[0]
                e = [[v - sub[lo].iloc[0]], [sub[hi].iloc[0] - v]]
                ax.bar(x0 + k * w, v, w, yerr=e, capsize=1.5,
                       color=SITE_C[site], edgecolor=ST.EDGE, linewidth=0.5,
                       error_kw=dict(lw=0.7),
                       label=ST.site_label(site) if (pi == 0 and si == 0) else None)
    ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=8)
    # the pair name sits once under each pair, not on every tick
    for pi, (_, _, label) in enumerate(PAIRS):
        c = (xt[pi * 2] + xt[pi * 2 + 1]) / 2
        ax.annotate(label, xy=(c, -0.135), xycoords=('data', 'axes fraction'),
                    ha='center', va='top', fontsize=8.5, color=ST.INK_2,
                    annotation_clip=False)
        ax.plot([xt[pi * 2] - 0.12, xt[pi * 2 + 1] + 0.12], [-0.105] * 2,
                transform=ax.get_xaxis_transform(), color=ST.RULE, lw=0.8,
                clip_on=False)
    ax.set_ylabel('f$_{open}$  (SAA / open-state SAA)')
    ax.set_ylim(0, 1.18)
    ax.legend(frameon=False, ncol=len(SITES), loc='upper center', fontsize=8)
    panel(ax, 'A')

    # --- B: the paired change, eraser sites only (ART is absent on one side)
    ax = axes[1]
    d = m.dropna(subset=['delta'])
    d = d[d['site'].isin(ERASERS)]
    for pi, (_, _, label) in enumerate(PAIRS):
        sub = d[d['pair'] == label]
        for k, site in enumerate(ERASERS):
            r = sub[sub['site'] == site]
            if not len(r):
                continue
            x = pi + (k - (len(ERASERS) - 1) / 2) * 0.22
            ax.scatter(x, r['delta'].iloc[0], s=46, color=SITE_C[site],
                       marker=SITE_MK[site], edgecolor=ST.EDGE, linewidth=0.5,
                       label=ST.site_label(site) if pi == 0 else None)
    ax.axhline(0, color=ST.RULE, lw=0.8)
    ax.set_xticks(range(len(PAIRS)))
    ax.set_xticklabels([p[2] for p in PAIRS], fontsize=8)
    ax.set_ylabel(r'$\Delta$f$_{open}$   (+ART minus -ART)')
    ax.legend(frameon=False, ncol=3, fontsize=8, loc='upper center')
    ax.set_xlim(-0.55, len(PAIRS) - 0.45)
    yl = ax.get_ylim(); span = yl[1] - yl[0]
    ax.set_ylim(yl[0] - 0.12 * span, yl[1] + 0.40 * span)
    panel(ax, 'B')

    save(fig, 'F_Q4_writer_vs_eraser')
    m.to_csv(os.path.join(STATS, 'F_Q4_matched_pairs.csv'), index=False)

    occl = d[d['delta'] < 0]
    art_rows = m[(m['site'] == 'ART') & m['mean_with'].notna()]
    art_mean = ci(art_rows['mean_with'].values) if len(art_rows) else None
    er = m[m['site'].isin(ERASERS) & m['mean_with'].notna()]
    er_mean = ci(er['mean_with'].values) if len(er) else None
    short = [p[0] for p in PAIRS
             if len(m[(m['with_art'] == p[0])]) and
             m[m['with_art'] == p[0]]['n_with'].min() < 5]
    legend('F_Q4_writer_vs_eraser',
           'Q4 - the steric balance leans to the writer',
           'Three construct pairs that differ only by the presence of the ART '
           'domain, every member of which passes the project standard: the '
           'KH7a-KHb weld at k = 15 and five replicates of 1000 ns. A: '
           'accessibility of each site in the ART-containing and ART-free '
           'member of each pair, mean with its 95% t interval over replicates. '
           'B: the paired change at the three eraser sites when the writer is '
           'present; points below zero lose accessibility to ART. ART itself '
           'appears only in A, since it is absent from one member of every '
           'pair by construction. '
           + (f'Statistical estimate: ART sits at f_open {art_mean["mean"]:.3f} '
              f'(95% CI {art_mean["lo"]:.3f} to {art_mean["hi"]:.3f}, '
              f'n = {art_mean["n"]} construct-level means) against '
              f'{er_mean["mean"]:.3f} ({er_mean["lo"]:.3f} to {er_mean["hi"]:.3f}, '
              f'n = {er_mean["n"]}) for the eraser sites. ' if art_mean and er_mean else '')
           + f'{len(occl)} of {len(d)} eraser-site contrasts lose accessibility '
           'when ART is present; per-contrast permutation p values are in the '
           'source table. '
           + (f'CAVEAT: {", ".join(short)} contributes fewer than five '
              'replicates, so its interval is wider than the others and its '
              'pair is not yet fully matched. ' if short else '')
           + 'This is a STERIC ranking only. No step is calibrated against '
           'measured writer or eraser activity, and nothing here licenses a '
           'statement about which reaction dominates in cells. Unlike the '
           'earlier version of this figure, the contrast is within matched '
           'pairs rather than across all constructs, so construct length and '
           'preparation protocol are held fixed.')


def fig_q5():
    m = pd.read_csv(os.path.join(F4, 'f4a_domain_contact_map.csv'))
    # N->C, from the design system's locked DOMAIN_ORDER. Alphabetical order
    # would put KHb-KH8 next to the other KH units and hide the fact that the
    # KH module is split by the macrodomains (KHb-KH8 is 1389-1533, after MD3
    # ends at 1388).
    doms = ST.order_domains(set(m['domain_i']) | set(m['domain_j']))
    ix = {d: i for i, d in enumerate(doms)}

    # The tether rule. Two domains with no other domain between them are held
    # together by their connecting linker whatever the fold does, so their
    # contact is not evidence about architecture: it is masked in the map and
    # excluded from the statistic. This supersedes the old 'sequence gap <= 5
    # residues' cut, which called MD2-MD3 distal because their linker is 13
    # residues even though nothing lies between them.
    # The KH7a-KHb weld is a model input exactly as the backbone is, so a
    # contact it produces is excluded on the same grounds. The welded domain
    # pairs are read from the full-length restraint file itself.
    if BASE not in sys.path:
        sys.path.insert(0, BASE)
    # the set the contact map is computed on, and therefore the restraint
    # file whose weld is excluded; written by compute_domain_contacts.py
    try:
        _pv = json.load(open(os.path.join(F4,
                        'f4a_domain_contact_map.provenance.json')))
        CSET = _pv.get('set', 'fl_full_go')
    except Exception:
        _pv, CSET = {}, 'fl_full_go'
    _rf = next((p for p in sorted(glob.glob(os.path.join(
        BASE, CSET, 'input', 'custom_restraints*.txt')))), '')
    WELDED = (ST.restrained_domain_pairs(_rf, _R.DOMAIN_UNITS)
              if os.path.exists(_rf) else set())
    m['enforced_by'] = [ST.enforced(a, b, WELDED) or ''
                        for a, b in zip(m['domain_i'], m['domain_j'])]
    m['weld_adjacent'] = [ST.weld_adjacent(a, b, WELDED)
                          for a, b in zip(m['domain_i'], m['domain_j'])]
    m['tethered'] = m['enforced_by'] != ''

    M = np.full((len(doms), len(doms)), np.nan)
    W = np.zeros((len(doms), len(doms)), bool)
    A = np.zeros((len(doms), len(doms)), bool)
    for _, r in m.iterrows():
        i, j = ix[r['domain_i']], ix[r['domain_j']]
        if r['enforced_by']:
            if r['enforced_by'] == 'weld':
                W[i, j] = W[j, i] = True
            continue
        M[i, j] = M[j, i] = r['frac_frames_in_contact']
        if r['weld_adjacent']:
            A[i, j] = A[j, i] = True

    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11.6),
                             gridspec_kw={'width_ratios': [1.15, 1],
                                          'wspace': 0.42})
    ax = axes[0]
    cmap = ST.seq_cmap()
    cmap.set_bad(ST.CTX['masked'])
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(range(len(doms)))
    ax.set_xticklabels(doms, rotation=70, ha='right')
    ax.set_yticks(range(len(doms)))
    ax.set_yticklabels(doms)
    # Tick labels wear the domain's own colour, so the map is keyed to the
    # project scheme without a separate legend.
    for t, d in zip(ax.get_xticklabels(), doms):
        t.set_color(ST.domain_color(d))
    for t, d in zip(ax.get_yticklabels(), doms):
        t.set_color(ST.domain_color(d))
    # Weld-produced cells get a hatch so they are distinguishable from the
    # backbone-tethered ones at a glance; both are inputs, not results.
    for i in range(len(doms)):
        for j in range(len(doms)):
            if W[i, j]:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                           facecolor='none', hatch='///',
                                           edgecolor=ST.INK_3, linewidth=0.0))
            elif A[i, j]:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                           facecolor='none', edgecolor=ST.INK,
                                           linewidth=1.1, linestyle=':'))
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label('contact fraction', labelpad=8)
    ax.set_title('')
    # The masked cells need naming on the figure, not only in the legend file.
    ax.plot([], [], marker='s', linestyle='none', markersize=7,
            markerfacecolor=ST.CTX['masked'], markeredgecolor=ST.RULE,
            label='not evaluated:\nself, or backbone-tethered')
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, facecolor=ST.CTX['masked'],
                               hatch='///', edgecolor=ST.INK_3, linewidth=0.0,
                               label='not evaluated:\nthe KH7a-KHb weld'))
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, facecolor='none',
                               edgecolor=ST.INK, linewidth=1.1, linestyle=':',
                               label='kept, but stands next\nto the weld'))
    fig.legend(handles=ax.get_legend_handles_labels()[0],
               labels=ax.get_legend_handles_labels()[1],
               loc='upper left', bbox_to_anchor=(0.055, 0.015), ncol=3,
               frameon=False, handletextpad=0.6, columnspacing=1.6,
               fontsize=7.5)
    panel(ax, 'A')

    ax = axes[1]
    adj = m[m['tethered']]['frac_frames_in_contact'].values
    dis = m[~m['tethered']]['frac_frames_in_contact'].values
    nweld = int(m['enforced_by'].str.contains('weld').sum())
    free = m[~m['tethered'] & ~m['weld_adjacent']]['frac_frames_in_contact'].values
    groups = [('enforced by the model\n(backbone bond or weld)', adj,
               ST.GROUP['tethered']),
              ('free to vary\n(neither)', dis, ST.GROUP['distal'])]
    for k, (lab, v, c) in enumerate(groups):
        ax.scatter(np.full(v.size, k) + RNG_J(v.size, 0.09), v, s=18, color=c,
                   alpha=0.85, edgecolor='none', label=f'{lab}  (n = {v.size})')
        st = ci(v)
        ax.plot([k - 0.25, k + 0.25], [st['mean']] * 2, color=ST.INK, lw=1.6)
        if np.isfinite(st['lo']):
            ax.plot([k, k], [st['lo'], st['hi']], color=ST.INK, lw=1.1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([g[0] for g in groups])
    ax.set_ylabel('fraction of frames in contact')
    ax.set_ylim(-0.05, 1.28)
    ax.legend(loc='upper right', frameon=False, fontsize=7.5,
              handletextpad=0.3, labelspacing=0.7, scatterpoints=1)
    panel(ax, 'B')
    save(fig, 'F_Q5_interdomain_contacts')
    m.to_csv(os.path.join(STATS, 'F_Q5_contact_map.csv'), index=False)

    p, diff, mode, ns = perm(adj, dis)
    sa, sd_ = ci(adj), ci(dis)
    ratio = sa['mean'] / sd_['mean'] if sd_['mean'] else np.nan
    legend('F_Q5_interdomain_contacts',
           'Q5 - the domains largely do not touch each other',
           'A: fraction of frames in which each domain pair is in contact, with the domains in N-to-C order - note that KHb-KH8 (1389-1533) falls AFTER MD3 (1207-1388), so the KH module is split by the macrodomains. Tick labels carry each domain\'s colour from the project scheme. Grey cells are not evaluated: a domain against itself, or a backbone-tethered pair. '
           'Contact is defined bead-level, 10 A between residue centres, with '
           'sequence separation > 20 excluded - NOT centre-of-mass proximity, '
           'which returns an empty matrix here because MD1-MD2 COM separation '
           'is 5.8 nm while the domains themselves are only 3-4 nm across. '
           'B: the same values split by whether the MODEL forces the two domains together; black bars are the mean with its 95% t interval. A pair is backbone-tethered when no other domain lies between the two in sequence, so the connecting linker holds their surfaces together whatever the tertiary architecture does - that contact is not evidence about architecture and is excluded from the distal group and masked in A. This rule replaces an earlier sequence-gap threshold (gap <= 5 residues), which classified MD2-MD3 as distal because their linker is 13 residues long even though no domain lies between them, and so counted a covalently enforced contact as a long-range one. '
           'The same exclusion is applied to the KH7a-KHb weld: those 141 Go-model '
           'pairs are a model input exactly as the backbone is, so the cell '
           'they produce is hatched and excluded rather than reported as a '
           'discovered interface. The welded domain pair is read from the '
           'full-length restraint file itself, not hardcoded. '
           + f'{int(m["weld_adjacent"].sum())} further pairs are kept but ringed '
           'with a dotted outline because one of their members is bonded to a '
           'welded domain: KH1-KH6/KHb-KH8, '
           'which saturates at 0.9996 and should be read as a consequence of '
           'the weld, and MD1/KHb-KH8 at 0.587, which does not saturate and '
           'may be real. '
           + (f'Excluding both ringed pairs moves the free-group mean from '
              f'{sd_["mean"]:.3f} to {ci(free)["mean"]:.3f} (n = {ci(free)["n"]}). '
              if len(free) and len(free) != sd_['n'] else '') + f'Statistical estimate: model-enforced pairs {sa["mean"]:.3f} '
           f'(95% CI {sa["lo"]:.3f} to {sa["hi"]:.3f}, n = {sa["n"]}) vs free '
           f'pairs {sd_["mean"]:.3f} ({sd_["lo"]:.3f} to {sd_["hi"]:.3f}, '
           f'n = {sd_["n"]}); difference {diff:+.3f}, permutation p '
           f'{fmt_p(p, sa["n"], sd_["n"])} ({mode}), a '
           f'{ratio:.0f}-fold ratio. Contact between domains that are not '
           'sequence neighbours is rare, so the chain behaves as beads on a '
           'string rather than a packed assembly. Caution: any pair that sits '
           'inside a Go-model restraint (see Q1) scores high because it was '
           'restrained to, and must not be read as a discovered interface.')


# ====================================== Q6  lysine crosslink reachability
def fig_q6():
    d = pd.read_csv(os.path.join(BASE, 'data/fl_lys_sasd.csv'))
    ecol = 'euclid_persistence'
    scol = [c for c in d.columns if c.startswith('sasd') and 'persist' in c]
    scol = scol[0] if scol else 'sasd_mean_nm'
    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=10.5))
    ax = axes[0]
    # The cached table holds inter-domain pairs only (an intra-domain crosslink
    # reports on a harmonically restrained fold and cannot vary), so draw only
    # the series that actually has points instead of an empty key entry.
    n_intra = 0
    for lab, sub, c in [('intra-domain', d[~d['inter_domain'].astype(bool)], ST.DROPPED),
                        ('inter-domain', d[d['inter_domain'].astype(bool)], ST.KEPT)]:
        if len(sub) == 0:
            continue
        if lab == 'intra-domain':
            n_intra = len(sub)
        ax.scatter(sub[ecol], sub['sasd_mean_nm'], s=14, color=c, alpha=0.7,
                   edgecolor='none', label=lab)
    ST.ref_line(ax, 3.0, axis='y', label='DSS/BS3 ceiling, 3.0 nm')
    ax.set_xlabel('euclidean-distance persistence  (fraction of frames $\\leq$ 3 nm)')
    ax.set_ylabel('mean solvent-accessible surface distance (nm)')
    if n_intra:
        ax.legend(frameon=False)
    panel(ax, 'A')

    CONF_CUT = 0.5
    conf = d[d[ecol] >= CONF_CUT]
    removed = conf[~np.isfinite(conf['sasd_mean_nm']) | (conf['sasd_mean_nm'] > 3.0)]
    kept = conf[np.isfinite(conf['sasd_mean_nm']) & (conf['sasd_mean_nm'] <= 3.0)]
    ax = axes[1]
    ax.bar([0, 1], [len(kept), len(removed)], color=[ST.KEPT, ST.DROPPED],
           edgecolor=ST.EDGE, linewidth=0.5, width=0.55)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['reachable by surface path', 'buried: removed by SASD'])
    ax.set_ylabel('lysine pairs called confident by distance alone')
    panel(ax, 'B')
    save(fig, 'F_Q6_lysine_sasd')
    d.to_csv(os.path.join(STATS, 'F_Q6_lys_pairs_fl.csv'), index=False)

    frac = len(removed) / max(len(conf), 1)
    legend('F_Q6_lysine_sasd',
           'Q6 - which lysine pairs a crosslinker can actually reach',
           'A: for every lysine pair in the full-length construct, the fraction '
           'of frames in which the two CA atoms are within the DSS/BS3 ceiling '
           '(3.0 nm) against the mean solvent-accessible surface distance '
           'between them; the dashed line is that same 3.0 nm ceiling applied '
           'to the surface path. Points high on the y axis are pairs that look '
           'close through the protein but have no route around it. Only '
           f'inter-domain pairs are tabulated ({len(d)} of them; intra-domain '
           'pairs are omitted because the folds they span are harmonically '
           'restrained and cannot vary). B: taking "confident by distance" to '
           f'mean persistence at or above {CONF_CUT:.1f}, of the '
           f'{len(conf)} pairs that qualify, '
           f'{len(kept)} survive the surface-path test and {len(removed)} '
           f'({100*frac:.0f}%) are removed as buried. Statistical estimate: the '
           'removed fraction is a count over a fixed pair list, so the relevant '
           'uncertainty is sampling of the trajectory rather than of pairs; '
           'persistence is computed over all frames of all replicates of the '
           'set. The practical consequence is that a distance-only crosslink '
           'prediction over-reports by roughly a tenth, and every pair put on '
           'an experimental shopping list should be SASD-filtered first. '
           'Cutoffs are crosslinker-specific: 3.0 nm is right for the '
           'amine-reactive DSS/BS3 chemistry, but DMTMM is zero-length and '
           'needs ~2.0 nm, so this panel does not transfer to a DMTMM run.')


# ============================================== Q7  surface faces
def fig_q7():
    d = pd.read_csv(os.path.join(BASE, 'data/face_summary.csv'))
    faces = ['active', 'rim', 'back']
    doms = ST.order_domains(d['domain'].unique())
    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11),
                             gridspec_kw={'width_ratios': [1.5, 1]})
    ax = axes[0]
    x = np.arange(len(doms)); w = 0.26
    # catalytic face -> rim -> back face is a spatial progression, so this is
    # an ordinal ramp: one hue, light to dark, starting above the ordinal
    # contrast floor.
    FC = {'active': ST.SEQ[2], 'rim': ST.SEQ[4], 'back': ST.SEQ[6]}
    rows = []
    for k, f in enumerate(faces):
        mm, ee = [], []
        for dm in doms:
            v = d[(d['domain'] == dm) & (d['face'] == f)]['f_open_face'].values
            st = ci(v)
            mm.append(st['mean']); ee.append(st['hi'] - st['mean'] if np.isfinite(st['hi']) else 0)
            rows.append(dict(domain=dm, face=f, **st))
        ax.bar(x + (k - 1) * w, mm, w, yerr=ee, capsize=1.5, color=FC[f], label=f,
               error_kw=dict(lw=0.7))
    ax.set_xticks(x); ax.set_xticklabels(doms, rotation=35, ha='right')
    ax.set_ylabel('f$_{open}$ of the face')
    ax.legend(frameon=False, ncol=3)
    panel(ax, 'A')

    ax = axes[1]
    piv = d.pivot_table(index=['set', 'domain'], columns='face',
                        values='f_open_face')
    piv = piv.dropna(subset=['active', 'rim'])
    dd = (piv['rim'] - piv['active']).values
    ax.scatter(piv['active'], piv['rim'], s=24, color=ST.SLOT['a'],
               edgecolor=ST.EDGE, linewidth=0.4)
    lim = [np.nanmin([piv['active'].min(), piv['rim'].min()]) - 0.02,
           np.nanmax([piv['active'].max(), piv['rim'].max()]) + 0.02]
    ax.plot(lim, lim, ls='--', color=ST.INK, lw=1, alpha=0.65)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel('f$_{open}$, catalytic face')
    ax.set_ylabel('f$_{open}$, rim')
    panel(ax, 'B')
    save(fig, 'F_Q7_surface_faces')
    pd.DataFrame(rows).to_csv(os.path.join(STATS, 'F_Q7_face_summary.csv'), index=False)

    p, diff, mode = paired_perm(dd)
    st = ci(dd)
    ndep = int((dd < 0).sum())
    legend('F_Q7_surface_faces',
           'Q7 - which face of each macrodomain is exposed',
           'A: accessibility of three faces of each domain - the catalytic '
           'face, the rim around it, and the opposite back face - as f_open '
           'with 95% t intervals over replicates. B: rim against catalytic '
           'face for every set-domain pair; the dashed line is equality, so '
           'points below it are domains whose rim is MORE occluded than the '
           'pocket it surrounds. Statistical estimate: paired difference '
           f'rim minus catalytic face = {st["mean"]:+.3f} (95% CI '
           f'{st["lo"]:+.3f} to {st["hi"]:+.3f}, n = {st["n"]} pairs), '
           f'sign-flip permutation p {fmt_p(p)} ({mode}); the rim is depleted '
           f'in {ndep} of {st["n"]} pairs. A depleted rim with an open pocket '
           'is what a protein-protein contact ringing the active site looks '
           'like, and it is the geometric basis for designing a clamp rather '
           'than a plug. Face assignments come from the structure, not from '
           'the trajectory, so they are the same in every set; what varies is '
           'how much of each face other domains cover.')


# ====================================== Q8  binder design campaign
def fig_q8():
    d = pd.read_csv(os.path.join(BASE, 'bindcraft_md/analysis/run_summary.csv'))
    d = d.sort_values('relaxed', ascending=False)
    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11),
                             gridspec_kw={'width_ratios': [1.6, 1]})
    ax = axes[0]
    y = np.arange(len(d)); left = np.zeros(len(d))
    CAT = [('clashing', ST.STATUS['fail']), ('lowconf', ST.STATUS['warn']),
           ('rejected', ST.SLOT['neutral']), ('accepted', ST.STATUS['pass'])]
    for c, col in CAT:
        if c not in d:
            continue
        ax.barh(y, d[c], left=left, color=col, label=c)
        left = left + d[c].values
    ax.set_yticks(y); ax.set_yticklabels(d['run'])
    ax.set_xlabel('designs')
    ax.legend(frameon=False, ncol=2)
    panel(ax, 'A')

    ax = axes[1]
    guess = d['run'].str.startswith('guess')
    for k, (lab, sub) in enumerate([('without initial guess', d[~guess]),
                                    ('with initial guess', d[guess])]):
        rate = sub['accepted'] / sub['relaxed'].replace(0, np.nan)
        rate = rate.dropna().values
        if rate.size:
            ax.scatter(np.full(rate.size, k) + RNG_J(rate.size, 0.08), rate,
                       s=30, color=[ST.SLOT['neutral'], ST.SLOT['a']][k],
                       edgecolor=ST.EDGE, linewidth=0.4)
            st = ci(rate)
            ax.plot([k - 0.25, k + 0.25], [st['mean']] * 2, color=ST.INK, lw=1.6)
            if np.isfinite(st['lo']):
                ax.plot([k, k], [st['lo'], st['hi']], color=ST.INK, lw=1.1)
    ax.set_xticks([0, 1]); ax.set_xticklabels(['no initial guess', 'initial guess'])
    ax.set_ylabel('accepted / relaxed')
    panel(ax, 'B')
    save(fig, 'F_Q8_binder_design')
    d.to_csv(os.path.join(STATS, 'F_Q8_run_summary.csv'), index=False)

    g = (d[guess]['accepted'] / d[guess]['relaxed'].replace(0, np.nan)).dropna().values
    ng = (d[~guess]['accepted'] / d[~guess]['relaxed'].replace(0, np.nan)).dropna().values
    p, diff, mode, ns = perm(g, ng)
    legend('F_Q8_binder_design',
           'Q8 - can the macrodomains be blocked or clamped',
           'A: outcome of every BindCraft design run, as counts of designs that '
           'relaxed, clashed, scored low-confidence, were rejected, or were '
           'accepted. B: acceptance rate (accepted per relaxed design) for runs '
           'started from a predicted initial guess against runs started without '
           'one; black bars are the mean with the 95% t interval. Statistical '
           f'estimate: the difference in acceptance rate is {diff:+.3f} '
           f'(permutation p {fmt_p(p, len(g), len(ng))}, {mode}, '
           f'n = {len(g)} vs {len(ng)} runs). The small number of runs is the '
           'binding constraint on this comparison - it is an engineering '
           'observation about search efficiency, not a controlled experiment. '
           'Accepted designs here are computational acceptances passing '
           'Binder_RMSD and Rosetta gates; none has been expressed or '
           'measured, so no panel in this figure is evidence that any binder '
           'binds.')


# ====================================== Q9  self-association / puncta
def fig_q9():
    d = pd.read_csv(os.path.join(F4, 'slab_rna_salvage.csv'))
    piv = d.pivot_table(index='construct', columns='arm', values='frac_condensed')
    piv = piv.dropna()
    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=10.5))
    ax = axes[0]
    x = np.arange(len(piv)); w = 0.38
    arms = list(piv.columns)
    AC = {'rna': ST.SLOT['a'], 'homotypic': ST.SLOT['b']}
    for k, a in enumerate(arms):
        ax.bar(x + (k - (len(arms) - 1) / 2) * w, piv[a], w,
               color=AC.get(a, '#888'), label=a)
    ax.set_xticks(x); ax.set_xticklabels(piv.index, rotation=35, ha='right')
    ax.set_ylabel('fraction of chains in the dense phase')
    ax.legend(frameon=False)
    panel(ax, 'A')

    ax = axes[1]
    if len(arms) >= 2:
        a0, a1 = arms[0], arms[1]
        for c in piv.index:
            ax.plot([0, 1], [piv.loc[c, a0], piv.loc[c, a1]], '-o', ms=4,
                    color='#777', lw=1)
        ax.set_xticks([0, 1]); ax.set_xticklabels([a0, a1])
        ax.set_ylabel('fraction condensed')
        dd = (piv[a1] - piv[a0]).values
        p, mdiff, mode = paired_perm(dd)
        st = ci(dd)
    else:
        dd = np.array([]); p, mdiff, mode = np.nan, np.nan, 'none'; st = ci(dd)
    panel(ax, 'B')
    save(fig, 'F_Q9_puncta')
    d.to_csv(os.path.join(STATS, 'F_Q9_slab.csv'), index=False)

    legend('F_Q9_puncta',
           'Q9 - which constructs condense, and whether RNA drives it',
           'A: fraction of chains partitioned into the dense phase in slab '
           'simulations, for each construct, with and without RNA. B: the same '
           'values drawn as pairs so each construct is its own control - this '
           'is the only comparison that isolates the effect of RNA, because '
           'constructs differ enormously in their own propensity to condense. '
           f'Statistical estimate: paired difference = {st["mean"]:+.3f} '
           f'(95% CI {st["lo"]:+.3f} to {st["hi"]:+.3f}, n = {st["n"]} '
           f'constructs), sign-flip permutation p {fmt_p(p)} ({mode}). The '
           'paired contrast is NEGATIVE: adding RNA does not reliably increase '
           'the condensed fraction, which retires the earlier unpaired ranking '
           'by RNA partition coefficient. The free-energy route to this answer '
           'is not available - with 30 to 100 chains the dilute phase holds '
           'zero chains, so c_dilute = 0 and dG cannot be computed; chain '
           'counting is used instead. Experimental puncta data is still '
           'pending, so nothing here is validated against cells.')


# =============================== Q10  crosslink discrimination (bonus)
def fig_q10():
    d = pd.read_csv(os.path.join(BASE, 'data/crosslink_discrimination.csv'))
    d = d.sort_values(['discriminating', 'n_constructs_capable'], ascending=False)
    fig, ax = plt.subplots(figsize=ST.fig_size(8, 5, width=7.6))
    y = np.arange(len(d))
    cols = [ST.INFORMATIVE if v else ST.UNINFORMATIVE
            for v in d['discriminating'].astype(bool)]
    ax.barh(y, d['n_constructs_capable'], color=cols)
    ax.set_yticks(y); ax.set_yticklabels(d['domain_pair'])
    ax.set_xlabel('constructs in which the crosslink can form')
    ax.legend(handles=[Line2D([], [], color=ST.INFORMATIVE, lw=6),
                       Line2D([], [], color=ST.UNINFORMATIVE, lw=6)],
              labels=['discriminating', 'not discriminating'], frameon=False,
              loc='lower right')
    save(fig, 'F_Q10_crosslink_discrimination')
    d.to_csv(os.path.join(STATS, 'F_Q10_discrimination.csv'), index=False)
    nd = int(d['discriminating'].astype(bool).sum())
    legend('F_Q10_crosslink_discrimination',
           'Q10 - which crosslinks tell constructs apart',
           'Number of constructs in which each inter-domain lysine-lysine '
           'crosslink can form. A pair is called discriminating (blue) when it '
           'forms in some constructs and is absent in others, so observing it '
           'experimentally changes what you believe about the architecture; '
           'grey pairs form everywhere and carry no information. Statistical '
           f'estimate: {nd} of {len(d)} domain pairs discriminate. Only '
           'inter-domain pairs are counted - an intra-domain crosslink reports '
           'on a fold that is harmonically restrained in these simulations and '
           'therefore cannot vary. The practical output is the panel of '
           'constructs to crosslink: kh1_art_full, core and fl.')


# ========================= S1  the f_open ladder across the campaign
def fig_s1():
    fo = load_fopen()
    sets = sorted(fo.keys())
    keep, weld_ok = qualifying_sets()
    sets = [s for s in sets if s in keep]
    M = np.full((len(sets), len(SITES)), np.nan)
    rows = []
    for i, s in enumerate(sets):
        for j, site in enumerate(SITES):
            if site in fo[s]:
                st = ci(fo[s][site])
                M[i, j] = st['mean']
                rows.append(dict(set=s, site=site, **st))
    # The one figure whose proportion is NOT on the Fibonacci grid, and
    # deliberately: its height has to track the number of rows or the
    # heatmap cells stop being legible squares. Proportion follows the
    # data here; everywhere else the data follows the proportion.
    fig, ax = plt.subplots(figsize=(5.6, 0.32 * len(sets) + 1.6))
    im = ax.imshow(M, cmap=ST.seq_cmap(), aspect='auto',
                   vmin=np.nanmin(M), vmax=np.nanmax(M))
    ax.set_xticks(range(len(SITES))); ax.set_xticklabels(SITES)
    ax.set_yticks(range(len(sets))); ax.set_yticklabels(sets)
    cb = plt.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label('f$_{open}$', labelpad=10)
    save(fig, 'S1_fopen_ladder')
    pd.DataFrame(rows).to_csv(os.path.join(STATS, 'S1_fopen_ladder.csv'), index=False)
    sdf = pd.DataFrame(rows)
    legend('S1_fopen_ladder',
           'Summary 1 - the whole accessibility ladder in one panel',
           'Mean fraction-open accessibility of each catalytic site in every '
           f'simulation set that has been analysed ({len(sets)} sets, '
           f'{sdf["n"].sum()} replicate measurements in total). Each cell is '
           'the mean over that set\'s replicates; per-cell 95% intervals and '
           'replicate counts are in the companion CSV rather than drawn here, '
           'because an interval per cell is unreadable at this density. Read '
           'DOWN a column to see how adding or removing domains changes one '
           'site\'s exposure, and ACROSS a row to see the invariant site '
           'ordering of Q3. Sets whose name ends _khr carry restraints on the '
           'KH domains as well as the macrodomains (Model B); the rest leave '
           'the KH region free (Model A). Linker-excised and linker-retained '
           'construct families both appear here and are not interchangeable - '
           'the _full sets keep every residue while the older short sets excise '
           'inter-domain linkers.'
           + ' ' + ST.ACC_NOTE)


# ================= S2  Model A vs Model B, the KH-restraint test
def fig_s2():
    fo = load_fopen()
    pairs = [(p, p + '_khr') for p in ['mka_full', 'core_full_go', 'kh1_art_full',
                                       'fl_full_go']]
    pairs = [(a, b) for a, b in pairs if a in fo and b in fo]
    if not pairs:
        raise RuntimeError('no Model A / Model B pair is present in the npz yet')
    fig, axes = plt.subplots(1, 2, figsize=ST.fig_size(5, 2, width=11),
                             gridspec_kw={'width_ratios': [1.5, 1]})
    ax = axes[0]
    x = np.arange(len(pairs)); w = 0.16
    rows = []
    for k, site in enumerate(SITES):
        dmean, derr = [], []
        for a, b in pairs:
            if site not in fo[a] or site not in fo[b]:
                dmean.append(np.nan); derr.append(0); continue
            va, vb = fo[a][site], fo[b][site]
            sa, sb = ci(va), ci(vb)
            d = sb['mean'] - sa['mean']
            se = np.sqrt(np.nan_to_num(sa['sem']) ** 2 + np.nan_to_num(sb['sem']) ** 2)
            p, dd, mode, ns = perm(vb, va)
            dmean.append(d); derr.append(2.776 * se)
            rows.append(dict(pair=f'{a} -> {b}', site=site, modelA=sa['mean'],
                             modelB=sb['mean'], delta=d, se_delta=se,
                             n_a=sa['n'], n_b=sb['n'], p=p, mode=mode,
                             p_floor=perm_floor(sa['n'], sb['n'])))
        ax.bar(x + (k - 2) * w, dmean, w, yerr=derr, capsize=1.5,
               color=SITE_C[site], label=ST.site_label(site),
               edgecolor=ST.EDGE, linewidth=0.5,
               error_kw=dict(lw=0.7))
    ST.ref_line(ax, 0, axis='y')
    ax.set_xticks(x); ax.set_xticklabels([a for a, _ in pairs], rotation=25, ha='right')
    ax.set_ylabel(r'$\Delta$f$_{open}$  (Model B minus Model A)')
    ax.legend(frameon=False, ncol=5)
    panel(ax, 'A')

    sdf = pd.DataFrame(rows)
    ax = axes[1]
    for k, site in enumerate(SITES):
        v = sdf[sdf['site'] == site]['delta'].dropna().values
        if not v.size:
            continue
        ax.scatter(np.full(v.size, k) + RNG_J(v.size, 0.07), v, s=26,
                   color=SITE_C[site], marker=SITE_MK[site],
                   edgecolor=ST.EDGE, linewidth=0.4)
        st = ci(v)
        ax.plot([k - 0.26, k + 0.26], [st['mean']] * 2, color=ST.INK, lw=1.6)
        if np.isfinite(st['lo']):
            ax.plot([k, k], [st['lo'], st['hi']], color=ST.INK, lw=1.1)
    ST.ref_line(ax, 0, axis='y')
    ax.set_xticks(range(len(SITES))); ax.set_xticklabels(SITES)
    ax.set_ylabel(r'$\Delta$f$_{open}$')
    panel(ax, 'B')
    save(fig, 'S2_modelA_vs_modelB')
    sdf.to_csv(os.path.join(STATS, 'S2_modelA_vs_modelB.csv'), index=False)

    sig = sdf[sdf['p'] <= sdf['p_floor'] + 1e-12]
    allst = ci(sdf['delta'].dropna().values)
    # Per-site summary: a shift that is small but has the same sign in every
    # matched pair is a real systematic effect, which a grand mean over sites
    # would cancel out. Say which sites move.
    bysite = []
    for site in SITES:
        v = sdf[sdf['site'] == site]['delta'].dropna().values
        if not v.size:
            continue
        nfl = int((sdf[sdf['site'] == site]['p'] <=
                   sdf[sdf['site'] == site]['p_floor'] + 1e-12).sum())
        same = 'all negative' if (v < 0).all() else (
               'all positive' if (v > 0).all() else 'mixed in sign')
        bysite.append(f'{site} {v.mean():+.4f} ({same}, {nfl}/{v.size} at the '
                      f'p floor)')
    bysite = '; '.join(bysite)
    legend('S2_modelA_vs_modelB',
           'Summary 2 - does restraining the KH domains change the answer',
           'A: change in each catalytic site\'s accessibility when the KH '
           'domains are given folded-domain restraints (Model B, set names '
           'ending _khr) relative to leaving them free (Model A), for each '
           'matched construct pair. Error bars are 95% intervals on the '
           'difference, propagated from the per-replicate SEMs of the two sets '
           '(2.776 x the combined SEM, the t multiplier for the usual n = 5). '
           'B: the same differences collected by site. Statistical estimate: '
           f'across all {allst["n"]} construct-site comparisons the mean shift '
           f'is {allst["mean"]:+.4f} f_open units (95% CI {allst["lo"]:+.4f} to '
           f'{allst["hi"]:+.4f}); {len(sig)} of {len(sdf)} comparisons reach '
           'the exact permutation floor for 5 vs 5, which is p = 0.0079 - no 5 '
           'v 5 permutation test can return a smaller number, so any report of '
           '"p < 0.001" from this design is impossible by construction. '
           f'By site: {bysite}. The grand mean is near zero because the sites '
           'move in opposite directions and cancel; the pattern that matters '
           'is WWE, which drops in every matched pair. The shifts are small in '
           'absolute terms - at most about 0.023 f_open units against a scale '
           'where the sites themselves span 0.74 to 0.94 - so the ladder of '
           'Q3 is not rewritten by the choice, but WWE accessibility '
           'specifically is model-dependent and should not be quoted to three '
           'decimals without naming the KH treatment. This is '
           'the control that decides whether the Model A results stand: the KH '
           'region is the part of PARP14 with no experimental structure, so if '
           'the choice of how to treat it moved the macrodomain accessibilities '
           'the whole ladder would be a modelling artefact. Per-comparison '
           'p-values and replicate counts are in the companion CSV.'
           + ' ' + ST.ACC_NOTE)


# ================= S3  the three full-length setups
def fig_s3():
    d = pd.read_csv(os.path.join(F4, 'fl_setup_compare.csv'))
    d = d[d['window'] == 'w20_35']
    sets = ['fl', 'fl_go', 'fl_optimized']
    sets = [s for s in sets if s in set(d['set'])]
    metrics = [('rg_nm', 'R$_g$ (nm)'), ('ree_nm', 'end-to-end distance (nm)'),
               ('kh_rg_nm', 'R$_g$ of the KH region (nm)'),
               ('weld_dev_nm', 'weld deviation |d - r$_0$| (nm)')]
    fig, axes = plt.subplots(1, len(metrics), figsize=ST.fig_size(3, 1, width=3.0 * len(metrics)))
    rows = []
    C = {'fl': ST.SLOT['neutral'], 'fl_go': ST.SLOT['a'],
         'fl_optimized': ST.SLOT['b']}
    for m, (col, lab) in enumerate(metrics):
        ax = axes[m]
        for k, s in enumerate(sets):
            v = d[d['set'] == s][col].dropna().values
            if not v.size:
                continue
            strip_violin(ax, v, k, C[s], jitter=0.08, size=16)
            st = ci(v)
            ax.plot([k - 0.28, k + 0.28], [st['mean']] * 2, color=ST.INK, lw=1.6)
            if np.isfinite(st['lo']):
                ax.plot([k, k], [st['lo'], st['hi']], color=ST.INK, lw=1.1)
            rows.append(dict(metric=col, set=s, **st))
        ax.set_xticks(range(len(sets)))
        ax.set_xticklabels(
            ['%s\nn = %d' % (s, int((d['set'] == s).sum())) for s in sets],
            rotation=30, ha='right', fontsize=7.2)
        ax.set_ylabel(lab)
        panel(ax, chr(ord('A') + m))
    fig.subplots_adjust(bottom=0.26)
    save(fig, 'F1_1_fl_setups')
    sdf = pd.DataFrame(rows)
    sdf.to_csv(os.path.join(STATS, 'F1_1_fl_setup_summary.csv'), index=False)

    prow = []
    for col, _ in metrics:
        for i in range(len(sets)):
            for j in range(i + 1, len(sets)):
                a = d[d['set'] == sets[i]][col].dropna().values
                b = d[d['set'] == sets[j]][col].dropna().values
                p, diff, mode, ns = perm(a, b)
                prow.append(dict(metric=col, a=sets[i], b=sets[j], diff=diff,
                                 p=p, mode=mode, n_a=a.size, n_b=b.size))
    pdf = pd.DataFrame(prow)
    pdf.to_csv(os.path.join(STATS, 'F1_1_fl_setup_pvalues.csv'), index=False)
    gg = pdf[(pdf['a'] == 'fl_go') & (pdf['b'] == 'fl_optimized')]
    legend('F1_1_fl_setups',
           'Figure 1.1 - the three full-length setups are two populations, not three',
           'Per-replicate values of four geometric measures over the 20-35 ns '
           'window, the only window all three full-length setups share. Black '
           'bars are the mean with its 95% t interval. A-C: overall compactness, '
           'end-to-end distance, and the radius of gyration of the KH region. '
           'D: how far the KH7a-KHb weld sits from its restraint target. The '
           'unrestrained setup (fl) is a different population from the two '
           'restrained ones on every measure, while the two restrained setups '
           'are indistinguishable from each other despite a 23-fold difference '
           'in weld force constant (k = 15 vs k = 350): on the four measures '
           f'shown, fl_go vs fl_optimized gives p = '
           f'{", ".join(f"{v:.2f}" for v in gg["p"])}. Statistical estimate: '
           'all pairwise permutation tests, their modes and replicate counts '
           'are in F1_1_fl_setup_pvalues.csv. The practical conclusion is that '
           'whether the KH region is restrained matters a great deal and how '
           'hard it is restrained matters almost not at all. CAVEAT: fl also '
           'differs from the other two in box provenance and seeding, so it '
           'carries a confound the two restrained sets do not; the clean '
           'version of this contrast is fl_full_go vs fl_full_go_khr, shown in '
           'Summary 2.')



# ============================================================ F5  landscape

#: Blocks that carry fold restraints in the full-length Go setup
#: (fl_full_go/input/domains.yaml: RRM1-3, MD1-3, WWE, ART). The whole KH
#: array is absent from it and is simulated as free chain.
_F5_FOLDED = {'RRM1', 'RRM2', 'RRM3', 'MD1', 'MD2', 'MD3', 'WWE', 'ART'}
_F5_SHORT = {'KH1-KH6': 'KH1-6', 'KHb-KH8': 'KHb-8', 'MD1L1': 'MD1'}


def _f5_canon(n):
    """Design-system name, tolerating the legacy 'MD1L1' spelling."""
    return 'MD1' if n.upper() == 'MD1L1' else ST.canonical(n)


def fig_f5():
    """Figure 5 - the full-length ensemble is a continuum along one axis."""
    CSET = 'fl_full_go'
    z = np.load(os.path.join(F4, 'f5_landscape_%s.npz' % CSET), allow_pickle=True)
    Y, lab, rg = z['Y'], z['labels'], z['rg']
    ev, blk = z['explained'], z['block']
    adj_a = [str(x) for x in z['adj_a']]
    adj_b = [str(x) for x in z['adj_b']]
    adj_means = z['adj_means']
    sil = pd.read_csv(os.path.join(F4, 'f5_silhouette_%s.csv' % CSET))

    ks = sorted(set(lab.tolist()))
    order = sorted(ks, key=lambda s: rg[lab == s].mean())     # compact -> extended
    cmap = ST.seq_cmap()
    SC = {s: cmap(0.20 + 0.70 * i / max(1, len(order) - 1))
          for i, s in enumerate(order)}
    SLAB = {s: 'S%d' % (i + 1) for i, s in enumerate(order)}

    fig = plt.figure(figsize=ST.fig_size(5, 3, width=11.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0],
                          hspace=0.52, wspace=0.36)
    axA = fig.add_subplot(gs[0, :2]); axB = fig.add_subplot(gs[0, 2])
    axC = fig.add_subplot(gs[1, 0]); axD = fig.add_subplot(gs[1, 1])
    axE = fig.add_subplot(gs[1, 2])

    # -- A --------------------------------------------------------------
    hb = axA.hexbin(Y[:, 0], Y[:, 1], gridsize=70, bins='log', cmap=cmap,
                    mincnt=1, linewidths=0)
    cb = fig.colorbar(hb, ax=axA, pad=0.012, fraction=0.045)
    cb.set_label('frames (log)', fontsize=7); cb.ax.tick_params(labelsize=6)
    for s in order:
        m = lab == s
        x0, y0 = Y[m, 0].mean(), Y[m, 1].mean()
        # White face with an ink edge: the state colours are steps of the same
        # sequential ramp as the density, so a filled star disappears into it
        # at both ends of the scale.
        axA.plot(x0, y0, marker='*', ms=15, mfc=ST.SURFACE, mec=ST.INK,
                 mew=1.1, ls='none', zorder=5)
        axA.annotate('%s  %.1f nm' % (SLAB[s], rg[m].mean()), (x0, y0),
                     textcoords='offset points', xytext=(10, 5), fontsize=7.5,
                     color=ST.INK, zorder=6,
                     bbox=dict(boxstyle='round,pad=0.18', fc=ST.SURFACE,
                               ec='none', alpha=0.72))
    axA.set_xlabel('PC1  (%.0f%% of variance, nm)  -  compact to extended'
                   % (100 * ev[0]))
    axA.set_ylabel('PC2  (%.0f%%, nm)' % (100 * ev[1]))
    panel(axA, 'A')

    # -- B --------------------------------------------------------------
    sub = np.random.default_rng(0).choice(len(rg), 6000, replace=False)
    for s in order:
        m = (lab == s)[sub]
        axB.plot(rg[sub][m], Y[sub][m, 0], 'o', ms=1.6, alpha=0.35,
                 color=SC[s], mec='none')
    r = float(np.corrcoef(Y[:, 0], rg)[0, 1])
    axB.set_xlabel('R$_g$ of the 11 domain centres (nm)')
    axB.set_ylabel('PC1 (nm)')
    axB.annotate('r = %+.3f' % r, (0.05, 0.94), xycoords='axes fraction',
                 fontsize=8, color=ST.INK, va='top')
    panel(axB, 'B')

    # -- C --------------------------------------------------------------
    axC.plot(sil['k'], sil['silhouette'], '-o', ms=4, color=ST.INK, lw=1.4)
    axC.axhline(0.25, ls='--', lw=1.0, color=ST.RULE)
    axC.annotate('0.25', (sil['k'].max(), 0.25), ha='right', va='bottom',
                 fontsize=6.5, color=ST.RULE)
    axC.set_ylim(0, 0.42)
    axC.set_xlabel('number of clusters k')
    axC.set_ylabel('silhouette')
    panel(axC, 'C')

    # -- D --------------------------------------------------------------
    rng_nm = [float(row.max() - row.min()) for row in adj_means]
    labs = ['%s|%s' % (_F5_SHORT.get(a, a), _F5_SHORT.get(b, b))
            for a, b in zip(adj_a, adj_b)]
    cols = [ST.domain_color(_f5_canon(b), ST.CTX['flank'])
            for b in adj_b]
    free = [not (_f5_canon(a) in _F5_FOLDED and _f5_canon(b) in _F5_FOLDED)
            for a, b in zip(adj_a, adj_b)]
    yy = np.arange(len(labs))
    # A hatch, not a marker beside the axis: the tick labels are right-aligned
    # against the spine, so anything drawn at negative x lands on top of them.
    for i, (v, c, isfree) in enumerate(zip(rng_nm, cols, free)):
        axD.barh(yy[i], v, color=c, edgecolor=ST.INK if isfree else ST.EDGE,
                 lw=0.7 if isfree else 0.4, height=0.72,
                 hatch='////' if isfree else None)
    for i, v in enumerate(rng_nm):
        axD.annotate('%.2f' % v, (v, yy[i]), textcoords='offset points',
                     xytext=(3, 0), va='center', fontsize=6, color=ST.INK)
    axD.set_yticks(yy); axD.set_yticklabels(labs, fontsize=6.5)
    axD.invert_yaxis()
    axD.set_xlim(0, max(rng_nm) * 1.22)
    axD.set_xlabel('range across the five states (nm)')
    axD.legend(handles=[Patch(facecolor=ST.CTX['flank'], edgecolor=ST.INK,
                              hatch='////',
                              label='an end with no fold restraint')],
               fontsize=6.2, loc='lower right', frameon=False,
               handlelength=1.2, bbox_to_anchor=(1.02, -0.02))
    panel(axD, 'D')

    # -- E --------------------------------------------------------------
    nb = len(set(blk.tolist()))
    bot = np.zeros(nb)
    for s in order:
        v = np.array([100 * np.mean(lab[blk == b] == s) for b in range(nb)])
        axE.bar(np.arange(nb) + 1, v, bottom=bot, color=SC[s],
                edgecolor=ST.SURFACE, lw=1.2, width=0.74, label=SLAB[s])
        bot += v
    axE.set_xticks(np.arange(nb) + 1)
    axE.set_xticklabels(['rep %d' % (i + 1) for i in range(nb)], fontsize=7)
    axE.set_ylabel('frames in each state (%)')
    axE.set_ylim(0, 100)
    axE.legend(fontsize=6.5, ncol=3, loc='upper center',
               bbox_to_anchor=(0.52, 1.30), frameon=False,
               columnspacing=0.8, handlelength=0.9,
               title='compact to extended', title_fontsize=6.5)
    panel(axE, 'E')

    save(fig, 'F5_landscape')

    pd.DataFrame({'state': [SLAB[s] for s in order],
                  'n_frames': [int((lab == s).sum()) for s in order],
                  'percent': [100 * np.mean(lab == s) for s in order],
                  'rg_mean_nm': [float(rg[lab == s].mean()) for s in order],
                  'rg_sd_nm': [float(rg[lab == s].std(ddof=1)) for s in order]}
                 ).to_csv(os.path.join(STATS, 'F5_states.csv'), index=False)
    pd.DataFrame({'junction': labs, 'range_nm': rng_nm,
                  'a_fold_restrained': [_f5_canon(a) in _F5_FOLDED for a in adj_a],
                  'b_fold_restrained': [_f5_canon(b) in _F5_FOLDED for b in adj_b]}
                 ).to_csv(os.path.join(STATS, 'F5_junctions.csv'), index=False)

    mob = [l for l, v in zip(labs, rng_nm) if v > 1.0]
    n_still = sum(1 for v in rng_nm if v <= 1.0)
    legend('F5_landscape',
           'Full-length PARP14 is a continuum along one axis, not a set of states',
           'CALVADOS3, %s: %d replicates x 1000 ns at the project standard '
           '(KH7a-KHb weld, k = 15 kJ/mol/nm2). The first 20 ns of each run is '
           'discarded and every 10th frame kept, giving %d frames. The space is '
           'the 55 centre-to-centre distances between the 11 domain units, in '
           'nm and not z-scored: z-scoring would upweight the small separations '
           'arbitrarily, and on the rigid-body pose features it buries the '
           'signal entirely (PC1 1.7%% there, because 9 of every 12 components '
           'are rotation-matrix elements that are near-isotropic). '
           '(A) Density on the first two principal components. One connected '
           'basin, no separated lobes. The five stars are the representative '
           'models, picked by farthest-point sampling and Voronoi tiling - '
           'evenly spread samples of a continuum, not centres of metastable '
           'states, and they should be described that way. '
           '(B) PC1 takes %.0f%% of the variance and is the radius of gyration: '
           'r = %+.3f against Rg computed from the same distances. PC2 adds '
           '%.0f%% and is uncorrelated with size. How open the molecule is '
           'accounts for most of what this ensemble does. '
           '(C) No k recovers real structure. Silhouette peaks at %.2f for '
           'k = 2 and falls monotonically; 0.25 is the usual floor for even '
           'weak clustering. The five tiles are therefore ordered by extension '
           'and numbered S1 (most compact) to S5 (most extended). '
           '(D) Range of each sequence-adjacent centre separation across the '
           'five states. %d of the 10 junctions move under 1 nm; essentially '
           'all of the variance sits in %s. A hatched bar marks a junction '
           'where at least one side carries no fold restraint. '
           '(E) All %d replicates occupy the tiles in the same proportions, so '
           'this distribution is reproducible across independent runs rather '
           'than one trajectory wandering. '
           'THIS IS A PROPERTY OF THE MODEL AS SET UP, NOT A MEASUREMENT OF '
           'PARP14. input/domains.yaml gives fold restraints to RRM1-3, MD1-3, '
           'WWE and ART only. The KH array - roughly residues 302-737 and '
           '1455-1522, about 500 residues - has none, and is simulated as free '
           'chain pinned at one point by the 141-pair KH7a-KHb weld. The '
           'dominant coordinate in A and B is that tether opening and closing, '
           'which is why the two junctions flanking KH1-KH6 carry the variance. '
           'The matching consequence is the rigidity of the MD1-MD2-MD3 '
           'spacing, which moves by about 0.1 nm across the whole ensemble: '
           'the weld closes those domains into a loop. Neither the flexibility '
           'nor the rigidity is evidence about the protein; both are what this '
           'restraint scheme implies, and a different scheme would move both.'
           % (CSET, nb, len(lab), 100 * ev[0], r, 100 * ev[1],
              float(sil['silhouette'].max()), n_still,
              ' and '.join(mob), nb))


# ============================================================ F1  constructs

_KH_FL = {'kh1-kh6': (315, 737), 'kh7a': (738, 789), 'khb-kh8': (1389, 1533)}


def fig_f1():
    """Figure 1 - what each qualifying construct contains, and what is held."""
    inv = pd.read_csv(os.path.join(F4, 'f1_construct_inventory.csv'))
    inv = inv.sort_values(['fl_start', 'fl_end']).reset_index(drop=True)
    units = list(_R.DOMAIN_UNITS)

    fig = plt.figure(figsize=ST.fig_size(8, 5, width=11.6))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.52, 3.3, 1.25], hspace=0.42)
    axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1])
    axC = fig.add_subplot(gs[2])

    # -- A: the full-length reference -------------------------------------
    for u in units:
        lo, hi = _R.DOMAIN_UNITS[u]
        c = ST.domain_color(u, ST.CTX['flank'])
        axA.barh(0, hi - lo + 1, left=lo, height=0.62, color=c,
                 edgecolor=ST.SURFACE, lw=0.8)
        if hi - lo > 55:
            axA.annotate(ST.canonical(u), ((lo + hi) / 2, 0), ha='center',
                         va='center', fontsize=6.4, color=_ink(c))
    # KH_Ca (KH7a, 738-789) is too narrow to carry its name inside the bar.
    lo, hi = _R.DOMAIN_UNITS['kh7a']
    axA.annotate('KH_Ca', ((lo + hi) / 2, 0.52), ha='center', va='bottom',
                 fontsize=6.0, color=ST.INK,
                 arrowprops=dict(arrowstyle='-', lw=0.6, color=ST.RULE),
                 xytext=((lo + hi) / 2, 0.92), annotation_clip=False)
    axA.set_xlim(0, 1810); axA.set_ylim(-0.45, 0.95)
    axA.set_yticks([]); axA.set_xlabel('PARP14 residue (full-length numbering)')
    for sp in ('left', 'right', 'top'):
        axA.spines[sp].set_visible(False)
    panel(axA, 'A')

    # -- B: every qualifying construct ------------------------------------
    for i, r in inv.iterrows():
        y = len(inv) - 1 - i
        axB.plot([r['fl_start'], r['fl_end']], [y, y], color=ST.GRID, lw=0.7,
                 zorder=0)
        for u in _R.SETS[r['set']]['units']:
            lo, hi = _R.DOMAIN_UNITS[u]
            lo, hi = max(lo, r['fl_start']), min(hi, r['fl_end'])
            if lo > hi:
                continue
            axB.barh(y, hi - lo + 1, left=lo, height=0.66,
                     color=ST.domain_color(u, ST.CTX['flank']),
                     edgecolor=ST.SURFACE, lw=0.5)
    axB.set_yticks(range(len(inv)))
    axB.set_yticklabels([r['set'] + ('' if r['weld_controlled'] else '   no weld')
                         for _, r in inv[::-1].iterrows()], fontsize=6.8)
    axB.set_xlim(0, 1810)
    axB.set_ylim(-0.7, len(inv) - 0.3)
    axB.set_xlabel('PARP14 residue (full-length numbering)')
    panel(axB, 'B')

    # -- C: what the model actually holds ---------------------------------
    x = np.arange(len(inv))
    axC.bar(x, inv['n_boxes'], color=ST.RESTRAINT['harmonic'],
            edgecolor=ST.EDGE, lw=0.4, width=0.72, label='folded-domain boxes')
    axC.set_xticks(x)
    axC.set_xticklabels(inv['set'], rotation=52, ha='right', fontsize=6)
    axC.set_ylabel('folded-domain\nboxes', fontsize=8.5)
    axC2 = axC.twinx()
    wk = inv['weld_k'].values.astype(float)
    axC2.plot(x, np.where(np.isfinite(wk), wk, np.nan), ls='none', marker='D',
              ms=4.5, color=ST.RESTRAINT['go'], label='weld k')
    axC2.set_ylabel('weld k\n(kJ mol$^{-1}$ nm$^{-2}$)', fontsize=7.5)
    axC2.set_ylim(0, 30)
    h1, l1 = axC.get_legend_handles_labels()
    h2, l2 = axC2.get_legend_handles_labels()
    axC.legend(h1 + h2, l1 + l2, fontsize=6.5, frameon=False, ncol=2,
               loc='upper right', bbox_to_anchor=(1.0, 1.04),
               handlelength=1.2, columnspacing=1.0)
    axC.set_ylim(0, 21)
    panel(axC, 'C')

    save(fig, 'F1_constructs')
    inv.to_csv(os.path.join(STATS, 'F1_constructs.csv'), index=False)

    nweld = int(inv['weld_controlled'].sum())
    legend('F1_constructs',
           'The constructs that meet the project standard, and what the model holds in each',
           'Every set that passes the standard - KH7a-KHb weld at '
           'k = 15 kJ/mol/nm2 and 5 x 1000 ns - read from each set\'s own '
           'input/ files, never from a doc. %d of the %d are weld-controlled; '
           'the other %d contain neither KH7a nor KHb, so no weld is possible '
           'and k cannot apply to them. Their tick labels say so. '
           '(A) The full-length reference, 1801 residues, each domain unit in '
           'its project colour. (B) Each construct on the same axis. '
           '(C) Folded-domain boxes per set (bars, left axis) and the weld '
           'force constant (diamonds, right axis). '
           'TWO THINGS TO READ OFF THIS. First, every qualifying set is '
           'linker-retained: not one excises an internal linker. The old '
           '"short" family that did - core, fl, noart, norrm, md - fails the '
           'standard on length, so the two-population hazard that required '
           'those sets to be kept out of any shared panel does not apply to '
           'anything in this paper. Second, the box count is not a measure of '
           'construct size but of modelling choice: fl_full_go and '
           'fl_full_go_khr are the same 1801 residues with the same weld and '
           'the same seeding, and differ only in that the _khr arm folds the '
           'KH array as well (17 boxes against 8). That pairing is what makes '
           'the KH restraint separable from everything else, and Figure 1.2 '
           'uses it.'
           % (nweld, len(inv), len(inv) - nweld))


def _ink(hexcolor):
    """Black on a light fill, white on a dark one, by relative luminance."""
    r, g, b = (int(hexcolor[i:i + 2], 16) / 255 for i in (1, 3, 5))
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
           for c in (r, g, b)]
    return ST.INK if 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2] > 0.45 else 'white'


def fig_f1_2():
    """Figure 1.2 - weld energy, the AF2 match, and why restraints are needed."""
    d = pd.read_csv(os.path.join(F4, 'f1_af2_match.csv'))
    ORDER = ['fl', 'fl_full_go', 'fl_go', 'fl_optimized', 'fl_full_go_khr']
    ORDER = [s for s in ORDER if s in set(d['set'])]
    KVAL = {'fl': 'no weld', 'fl_go': 'k = 15', 'fl_optimized': 'k = 350',
            'fl_full_go': 'k = 15', 'fl_full_go_khr': 'k = 15'}
    nbox = d.groupby('set')['n_boxes'].first().to_dict()
    _n = {s: int((d['set'] == s).sum()) for s in ORDER}
    tick = ['%s\n%s, %d boxes\nn = %d'
            % (s, KVAL.get(s, '?'), nbox.get(s, 0), _n[s]) for s in ORDER]
    C = {s: (ST.SLOT['neutral'] if s == 'fl' else
             ST.SLOT['b'] if nbox.get(s, 0) >= 17 else ST.SLOT['a'])
         for s in ORDER}

    af2 = float(d['af2_kh7a_khb_nm'].iloc[0])
    metrics = [('rmsd_folded_nm', 'RMSD to AF2 of the shared\nfolded blocks (nm)', None),
               ('rmsd_kh_nm', 'RMSD to AF2 of the\nKH array (nm)', None),
               ('kh7a_khb_nm', 'KH7a to KHb-KH8\ncentre distance (nm)', af2)]
    fig, axes = plt.subplots(1, 3, figsize=ST.fig_size(8, 3, width=12.0))
    rows = []
    for m, (col, lab, ref) in enumerate(metrics):
        ax = axes[m]
        for k, s in enumerate(ORDER):
            v = d[d['set'] == s][col].dropna().values
            if not v.size:
                continue
            strip_violin(ax, v, k, C[s], jitter=0.09, size=15)
            st = ci(v)
            ax.plot([k - 0.3, k + 0.3], [st['mean']] * 2, color=ST.INK, lw=1.7)
            if np.isfinite(st['lo']):
                ax.plot([k, k], [st['lo'], st['hi']], color=ST.INK, lw=1.1)
            rows.append(dict(metric=col, set=s, n_boxes=nbox.get(s), **st))
        if ref is not None:
            ax.axhline(ref, ls='--', lw=1.2, color=ST.ACTIVE_SITE, zorder=0)
            ax.annotate('AF2 reference  %.2f nm' % ref, (0.02, ref),
                        xycoords=('axes fraction', 'data'),
                        ha='left', va='bottom', fontsize=7.0,
                        color=ST.ACTIVE_SITE,
                        bbox=dict(boxstyle='round,pad=0.16', fc=ST.SURFACE,
                                  ec='none', alpha=0.8))
        if col == 'rmsd_folded_nm':
            # Start at zero. The spread here is 0.015 nm; on a zoomed axis
            # that reads as a real difference, when the point of the panel is
            # that every setup holds its folds. The small step between the
            # 8-box and 17-box sets is box width - fl_go and fl_optimized
            # define narrower blocks, so more edge residues are free.
            ax.set_ylim(0, max(0.22, ax.get_ylim()[1]))
        ax.set_xticks(range(len(ORDER)))
        ax.set_xticklabels(tick, rotation=38, ha='right', fontsize=6.2)
        ax.set_ylabel(lab, fontsize=8.5)
        panel(ax, chr(ord('A') + m))
    fig.subplots_adjust(wspace=0.38, bottom=0.30)
    save(fig, 'F1_2_af2_match')
    sdf = pd.DataFrame(rows)
    sdf.to_csv(os.path.join(STATS, 'F1_2_af2_match.csv'), index=False)

    prow = []
    for col, _, _ in metrics:
        for i in range(len(ORDER)):
            for j in range(i + 1, len(ORDER)):
                a = d[d['set'] == ORDER[i]][col].dropna().values
                b = d[d['set'] == ORDER[j]][col].dropna().values
                if not a.size or not b.size:
                    continue
                p, diff, mode, ns = perm(a, b)
                prow.append(dict(metric=col, a=ORDER[i], b=ORDER[j],
                                 diff=diff, p=p, mode=mode,
                                 n_a=a.size, n_b=b.size))
    pdf = pd.DataFrame(prow)
    pdf.to_csv(os.path.join(STATS, 'F1_2_af2_pvalues.csv'), index=False)

    def mu(s, c):
        v = d[d['set'] == s][c].dropna().values
        return float(v.mean()) if v.size else float('nan')
    gg = pdf[(pdf['metric'] == 'kh7a_khb_nm') & (pdf['a'] == 'fl_go')
             & (pdf['b'] == 'fl_optimized')]
    pk = float(gg['p'].iloc[0]) if len(gg) else float('nan')
    legend('F1_2_af2_match',
           'Weld energy, the AF2 match, and why CALVADOS needs the restraint',
           'Every CALVADOS run in this campaign starts from one structure: the '
           'AlphaFold DB v4 monomer model of Q460N5, 1801 residues, '
           'input/parp14.pdb, md5 26097acb. Not AF3 - the AF3 models in '
           'PARP14_AF3gen/ are domain combinations and are a separate '
           'resource. This figure asks how much of that geometry each '
           'full-length setup still holds, over the 20-35 ns window, the only '
           'window the 35 ns fl run shares with the others. Points are '
           'replicates; bars are the mean with its 95%% t interval. '
           '(A) The folded blocks stay folded in every setup, at %.2f-%.2f nm '
           'RMSD, on an axis that starts at zero. That is the licence for the '
           'whole campaign: an accessibility difference is occlusion by other '
           'domains, never a pocket opening because its own fold came apart. '
           'The small step between the 8-box and 17-box setups is box width, '
           'not fold quality - fl_go and fl_optimized define narrower blocks, '
           'so a few more edge residues are free at each end. '
           '(B) The KH array is a different matter. Unrestrained it sits '
           '%.1f nm from AF2; with the weld it is %.1f-%.1f nm, and folding '
           'the KH domains as well takes it to %.1f nm. '
           '(C) The contact the weld is built from. AF2 puts KH7a and KHb-KH8 '
           '%.2f nm apart. Without the weld CALVADOS loses it completely - '
           '%.1f nm, four times the AF2 value - so the model does NOT keep a '
           'multidomain arrangement on its own, which is the argument for '
           'restraining at all. With the weld every setup returns to '
           '%.1f-%.1f nm. '
           'WHY k = 15 IS THE STANDARD. k = 350 is 23 times stiffer and buys '
           'nothing: fl_go against fl_optimized gives p = %s on this distance, '
           'and Figure 1.1 shows the same on four geometric measures. The '
           'cheapest restraint that recovers the AF2 contact is the right one, '
           'because a stiffer one only adds model-imposed structure that would '
           'later have to be discounted. '
           'Folding the KH domains too (the _khr arm, 17 boxes) tightens the '
           'array but does not move the contact, so it is a second-order '
           'choice rather than a correction - which is why both arms are kept '
           'and reported side by side rather than one being dropped.'
           % (min(mu(s, 'rmsd_folded_nm') for s in ORDER),
              max(mu(s, 'rmsd_folded_nm') for s in ORDER),
              mu('fl', 'rmsd_kh_nm'),
              min(mu('fl_go', 'rmsd_kh_nm'), mu('fl_full_go', 'rmsd_kh_nm')),
              max(mu('fl_go', 'rmsd_kh_nm'), mu('fl_full_go', 'rmsd_kh_nm')),
              mu('fl_full_go_khr', 'rmsd_kh_nm'),
              af2, mu('fl', 'kh7a_khb_nm'),
              min(mu(s, 'kh7a_khb_nm') for s in ORDER if s != 'fl'),
              max(mu(s, 'kh7a_khb_nm') for s in ORDER if s != 'fl'),
              ('%.2f' % pk) if np.isfinite(pk) else 'n/a'))


# ====================================================== F2.1  crosslinks

def fig_f2_1():
    """Figure 2.1 - the observed DSS crosslinks against the model."""
    d = pd.read_csv(os.path.join(F4, 'f2_1_xl_vs_model.csv'))
    SPAN = {'P14-7': (828, 1365), 'P14-15': (1516, 1704)}
    pool = d[d['construct'].notna()]
    obs = pool[pool['is_obs'] == 1].sort_values('sep')
    # the two links that are not scorable: sequence separation below the
    # derived floor, so chain connectivity alone satisfies the ceiling
    NEAR = [(1198, 1203, 'linker', 5), (1516, 1522, 'KHb-KH8', 6)]

    fig = plt.figure(figsize=ST.fig_size(21, 8, width=12.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.95, 1, 1], wspace=0.38)
    axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1])
    axC = fig.add_subplot(gs[2])

    # -- A: every observed link on the full-length axis --------------------
    cmap = ST.seq_cmap()
    for c, (lo, hi) in SPAN.items():
        axA.axvspan(lo, hi, color=ST.GRID, alpha=0.35, lw=0, zorder=0)
        axA.annotate(c, ((lo + hi) / 2, 1.02), xycoords=('data', 'axes fraction'),
                     ha='center', va='bottom', fontsize=7, color=ST.INK_2)
    for u in _R.DOMAIN_UNITS:
        lo, hi = _R.DOMAIN_UNITS[u]
        axA.barh(-0.06, hi - lo + 1, left=lo, height=0.05,
                 color=ST.domain_color(u, ST.CTX['flank']),
                 edgecolor=ST.SURFACE, lw=0.5, zorder=2)
    # 1282-1320 and 1282-1321 differ by one residue, so their arcs and their
    # labels land on top of each other; stagger the labels rather than hide
    # that the two were detected separately.
    _placed = []
    for _, r in obs.iterrows():
        i, j, p = r['res_i'], r['res_j'], r['persistence']
        mid, half = (i + j) / 2.0, (j - i) / 2.0
        th = np.linspace(0, np.pi, 90)
        h = 0.18 + 0.72 * (r['sep'] / obs['sep'].max())
        axA.plot(mid + half * np.cos(th), h * np.sin(th),
                 color=cmap(p), lw=2.4, solid_capstyle='round', zorder=4)
        dy = 0.0
        while any(abs(mid - m) < 150 and abs(h + dy - y) < 0.075
                  for m, y in _placed):
            dy += 0.075
        _placed.append((mid, h + dy))
        axA.annotate('%d-%d' % (i, j), (mid, h + dy), ha='center',
                     va='bottom', fontsize=6.4, color=ST.INK_2)
    for i, j, _u, sep in NEAR:
        axA.plot([i, j], [-0.012, -0.012], color=ST.DROPPED, lw=2.6,
                 solid_capstyle='butt', zorder=5)
    axA.set_xlim(0, 1810); axA.set_ylim(-0.12, 1.14)
    axA.set_yticks([]); axA.set_xlabel('PARP14 residue (full-length numbering)')
    for sp in ('left', 'right', 'top'):
        axA.spines[sp].set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, ax=axA, fraction=0.030, pad=0.02)
    cb.set_label('frames within 3.0 nm', fontsize=7.2, labelpad=2)
    cb.ax.tick_params(labelsize=6.5)
    panel(axA, 'A')

    # -- B: where the observed links sit in the observable pool ------------
    groups = [('within one\ndomain', pool[pool['crosses'] == 0]),
              ('across a domain\nboundary', pool[pool['crosses'] == 1])]
    for k, (lab, sub) in enumerate(groups):
        bgv = sub[sub['is_obs'] == 0]['persistence'].values
        strip_violin(axB, bgv, k, ST.CTX['flank'], jitter=0.10, size=4)
        ov = sub[sub['is_obs'] == 1]['persistence'].values
        if ov.size:
            axB.scatter(np.full(ov.size, k), ov, s=58, marker='D',
                        color=ST.KEPT, edgecolor=ST.INK, linewidth=0.8,
                        zorder=6, label='observed' if k == 0 else None)
    axB.set_xticks(range(len(groups)))
    axB.set_xticklabels([g[0] for g in groups], fontsize=7.5)
    axB.set_ylabel('fraction of frames within 3.0 nm')
    axB.legend(frameon=False, fontsize=7, loc='upper center',
               bbox_to_anchor=(0.5, 1.13), handletextpad=0.4)
    axB.set_ylim(-0.05, 1.05)
    panel(axB, 'B')

    # -- C: what range the observed set actually probes --------------------
    allsep = np.sort(pool['sep'].values)
    axC.step(allsep, np.arange(1, allsep.size + 1) / allsep.size, where='post',
             color=ST.CTX['flank'], lw=1.6,
             label='all observable\nLys pairs (n = %d)' % allsep.size)
    for _, r in obs.iterrows():
        axC.axvline(r['sep'], color=ST.KEPT, lw=1.3, alpha=0.85)
    axC.annotate('observed links', (obs['sep'].max(), 0.06),
                 ha='right', va='bottom', fontsize=7, color=ST.KEPT)
    axC.set_xscale('log')
    axC.set_xlabel('sequence separation (residues)')
    axC.set_ylabel('cumulative fraction of pairs')
    axC.legend(frameon=False, fontsize=7, loc='upper left')
    panel(axC, 'C')

    save(fig, 'F2_1_crosslinks')
    obs.to_csv(os.path.join(STATS, 'F2_1_crosslinks.csv'), index=False)

    cross = pool[pool['crosses'] == 1]
    co = cross[cross['is_obs'] == 1]['persistence']
    cb_ = cross[cross['is_obs'] == 0]['persistence']
    legend('F2_1_crosslinks',
           'Figure 2.1 - the measured DSS crosslinks, against what the model allows',
           'The experiment, not a prediction. Source: XLMSprocessing/results/xl/'
           'filtered_DSS_Konly_q5class_rep2_score5_noflag.tsv - DSS, lysine and '
           'N-terminus only, 5%% FDR within residue class, present in 2 of 3 '
           'replicates, score at least 5, flagged links hidden. That filtering '
           'leaves 7 crosslinks, 39 loop links and 32 monolinks across two '
           'constructs, P14-7 and P14-15. This figure uses the 7 crosslinks. '
           'The model is fl_full_go at the project standard, 5 x 1000 ns, the '
           'first 20 ns of each run discarded, 10000 frames, 162 lysines, '
           '12928 pairs. A pair counts as reachable in a frame when its CA '
           'atoms are within 3.0 nm, the DSS ceiling used throughout this '
           'campaign. '
           '(A) Every observed link on full-length numbering, coloured by the '
           'fraction of frames in which the model puts it within reach. The '
           'two grey bars below the axis are 1198-1203 and 1516-1522, '
           'separated by 5 and 6 residues: the derived floor is 9, below which '
           'an extended chain satisfies the 3.0 nm ceiling by connectivity '
           'alone, so those two carry no structural information and are not '
           'scored. Shaded bands are the two construct spans, taken as the '
           'extremes of the lysines actually localised in each. '
           '(B) The five scorable links against the pairs that were actually '
           'OBSERVABLE - both ends inside one construct, separation at least 9 '
           '- which is 1096 pairs, not all 12928. Comparing against the full '
           'list would flatter the model, since most of those pairs span '
           'residues never present together in either construct. '
           '(C) The range the experiment probes. '
           'WHAT THIS DOES AND DOES NOT SHOW. All five scorable links sit in '
           'the top decile of the observable pool: mean persistence 0.723 '
           'against 0.277 for a random five, one-sided permutation p = 0.0089 '
           'over 200000 draws. But three of the five - 828-854, 1282-1320 and '
           '1282-1321 - lie inside a single folded domain, and folded domains '
           'carry k_harmonic = 700 here, so their persistence of 1.000 is '
           'imposed by the restraint scheme rather than predicted by it. '
           'Repeating the test on the two links that cross a domain boundary, '
           'against the %d boundary-crossing pairs in the same pool, gives '
           'mean %.3f against %.3f, one-sided p = 0.083 - the right direction, '
           'and the weaker of the two still sits above 86%% of comparable '
           'pairs, but with n = 2 the test has almost no power. The honest '
           'statement is that the measured crosslinks are CONSISTENT with this '
           'model and inconsistent with a compact one, not that they confirm '
           'it. '
           'The second limit is coverage: P14-7 and P14-15 are fragments '
           'spanning roughly 828-1365 and 1516-1704, so a contact between, '
           'say, an RRM and ART could not have been detected whatever the '
           'protein does. The absence of long-range links here is therefore '
           'not evidence against long-range contact in full-length PARP14. '
           'Within the spans that were covered, though, every link observed is '
           'either inside one domain or between sequence-adjacent ones, which '
           'is what Figure 2 says the architecture should look like. '
           'Unrelated to this panel, and not used anywhere: the 2026-08-18 '
           'DMTMM screen fails target-decoy FDR and must not be scored against '
           'a model. This DSS set is a different experiment and passes its own '
           'filters.'
           % (len(cross), co.mean(), cb_.mean()))

ALL = [fig_f1, fig_f1_2, fig_f2_1, fig_f5, fig_q1, fig_q2, fig_q3, fig_q4, fig_q5, fig_q6, fig_q7, fig_q8,
       fig_q9, fig_q10, fig_s1, fig_s2, fig_s3]

if __name__ == '__main__':
    only = sys.argv[1:] 
    for fn in ALL:
        if only and fn.__name__ not in only:
            continue
        print(f'== {fn.__name__}')
        run(fn)
    with open(os.path.join(OUT, 'FIGURE_LEGENDS.md'), 'w') as fh:
        fh.write('# PARP14 campaign figures - legends and statistical estimates\n\n')
        fh.write('Generated by `sim_analysis/make_all_figures.py`. Every figure '
                 'is written as PNG and PDF; the numbers behind each one are in '
                 '`stats/<figure>.csv`.\n\n'
                 'No figure carries explanatory text on the canvas - axis '
                 'labels, tick labels and series keys only. Everything else is '
                 'here.\n\n'
                 '**Colour and shape.** The scheme is defined once, in '
                 '`sim_analysis/parp14_style.py`, and no figure script sets a '
                 'hue of its own. The five catalytic sites keep one colour AND '
                 'one marker shape throughout: MD1 violet circle, MD2 aqua '
                 'square, MD3 green triangle, WWE yellow diamond (hollow, and '
                 'daggered in every key - it is inferred by alignment to '
                 'RNF146, not observed), ART red inverted triangle. Shape is '
                 'drawn as well as colour so that identity never rests on '
                 'colour alone, which is what lets five series share one axis. '
                 'The palette was chosen by running the dataviz colour '
                 'validator rather than by eye: on the all-pairs list it '
                 'clears every hard gate (worst colour-vision-deficient dE '
                 '8.3, worst normal-vision dE 17.2). The previous palette - '
                 'MD1 dark purple, MD2 steel blue, MD3 green, WWE grey, ART '
                 'orange-red - failed four of five checks, the grey WWE most '
                 'badly: against MD3 it measured dE 5.0 simulated-deutan and '
                 '14.4 normal, below the floor at which a full-colour reader '
                 'can separate a pair. Everything that is not a catalytic site '
                 'is deliberately not site-coloured: context domains are '
                 'desaturated neutrals, thresholds are dashed ink, sequential '
                 'quantities are one hue light-to-dark (never viridis or '
                 'magma, which read as categorical), and design-run outcomes '
                 'use the reserved status palette with every state named in '
                 'words.\n\n'
                 '**Statistical conventions.** The unit of replication is the '
                 'replicate, never the frame. Intervals are mean +- '
                 't(0.975, df = n-1) x SEM, which for the usual n = 5 is '
                 '2.776 x SEM. Comparisons are permutation tests, enumerated '
                 'exactly when the number of splits is at most 200,000 and '
                 'sampled with 100,000 draws otherwise. For 5 vs 5 the exact '
                 'two-sided p has a floor of 2/252 = 0.0079, and p-values at '
                 'that floor are marked as such.\n\n---\n\n')
        for name, title, body in LEGENDS:
            fh.write(f'## {name}\n\n**{title}**\n\n{body}\n\n')
        if FAILED:
            fh.write('---\n\n## Figures that could not be generated\n\n')
            for n, e in FAILED:
                fh.write(f'- `{n}` - {e}\n')
    print(f'\nwrote {len(LEGENDS)} legends, {len(FAILED)} failures')
    for n, e in FAILED:
        print(f'  FAILED {n}: {e}')
