#!/usr/bin/env python
"""Completeness against the project standard: weld k = 15, 5 x 1000 ns.

Measured from disk, not from analysis/structure_manifest.csv, which is stale
for the newer sets (it has no fl_go rows at all and reports 2 runs for sets
that have 5 on disk).
"""
import glob
import os
import sys

import yaml

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
sys.path.insert(0, BASE)
import sim_registry as R  # noqa: E402

TARGET_K, TARGET_REPS, TARGET_NS = 15.0, 5, 1000.0
WELD_ANCHORS = {'kh7a', 'khb-kh8'}


def weld_of(c):
    for f in sorted(glob.glob(os.path.join(BASE, c, 'input', 'custom_restraints*.txt'))):
        ks, n = set(), 0
        for line in open(f):
            p = [x.strip() for x in line.strip().split('|')]
            if len(p) == 3:
                try:
                    ks.add(float(p[2].split()[-1])); n += 1
                except (ValueError, IndexError):
                    pass
        if n:
            return sorted(ks), n
    return None, 0


def production_dcd(d):
    """The production trajectory of a run directory.

    A run that was restarted leaves a 'backup_*.dcd' fragment beside the real
    trajectory. An unsorted glob()[0] picks that fragment on most filesystems,
    which is how an earlier version of this audit reported five complete sets
    as 2-of-5: it was measuring the backup, not the run.
    """
    cand = [x for x in sorted(glob.glob(os.path.join(d, '*.dcd')))
            if not os.path.basename(x).startswith('backup')]
    return cand[0] if cand else None


def runs_of(c):
    out = []
    for d in sorted(glob.glob(os.path.join(BASE, c, '*'))):
        if os.path.isdir(d) and production_dcd(d):
            out.append(d)
    return out


import MDAnalysis as mda  # noqa: E402
import warnings           # noqa: E402
warnings.filterwarnings('ignore')

print(f'{"set":22s} {"units?":7s} {"k":>6s} {"runs":>5s} {"≥1us":>5s} '
      f'{"median ns":>10s} {"total ns":>9s}  verdict')
print('-' * 100)

results = []
CSVROWS = []
for c in sorted(R.SETS.keys()):
    rd = runs_of(c)
    if not rd:
        continue
    ks, npairs = weld_of(c)
    units = set(R.SETS[c].get('units', []))
    can_weld = WELD_ANCHORS <= units
    lens = []
    for d in rd:
        try:
            cfg = yaml.safe_load(open(os.path.join(d, 'config.yaml')))
            top = glob.glob(os.path.join(d, 'top.pdb')) or glob.glob(os.path.join(d, '*.pdb'))
            u = mda.Universe(top[0], production_dcd(d))
            lens.append(len(u.trajectory) * cfg['wfreq'] * float(cfg.get('dt', 0.01)) / 1000.0)
        except Exception:
            continue
    if not lens:
        continue
    lens.sort(reverse=True)
    n_long = sum(1 for v in lens if v >= TARGET_NS - 1)
    kstr = 'none' if not ks else ('/'.join(f'{k:g}' for k in ks))
    k_ok = bool(ks) and max(ks) == TARGET_K and min(ks) == TARGET_K
    len_ok = n_long >= TARGET_REPS
    if not can_weld:
        verdict = 'N/A weld (no KH7a+KHb)' + ('  LENGTH OK' if len_ok else '  length short')
    elif k_ok and len_ok:
        verdict = 'COMPLETE'
    elif k_ok:
        verdict = f'k ok, only {n_long} rep(s) >= 1 us'
    elif len_ok:
        verdict = f'length ok, weld k = {kstr}'
    else:
        verdict = f'weld k = {kstr}, {n_long} rep(s) >= 1 us'
    med = lens[len(lens) // 2]
    print(f'{c:22s} {"yes" if can_weld else "no":7s} {kstr:>6s} {len(lens):5d} '
          f'{n_long:5d} {med:10.0f} {sum(lens):9.0f}  {verdict}')
    results.append((c, verdict))
    CSVROWS.append([c, 'yes' if can_weld else 'no', kstr, len(lens),
                    n_long, round(med, 1), round(sum(lens), 1), verdict,
                    'yes' if (len_ok and (k_ok or not can_weld)) else 'no',
                    'yes' if (k_ok and len_ok) else 'no'])

# One machine-readable source of truth for every figure that must restrict
# itself to qualifying data. Figures read this; they keep no list of their own.
import csv  # noqa: E402
OUTCSV = os.path.join(BASE, 'f4_analysis', 'standard_conditions.csv')
with open(OUTCSV, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['set', 'weld_possible', 'weld_k', 'n_runs', 'n_reps_ge_1us',
                'median_ns', 'total_ns', 'verdict', 'qualifies',
                'weld_controlled'])
    w.writerows(CSVROWS)
print('\nwrote', OUTCSV, '(%d sets)' % len(CSVROWS))

print('\nCOMPLETE at the standard:',
      ', '.join(c for c, v in results if v == 'COMPLETE') or 'none')
