#!/usr/bin/env python
"""Figure 1: what each qualifying construct contains, and what the model holds.

One row per set that meets the project standard, read from each set's own
input/ files -- never from a doc. Writes f4_analysis/f1_construct_inventory.csv.

Env: miniconda3/envs/CALVADOS.
"""
import os, sys, glob, csv
import numpy as np, pandas as pd, yaml
BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
sys.path.insert(0, BASE); sys.path.insert(0, os.path.join(BASE, 'sim_analysis'))
import sim_registry as R


def boxes(setname):
    p = os.path.join(BASE, setname, 'input', 'domains.yaml')
    if not os.path.exists(p):
        return None
    d = yaml.safe_load(open(p)) or {}
    if not d:
        return []
    return [tuple(x) for x in list(d.values())[0]]


def weld(setname):
    """(n_pairs, k) from the set's own restraint file."""
    f = sorted(glob.glob(os.path.join(BASE, setname, 'input',
                                      'custom_restraints*.txt')))
    if not f:
        return 0, float('nan')
    ks, n = [], 0
    for ln in open(f[0]):
        parts = ln.split('|')
        if len(parts) < 3:
            continue
        n += 1
        ks.append(float(parts[2].split()[-1]))
    return n, (max(ks) if ks else float('nan'))


def fl_blocks(s):
    u = R.SETS[s]['units']
    if set(u) == set(R.DOMAIN_UNITS.keys()):
        return [(1, 1801)], 'full'
    if s in R.CONTIGUOUS_FL_RANGE:
        return [tuple(R.CONTIGUOUS_FL_RANGE[s])], 'contiguous'
    return [tuple(b) for b in R.compute_fl_blocks(u)], 'excised'


#: KH unit spans in FULL-LENGTH numbering.
KH_FL = {'kh1-kh6': (315, 737), 'kh7a': (738, 789), 'khb-kh8': (1389, 1533)}


def kh_restrained(s, blocks, bx):
    """Does this set give fold restraints to any KH unit it contains?

    domains.yaml is written in CONSTRUCT-LOCAL numbering for every set that is
    not full length, so box coordinates must be lifted to FL before they can
    be compared with the KH spans. Testing them directly against FL spans - as
    a first version of this did - calls mka_full (which starts at MD1 and has
    no KH at all) KH-restrained, because its local boxes happen to fall in the
    FL KH range.
    """
    if not bx:
        return False
    units = set(R.SETS[s]['units'])
    present = [KH_FL[u] for u in KH_FL if u in units]
    if not present:
        return False
    off = blocks[0][0] - 1                      # contiguous or full: one offset
    fl_boxes = [(a + off, b + off) for a, b in bx]
    return any(a <= hi and b >= lo
               for lo, hi in present for a, b in fl_boxes)


q = pd.read_csv(os.path.join(BASE, 'f4_analysis/standard_conditions.csv'))
q = q[q['qualifies'] == 'yes']
rows = []
for s in sorted(q['set']):
    bl, kind = fl_blocks(s)
    bx = boxes(s)
    npair, k = weld(s)
    r = q[q['set'] == s].iloc[0]
    rows.append(dict(set=s, kind=kind,
                     fl_start=bl[0][0], fl_end=bl[-1][1],
                     n_blocks=len(bl), linker_retained=(kind != 'excised'),
                     n_boxes=(len(bx) if bx is not None else -1),
                     kh_boxed=kh_restrained(s, bl, bx),
                     weld_pairs=npair, weld_k=k,
                     weld_controlled=(r['weld_controlled'] == 'yes'),
                     n_reps=r['n_reps_ge_1us'], median_ns=r['median_ns'],
                     units=' '.join(R.SETS[s]['units'])))
df = pd.DataFrame(rows)
out = os.path.join(BASE, 'f4_analysis/f1_construct_inventory.csv')
df.to_csv(out, index=False)
pd.set_option('display.width', 200)
print(df[['set', 'kind', 'fl_start', 'fl_end', 'n_boxes', 'kh_boxed',
          'weld_pairs', 'weld_k', 'weld_controlled', 'n_reps']].to_string(index=False))
print('\nlinker-excised sets among the qualifiers:',
      int((~df['linker_retained']).sum()))
print('wrote', out)

# repair the n_boxes column in the AF2-match CSV: the flow-style domains.yaml
# files do not match a line-prefix count, so that script wrote 0 for three sets
p2 = os.path.join(BASE, 'f4_analysis/f1_af2_match.csv')
if os.path.exists(p2):
    a = pd.read_csv(p2)
    a['n_boxes'] = a['set'].map(lambda s: len(boxes(s) or []))
    a.to_csv(p2, index=False)
    print('\nrepaired n_boxes in f1_af2_match.csv:')
    print(a.groupby('set')['n_boxes'].first().to_string())
