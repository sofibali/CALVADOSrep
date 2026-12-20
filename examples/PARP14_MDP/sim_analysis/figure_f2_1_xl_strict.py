#!/usr/bin/env python
"""The enrichment test again, with the restraint-driven links removed.

Three of the five scorable links sit inside a single folded domain, which
carries k_harmonic = 700 in this model. Their persistence of 1.000 is very
largely imposed rather than predicted, so an enrichment statistic that
includes them measures the restraint scheme, not agreement with the data.
This repeats the test on the links that cross a domain boundary, against a
background of pairs that also cross one.
"""
import os
import numpy as np, pandas as pd
BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
import sys
sys.path.insert(0, BASE)
import sim_registry as R
d = pd.read_csv(os.path.join(BASE, 'f4_analysis/f2_1_xl_vs_model.csv'))

U = R.DOMAIN_UNITS
def unit(r):
    for u, (lo, hi) in U.items():
        if lo <= r <= hi:
            return u
    return 'linker'

d['u_i'] = d['res_i'].map(unit)
d['u_j'] = d['res_j'].map(unit)
d['crosses'] = (d['u_i'] != d['u_j']).astype(int)
d.to_csv(os.path.join(BASE, 'f4_analysis/f2_1_xl_vs_model.csv'), index=False)

pool = d[d['construct'].notna() & (d['crosses'] == 1)]
obs = pool[pool['is_obs'] == 1]
bg = pool[pool['is_obs'] == 0]
print('boundary-crossing pairs in the observable pool: %d' % len(pool))
print('  observed as crosslinks: %d  ->  %s' % (
    len(obs), ', '.join('%d-%d (%.3f)' % (r.res_i, r.res_j, r.persistence)
                        for r in obs.itertuples())))
print()
print('persistence, boundary-crossing only')
print('  observed      mean %.3f' % obs['persistence'].mean())
print('  not observed  mean %.3f  median %.3f  90th pct %.3f'
      % (bg['persistence'].mean(), bg['persistence'].median(),
         bg['persistence'].quantile(0.90)))

rng = np.random.default_rng(23)
P = pool['persistence'].values
k = len(obs)
stat = obs['persistence'].mean()
draws = np.array([rng.choice(P, k, replace=False).mean() for _ in range(200000)])
p = float((draws >= stat).mean())
print()
print('permutation, 200,000 draws of %d from %d boundary-crossing pairs' % (k, len(pool)))
print('  observed mean %.3f   random mean %.3f' % (stat, draws.mean()))
print('  one-sided p = %.4f' % p)
pct = 100 * (P < obs['persistence'].min()).mean()
print('  the weaker of the two sits above %.0f%% of boundary-crossing pairs' % pct)
print()
print('VERDICT')
if p < 0.05:
    print('  enrichment survives removing the intra-domain links')
else:
    print('  with n = %d the test has almost no power: the two informative' % k)
    print('  links are consistent with the model but do not on their own')
    print('  demonstrate agreement. Report the direction, not a p-value.')
