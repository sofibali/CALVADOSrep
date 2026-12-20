#!/usr/bin/env python
"""Enrichment of the observed DSS links among the pairs that were OBSERVABLE.

Comparing the observed links against all 12,923 model pairs is not a fair
test: most of those pairs span residues that are not present together in
either construct, so they could never have been detected whatever the
structure did. The denominator here is restricted to Lys pairs with both ends
inside one construct's span, taken as the extremes of the lysines actually
localized in that construct (conservative: the real construct is at least
this long).
"""
import os, sys
import numpy as np, pandas as pd
BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
d = pd.read_csv(os.path.join(BASE, 'f4_analysis/f2_1_xl_vs_model.csv'))

SPAN = {'P14-7': (828, 1365), 'P14-15': (1516, 1704)}
OBS = {(828, 854): 'P14-7', (1203, 1364): 'P14-7', (1282, 1320): 'P14-7',
       (1282, 1321): 'P14-7', (1522, 1663): 'P14-15'}

def inside(r):
    for c, (lo, hi) in SPAN.items():
        if lo <= r['res_i'] <= hi and lo <= r['res_j'] <= hi:
            return c
    return None

d['construct'] = d.apply(inside, axis=1)
obs_mask = d.apply(lambda r: (r['res_i'], r['res_j']) in OBS, axis=1)
d['is_obs'] = obs_mask.astype(int)
d.to_csv(os.path.join(BASE, 'f4_analysis/f2_1_xl_vs_model.csv'), index=False)

pool = d[d['construct'].notna()]
obs = pool[pool['is_obs'] == 1]
bg = pool[pool['is_obs'] == 0]
print('observable pool: %d Lys pairs (both ends in one construct, sep >= 9)'
      % len(pool))
print('  of which observed as crosslinks: %d' % len(obs))
print()
print('persistence (fraction of frames within the 3.0 nm DSS ceiling)')
print('  observed      median %.3f   min %.3f   max %.3f'
      % (obs['persistence'].median(), obs['persistence'].min(),
         obs['persistence'].max()))
print('  not observed  median %.3f   90th pct %.3f   99th pct %.3f'
      % (bg['persistence'].median(), bg['persistence'].quantile(0.90),
         bg['persistence'].quantile(0.99)))

thr = obs['persistence'].min()
n_ge = int((pool['persistence'] >= thr).sum())
print()
print('every observed link has persistence >= %.3f' % thr)
print('  pairs in the observable pool that clear that bar: %d of %d (%.1f%%)'
      % (n_ge, len(pool), 100 * n_ge / len(pool)))

# exact one-sided permutation: are the 5 observed links higher-persistence
# than 5 pairs drawn at random from the observable pool?
rng = np.random.default_rng(11)
P = pool['persistence'].values
k = len(obs)
stat = obs['persistence'].mean()
draws = np.array([rng.choice(P, k, replace=False).mean() for _ in range(200000)])
p = float((draws >= stat).mean())
print()
print('permutation, 200,000 draws of %d pairs from the observable pool:' % k)
print('  observed mean persistence  %.3f' % stat)
print('  random    mean persistence %.3f (95%% of draws below %.3f)'
      % (draws.mean(), np.percentile(draws, 95)))
print('  one-sided p = %.6f' % max(p, 1 / 200000))

print()
print('WHICH LINKS ACTUALLY CARRY STRUCTURAL INFORMATION')
for _, r in obs.sort_values('sep').iterrows():
    intra = r['sep'] <= 60
    print('  %5d-%-5d sep %3d  persist %.3f  mean %.2f nm   %s'
          % (r['res_i'], r['res_j'], r['sep'], r['persistence'], r['mean_nm'],
             'intra-domain: inside a harmonically restrained fold, so a high '
             'value is partly guaranteed by the restraint'
             if intra else 'spans a domain boundary: informative'))
