#!/usr/bin/env python
"""Do the observed DSS crosslinks fall inside the model's reachable set?

Observed links: ~/XLMSprocessing/results/xl/filtered_DSS_Konly_q5class_rep2_
score5_noflag.tsv, type crosslink-self, DSS, K-only, 5% FDR within residue
class, 2 of 3 replicates, score >= 5, flagged links hidden.

Model: fl_full_go at the project standard, 5 x 1000 ns, 20 ns equilibration
discarded per campaign policy. DSS ceiling 3.0 nm CA-CA, the same constant the
accessibility analysis uses. Minimum sequence separation 9, derived as
ceil(3.0 / 0.38) + 1: below that an extended CG chain cannot exceed the
ceiling, so such a pair is satisfied by connectivity rather than structure.

Env: miniconda3/envs/CALVADOS.
"""
import os, sys, glob, csv
import numpy as np
BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
sys.path.insert(0, BASE); sys.path.insert(0, os.path.join(BASE, 'sim_analysis'))
import sim_registry as R
import traj_std as T
import MDAnalysis as mda

SET = 'fl_full_go'
CEIL = 3.0
MIN_SEP = 9
TARGET = 2000

OBS = [  # (fl_i, fl_j, construct, dom_i, dom_j)
    (1516, 1522, 'P14-15', 'KHb-KH8', 'KHb-KH8'),
    (1522, 1663, 'P14-15', 'KHb-KH8', 'ART'),
    (828,  854,  'P14-7',  'MD1',     'MD1'),
    (1198, 1203, 'P14-7',  'linker',  'linker'),
    (1203, 1364, 'P14-7',  'linker',  'MD3'),
    (1282, 1320, 'P14-7',  'MD3',     'MD3'),
    (1282, 1321, 'P14-7',  'MD3',     'MD3'),
]

reps = sorted(d for d in glob.glob(os.path.join(BASE, SET, 'seed-*_sample-*'))
              if os.path.isdir(d))
print('%s: %d replicate dirs' % (SET, len(reps)))

counts = None      # frames within the ceiling, per Lys pair
total = 0
dsum = None
dmin = None
lys_res = None
obs_tracks = {k[:2]: [] for k in OBS}

for rd in reps:
    dcds = [p for p in sorted(glob.glob(os.path.join(rd, '*.dcd')))
            if not os.path.basename(p).startswith('backup')]
    pdb = os.path.join(rd, 'top.pdb')
    if not dcds or not os.path.isfile(pdb):
        print('  skip', os.path.basename(rd), '(no production dcd or top)')
        continue
    u = mda.Universe(pdb, dcds[0])
    ns_f = T.ns_per_frame(rd)
    skip = int(round(T.EQ_NS[T.family(rd)] / ns_f)) if ns_f else 2000
    step = max(1, (len(u.trajectory) - skip) // TARGET)
    sel = u.atoms
    idx = np.where(sel.resnames == 'LYS')[0]
    rid = sel.resids[idx]
    if lys_res is None:
        lys_res = rid.copy()
        n = len(idx)
        counts = np.zeros((n, n))
        dsum = np.zeros((n, n))
        dmin = np.full((n, n), np.inf)
        pos_of = {int(r): k for k, r in enumerate(rid)}
    nf = 0
    for ts in u.trajectory[skip::step]:
        p = sel.positions[idx] / 10.0
        d = np.linalg.norm(p[:, None, :] - p[None, :, :], axis=-1)
        counts += (d <= CEIL)
        dsum += d
        dmin = np.minimum(dmin, d)
        for i, j, *_ in OBS:
            if i in pos_of and j in pos_of:
                obs_tracks[(i, j)].append(d[pos_of[i], pos_of[j]])
        nf += 1
    total += nf
    print('  %-22s %5d frames (skip %d, step %d, %.3f ns/frame)'
          % (os.path.basename(rd), nf, skip, step, ns_f or -1))

print('total frames: %d; lysines: %d' % (total, len(lys_res)))
obs_set = {(i, j) for i, j, *_ in OBS}
out = os.path.join(BASE, 'f4_analysis', 'f2_1_xl_vs_model.csv')
rows = []
n = len(lys_res)
for a in range(n):
    for b in range(a + 1, n):
        ri, rj = int(lys_res[a]), int(lys_res[b])
        if abs(ri - rj) < MIN_SEP:
            continue
        rows.append(dict(res_i=ri, res_j=rj, sep=abs(rj - ri),
                         persistence=counts[a, b] / total,
                         mean_nm=dsum[a, b] / total,
                         min_nm=float(dmin[a, b]),
                         observed=int((ri, rj) in obs_set)))
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print('wrote %s (%d pairs)' % (out, len(rows)))

print('\nOBSERVED LINKS AGAINST THE MODEL (fl_full_go)')
print('  %-13s %-6s %-20s %8s %9s %9s' %
      ('pair (FL)', 'sep', 'domains', 'persist', 'mean nm', 'min nm'))
found = 0
for i, j, con, d1, d2 in OBS:
    m = [r for r in rows if (r['res_i'], r['res_j']) == (i, j)
         or (r['res_i'], r['res_j']) == (j, i)]
    if not m:
        print('  %-13s %-6s %-20s   NOT IN MODEL PAIR LIST (sep < %d)'
              % ('%d-%d' % (i, j), abs(j - i), '%s-%s' % (d1, d2), MIN_SEP))
        continue
    r = m[0]; found += 1
    print('  %-13s %-6d %-20s %8.3f %9.2f %9.2f'
          % ('%d-%d' % (i, j), r['sep'], '%s-%s' % (d1, d2),
             r['persistence'], r['mean_nm'], r['min_nm']))
bg = np.array([r['persistence'] for r in rows if not r['observed']])
ob = np.array([r['persistence'] for r in rows if r['observed']])
print('\n  observed links in the pair list: %d of %d' % (found, len(OBS)))
if ob.size:
    print('  persistence  observed  median %.3f  (n=%d)' % (np.median(ob), ob.size))
    print('  persistence  all other median %.3f  (n=%d)' % (np.median(bg), bg.size))
    print('  observed links above the 90th percentile of all pairs: %d of %d'
          % (int((ob > np.percentile(bg, 90)).sum()), ob.size))
