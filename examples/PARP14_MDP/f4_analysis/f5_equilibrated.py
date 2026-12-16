#!/usr/bin/env python
"""F5E measured after the docked starting pose has relaxed.

md3_onset.csv shows the MD3-occluding configuration is present at t = 0 in
every replicate that has it, and decays to zero by 100-350 ns. That makes it a
property of the AF3 docked seed, not a sampled binding mode: the pooled F5E
"signal" is the initial condition draining away.

This re-measures the same quantity discarding the first SKIP_NS, across all 20
ternary_docked replicates, and reports it per replicate so the result can be
read the way complex/RESULTS.md requires.

If occlusion is ~0 everywhere after equilibration, F5E is a clean negative:
in the ternary ensemble the partners do not cover any PARP14 active site.
"""
import os, sys, glob, csv, collections
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

P = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
C = os.path.join(P, 'complex', 'binding')
OUT = os.path.expanduser('~/parp14_f4_analysis')
PROBE, MAXD, NRAYS, SEQ_SEP, BOUND = 0.5, 3.0, 200, 10, 1.0
NS_PER_FRAME = 0.05
SKIP_NS = float(os.environ.get('SKIP_NS', '350'))
TARGET = int(os.environ.get('TARGET_FRAMES', '200'))
SYS = os.environ.get('SYS', 'ternary_docked')
N_P14 = 1801

sys.path.insert(0, P)
import sim_registry as reg


def fib(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def saa(com, blk, rays):
    if len(blk) == 0:
        return 1.0
    v = blk - com
    pr = rays @ v.T
    ah = (pr > 0) & (pr < MAXD)
    pp = np.sum(v ** 2, axis=1)[None, :] - pr ** 2
    return 1.0 - np.any(ah & (pp < PROBE ** 2), axis=1).mean()


def main():
    rays = fib(NRAYS)
    sites = {s: np.array(sorted(set(reg.ACTIVE_SITES_FL[s]['pocket'])), dtype=int)
             for s in reg.SITE_NAMES}
    near = {}
    rows = []
    agg = collections.defaultdict(list)
    nb_tot = collections.Counter()
    print(f'discarding first {SKIP_NS:.0f} ns of each 500 ns replicate\n')
    print(f'{"rep":8s} {"bound frames":>13s} {"bound%":>7s}   ' +
          '  '.join(f'{s:>6s}' for s in reg.SITE_NAMES))
    for rdir in sorted(glob.glob(os.path.join(C, SYS, 'rep-*'))):
        top = os.path.join(rdir, 'checkpoint.pdb')
        dcds = [f for f in glob.glob(os.path.join(rdir, '*.dcd'))
                if 'backup' not in os.path.basename(f)]
        if not (os.path.exists(top) and dcds):
            continue
        u = mda.Universe(top, dcds[0])
        n = u.atoms.n_atoms
        if not near:
            for s, pk in sites.items():
                m = np.zeros(n, dtype=bool)
                for r in pk:
                    m[max(0, r - 1 - SEQ_SEP): r + SEQ_SEP] = True
                near[s] = m
        start = int(SKIP_NS / NS_PER_FRAME)
        ntot = len(u.trajectory)
        if start >= ntot:
            print(f'{os.path.basename(rdir):8s} shorter than skip'); continue
        stride = max(1, (ntot - start) // TARGET)
        p14, partner = np.arange(N_P14), np.arange(N_P14, n)
        acc = {s: [] for s in sites}
        nb = 0
        for ts in u.trajectory[start::stride]:
            pos = u.atoms.positions / 10.0
            if distance_array(pos[p14], pos[partner]).min() >= BOUND:
                continue
            nb += 1
            for s, pk in sites.items():
                com = pos[pk - 1].mean(axis=0)
                acc[s].append(saa(com, pos[p14][~near[s][p14]], rays)
                              - saa(com, pos[~near[s]], rays))
        rep = os.path.basename(rdir)
        if nb == 0:
            print(f'{rep:8s} {0:13d} {0:6.0%}   ' + '  '.join('   —  ' for _ in sites))
            rows.append(dict(rep=rep, n_bound=0, **{f'occl_{s}': '' for s in reg.SITE_NAMES}))
            continue
        line = f'{rep:8s} {nb:13d} {nb/ (len(range(start, ntot, stride))):6.0%}   '
        row = dict(rep=rep, n_bound=nb)
        for s in reg.SITE_NAMES:
            v = float(np.mean(acc[s])); agg[s].append(v); row[f'occl_{s}'] = round(v, 4)
            line += f'{v:6.3f}  '
        nb_tot[rep] = nb
        print(line)
        rows.append(row)

    print(f'\n=== {SYS}, after {SKIP_NS:.0f} ns equilibration ===')
    print(f'{"site":6s} {"R":>3s} {"mean":>8s} {"median":>8s} {"max":>8s} {"reps>0.05":>11s}')
    for s in reg.SITE_NAMES:
        v = np.array(agg[s])
        if v.size == 0:
            continue
        print(f'{s:6s} {v.size:3d} {v.mean():8.3f} {np.median(v):8.3f} {v.max():8.3f} '
              f'{int((v>0.05).sum()):6d}/{v.size:<4d}')
    p = os.path.join(OUT, f'f5_equilibrated_{SYS}.csv')
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f'\nwrote {p}')


if __name__ == '__main__':
    main()
