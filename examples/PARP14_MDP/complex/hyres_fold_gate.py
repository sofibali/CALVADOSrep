#!/usr/bin/env python3
"""Fold-retention gate for HyRes runs. Run this BEFORE interpreting anything.

Every unrestrained HyRes run in this tree fails: median per-block Ca RMSD
18-21 A, Rg x1.7-1.8. The restrained ones pass: `matched` at 0.79 A median,
`ternary` at 0.99 A worst block. A structural claim backed by a frame whose
domains have come apart is not a claim about a structure, so the state pickers
downstream take their eligible frames from this script's mask, not from the
trajectory directly.

The note that said to "always run hyres_fold_gate.py first" referred to a file
that did not exist. This is it.

Per restrained block, per frame: Ca RMSD to the starting conformer after
superposing THAT BLOCK alone (fold retention, not global drift), and Rg/Rg0.

Writes
  <out>/hyres_gates.csv       one row per (run, replicate, block)
  <out>/<run>_<rep>_mask.npz  per-frame boolean: all blocks under the cutoff

Usage
  python hyres_fold_gate.py --run ternary
  python hyres_fold_gate.py --run matched --stride 10
"""
import sys, warnings
from pathlib import Path
from argparse import ArgumentParser
import numpy as np, pandas as pd, yaml
import MDAnalysis as mda
warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
HY = HERE / 'hyres' / 'runs'
OUT = HERE / 'analysis' / 'hyres'
OUT.mkdir(parents=True, exist_ok=True)
DOMAINS = HERE / 'binding/ternary_docked/input/domains.yaml'

# Chain order is the PSF segment order, and it is NOT alphabetical -- read it
# from the run rather than assuming.
LAYOUT = {'ternary': [('parp14', 1801), ('parp9', 854), ('dtx3l', 740)],
          'matched': [('parp9', 854), ('dtx3l', 740)],
          'hy_fl_noweld': [('parp14', 1801)],
          'hy_fl_weld': [('parp14', 1801)]}

# The recorded "0.79 A fold retention" / "0.99 A worst block" figures are
# MEDIANS, not worst-case bounds. Measured here on `matched`: median over all
# blocks and frames 0.78 A (reproducing the record), but the worst single block
# reaches 3.1-7.3 A, so an all-blocks-under-1.0-A rule passes 0.4% of frames.
#
# The offenders are small and known: parp9 60-96 (37 res) and parp9 516-539
# (24 res) are the two halves of PARP9's split KH1, which is held by CROSS-block
# restraints, not within-block ones. Blocks of 130-183 residues all sit under
# 1.4 A. RMSD at fixed restraint strength scales with block size, so one flat
# cutoff across 24- and 183-residue blocks measures block size, not fold loss.
PASS_MEDIAN_A = 1.0     # median over blocks, the statistic the record quotes
PASS_CORE_A = 2.0       # every block >= CORE_MIN_RES residues
CORE_MIN_RES = 50


def kabsch_rmsd(P, Q):
    """RMSD after optimal superposition of P onto Q (both (n,3), Angstrom)."""
    p = P - P.mean(0)
    q = Q - Q.mean(0)
    V, S, W = np.linalg.svd(p.T @ q)
    if (np.linalg.det(V) * np.linalg.det(W)) < 0.0:
        S = S.copy(); S[-1] = -S[-1]
        V = V.copy(); V[:, -1] = -V[:, -1]
    r = V @ W
    diff = (p @ r) - q
    return float(np.sqrt((diff ** 2).sum() / len(p)))


def rg(P):
    c = P.mean(0)
    return float(np.sqrt(((P - c) ** 2).sum(1).mean()))


def blocks_for(run):
    """(chain, lo, hi, global_ca_index_slice) for every restrained block."""
    dom = yaml.safe_load(open(DOMAINS))
    out, off = [], 0
    for chain, n in LAYOUT[run]:
        for lo, hi in dom[chain]:
            out.append((chain, lo, hi, off + lo - 1, off + hi))
        off += n
    return out, off


def reps_for(run):
    d = HY / run
    pats = {'matched': ('docked_rep*', 'separated_rep*'),
            'ternary': ('docked_rep*',)}.get(run, ('rep*',))
    reps = []
    for p in pats:
        reps += sorted(d.glob(p))
    # A replicate that NaN'd is excluded, not reseeded and quietly pooled.
    return [r for r in reps if 'nan' not in r.name and (r / 'system.dcd').exists()]


def main():
    ap = ArgumentParser()
    ap.add_argument('--run', default='ternary', choices=list(LAYOUT))
    ap.add_argument('--stride', type=int, default=20)
    ap.add_argument('--median-cut', type=float, default=PASS_MEDIAN_A)
    ap.add_argument('--core-cut', type=float, default=PASS_CORE_A)
    a = ap.parse_args()

    blks, ntot = blocks_for(a.run)
    rows = []
    for rep in reps_for(a.run):
        u = mda.Universe(str(rep / 'start.pdb'), str(rep / 'system.dcd'))
        # HyRes carries ~6 beads per residue. Selecting 'all' here would compare
        # side-chain beads as if they were Ca and the gate would be meaningless.
        ca = u.select_atoms('name CA')
        if len(ca) != ntot:
            print(f'  {rep.name}: {len(ca)} CA, expected {ntot} -- skipped')
            continue
        u.trajectory[0]
        ref = ca.positions.copy()
        per_block, nfr = {k: [] for k in range(len(blks))}, 0
        for ts in u.trajectory[::a.stride]:
            P = ca.positions
            nfr += 1
            for bi, (_, _, _, i0, i1) in enumerate(blks):
                per_block[bi].append(kabsch_rmsd(P[i0:i1], ref[i0:i1]))
        M = np.array([per_block[bi] for bi in range(len(blks))])   # (nblocks, nframes)
        core = np.array([(hi - lo + 1) >= CORE_MIN_RES for _, lo, hi, _, _ in blks])
        mask = (np.median(M, axis=0) <= a.median_cut) & \
               (M[core] <= a.core_cut).all(axis=0)
        np.savez(OUT / f'{a.run}_{rep.name}_mask.npz', mask=mask,
                 stride=a.stride, rmsd=M.astype(np.float32))
        for bi, (chain, lo, hi, i0, i1) in enumerate(blks):
            v = M[bi]
            rows.append(dict(run=a.run, rep=rep.name, chain=chain, block=f'{lo}-{hi}',
                             n_res=hi - lo + 1, nframes=nfr,
                             median_A=round(float(np.median(v)), 3),
                             p95_A=round(float(np.percentile(v, 95)), 3),
                             max_A=round(float(v.max()), 3),
                             rg_ratio=round(rg(ca.positions[i0:i1]) / rg(ref[i0:i1]), 3)))
        core = np.array([(hi - lo + 1) >= CORE_MIN_RES for _, lo, hi, _, _ in blks])
        print(f'  {rep.name}: {nfr} frames | median {np.median(M):.2f} A | '
              f'worst block {M.max():.2f} A | worst core block {M[core].max():.2f} A | '
              f'eligible {100*mask.mean():.1f}%')
    df = pd.DataFrame(rows)
    p = OUT / 'hyres_gates.csv'
    df.to_csv(p, mode='a', header=not p.exists(), index=False)
    if len(df):
        print(f'\nGATE: median over blocks <= {a.median_cut} A, every block '
              f'>= {CORE_MIN_RES} res <= {a.core_cut} A')
        for rep, g in df.groupby('rep'):
            med = float(g.median_A.median())
            cw = float(g[g.n_res >= CORE_MIN_RES].p95_A.max())
            ok = med <= a.median_cut and cw <= a.core_cut
            print(f'  {rep:28s} median {med:5.2f} A  core p95 {cw:5.2f} A  '
                  f'{"PASS" if ok else "FAIL"}')
    print('wrote', p)


if __name__ == '__main__':
    main()
