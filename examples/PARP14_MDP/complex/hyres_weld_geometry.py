#!/usr/bin/env python3
"""KH7a-KHb weld geometry in HyRes: does the interface hold, and when?

The 111 cross-block pairs at k=350 in the ternary restraint network are the
PARP14 KH7a-KHb weld (residues 739-776 <-> 1427-1453), ported from CALVADOS.
The ternary therefore measures a RESTRAINED weld -- it is the arm B reference,
not a test. The test is arm A (hy_fl_noweld), where the same pairs are present
in the geometry but absent from the restraints.

Reports per replicate:
  mean |d - r0| over the pairs          (how far the interface sits from its target)
  contact fraction                       (any welded pair within CONTACT_A)
  onset: contact fraction in the first vs last fifth of the run

The onset column is the F5E check. A high contact fraction that decays
monotonically from frame 0 is the starting pose relaxing, not an interface --
that is how the "MD3 occlusion" turned into a negative, and it is the thing to
look at before anything else.

Usage: python hyres_weld_geometry.py --run ternary [--run hy_fl_noweld ...]
"""
import warnings
from pathlib import Path
from argparse import ArgumentParser
import numpy as np, pandas as pd
import MDAnalysis as mda
warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
HY = HERE / 'hyres' / 'runs'
OUT = HERE / 'analysis' / 'hyres'
OUT.mkdir(parents=True, exist_ok=True)
REF_RESTR = HY / 'ternary' / 'domain_restraints.txt'
N_P14 = 11258
CONTACT_A = 10.0      # the campaign bead-contact criterion


def weld_pairs():
    """The k=350 cross-block pairs that lie inside PARP14, as CA indices."""
    import collections
    rows = []
    for l in open(REF_RESTR):
        if l.startswith('#') or not l.strip():
            continue
        a, b, r0, k = l.split()
        if float(k) == 350.0 and int(a) < N_P14 and int(b) < N_P14:
            rows.append((int(a), int(b), float(r0)))
    return rows


def ca_resids(pdb):
    out = []
    for l in open(pdb):
        if l.startswith('ATOM') and l[12:16].strip() == 'CA':
            out.append(int(l[22:26]))
    return np.array(out)


def main():
    ap = ArgumentParser()
    ap.add_argument('--run', action='append', required=True)
    ap.add_argument('--stride', type=int, default=40)
    a = ap.parse_args()
    pairs = weld_pairs()
    print(f'{len(pairs)} welded pairs inside PARP14')
    # bead index -> residue, from the prep conformer, then residue -> CA index
    prep = HY / 'prep_ternary' / 'parp14_hyres.pdb'
    res_of_bead = []
    for l in open(prep):
        if l.startswith('ATOM'):
            res_of_bead.append(int(l[22:26]))
    res_of_bead = np.array(res_of_bead)
    ra = np.array([res_of_bead[i] for i, _, _ in pairs])
    rb = np.array([res_of_bead[j] for _, j, _ in pairs])
    r0 = np.array([x for _, _, x in pairs])
    print(f'  i residues {ra.min()}-{ra.max()}, j residues {rb.min()}-{rb.max()}')

    rows = []
    for run in a.run:
        for rep in sorted((HY / run).glob('*rep*')):
            dcd = rep / 'system.dcd'
            if not dcd.exists() or 'nan' in rep.name:
                continue
            u = mda.Universe(str(rep / 'start.pdb'), str(dcd))
            ca = u.select_atoms('name CA')
            resid = ca.resids
            # PARP14 is first, so its residues are the first 1801 CA entries
            ia = ra - 1
            ib = rb - 1
            if ia.max() >= len(ca) or ib.max() >= len(ca):
                print(f'  {run}/{rep.name}: index out of range, skipped'); continue
            d, t = [], []
            for k, ts in enumerate(u.trajectory[::a.stride]):
                P = ca.positions
                dd = np.linalg.norm(P[ia] - P[ib], axis=1) / 10.0   # nm
                d.append(dd); t.append(k * a.stride)
            D = np.array(d)
            dev = np.abs(D - r0[None, :]).mean(1)
            cf = (D.min(1) * 10.0 <= CONTACT_A).astype(float)
            n5 = max(1, len(cf) // 5)
            rows.append(dict(run=run, rep=rep.name, nframes=len(cf),
                             mean_dev_nm=round(float(dev.mean()), 4),
                             min_pair_nm=round(float(D.min()), 3),
                             contact_frac=round(float(cf.mean()), 3),
                             first_fifth=round(float(cf[:n5].mean()), 3),
                             last_fifth=round(float(cf[-n5:].mean()), 3)))
            print(f'  {run}/{rep.name}: dev {dev.mean():.3f} nm, contact '
                  f'{cf.mean():.3f} (first {cf[:n5].mean():.2f} -> last {cf[-n5:].mean():.2f})')
    df = pd.DataFrame(rows)
    p = OUT / 'hyres_weld_geometry.csv'
    df.to_csv(p, mode='a', header=not p.exists(), index=False)
    print('wrote', p)


if __name__ == '__main__':
    main()
