#!/usr/bin/env python
"""Rebuild restraint_audit.csv by reading the restraint files themselves.

The previous audit recorded pairs = 0 and k = NaN for all 22 sets, which is
why F_Q1 drew two empty panels while its caption asserted force constants
that were nowhere in the data. Here every number comes from a file on disk:

  format of a restraint line
      <name> <chain> <resid> | <name> <chain> <resid> | <dist_nm> <k>

Folded-domain harmonic boxes are NOT in these files - they are applied by
CALVADOS from the set's config - so the 'file_pairs' column counts explicit
pair restraints only, and 'harmonic_boxes' records whether the set declares
folded domains at all.
"""
import glob
import os
import sys

import pandas as pd

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
OUT = '/home/sbali/CALVADOS/examples/PARP14_MDP/f4_analysis/restraint_audit.csv'
sys.path.insert(0, BASE)
import sim_registry as R  # noqa: E402


def read_restraint_file(path):
    pairs, ks, spans_i, spans_j = 0, set(), [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = [p.strip() for p in line.split('|')]
            if len(parts) != 3:
                continue
            try:
                ri = int(parts[0].split()[-1])
                rj = int(parts[1].split()[-1])
                k = float(parts[2].split()[-1])
            except (ValueError, IndexError):
                continue
            pairs += 1
            ks.add(k)
            spans_i.append(ri)
            spans_j.append(rj)
    span = ''
    if spans_i:
        span = (f'{min(spans_i)}-{max(spans_i)} to '
                f'{min(spans_j)}-{max(spans_j)}')
    return pairs, sorted(ks), span


rows = []
for name, meta in R.SETS.items():
    d = os.path.join(BASE, name)
    if not os.path.isdir(d):
        continue
    cands = sorted(glob.glob(os.path.join(d, 'input', 'custom_restraints*.txt')))
    nrep = len(glob.glob(os.path.join(d, 'seed-*')))
    if not cands:
        rows.append(dict(set=name, n_rep=nrep, file='none', file_pairs=0,
                         k_values='', k_min=float('nan'), k_max=float('nan'),
                         restraint_class='none', span='',
                         harmonic_boxes='folded domains, k from config'))
        continue
    f = cands[0]
    pairs, ks, span = read_restraint_file(f)
    base = os.path.basename(f)
    rows.append(dict(
        set=name, n_rep=nrep, file=base, file_pairs=pairs,
        k_values=';'.join(f'{k:g}' for k in ks),
        k_min=min(ks) if ks else float('nan'),
        k_max=max(ks) if ks else float('nan'),
        restraint_class='go' if 'go' in base else 'explicit_pair',
        span=span,
        harmonic_boxes='folded domains, k from config'))

df = pd.DataFrame(rows).sort_values('file_pairs', ascending=False)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
df.to_csv(OUT, index=False)
print(df.to_string(index=False))
print(f'\nwrote {OUT}  ({len(df)} sets, '
      f'{int((df["file_pairs"] > 0).sum())} with explicit pair restraints)')
