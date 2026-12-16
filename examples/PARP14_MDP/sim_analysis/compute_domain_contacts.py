#!/usr/bin/env python
"""Domain-domain contact map for one simulation set.

Project convention, not re-invented here:
  * bead level, 10 A between residue centres (1 bead = 1 residue in CALVADOS)
  * sequence separation > 20 residues excluded as own-fold
  * minimum-image distances, so a chain straddling the periodic boundary is
    not scored as two distant halves
  * domain spans read from sim_registry.DOMAIN_UNITS, never a local copy
  * the first EQ_NS of every replicate is discarded
  * the replicate is the unit of replication: per-replicate fractions are
    written alongside the pooled value

The cache this replaces (f4a_domain_contact_map.csv, 2026-12-02) had no
generating script in the repository, so its set and settings could not be
checked. This script records both in its output.

Usage:  compute_domain_contacts.py <set_name> [stride_frames]
"""
import os
import sys
import glob
import json
import warnings

import numpy as np
import pandas as pd
import yaml

warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.lib.distances import self_capped_distance

BASE = '/home/sbali/CALVADOS/examples/PARP14_MDP'
OUT = os.path.join(BASE, 'f4_analysis')
sys.path.insert(0, BASE)
import sim_registry as R  # noqa: E402

#: unit key -> the label the figures print. The design system maps these to
#: colours and to N->C order; it does not supply the printed spelling.
DISPLAY = {'rrm1': 'RRM1', 'rrm2': 'RRM2', 'rrm3': 'RRM3',
           'kh1-kh6': 'KH1-KH6', 'kh7a': 'KH7a', 'md1': 'MD1', 'md2': 'MD2',
           'md3': 'MD3', 'khb-kh8': 'KHb-KH8', 'wwe': 'WWE', 'art': 'ART'}

CUTOFF_A = 10.0     # bead-bead contact, Angstrom
SEQ_SEP = 20        # residues; pairs closer than this in sequence are own-fold
EQ_NS = 20.0        # discarded from the head of every replicate


def production_dcd(d):
    """The production trajectory, never the backup_*.dcd restart fragment."""
    c = [x for x in sorted(glob.glob(os.path.join(d, '*.dcd')))
         if not os.path.basename(x).startswith('backup')]
    return c[0] if c else None


def main():
    setname = sys.argv[1]
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 50

    units = R.SETS[setname]['units']
    # Construct-local residue -> full-length residue, from the registry's own
    # mapper. Hand-rolling this by concatenating unit lengths is wrong for the
    # _full sets, which RETAIN the inter-domain linkers: it shifted every
    # domain downstream of MD2 by 13 residues and made the bead count come out
    # 1788 instead of 1801.
    c2f = R.build_construct_to_fl_map(units, setname)
    names = list(units)
    print('set %s | %d units' % (setname, len(units)))

    runs = [d for d in sorted(glob.glob(os.path.join(BASE, setname, '*')))
            if os.path.isdir(d) and production_dcd(d)]
    print('%d replicates' % len(runs))

    npair = len(names)
    per_rep = {}            # (i,j) -> list of per-replicate fractions
    per_rep_beads = {}
    meta = []

    for rd in runs:
        cfg = yaml.safe_load(open(os.path.join(rd, 'config.yaml')))
        nsf = cfg['wfreq'] * float(cfg.get('dt', 0.01)) / 1000.0
        u = mda.Universe(os.path.join(rd, 'top.pdb'), production_dcd(rd))
        nres = u.atoms.n_atoms
        # bead -> domain index, via FL numbering. Linker beads stay at -1 and
        # take no part in any domain pair.
        dom = np.full(nres, -1, int)
        for k in range(nres):
            fl = c2f(k + 1)
            if fl is None:
                continue
            for di, un in enumerate(names):
                lo, hi = R.DOMAIN_UNITS[un]
                if lo <= fl <= hi:
                    dom[k] = di
                    break
        resid = np.arange(nres)
        assigned = int((dom >= 0).sum())
        print('  %-24s %d beads, %d in a domain, %d linker'
              % (os.path.basename(rd), nres, assigned, nres - assigned))

        skip = int(round(EQ_NS / nsf))
        frames = range(skip, len(u.trajectory), stride)
        hits = np.zeros((npair, npair))
        beads = np.zeros((npair, npair))
        nfr = 0
        for fi in frames:
            ts = u.trajectory[fi]
            pairs = self_capped_distance(ts.positions, max_cutoff=CUTOFF_A,
                                         box=ts.dimensions, return_distances=False)
            if not len(pairs):
                nfr += 1
                continue
            a, b = pairs[:, 0], pairs[:, 1]
            keep = np.abs(resid[a] - resid[b]) > SEQ_SEP
            a, b = a[keep], b[keep]
            da, db = dom[a], dom[b]
            keep = da != db
            da, db = da[keep], db[keep]
            if len(da):
                cnt = np.zeros((npair, npair))
                np.add.at(cnt, (da, db), 1.0)
                cnt = cnt + cnt.T
                beads += cnt
                hits += (cnt > 0)
            nfr += 1
        hits /= max(nfr, 1)
        beads /= max(nfr, 1)
        for i in range(npair):
            for j in range(i + 1, npair):
                per_rep.setdefault((i, j), []).append(hits[i, j])
                per_rep_beads.setdefault((i, j), []).append(beads[i, j])
        meta.append(dict(run=os.path.basename(rd), n_frames_used=nfr,
                         ns_per_frame=nsf, length_ns=len(u.trajectory) * nsf))
        print('  %-24s %5d frames used (stride %d, %.1f ns discarded)'
              % (os.path.basename(rd), nfr, stride, EQ_NS))

    rows = []
    for (i, j), vals in sorted(per_rep.items()):
        v = np.asarray(vals, float)
        bv = np.asarray(per_rep_beads[(i, j)], float)
        gap = R.DOMAIN_UNITS[names[j]][0] - R.DOMAIN_UNITS[names[i]][1] - 1
        rows.append(dict(
            domain_i=DISPLAY.get(names[i], names[i]),
            domain_j=DISPLAY.get(names[j], names[j]),
            seq_gap_residues=int(max(gap, 0)),
            frac_frames_in_contact=round(float(v.mean()), 4),
            frac_sd=round(float(v.std(ddof=1)) if len(v) > 1 else np.nan, 4),
            frac_min=round(float(v.min()), 4), frac_max=round(float(v.max()), 4),
            n_rep=len(v),
            mean_contacting_bead_pairs=round(float(bv.mean()), 3),
            per_rep=';'.join('%.4f' % x for x in v)))
    df = pd.DataFrame(rows)
    if not len(df):
        sys.exit('no contact rows produced - refusing to overwrite the cache')
    out = os.path.join(OUT, 'f4a_domain_contact_map.csv')
    tmp = out + '.tmp'
    df.to_csv(tmp, index=False)
    os.replace(tmp, out)
    prov = dict(set=setname, cutoff_A=CUTOFF_A, seq_sep_excluded=SEQ_SEP,
                equilibration_discarded_ns=EQ_NS, stride_frames=stride,
                replicates=meta, generated='compute_domain_contacts.py')
    with open(os.path.join(OUT, 'f4a_domain_contact_map.provenance.json'), 'w') as f:
        json.dump(prov, f, indent=2)
    print('\nwrote %s  (%d pairs)' % (out, len(df)))
    print(df.sort_values('frac_frames_in_contact', ascending=False)
          .head(12)[['domain_i', 'domain_j', 'seq_gap_residues',
                     'frac_frames_in_contact', 'frac_sd', 'n_rep']]
          .to_string(index=False))


if __name__ == '__main__':
    main()
