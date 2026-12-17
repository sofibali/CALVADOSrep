#!/usr/bin/env python
"""Zero-simulation comparison of the three finished full-length PARP14 setups.

Covers features 3-6 of FL_COMPARISON_PLAN.md section 6, which are the ones that
do NOT depend on the f_open normalisation and are therefore valid across setups
whose harmonic boxes differ:

  3  Rg and end-to-end distance            (global dimension)
  4  KH-region Rg                          (THE GATE: does restraining KH do anything?)
  5  KH7a-MD1 contact frequency            (the mechanism behind the -0.101 step)
  6  weld geometry, 141 pairs vs d0        (separates no-weld / k=15 / k=350)

The three arms, read from each set's own input/ files rather than from any doc:

  fl             8 boxes, KH free,       no weld
  fl_go         17 boxes, KH restrained, weld k=15,  11 TICA-seeded reps
  fl_optimized  17 boxes, KH restrained, weld k=350

One row per (set, replicate, window). The unit of replication is the REPLICATE,
never the frame -- pooling frames is how conf_prop.npz got error bars too small
by sqrt(2). Writes incrementally: q7_faces.py wrote its CSV only at the very end
and a kill lost 22 h of work.
"""
import os, sys, csv, glob, time
import numpy as np
import MDAnalysis as mda

BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'f4_analysis', 'fl_setup_compare.csv')

# dt is NOT a key in config.yaml; 0.01 ps is the campaign constant, same source
# as campaign_status.py DT_PS. ns/frame = wfreq * dt / 1000.
DT_PS = 0.01

# Equilibration, per the single-chain traj_std policy.
EQ_NS = 20.0

# Matched windows. fl is only 35 ns, so 20-35 is the only window all three share.
WINDOWS = [('w20_35', 20.0, 35.0), ('w20_100', 20.0, 100.0), ('w20_end', 20.0, None)]

SETS = ['fl', 'fl_go', 'fl_optimized']

# KH boxes, copied from the khr/trim_00 box list (identical between them).
KH_BOXES = [(320, 379), (390, 449), (460, 515), (531, 583), (599, 660),
            (676, 727), (738, 789), (1389, 1461), (1462, 1522)]
KH7A = (738, 789)
MD1 = (791, 978)          # campaign-standard MD1 box

CONTACT_CUT = 10.0        # Angstrom, bead-level, the campaign contact criterion
SEQ_SEP = 20              # excluded as own-fold; KH7a/MD1 are 2+ apart anyway


def resid_idx(lo, hi):
    """0-based bead indices for an inclusive residue range on a 1..1801 chain."""
    return np.arange(lo - 1, hi)


KH_IDX = np.concatenate([resid_idx(a, b) for a, b in KH_BOXES])
KH7A_IDX = resid_idx(*KH7A)
MD1_IDX = resid_idx(*MD1)


def read_wfreq(repdir):
    wf = None
    with open(os.path.join(repdir, 'config.yaml')) as fh:
        for line in fh:
            if line.strip().startswith('wfreq:'):
                wf = int(line.split(':')[1].strip())
    if wf is None:
        raise ValueError('no wfreq in %s' % repdir)
    return wf


def read_weld(setname):
    """The 141 welded pairs and their d0, from the set's own restraint file.

    fl has no weld file -- it still gets measured on the SAME pairs, which is
    exactly what makes it the no-weld baseline rather than a missing row.
    """
    for fn in ('custom_restraints_go.txt', 'custom_restraints.txt'):
        p = os.path.join(BASE, setname, 'input', fn)
        if os.path.exists(p):
            i, j, d0, k = [], [], [], []
            with open(p) as fh:
                for line in fh:
                    if not line.strip() or line.startswith('#'):
                        continue
                    # "parp14 1 738 | parp14 1 1432 | 0.658 15.0" -- THREE
                    # fields, not two: the pipe separates chain-i, chain-j and
                    # the (d0, k) pair.
                    a, b, c = [x.split() for x in line.split('|')]
                    i.append(int(a[2]) - 1)
                    j.append(int(b[2]) - 1)
                    d0.append(float(c[0]))
                    k.append(float(c[1]))
            return np.array(i), np.array(j), np.array(d0), float(np.mean(k))
    return None


def rg(pos):
    """Radius of gyration of an (n,3) block, unweighted (1 bead = 1 residue)."""
    c = pos.mean(axis=0)
    return float(np.sqrt(((pos - c) ** 2).sum(axis=1).mean()))


def analyse_rep(repdir, weld):
    dcd = glob.glob(os.path.join(repdir, '*.dcd'))
    dcd = [d for d in dcd if 'backup' not in os.path.basename(d)]
    if not dcd:
        return None
    pdb = os.path.join(repdir, 'top.pdb')
    if not os.path.exists(pdb):
        cands = sorted(glob.glob(os.path.join(repdir, 'parp14_2026*.pdb')))
        if not cands:
            return None
        pdb = cands[0]
    u = mda.Universe(pdb, dcd[0])
    n = len(u.atoms)
    if n != 1801:
        return {'error': 'natoms %d != 1801' % n}
    nsperframe = read_wfreq(repdir) * DT_PS / 1000.0
    ag = u.atoms

    wi, wj, wd0 = (weld[0], weld[1], weld[2]) if weld is not None else (None, None, None)

    acc = {w[0]: {'rg': [], 'ree': [], 'khrg': [], 'contact': [], 'weld': []}
           for w in WINDOWS}

    for ts in u.trajectory:
        t = ts.frame * nsperframe
        if t < EQ_NS:
            continue
        p = ag.positions / 10.0          # nm, the campaign convention
        g = rg(p)
        ree = float(np.linalg.norm(p[-1] - p[0]))
        kg = rg(p[KH_IDX])
        a = p[KH7A_IDX][:, None, :]
        b = p[MD1_IDX][None, :, :]
        d = np.sqrt(((a - b) ** 2).sum(axis=-1))
        inc = float((d.min() * 10.0) < CONTACT_CUT)
        wdev = float(np.abs(np.linalg.norm(p[wi] - p[wj], axis=1) - wd0).mean()) \
            if wi is not None else np.nan
        for name, lo, hi in WINDOWS:
            if t >= lo and (hi is None or t <= hi):
                acc[name]['rg'].append(g)
                acc[name]['ree'].append(ree)
                acc[name]['khrg'].append(kg)
                acc[name]['contact'].append(inc)
                acc[name]['weld'].append(wdev)

    out = {}
    for name, _, _ in WINDOWS:
        a = acc[name]
        if len(a['rg']) < 10:
            continue
        out[name] = dict(nframes=len(a['rg']),
                         rg_nm=np.mean(a['rg']),
                         ree_nm=np.mean(a['ree']),
                         kh_rg_nm=np.mean(a['khrg']),
                         kh7a_md1_contact=np.mean(a['contact']),
                         weld_dev_nm=np.nanmean(a['weld']))
    out['_ns'] = len(u.trajectory) * nsperframe
    return out


def main():
    fields = ['set', 'rep', 'window', 'nframes', 'traj_ns', 'rg_nm', 'ree_nm',
              'kh_rg_nm', 'kh7a_md1_contact', 'weld_dev_nm', 'weld_k']
    new = not os.path.exists(OUT)
    fh = open(OUT, 'a', buffering=1)
    w = csv.DictWriter(fh, fieldnames=fields)
    if new:
        w.writeheader()

    # The no-weld set has no restraint file, but it must still be measured on
    # the SAME 141 pairs -- that is what makes it the baseline rather than a
    # missing row. Falling through to None silently produced a nan column.
    ref_weld = read_weld('fl_go')

    for s in SETS:
        weld = read_weld(s)
        wk = weld[3] if weld is not None else 0.0
        if weld is None:
            weld = ref_weld
        reps = sorted(d for d in glob.glob(os.path.join(BASE, s, '*/'))
                      if os.path.basename(d.rstrip('/')) != 'input')
        print('[%s] %d replicates, weld k=%g' % (s, len(reps), wk), flush=True)
        for rd in reps:
            rep = os.path.basename(rd.rstrip('/'))
            t0 = time.time()
            try:
                res = analyse_rep(rd, weld)
            except Exception as e:
                print('  %-40s FAILED %s' % (rep, e), flush=True)
                continue
            if res is None:
                print('  %-40s no trajectory' % rep, flush=True)
                continue
            if 'error' in res:
                print('  %-40s %s' % (rep, res['error']), flush=True)
                continue
            ns = res.pop('_ns')
            for win, v in res.items():
                w.writerow(dict(set=s, rep=rep, window=win, traj_ns=round(ns, 1),
                                weld_k=wk, **{k: (round(x, 5) if isinstance(x, float) else x)
                                              for k, x in v.items()}))
            print('  %-40s %6.1f ns  %4.0fs  windows=%s'
                  % (rep, ns, time.time() - t0, ','.join(res)), flush=True)
    fh.close()
    print('wrote', OUT, flush=True)


if __name__ == '__main__':
    main()
