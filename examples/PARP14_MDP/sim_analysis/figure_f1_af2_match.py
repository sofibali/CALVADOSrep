#!/usr/bin/env python
"""Figure 1.2: how closely each full-length setup keeps the AF2 geometry.

Every CALVADOS run in the campaign starts from one structure -- the AlphaFold
DB v4 monomer model of Q460N5, 1801 residues (input/parp14.pdb, md5
26097acb8461e0f228fdeed2a91b7322). This measures how much of that geometry
each setup still has after equilibration, which is the evidence behind
"CALVADOS needs restraints to model a multidomain protein".

Three quantities per (set, replicate), over the 20-35 ns window -- the only
window the 35 ns `fl` run shares with the other two:

  rmsd_folded_nm  mean over the 8 blocks that EVERY full-length setup folds
                  (RRM1-3, MD1-3, WWE, ART) of that block's CA RMSD to AF2
                  after superposing that block alone. Internal fold retention.
  rmsd_kh_nm      CA RMSD of the 9-box KH array to AF2 after superposing the
                  KH array as a whole. This is the discriminating one: fl and
                  fl_full_go leave the KH array free (8 boxes), fl_go and
                  fl_optimized fold it (17 boxes).
  kh7a_khb_nm     centre-to-centre KH7a <-> KHb-KH8 distance, against its AF2
                  value. This is the contact the weld is built from.

Unit of replication is the REPLICATE, never the frame. Writes incrementally.
Env: miniconda3/envs/CALVADOS.
"""
import os, sys, csv, glob
import numpy as np
import MDAnalysis as mda

BASE = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP')
sys.path.insert(0, BASE)
import traj_std as T

OUT = os.path.join(BASE, 'f4_analysis', 'f1_af2_match.csv')
REF_PDB = os.path.join(BASE, 'input', 'parp14.pdb')
EQ_LO, EQ_HI = 20.0, 35.0
SETS = ['fl', 'fl_go', 'fl_optimized', 'fl_full_go', 'fl_full_go_khr']

# Blocks every full-length setup folds, in FL numbering (fl / fl_full_go box
# list; fl_go's are a few residues narrower, so the comparison uses the
# intersection -- the narrower fl_go boxes -- for all sets alike.)
FOLDED = [(16, 78), (156, 214), (235, 304), (800, 968),
          (1015, 1183), (1217, 1378), (1549, 1587), (1613, 1791)]
KH_BOXES = [(320, 379), (390, 449), (460, 515), (531, 583), (599, 660),
            (676, 727), (738, 789), (1389, 1461), (1462, 1522)]
KH7A, KHB = (738, 789), (1389, 1522)


def idx(lo, hi):
    return np.arange(lo - 1, hi)


KH_IDX = np.concatenate([idx(a, b) for a, b in KH_BOXES])
KH7A_IDX, KHB_IDX = idx(*KH7A), idx(*KHB)


def kabsch_rmsd(P, Q):
    """RMSD of P onto Q after optimal superposition (both (n,3), nm)."""
    P = P - P.mean(0); Q = Q - Q.mean(0)
    V, S, W = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(V @ W))
    R = V @ np.diag([1.0, 1.0, d]) @ W
    return float(np.sqrt(((P @ R - Q) ** 2).sum() / len(P)))


ref = mda.Universe(REF_PDB).select_atoms('name CA').positions / 10.0
assert len(ref) == 1801, len(ref)
AF2_KH7A_KHB = float(np.linalg.norm(ref[KH7A_IDX].mean(0) - ref[KHB_IDX].mean(0)))
print('AF2 reference: %d CA, KH7a-KHb centre distance %.3f nm'
      % (len(ref), AF2_KH7A_KHB))

rows_written = 0
with open(OUT, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['set', 'rep', 'n_boxes', 'nframes', 'rmsd_folded_nm',
                'rmsd_kh_nm', 'kh7a_khb_nm', 'af2_kh7a_khb_nm'])
    for s in SETS:
        sd = os.path.join(BASE, s)
        dy = os.path.join(sd, 'input', 'domains.yaml')
        nbox = sum(1 for ln in open(dy) if ln.strip().startswith('- - ')) \
            if os.path.exists(dy) else -1
        reps = sorted(d for d in glob.glob(os.path.join(sd, '*'))
                      if os.path.isdir(d) and glob.glob(os.path.join(d, '*.dcd')))
        print('\n--- %s (%d boxes, %d replicates) ---' % (s, nbox, len(reps)))
        for rd in reps:
            top, dcd = T.trajectory(rd)
            if not dcd:
                continue
            try:
                nsf = T.ns_per_frame(rd)
            except Exception as e:
                print('   skip %s: %s' % (os.path.basename(rd), e)); continue
            u = mda.Universe(top, dcd)
            if u.atoms.n_atoms != 1801:
                print('   skip %s: %d atoms' % (os.path.basename(rd), u.atoms.n_atoms))
                continue
            lo, hi = int(EQ_LO / nsf), int(EQ_HI / nsf)
            hi = min(hi, len(u.trajectory))
            if hi - lo < 10:
                print('   skip %s: only %d frames in window' % (os.path.basename(rd), hi - lo))
                continue
            fold, kh, d78 = [], [], []
            for ts in u.trajectory[lo:hi]:
                p = u.atoms.positions / 10.0
                fold.append(np.mean([kabsch_rmsd(p[idx(a, b)], ref[idx(a, b)])
                                     for a, b in FOLDED]))
                kh.append(kabsch_rmsd(p[KH_IDX], ref[KH_IDX]))
                d78.append(np.linalg.norm(p[KH7A_IDX].mean(0) - p[KHB_IDX].mean(0)))
            w.writerow([s, os.path.basename(rd), nbox, hi - lo,
                        '%.5f' % np.mean(fold), '%.5f' % np.mean(kh),
                        '%.5f' % np.mean(d78), '%.5f' % AF2_KH7A_KHB])
            fh.flush(); rows_written += 1
            print('   %-38s folded %.3f  KH %.3f  KH7a-KHb %.3f nm'
                  % (os.path.basename(rd)[:38], np.mean(fold), np.mean(kh), np.mean(d78)))
print('\nwrote %d rows -> %s' % (rows_written, OUT))
