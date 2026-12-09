#!/usr/bin/env python3
"""Build the restrained HyRes TERNARY arm (PARP14 + PARP9 + DTX3L).

Follows prepare_hyres_matched.py, with two deliberate changes.

1. BOTH ARMS USE THE SAME CONFORMERS -- the three chains of the AF3 ternary
   model. That script records why monomer conformers must not be superposed
   onto a docked pose (2.2-3.9 nm CA RMSD, 0.09 nm clash). Using the complex's
   own chains for the separated arm as well means the two arms differ ONLY in
   starting placement, not in internal geometry, so the restraint networks are
   identical between them.

2. THE SPLIT-FOLD GAP IS CLOSED. prepare_hyres_matched.py built pairs only
   WITHIN each domains.yaml block, so PARP9's split KH1 came apart in HyRes
   (0.87 nm in CALVADOS vs 4.6-5.0 nm). CALVADOS handles this with
   binding/ternary/input/custom_restraints.txt -- 196 cross-block pairs at
   k = 350. Those are ported here, with r0 recomputed from the HyRes conformer
   so the network is self-consistent, exactly as the intra-domain pairs are.

Writes start_docked.pdb, start_separated.pdb and one restraints file (shared,
since both arms use the same conformers).
"""
import shutil, sys
from pathlib import Path
import numpy as np, yaml

H = Path.home() / 'CALVADOS/examples/PARP14_MDP/complex'
PREP = H / 'hyres/runs/prep_ternary'
DST = H / 'hyres/runs/ternary'
DOMAINS = H / 'binding/ternary_docked/input/domains.yaml'
CUSTOM = H / 'binding/ternary/input/custom_restraints.txt'
CHAINS = ('parp14', 'parp9', 'dtx3l')          # PSF segment order A0,B0,C0
LEN = {'parp14': 1801, 'parp9': 854, 'dtx3l': 740}
CUTOFF_NM, K_HARM, K_CUSTOM, BOX = 0.9, 700.0, 350.0, 40.0


def read_pdb(fn):
    lines, xyz = [], []
    for l in open(fn):
        if l.startswith('ATOM'):
            lines.append(l)
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return lines, np.array(xyz)


def ca_mask(lines):
    return np.array([l[12:16].strip() == 'CA' for l in lines])


def write_pdb(fn, chains, box_nm):
    L = box_nm * 10.0
    n = 0
    with open(fn, 'w') as g:
        g.write(f'CRYST1{L:9.3f}{L:9.3f}{L:9.3f}  90.00  90.00  90.00 P 1           1\n')
        for lines, xyz in chains:
            for l, c in zip(lines, xyz):
                n += 1
                g.write(l[:6] + f'{n:5d}' + l[11:30] +
                        f'{c[0]:8.3f}{c[1]:8.3f}{c[2]:8.3f}' + l[54:])
        g.write('END\n')
    return n


def main():
    data = {c: read_pdb(PREP / f'{c}_hyres.pdb') for c in CHAINS}
    DST.mkdir(parents=True, exist_ok=True)

    # absolute CA index and nm coords per chain
    base, ca_idx, ca_xyz = 0, {}, {}
    for c in CHAINS:
        lines, xyz = data[c]
        m = ca_mask(lines)
        ca_idx[c] = np.where(m)[0] + base
        ca_xyz[c] = xyz[m] / 10.0
        assert len(ca_idx[c]) == LEN[c], f'{c}: {len(ca_idx[c])} CA, want {LEN[c]}'
        ext = (xyz.max(0) - xyz.min(0)) / 10.0
        print(f'  {c:7s} {len(lines):6d} particles, {LEN[c]:5d} CA, '
              f'extent {np.round(ext,1)} nm')
        base += len(lines)

    # ---- restraints -----------------------------------------------------
    dom = yaml.safe_load(open(DOMAINS))
    pairs = []
    for c in CHAINS:
        X_all = ca_xyz[c]
        for lo, hi in dom[c]:
            sel = np.arange(lo - 1, hi)
            X = X_all[sel]
            d = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
            iu = np.triu_indices(len(sel), 1)
            keep = d[iu] < CUTOFF_NM
            for a, b, r in zip(np.array(iu[0])[keep], np.array(iu[1])[keep], d[iu][keep]):
                pairs.append((int(ca_idx[c][sel[a]]), int(ca_idx[c][sel[b]]),
                              float(r), K_HARM))
    n_intra = len(pairs)

    n_custom = 0
    if CUSTOM.exists():
        for line in open(CUSTOM):
            if not line.strip() or line.startswith('#'):
                continue
            left, right, val = [p.strip() for p in line.split('|')]
            c1, _, r1 = left.split()
            c2, _, r2 = right.split()
            if c1 not in ca_idx or c2 not in ca_idx:
                continue
            i1, i2 = int(r1) - 1, int(r2) - 1
            r0 = float(np.linalg.norm(ca_xyz[c1][i1] - ca_xyz[c2][i2]))
            pairs.append((int(ca_idx[c1][i1]), int(ca_idx[c2][i2]), r0, K_CUSTOM))
            n_custom += 1

    out = DST / 'domain_restraints.txt'
    with open(out, 'w') as g:
        g.write('# CALVADOS-equivalent restraints for the HyRes ternary\n')
        g.write(f'# intra-domain: cutoff {CUTOFF_NM} nm, k {K_HARM}; '
                f'custom cross-block: k {K_CUSTOM}\n')
        g.write('# r0 recomputed from the HyRes conformer; 0-based particle indices\n')
        for i, j, r, k in pairs:
            g.write(f'{i} {j} {r:.4f} {k}\n')
    print(f'\n  {out.name}: {len(pairs)} pairs '
          f'({n_intra} intra-domain + {n_custom} custom cross-block)')
    if n_custom == 0:
        print('  !! no custom restraints applied -- split folds WILL come apart')

    # ---- docked arm: AF3 geometry, centred ------------------------------
    allx = np.vstack([data[c][1] for c in CHAINS])
    shift = np.array([BOX / 2] * 3) * 10.0 - allx.mean(0)
    dock = {c: data[c][1] + shift for c in CHAINS}
    n = write_pdb(DST / 'start_docked.pdb',
                  [(data[c][0], dock[c]) for c in CHAINS], BOX)
    lo = np.vstack([dock[c] for c in CHAINS]).min(0) / 10
    hi = np.vstack([dock[c] for c in CHAINS]).max(0) / 10
    print(f'\n  start_docked.pdb: {n} particles, extent '
          f'{np.round(lo,1)} to {np.round(hi,1)} nm (box 0..{BOX})')
    if lo.min() < 0 or hi.max() > BOX:
        print('  !! DOCKED POSE DOES NOT FIT IN THE BOX')
    from scipy.spatial import cKDTree
    for a, b in (('parp14', 'parp9'), ('parp14', 'dtx3l'), ('parp9', 'dtx3l')):
        d = cKDTree(dock[a][ca_mask(data[a][0])]).query(
            dock[b][ca_mask(data[b][0])])[0].min() / 10
        print(f'    min CA-CA {a}-{b}: {d:.2f} nm')

    # ---- separated arm: triangle, as far apart as the box allows --------
    rad = {c: np.linalg.norm(data[c][1] - data[c][1].mean(0), axis=1).max() / 10
           for c in CHAINS}
    print(f'\n  chain radii (nm): ' + ', '.join(f'{c} {rad[c]:.1f}' for c in CHAINS))
    R = (BOX / 2) - max(rad.values()) - 1.0      # 1 nm clearance from the wall
    sep = {}
    for k, c in enumerate(CHAINS):
        ang = 2 * np.pi * k / 3
        tgt = np.array([BOX / 2 + R * np.cos(ang), BOX / 2 + R * np.sin(ang), BOX / 2])
        sep[c] = data[c][1] + tgt * 10.0 - data[c][1].mean(0)
    n = write_pdb(DST / 'start_separated.pdb',
                  [(data[c][0], sep[c]) for c in CHAINS], BOX)
    lo = np.vstack([sep[c] for c in CHAINS]).min(0) / 10
    hi = np.vstack([sep[c] for c in CHAINS]).max(0) / 10
    print(f'  start_separated.pdb: {n} particles, centroid radius {R:.1f} nm, '
          f'extent {np.round(lo,1)} to {np.round(hi,1)} nm')
    if lo.min() < 0 or hi.max() > BOX:
        print('  !! SEPARATED CHAINS STICK OUT OF THE BOX')
    for a, b in (('parp14', 'parp9'), ('parp14', 'dtx3l'), ('parp9', 'dtx3l')):
        d = cKDTree(sep[a][ca_mask(data[a][0])]).query(
            sep[b][ca_mask(data[b][0])])[0].min() / 10
        print(f'    min CA-CA {a}-{b}: {d:.2f} nm')

    for f in ('ternary.psf', 'top_hyres_GPU.inp', 'param_hyres_GPU.inp'):
        shutil.copy2(PREP / f, DST / f)
    for f in ('run_matched.py', '_ff_body.py'):
        shutil.copy2(H / 'hyres/runs/matched' / f, DST / f)
    print(f'\n  prepared in {DST}')


if __name__ == '__main__':
    main()
