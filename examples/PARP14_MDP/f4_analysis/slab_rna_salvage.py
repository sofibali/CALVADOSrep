"""Salvage measurement for the RNA slab arm.

The slabs ran to completion (199.9/200 M steps) but analyze_slab.py returned
empty c_dense and dG: with only 30-100 chains the dilute phase holds zero
chains, so c_dilute = 0 and dG = kT ln(c_dil/c_den) is undefined. That is a
finite-size limit of the standard coexistence analysis, not a failed physics
run.

Chain-counting observables survive it. This computes, per construct and per arm:
  f_cond   fraction of protein chains whose COM sits in the dense region
  rho_den  protein bead density in the dense region
  K_rna    RNA enrichment = (RNA density in dense)/(RNA density outside)
K_rna is the question the arm was built to answer: does polyU partition into a
PARP14 condensate, and does it change how much protein condenses?
"""
import os, sys, glob, csv
import numpy as np
import MDAnalysis as mda

S = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP/slab')
OUT = os.path.expanduser('~/parp14_f4_analysis')
NFRAMES = int(os.environ.get('NFRAMES', '40'))   # from the end of the run

rows = []
print(f'{"construct":18s} {"arm":10s} {"chains":>6s} {"f_cond":>7s} {"rho_den":>8s} '
      f'{"K_rna":>7s} {"n_rna":>6s}')
for arm in ('rna', 'homotypic'):
    for d in sorted(glob.glob(os.path.join(S, arm, '*/'))):
        name = os.path.basename(d.rstrip('/'))
        top = os.path.join(d, 'top.pdb')
        dcds = [f for f in glob.glob(os.path.join(d, '*.dcd'))
                if not os.path.basename(f).startswith(('backup_', 'equilibration_'))
                and 'centered' not in os.path.basename(f)]
        if not (os.path.exists(top) and dcds):
            continue
        try:
            u = mda.Universe(top, dcds[0])
        except Exception as e:
            print(f'{name:18s} {arm:10s} load failed: {e}'); continue
        prot = u.select_atoms('not resname r')
        rna = u.atoms - prot
        if prot.n_atoms == 0:
            continue
        # protein chains: contiguous equal-length blocks
        import yaml
        meta = yaml.safe_load(open(os.path.join(d, 'slab_meta.yaml')))
        nres, nchain = int(meta['nres']), int(meta['nchain'])
        if prot.n_atoms < nres * nchain:
            nchain = prot.n_atoms // nres
        Lz = u.dimensions[2] / 10.0
        fc, rd, kr = [], [], []
        traj = u.trajectory[-NFRAMES:]
        for ts in traj:
            z = prot.positions[:, 2] / 10.0
            z = np.mod(z, Lz)
            # centre on the densest slab via the circular mean
            ang = 2 * np.pi * z / Lz
            c = np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())
            zc = np.mod(z - c * Lz / (2 * np.pi) + Lz / 2, Lz)
            hist, edges = np.histogram(zc, bins=200, range=(0, Lz))
            dens = hist / (hist.sum() + 1e-12)
            thr = dens.max() / 2.0
            inside = dens > thr
            lo, hi = edges[:-1][inside].min(), edges[1:][inside].max()
            width = hi - lo
            # chain COMs
            coms = zc[:nres * nchain].reshape(nchain, nres).mean(axis=1)
            fc.append(float(((coms >= lo) & (coms <= hi)).mean()))
            rd.append(float((inside * hist).sum() / max(width, 1e-9)))
            if rna.n_atoms:
                zr = np.mod(rna.positions[:, 2] / 10.0
                            - c * Lz / (2 * np.pi) + Lz / 2, Lz)
                nin = ((zr >= lo) & (zr <= hi)).sum()
                nout = rna.n_atoms - nin
                vin, vout = width, Lz - width
                kr.append(float((nin / vin) / max(nout / vout, 1e-9))
                          if nout else float('inf'))
        f, r = float(np.mean(fc)), float(np.mean(rd))
        k = float(np.mean(kr)) if kr else float('nan')
        print(f'{name:18s} {arm:10s} {nchain:6d} {f:7.3f} {r:8.1f} '
              f'{k:7.1f} {rna.n_atoms:6d}')
        rows.append(dict(construct=name, arm=arm, n_chain=nchain,
                         frac_condensed=round(f, 4), rho_dense=round(r, 2),
                         K_rna=round(k, 2) if np.isfinite(k) else '',
                         n_rna_beads=rna.n_atoms))
if rows:
    p = os.path.join(OUT, 'slab_rna_salvage.csv')
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f'\nwrote {p}')
