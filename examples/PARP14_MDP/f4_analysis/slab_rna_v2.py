#!/usr/bin/env python
"""RNA slab re-analysis: convergence, uncertainty, and the paired contrast.

slab_rna_salvage.py established that the runs completed and that polyU
partitions into every PARP14 condensate. It used the last 40 frames only and
reported bare means, so three questions were left open:

  1. Is f_cond equilibrated, or still drifting at the end of the run?
  2. How uncertain are f_cond and K_rna? (block averaging over the second half)
  3. Does RNA actually CHANGE condensation? The RNA and homotypic arms are the
     same constructs at the same chain count, so f_cond(rna) - f_cond(homo) is
     a paired contrast that does not depend on the dense-region normalisation
     that inflates md_full's K_rna.

Also reports the dense-slab width, since a narrow slab inflates K_rna
mechanically: K is a density ratio and the dense volume sits in its denominator.
And rna_per_prot = RNA beads per protein bead inside the dense region, which is
width-free and is the quantity "how much RNA does this condensate hold" really
means.

Geometry (circular-mean centring, half-max dense threshold) is identical to
slab_rna_salvage.py so the numbers are comparable.
"""
import os, glob, csv
import numpy as np
import yaml
import MDAnalysis as mda

S = os.path.expanduser('~/CALVADOS/examples/PARP14_MDP/slab')
OUT = os.path.expanduser('~/parp14_f4_analysis')
NSAMPLE = int(os.environ.get('NSAMPLE', '200'))   # frames spread over whole run
NBLOCK = 5


def frame_metrics(prot, rna, nres, nchain, Lz):
    z = np.mod(prot.positions[:, 2] / 10.0, Lz)
    ang = 2 * np.pi * z / Lz
    c = np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())
    zc = np.mod(z - c * Lz / (2 * np.pi) + Lz / 2, Lz)
    hist, edges = np.histogram(zc, bins=200, range=(0, Lz))
    dens = hist / (hist.sum() + 1e-12)
    inside = dens > dens.max() / 2.0
    lo, hi = edges[:-1][inside].min(), edges[1:][inside].max()
    width = hi - lo
    coms = zc[:nres * nchain].reshape(nchain, nres).mean(axis=1)
    f = float(((coms >= lo) & (coms <= hi)).mean())
    nprot_in = int((inside * hist).sum())
    rho = nprot_in / max(width, 1e-9)
    k, rpp = float('nan'), float('nan')
    if rna.n_atoms:
        zr = np.mod(rna.positions[:, 2] / 10.0 - c * Lz / (2 * np.pi) + Lz / 2, Lz)
        nin = int(((zr >= lo) & (zr <= hi)).sum())
        nout = rna.n_atoms - nin
        if nout:
            k = (nin / width) / max(nout / (Lz - width), 1e-9)
        rpp = nin / max(nprot_in, 1)
    return f, rho, k, width, rpp


def blocks(x, nb=NBLOCK):
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    if x.size < nb:
        return (float(x.mean()) if x.size else float('nan')), float('nan')
    m = [b.mean() for b in np.array_split(x, nb)]
    return float(np.mean(m)), float(np.std(m, ddof=1) / np.sqrt(nb))


def main():
    rows, series = [], []
    print(f'{"construct":18s} {"arm":10s} {"f_cond":>14s} {"drift":>7s} '
          f'{"K_rna":>14s} {"width":>7s} {"rna/prot":>9s}')
    for arm in ('rna', 'homotypic'):
        for d in sorted(glob.glob(os.path.join(S, arm, '*/'))):
            name = os.path.basename(d.rstrip('/'))
            top = os.path.join(d, 'top.pdb')
            dcds = [f for f in glob.glob(os.path.join(d, '*.dcd'))
                    if not os.path.basename(f).startswith(('backup_', 'equilibration_'))
                    and 'centered' not in os.path.basename(f)]
            meta_p = os.path.join(d, 'slab_meta.yaml')
            if not (os.path.exists(top) and dcds and os.path.exists(meta_p)):
                continue
            try:
                u = mda.Universe(top, dcds[0])
            except Exception as e:
                print(f'{name:18s} {arm:10s} load failed: {e}'); continue
            prot = u.select_atoms('not resname r')
            rna = u.atoms - prot
            meta = yaml.safe_load(open(meta_p))
            nres, nchain = int(meta['nres']), int(meta['nchain'])
            if prot.n_atoms < nres * nchain:
                nchain = prot.n_atoms // nres
            Lz = u.dimensions[2] / 10.0
            ntot = len(u.trajectory)
            stride = max(1, ntot // NSAMPLE)
            F, R, K, W, P, T = [], [], [], [], [], []
            for i, ts in enumerate(u.trajectory[::stride]):
                f, rho, k, w, rpp = frame_metrics(prot, rna, nres, nchain, Lz)
                F.append(f); R.append(rho); K.append(k); W.append(w); P.append(rpp)
                T.append(i * stride / max(ntot - 1, 1))
            F = np.array(F); T = np.array(T)
            half = len(F) // 2
            fm, fe = blocks(F[half:])
            km, ke = blocks(np.array(K)[half:])
            wm, _ = blocks(np.array(W)[half:])
            pm, _ = blocks(np.array(P)[half:])
            drift = float(F[half:].mean() - F[:half].mean())
            kstr = f'{km:7.1f}+-{ke:4.1f}' if np.isfinite(km) else '            —'
            print(f'{name:18s} {arm:10s} {fm:7.3f}+-{fe:5.3f} {drift:+7.3f} '
                  f'{kstr:>14s} {wm:7.1f} {pm:9.3f}')
            rows.append(dict(construct=name, arm=arm, n_chain=nchain,
                             f_cond=round(fm, 4), f_cond_se=round(fe, 4),
                             f_cond_drift=round(drift, 4),
                             K_rna=round(km, 2) if np.isfinite(km) else '',
                             K_rna_se=round(ke, 2) if np.isfinite(ke) else '',
                             dense_width_nm=round(wm, 2),
                             rna_per_prot=round(pm, 4) if np.isfinite(pm) else '',
                             n_frames_used=len(F)))
            for t, f in zip(T, F):
                series.append(dict(construct=name, arm=arm,
                                   t_frac=round(float(t), 4), f_cond=round(float(f), 4)))

    print('\n=== paired contrast: does RNA change condensation? ===')
    by = {(r['construct'], r['arm']): r for r in rows}
    print(f'{"construct":18s} {"f_cond(RNA)":>12s} {"f_cond(homo)":>13s} {"delta":>8s}  note')
    for c in sorted({r['construct'] for r in rows}):
        a, b = by.get((c, 'rna')), by.get((c, 'homotypic'))
        if not (a and b):
            continue
        d = a['f_cond'] - b['f_cond']
        se = float(np.hypot(a['f_cond_se'], b['f_cond_se']))
        note = 'RNA promotes' if d > 2 * se else ('RNA suppresses' if d < -2 * se else 'no effect')
        print(f'{c:18s} {a["f_cond"]:12.3f} {b["f_cond"]:13.3f} {d:+8.3f}  {note} (2se={2*se:.3f})')

    for p, data in ((os.path.join(OUT, 'slab_rna_v2.csv'), rows),
                    (os.path.join(OUT, 'slab_rna_v2_timeseries.csv'), series)):
        with open(p, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0].keys()))
            w.writeheader(); w.writerows(data)
        print(f'wrote {p}')


if __name__ == '__main__':
    main()
