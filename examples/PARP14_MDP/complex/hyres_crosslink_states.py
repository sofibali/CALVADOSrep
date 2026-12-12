#!/usr/bin/env python3
"""HyRes states keyed to which published PARP9-DTX3L crosslinks they satisfy.

The HyRes counterpart of make_crosslink_pse.py, which does this for CALVADOS.
Same data, same threshold, same frame-picking logic, so the two can be opened
side by side and compared without an asterisk.

THE DATA, AND THE ONE THAT IS NOT USED
--------------------------------------
Ashok Y et al., Biochem J 2022;479(3):289-304 (PMID 35037691). BS3, four
replicates, three constructs; 51 inter-protein rows, 36 unique residue pairs.

The 2026-08-18 in-house DMTMM screen is NOT used: it fails target-decoy FDR
(0.82 SB31, 0.91 P14-7+ADPr; 12 of the top 20 PSMs are decoys) and its residue
numbering does not fit the stated constructs.

That has a consequence worth stating wherever these states are shown: the
unusable set is the ONLY one containing PARP14. So in the ternary the
PARP9-DTX3L subcomplex is scored and PARP14's placement is NOT. A ternary state
"satisfying the crosslinks" says nothing about where PARP14 sits.

The 36 pairs come from three different constructs (FL+D3, FL+D3RD, FL+FL) and
only the last is what is simulated, so satisfaction is reported per construct as
well as pooled -- pooling alone would quietly credit the simulated complex with
links measured on a truncated one.

ELIGIBLE FRAMES
---------------
Only frames passing hyres_fold_gate.py are eligible to be picked. A state drawn
from a frame whose domains have come apart is not a structure. Run the gate
first, at the SAME stride, or this exits.

Usage
  python hyres_crosslink_states.py --run ternary --stride 40
  python hyres_crosslink_states.py --run matched --arm separated   # neg control
"""
import sys, json, warnings
from pathlib import Path
from argparse import ArgumentParser
import numpy as np, pandas as pd, yaml
import MDAnalysis as mda
from MDAnalysis.analysis.distances import distance_array
warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
HY = HERE / 'hyres' / 'runs'
GATE = HERE / 'analysis' / 'hyres'
OUT = HERE / 'analysis' / 'hyres' / 'states'
OUT.mkdir(parents=True, exist_ok=True)
XL = HERE / 'data' / 'published_xlinks_v2.csv'
DOMAINS = HERE / 'binding/ternary_docked/input/domains.yaml'

LAYOUT = {'ternary': [('parp14', 1801), ('parp9', 854), ('dtx3l', 740)],
          'matched': [('parp9', 854), ('dtx3l', 740)]}
CHAINID = {'parp14': 'A', 'parp9': 'B', 'dtx3l': 'C'}
CUT_NM = 3.0          # BS3 Ca-Ca, the project's LYS_LYS_CUTOFF
BOX_NM = 40.0

# Campaign palette, by role.
COLOR = {'parp14': '#6A3FA0', 'parp9': '#16A07B', 'dtx3l': '#C8481A'}


def load_xlinks():
    d = pd.read_csv(XL)
    d = d[d.block == 'P9-Dtx3L'].copy()
    uniq = (d.groupby(['res_a', 'res_b'])
              .agg(constructs=('construct', lambda s: ';'.join(sorted(set(s)))),
                   n_samples=('n_samples', 'max'))
              .reset_index())
    return d, uniq


def unwrap(P, L):
    """Make one chain contiguous across the periodic boundary, relative to its
    first bead. A chain that straddles the box would otherwise be written as two
    halves a box-length apart, and every distance read off it would be wrong."""
    ref = P[0]
    return P - L * np.round((P - ref) / L)


def reps_for(run, arm):
    pats = {'docked': ('docked_rep*',), 'separated': ('separated_rep*',),
            'both': ('docked_rep*', 'separated_rep*')}[arm]
    reps = []
    for p in pats:
        reps += sorted((HY / run).glob(p))
    return [r for r in reps if 'nan' not in r.name and (r / 'system.dcd').exists()]


def offsets(run):
    off, o = {}, 0
    for c, n in LAYOUT[run]:
        off[c] = o; o += n
    return off, o


def scan(run, arm, stride, use_gate=True):
    off, ntot = offsets(run)
    _, uniq = load_xlinks()
    ia = np.array([off['parp9'] + a - 1 for a in uniq.res_a])
    ib = np.array([off['dtx3l'] + b - 1 for b in uniq.res_b])
    L = BOX_NM * 10.0
    boxv = np.array([L, L, L, 90., 90., 90.], np.float32)
    sat, src, elig = [], [], []
    for rep in reps_for(run, arm):
        u = mda.Universe(str(rep / 'start.pdb'), str(rep / 'system.dcd'))
        ca = u.select_atoms('name CA')     # NOT 'all': ~6 beads per residue
        if len(ca) != ntot:
            print(f'  {rep.name}: {len(ca)} CA != {ntot}, skipped'); continue
        mask = None
        if use_gate:
            mp = GATE / f'{run}_{rep.name}_mask.npz'
            if not mp.exists():
                raise SystemExit(f'no fold-gate mask for {rep.name}; run '
                                 f'hyres_fold_gate.py --run {run} --stride {stride}')
            z = np.load(mp)
            if int(z['stride']) != stride:
                raise SystemExit(f'gate mask stride {int(z["stride"])} != {stride}')
            mask = z['mask']
        for k, ts in enumerate(u.trajectory[::stride]):
            P = ca.positions.astype(np.float32)
            d = np.array([distance_array(P[i:i + 1], P[j:j + 1], box=boxv)[0, 0]
                          for i, j in zip(ia, ib)]) / 10.0
            sat.append(d <= CUT_NM)
            src.append((rep, k * stride))
            elig.append(True if mask is None else bool(mask[k]) if k < len(mask) else False)
    return np.array(sat), src, np.array(elig), uniq


def medoids(S, k, seed=0):
    """k medoids of the binary satisfaction vectors, by Hamming distance."""
    keep = np.where(S.sum(1) > 0)[0]
    if len(keep) == 0:
        return []
    if len(keep) <= k:
        return list(keep)
    X = S[keep].astype(float)
    rng = np.random.default_rng(seed)
    cen = X[rng.choice(len(X), k, replace=False)]
    lab = np.zeros(len(X), int)
    for _ in range(50):
        lab = np.argmin(((X[:, None, :] != (cen[None] > 0.5)).sum(2)), axis=1)
        new = np.array([X[lab == i].mean(0) if (lab == i).any() else cen[i]
                        for i in range(k)])
        if np.allclose(new, cen):
            break
        cen = new
    out = []
    for i in range(k):
        m = np.where(lab == i)[0]
        if not len(m):
            continue
        dd = (X[m] != (cen[i] > 0.5)).sum(1)
        out.append((keep[m[np.argmin(dd)]], int(len(m))))
    return out


def write_state_pdb(run, rep, frame, path):
    off, ntot = offsets(run)
    u = mda.Universe(str(rep / 'start.pdb'), str(rep / 'system.dcd'))
    ca = u.select_atoms('name CA')
    u.trajectory[frame]
    P = ca.positions.astype(float).copy()
    L = BOX_NM * 10.0
    # Unwrap each chain, then bring every chain to its minimum image relative to
    # the first chain's centre so the complex is written as one object.
    segs = []
    o = 0
    for c, n in LAYOUT[run]:
        segs.append((c, o, o + n)); o += n
    ref = None
    for c, lo, hi in segs:
        P[lo:hi] = unwrap(P[lo:hi], L)
        cen = P[lo:hi].mean(0)
        if ref is None:
            ref = cen
        else:
            P[lo:hi] -= L * np.round((cen - ref) / L)
    P -= P.mean(0)
    with open(path, 'w') as g:
        g.write(f'CRYST1{L:9.3f}{L:9.3f}{L:9.3f}  90.00  90.00  90.00 P 1           1\n')
        n = 0
        for c, lo, hi in segs:
            for i in range(lo, hi):
                n += 1
                r = i - lo + 1
                g.write(f'ATOM  {n:5d}  CA  ALA {CHAINID[c]}{r:4d}    '
                        f'{P[i,0]:8.3f}{P[i,1]:8.3f}{P[i,2]:8.3f}  1.00  0.00           C\n')
            g.write('TER\n')
        g.write('END\n')


def main():
    ap = ArgumentParser()
    ap.add_argument('--run', default='ternary', choices=list(LAYOUT))
    ap.add_argument('--arm', default='docked', choices=['docked', 'separated', 'both'])
    ap.add_argument('--stride', type=int, default=40)
    ap.add_argument('--k', type=int, default=4)
    ap.add_argument('--no-gate', action='store_true')
    a = ap.parse_args()
    tag = f'{a.run}_{a.arm}'

    S, src, elig, uniq = scan(a.run, a.arm, a.stride, use_gate=not a.no_gate)
    if not len(S):
        raise SystemExit('no frames')
    n = S.sum(1)
    print(f'{len(S)} frames, {len(uniq)} unique inter-protein crosslinks, '
          f'{100*elig.mean():.1f}% pass the fold gate')
    print(f'  satisfied per frame (eligible only): max {n[elig].max() if elig.any() else 0}, '
          f'mean {n[elig].mean():.2f}, frames with >=1: {100*(n[elig]>0).mean():.1f}%')

    # Per construct -- the 36 pairs are not all from the simulated construct.
    print('  by source construct:')
    for con in sorted(set(';'.join(uniq.constructs).split(';'))):
        col = np.array([con in c for c in uniq.constructs])
        if not col.any():
            continue
        f = S[elig][:, col].mean(0) if elig.any() else np.zeros(col.sum())
        print(f'    {con:24s} {col.sum():3d} links, mean satisfied '
              f'{100*f.mean():5.1f}% of eligible frames')

    Se = S.copy()
    Se[~elig] = False          # ineligible frames can never be picked
    rows = []
    picks = [('best', int(np.argmax(Se.sum(1))), int(elig.sum()))]
    for i, (m, pop) in enumerate(medoids(Se, a.k), 1):
        if m != picks[0][1]:
            picks.append((f'mode{i}', int(m), pop))

    for name, idx, pop in picks:
        rep, frame = src[idx]
        pdb = OUT / f'{tag}_{name}.pdb'
        write_state_pdb(a.run, rep, frame, pdb)
        which = [f'K{r.res_a}-K{r.res_b}' for (_, r), s in zip(uniq.iterrows(), S[idx]) if s]
        rows.append(dict(state=name, pdb=pdb.name, rep=rep.name, frame=frame,
                         n_satisfied=int(S[idx].sum()), occupancy=pop,
                         crosslinks=';'.join(which)))
        print(f'  {name}: {rep.name} frame {frame}, {S[idx].sum()} satisfied, pop {pop}')

    pd.DataFrame(rows).to_csv(OUT / f'{tag}_states.csv', index=False)

    # per-crosslink occupancy, the companion table
    occ = pd.DataFrame(dict(
        crosslink=[f'K{r.res_a}-K{r.res_b}' for _, r in uniq.iterrows()],
        constructs=uniq.constructs,
        pct_eligible_frames=np.round(100 * S[elig].mean(0), 2) if elig.any() else 0.0))
    occ.sort_values('pct_eligible_frames', ascending=False).to_csv(
        OUT / f'{tag}_crosslink_occupancy.csv', index=False)

    json.dump(dict(run=a.run, arm=a.arm, cut_nm=CUT_NM, stride=a.stride,
                   n_frames=int(len(S)), pct_gate=round(100 * float(elig.mean()), 1),
                   layout=LAYOUT[a.run], chainid=CHAINID, color=COLOR,
                   xlinks=[dict(a=int(r.res_a), b=int(r.res_b), constructs=r.constructs)
                           for _, r in uniq.iterrows()],
                   states=rows),
              open(OUT / f'{tag}_viewer.json', 'w'), indent=1)

    # ---- PyMOL ----
    dom = yaml.safe_load(open(DOMAINS))
    L = ['from pymol import cmd', 'cmd.bg_color("white")',
         'cmd.set("dash_gap",0.4)', 'cmd.set("dash_width",2.5)',
         'cmd.set("cartoon_trace_atoms",1)', 'cmd.set("cartoon_tube_radius",1.1)',
         'cmd.set("ribbon_trace_atoms",1)', 'cmd.set("sphere_scale",0.5)',
         f'# HyRes {a.run}/{a.arm}; satisfied = CA-CA <= {CUT_NM} nm',
         '# PARP14 is NOT scored: no usable crosslinks exist for it.']
    for r in rows:
        ob = r['state']
        L += [f'cmd.load("{r["pdb"]}","{ob}")', f'cmd.hide("everything","{ob}")',
              f'cmd.show("cartoon","{ob}")', f'cmd.cartoon("tube","{ob}")']
        for c, _ in LAYOUT[a.run]:
            L.append(f'cmd.color("0x{COLOR[c][1:]}","{ob} and chain {CHAINID[c]}")')
        for _, x in uniq.iterrows():
            tag2 = f'K{x.res_a}-K{x.res_b}'
            if tag2 not in set(r['crosslinks'].split(';')):
                continue
            # Only the satisfied ones are created: cmd.group() re-enables its
            # members, so creating all and disabling the rest silently shows all.
            nm = f'{ob}_xl_{x.res_a}_{x.res_b}'
            L += [f'cmd.distance("{nm}","{ob} and chain {CHAINID["parp9"]} and resi {x.res_a} and name CA",'
                  f'"{ob} and chain {CHAINID["dtx3l"]} and resi {x.res_b} and name CA")',
                  f'cmd.color("limon","{nm}")', f'cmd.set("dash_radius",0.35,"{nm}")',
                  f'cmd.hide("labels","{nm}")']
        L.append(f'cmd.group("{ob}_xlinks","{ob}_xl_*")')
    L += ['cmd.orient("best")'] + \
         [f'cmd.disable("{r["state"]}")' for r in rows if r['state'] != 'best'] + \
         [f'cmd.save("{tag}_crosslink_states.pse")']
    (OUT / f'{tag}_crosslink_states.pml').write_text('\n'.join(L) + '\n')
    print(f'\nwrote {OUT}/{tag}_states.csv, _crosslink_occupancy.csv, '
          f'_viewer.json, _crosslink_states.pml')


if __name__ == '__main__':
    main()
