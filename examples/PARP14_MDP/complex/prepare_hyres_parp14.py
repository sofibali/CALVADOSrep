#!/usr/bin/env python3
"""Build the single-chain PARP14 HyRes arms: weld-free (A) and welded (B).

WHY FULL LENGTH, NOT `core`
---------------------------
The plan scoped these arms to core (738-1801) to save GPU time. That needs a
PSF for a truncated chain, and the psfgen step that produced ternary.psf is NOT
in this tree -- convert.sh stops at the HyRes PDB, and no psfgen script is
tracked. Rather than fake a topology, these arms are built at FULL LENGTH by
slicing PARP14 out of the ternary, which is exact: PARP14 is PSF segment 1, so
its atoms are indices 1..11258 and every bonded term that references only those
indices keeps its numbering unchanged. Nothing is renumbered, so nothing can be
silently misassigned.

Full length costs ~1.7x the beads of core, but these runs are launch-bound
rather than compute-bound at this size (measured: 9,968 beads 2,672 ns/day vs
21,226 beads 1,911 ns/day), so the wall-clock penalty is small. It also tests
the weld in the context the Model A figures actually describe.

THE TWO ARMS
------------
A  hy_fl_noweld   folded-domain restraints only (k=700, cutoff 0.9 nm)
B  hy_fl_weld     + the 111 KH7a-KHb cross-block pairs at k=350

Arm B reproduces the PARP14 restraint network of the existing ternary, minus
the partner chains. Arm A is the test: with the weld removed, does the KH7a-KHb
interface hold?

Usage:  python prepare_hyres_parp14.py            # writes both arms, launches nothing
"""
import shutil
from pathlib import Path
import numpy as np

_NATOM_ORIG = [21226]      # ternary.psf; set from the file in main()

H = Path(__file__).resolve().parent
TERN = H / 'hyres/runs/ternary'
PREP = H / 'hyres/runs/prep_ternary'
DST = H / 'hyres/runs'
N_P14 = 11258           # PARP14 HyRes beads, segment 1 of ternary.psf
BOX_NM = 40.0
ARMS = {'hy_fl_weld': True, 'hy_fl_noweld': False}


def _ints(lines, i, need):
    """Read `need` whitespace-separated ints starting at line i; return them
    and the index of the first line after them."""
    got = []
    while len(got) < need:
        got += [int(x) for x in lines[i].split()]
        i += 1
    return got, i


def _emit(out, flat, per_line):
    for a in range(0, len(flat), per_line):
        out.append(''.join(f'{x:8d}' for x in flat[a:a + per_line]))
    if not flat:
        out.append('')


# (tag, ints per term, terms per line) -- the per-line counts are CHARMM's, and
# OpenMM's reader is tolerant of them, but the SECTION LABELS are not optional:
# a first attempt wrote "!NBOND: see CHARMM docs" and the parser failed with
# "Array is too short".
TERMS = [('NBOND', 2, 4, 'bonds'), ('NTHETA', 3, 3, 'angles'),
         ('NPHI', 4, 2, 'dihedrals'), ('NIMPHI', 4, 2, 'impropers'),
         ('NCRTERM', 8, 1, 'cross-terms')]


def slice_psf(src, dst, natoms):
    """Keep segment 1 only. Exact because it is FIRST: atom indices 1..natoms
    need no remapping, so every retained bonded term keeps its numbering.

    Every section must be handled, not just the bonded ones. NNB carries a
    per-atom pointer array sized to NATOM and NGRP carries 0-based atom
    offsets; leaving either at full length is what made the first version
    unreadable."""
    lines = open(src).read().splitlines()
    out, i, seen = [], 0, {}
    while i < len(lines):
        L = lines[i]
        if '!NATOM' in L:
            n = int(L.split()[0])
            out.append(f'{natoms:8d} !NATOM')
            out += lines[i + 1:i + 1 + natoms]
            i += n + 1
            continue
        hit = next((t for t in TERMS if f'!{t[0]}' in L), None)
        if hit:
            tag, per, perline, label = hit
            n = int(L.split()[0])
            got, i = _ints(lines, i + 1, n * per)
            terms = [got[a:a + per] for a in range(0, len(got), per)]
            keep = [t for t in terms if all(x <= natoms for x in t)]
            seen[tag] = (len(terms), len(keep))
            out.append(f'{len(keep):8d} !{tag}: {label}')
            _emit(out, [x for t in keep for x in t], per * perline)
            continue
        if '!NNB' in L:
            nexcl = int(L.split()[0])
            got, j = _ints(lines, i + 1, nexcl) if nexcl else ([], i + 1)
            ptr, j = _ints(lines, j, int(seen.get('_natom', 0) or 0) or 0) \
                if False else ([], j)
            # pointer array is one entry per atom of the ORIGINAL system
            ptr, j = _ints(lines, j, _NATOM_ORIG[0])
            keep_ex = [x for x in got if x <= natoms]
            out.append(f'{len(keep_ex):8d} !NNB')
            _emit(out, keep_ex, 8)
            _emit(out, ptr[:natoms], 8)
            i = j
            continue
        if '!NGRP' in L:
            ngrp = int(L.split()[0])
            got, j = _ints(lines, i + 1, ngrp * 3)
            g = [got[a:a + 3] for a in range(0, len(got), 3)]
            keep = [t for t in g if t[0] < natoms]
            out.append(f'{len(keep):8d}{0:8d} !NGRP')
            _emit(out, [x for t in keep for x in t], 9)
            i = j
            continue
        out.append(L)
        i += 1
    Path(dst).write_text('\n'.join(out) + '\n')
    return seen


def slice_pdb(src, dst, natoms):
    L = BOX_NM * 10.0
    rows, xyz = [], []
    for l in open(src):
        if l.startswith('ATOM'):
            rows.append(l)
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if len(rows) == natoms:
                break
    P = np.array(xyz)
    P += np.array([L / 2] * 3) - P.mean(0)       # centre in the box
    with open(dst, 'w') as g:
        g.write(f'CRYST1{L:9.3f}{L:9.3f}{L:9.3f}  90.00  90.00  90.00 P 1           1\n')
        for k, (l, c) in enumerate(zip(rows, P), 1):
            g.write(l[:6] + f'{k:5d}' + l[11:30] +
                    f'{c[0]:8.3f}{c[1]:8.3f}{c[2]:8.3f}' + l[54:].rstrip('\n') + '\n')
        g.write('END\n')
    lo, hi = P.min(0) / 10.0, P.max(0) / 10.0
    return len(rows), lo, hi


def slice_restraints(src, dst, natoms, keep_weld):
    kept = dropped = weld = 0
    with open(dst, 'w') as g:
        g.write('# PARP14 single chain, sliced from the ternary network.\n')
        g.write(f'# weld (k=350 cross-block): {"KEPT" if keep_weld else "REMOVED"}\n')
        for l in open(src):
            if l.startswith('#') or not l.strip():
                continue
            a, b, r0, k = l.split()
            ia, ib, kk = int(a), int(b), float(k)
            if ia >= natoms or ib >= natoms:
                dropped += 1
                continue
            if kk == 350.0:
                weld += 1
                if not keep_weld:
                    continue
            g.write(l)
            kept += 1
    return kept, dropped, weld


def main():
    for arm, keep_weld in ARMS.items():
        d = DST / arm
        d.mkdir(parents=True, exist_ok=True)
        src = TERN / 'ternary.psf'
        for l in open(src):
            if '!NATOM' in l:
                _NATOM_ORIG[0] = int(l.split()[0]); break
        n = slice_psf(src, d / 'parp14.psf', N_P14)
        na, lo, hi = slice_pdb(TERN / 'start_docked.pdb', d / 'start.pdb', N_P14)
        kept, dropped, weld = slice_restraints(TERN / 'domain_restraints.txt',
                                               d / 'restraints.txt', N_P14, keep_weld)
        for f in ('top_hyres_GPU.inp', 'param_hyres_GPU.inp', 'run_matched.py',
                  '_ff_body.py'):
            shutil.copy(TERN / f, d / f)
        print(f'{arm}:')
        print(f'  psf sections {n}, start.pdb {na} atoms, extent '
              f'{np.round(lo,1)} to {np.round(hi,1)} nm in a {BOX_NM} nm box')
        print(f'  restraints kept {kept}, dropped (other chains) {dropped}, '
              f'weld pairs seen {weld} -> {"kept" if keep_weld else "removed"}')
        if lo.min() < 0 or hi.max() > BOX_NM:
            print('  !! CHAIN DOES NOT FIT IN THE BOX')


if __name__ == '__main__':
    main()
