#!/usr/bin/env python
"""Prepare the KH-restrained cohort (`*_khr`).

WHY THIS EXISTS
---------------
FL_RESTRAINT_DOMAINS in prepare_and_run_all.py lists eight harmonic boxes --
RRM1/RRM2/RRM3/MD1/MD2/MD3/WWE/ART -- and no KH box at all. Every set in the
campaign therefore simulates KH1-KH6 (315-737), KH7a (738-789) and KHb-KH8
(1389-1533) as free chain, held only by the 141-pair KH7a-KHb Go weld where
that is present.

That is not supported by the AF2 model the restraints come from:

    unit       range      mean pLDDT   %>70
    KH1-KH6    315-737       80.7       88%     <- as confident as RRM3 (81.2),
    KH7a       738-789       71.5       75%        which IS restrained
    KHb-KH8  1389-1533       71.8       68%

Leaving them free makes the campaign's headline Q3 trend (MD1 loses 18% of its
open-state accessibility as the N-terminus is extended, ART loses 1.5%)
impossible to attribute: "the KH domains occlude MD1" and "423 residues of
free chain drape over MD1" predict the same thing. These sets are the control.

WHAT IS RESTRAINED
------------------
KH_RESTRAINT_DOMAINS below are the nine KH boxes of `trim_00_kh7ab`, the
winner of the Q1 restraint sweep (restraint_tests/ranking.json), taken verbatim
from fl_optimized/input/domains.yaml. Everything else is unchanged: k_harmonic 700,
cutoff_restr 0.9, harmonic, use_com, 293 K, I 0.19 M, dt 0.01 ps, wfreq 1000,
5 reps x 1 us, seeds 1000..5000, sliced from input/parp14.pdb.

The KH7a-KHb Go weld is KEPT, unchanged at k=15: it encodes the inter-domain
KH7a:KHb contact, which no intra-domain harmonic box supplies.

SELECTION RULE
--------------
The eight base boxes keep the existing unit-filter + clip behaviour, so the
`*_khr` sets reproduce their parents' base restraints exactly. The new KH
boxes are selected by SPAN CONTAINMENT instead -- a box is added iff it lies
entirely inside [fl_start, fl_end]. This is deliberate: mka_full's prepare
script declares UNITS_PRESENT without 'khb-kh8' while its own metadata.json
lists it, and the set physically contains residues 1389-1533 either way. Span
containment is the physical truth and is immune to that disagreement.

    python prepare_kh_restrained.py            # prepare all 12
    python prepare_kh_restrained.py md3_wwe_full_khr   # or just some
"""
import os
import sys

import prepare_extra_full_constructs as pefc
from prepare_and_run_all import FL_RESTRAINT_DOMAINS

# (name, fl_start, fl_end) -- the KH boxes of the Q1 restraint sweep's WINNER,
# `trim_00_kh7ab` (restraint_tests/ranking.json rank 1, combined score 0.705 vs
# 0.612 for `baseline_current`, the 8-box KH-free scheme every production set
# currently uses). Read verbatim from fl_optimized/input/domains.yaml, which is
# the only set that implements trim_00. "trim_00" means the AF2 domain
# boundaries untrimmed -- the sweep tested trimming each domain inward by
# 5/10/15/20/25/30 residues and 0 won on both Rg deviation and contact-map
# correlation.
#
# These supersede a pLDDT-block derivation I made before finding the sweep:
# that one fused KH3/KH4/KH5 into a single 160-residue rigid body (467-626),
# which would have frozen inter-KH orientation that the sweep deliberately
# leaves free. Six separate KH boxes with flexible linkers is the validated
# model. Do not re-derive these from pLDDT.
KH_RESTRAINT_DOMAINS = [
    ('KH1',   320,  379, 'kh1-kh6'),
    ('KH2',   390,  449, 'kh1-kh6'),
    ('KH3',   460,  515, 'kh1-kh6'),
    ('KH4',   531,  583, 'kh1-kh6'),
    ('KH5',   599,  660, 'kh1-kh6'),
    ('KH6',   676,  727, 'kh1-kh6'),
    ('KH7a',  738,  789, 'kh7a'),     # Go-welded to KHb; weld retained at k=15
    ('KHb',  1389, 1461, 'khb-kh8'),
    # trim_00 ends KH8 at 1533, but trim_00's WWE starts at 1549 whereas the
    # campaign's WWE box (which we keep, so the base restraints stay identical
    # to each parent set) starts at 1523. Left at 1533 the two boxes would
    # share residues 1523-1533 and harmonically weld KH8 to WWE -- a rigid link
    # neither scheme intends. Clipped to 1522, one residue short of WWE.
    ('KH8',  1462, 1522, 'khb-kh8'),
]


def restraint_cores_khr(fl_start, fl_end, units_present):
    """Base eight by unit-filter + clip (identical to the parent sets);
    KH boxes by full span containment (see module docstring)."""
    domains, labels = [], []
    for name, fl_s, fl_e, unit in FL_RESTRAINT_DOMAINS:
        if unit not in units_present:
            continue
        s, e = max(fl_s, fl_start), min(fl_e, fl_end)
        if s > e:
            continue
        domains.append([s - (fl_start - 1), e - (fl_start - 1)])
        labels.append(name)
    for name, fl_s, fl_e, _unit in KH_RESTRAINT_DOMAINS:
        if fl_s < fl_start or fl_e > fl_end:
            continue
        domains.append([fl_s - (fl_start - 1), fl_e - (fl_start - 1)])
        labels.append(name)
    order = sorted(range(len(domains)), key=lambda i: domains[i][0])
    domains = [domains[i] for i in order]
    labels = [labels[i] for i in order]
    # No two restraint boxes may share a residue: a residue inside two boxes is
    # harmonically tied to both folds, welding them into one rigid body.
    for (a, b), (c, d), la, lb in zip(domains, domains[1:], labels, labels[1:]):
        assert b < c, 'restraint boxes %s %s and %s %s overlap' % (la, [a, b], lb, [c, d])
    return domains, labels


# key, fl_start, fl_end, box_nm, units_present (base-8 filter), needs_go.
# Spans/boxes/units copied verbatim from each parent set so the only
# difference from the parent is the presence of the KH boxes.
CONSTRUCTS_KHR = [
    {'key': 'md3_wwe_full_khr', 'fl_start': 1207, 'fl_end': 1602, 'box': 70,
     'units': ('md3', 'khb-kh8', 'wwe'), 'needs_go': False},
    {'key': 'md2_wwe_full_khr', 'fl_start': 1004, 'fl_end': 1602, 'box': 80,
     'units': ('md2', 'md3', 'khb-kh8', 'wwe'), 'needs_go': False},
    {'key': 'md3_art_full_khr', 'fl_start': 1207, 'fl_end': 1801, 'box': 80,
     'units': ('md3', 'khb-kh8', 'wwe', 'art'), 'needs_go': False},
    {'key': 'md2_art_full_khr', 'fl_start': 1004, 'fl_end': 1801, 'box': 90,
     'units': ('md2', 'md3', 'khb-kh8', 'wwe', 'art'), 'needs_go': False},
    {'key': 'mka_wwe_full_khr', 'fl_start': 790, 'fl_end': 1602, 'box': 90,
     'units': ('md1l1', 'md2', 'md3', 'khb-kh8', 'wwe'), 'needs_go': False},
    {'key': 'mka_full_khr', 'fl_start': 790, 'fl_end': 1801, 'box': 100,
     'units': ('md1l1', 'md2', 'md3', 'wwe', 'art'), 'needs_go': False},
    {'key': 'core_wwe_full_go_khr', 'fl_start': 738, 'fl_end': 1602, 'box': 110,
     'units': ('kh7a', 'md1l1', 'md2', 'md3', 'khb-kh8', 'wwe'), 'needs_go': True},
    {'key': 'core_full_go_khr', 'fl_start': 738, 'fl_end': 1801, 'box': 120,
     'units': ('kh7a', 'md1l1', 'md2', 'md3', 'khb-kh8', 'wwe', 'art'),
     'needs_go': True},
    {'key': 'kh1_wwe_full_khr', 'fl_start': 315, 'fl_end': 1602, 'box': 200,
     'units': ('kh1-kh6', 'kh7a', 'md1l1', 'md2', 'md3', 'khb-kh8', 'wwe'),
     'needs_go': True},
    {'key': 'kh1_art_full_khr', 'fl_start': 315, 'fl_end': 1801, 'box': 250,
     'units': ('kh1-kh6', 'kh7a', 'md1l1', 'md2', 'md3', 'khb-kh8', 'wwe', 'art'),
     'needs_go': True},
    {'key': 'fl_wwe_full_go_khr', 'fl_start': 1, 'fl_end': 1602, 'box': 280,
     'units': ('rrm1', 'rrm2', 'rrm3', 'kh1-kh6', 'kh7a', 'md1l1', 'md2', 'md3',
               'khb-kh8', 'wwe'), 'needs_go': True},
    {'key': 'fl_full_go_khr', 'fl_start': 1, 'fl_end': 1801, 'box': 300,
     'units': ('rrm1', 'rrm2', 'rrm3', 'kh1-kh6', 'kh7a', 'md1l1', 'md2', 'md3',
               'khb-kh8', 'wwe', 'art'), 'needs_go': True},
]

# 60 replicates at once on pollux's 256 cores.
THREADS_KHR = 4

if __name__ == '__main__':
    pefc.restraint_cores = restraint_cores_khr
    pefc.THREADS = THREADS_KHR
    only = set(sys.argv[1:])
    for spec in CONSTRUCTS_KHR:
        if only and spec['key'] not in only:
            continue
        pefc.prepare_one(spec)
    print('\n%d sets prepared, %d threads/replicate.'
          % (len(only) or len(CONSTRUCTS_KHR), THREADS_KHR))
