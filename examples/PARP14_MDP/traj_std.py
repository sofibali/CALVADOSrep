#!/usr/bin/env python
"""One trajectory-processing policy for the whole PARP14 campaign.

WHY THIS EXISTS
---------------
Two defects made measurements non-comparable across sets.

1. Equilibration was discarded as a fixed FRAME count (SKIP_FRAMES = 50), not a
   fixed TIME. Frame spacing is not constant across the campaign, so the same
   constant threw away different amounts of simulation in different sets.

2. Frame spacing was then hardcoded per script, and the values disagreed with
   the runs. convergence_probe.py carried
       {'fl_go': 0.02, 'fl_optimized': 0.05, 'md_full': 0.1}
   while every one of those runs writes a frame every wfreq=1000 steps at
   dt = 0.01 ps, i.e. 0.01 ns/frame. Reported timescales were 2-10x too long.

So: frame spacing is READ FROM THE RUN, never assumed, and equilibration is
discarded as a TIME.

    ns_per_frame = wfreq * dt / 1000      (config.yaml of that replicate)

A run shorter than its family's equilibration time is NOT silently included
with whatever frames it has. describe() marks it ok=False and callers must skip
it and report it as excluded. Quietly averaging a 35 ns run into a statistic
that discards 350 ns is how a start-structure artefact becomes a result.
"""
import os, glob
import yaml

# ---------------------------------------------------------------- policy ----
# Equilibration time to discard, per simulation family. Each value is measured,
# not assumed; see the note beside it.
EQ_NS = {
    # AF3-docked ternary/binary complexes. The docked pose is an artefact of the
    # starting model: md3_onset.csv shows the MD3-occluding configuration present
    # at t=0 in every replicate that has it, decaying to zero by 100-350 ns.
    'docked_complex': 350.0,
    # CALVADOS single-chain conformational sets, started from TICA-clustered
    # conformers rather than a docked pose. MEASURED, not inherited. Scanning
    # the opening 100 ns of 7 sets in 2 ns windows (equilibration_fine.csv)
    # gives a median settle time of 1 ns and a 90th percentile of 46 ns, with
    # the only clear monotone transients in the first 6-16 ns, concentrated in
    # MD1 (the enclosed site). A 50 ns scan over the full runs
    # (equilibration_scan.csv) found no first-window deviation beyond 1.9 SD in
    # any of 15 set/site series. 20 ns covers every clear transient.
    #
    # The docked_complex value of 350 ns MUST NOT be transplanted here. These
    # runs do not start from an artefactual pose, and a 350 ns cut would delete
    # core, fl, noart, norrm, fl_optimized and 20 of 25 md_full replicates
    # (125 of 211) to remove a transient that is not there.
    'single_chain': 20.0,
    # HyRes restrained runs: folds are held by restraints from frame 0 and the
    # gate measures internal distortion, so only the thermostat burn-in matters.
    'hyres': 20.0,
    # Slab/coexistence runs: density profile needs the slab to form.
    'slab': 200.0,
}

# A run must retain at least this much post-equilibration time to be usable.
# Below this a replicate is unusable. Between MIN and THIN it is kept but
# flagged: the four 30-42 ns sets have 25 replicates each, so their aggregate
# post-cut sampling is substantial even though each run alone is short.
MIN_USABLE_NS = 5.0
THIN_USABLE_NS = 50.0

FAMILY_BY_PATH = (
    ('complex/binding', 'docked_complex'),
    ('complex/hyres',   'hyres'),
    ('hyres/runs',      'hyres'),
    ('slab',            'slab'),
)


def family(rep_dir):
    """Which equilibration policy applies to this replicate directory."""
    p = os.path.abspath(rep_dir).replace(os.sep, '/')
    for frag, fam in FAMILY_BY_PATH:
        if frag in p:
            return fam
    return 'single_chain'


def ns_per_frame(rep_dir):
    """Frame spacing in ns, read from the replicate's own config.yaml.

    Never guess this. The campaign's hardcoded tables were wrong by 2-10x.
    """
    cfg = os.path.join(rep_dir, 'config.yaml')
    if not os.path.exists(cfg):
        raise FileNotFoundError(
            f'no config.yaml in {rep_dir}; frame spacing cannot be established '
            f'and must not be assumed')
    c = yaml.safe_load(open(cfg)) or {}
    wfreq = c.get('wfreq')
    dt = c.get('dt', 0.01)          # CALVADOS LangevinMiddleIntegrator default, ps
    if not wfreq:
        raise ValueError(f'config.yaml in {rep_dir} has no wfreq')
    return float(wfreq) * float(dt) / 1000.0


def trajectory(rep_dir):
    """(topology, trajectory) paths for a replicate, or (None, None)."""
    dcds = [x for x in glob.glob(os.path.join(rep_dir, '*.dcd'))
            if 'backup' not in os.path.basename(x)]
    top = os.path.join(rep_dir, 'checkpoint.pdb')
    if not os.path.exists(top):
        cands = sorted(glob.glob(os.path.join(rep_dir, '*.pdb')))
        top = cands[0] if cands else None
    if not dcds or not top:
        return None, None
    return top, sorted(dcds)[0]


def describe(rep_dir, n_frames=None, eq_ns=None):
    """What this replicate contributes under the standard policy.

    Returns a dict with ok=False and a reason when the run is too short to
    survive its own equilibration cut. Callers must skip those and report them.
    """
    top, dcd = trajectory(rep_dir)
    fam = family(rep_dir)
    eq = EQ_NS.get(fam) if eq_ns is None else eq_ns
    d = dict(rep=os.path.basename(rep_dir.rstrip('/')), family=fam,
             eq_ns=eq, top=top, dcd=dcd, ok=False, reason='')
    if top is None:
        d['reason'] = 'no trajectory'
        return d
    if eq is None:
        d['reason'] = f'no equilibration time set for family {fam!r}'
        return d
    try:
        f = ns_per_frame(rep_dir)
    except Exception as e:
        d['reason'] = str(e)
        return d
    if n_frames is None:
        import warnings
        warnings.filterwarnings('ignore')
        import MDAnalysis as mda
        n_frames = len(mda.Universe(top, dcd).trajectory)
    total = n_frames * f
    n_eq = int(round(eq / f))
    usable = max(0.0, total - eq)
    d.update(ns_per_frame=f, n_frames=int(n_frames), total_ns=total,
             first_frame=n_eq, n_usable=max(0, int(n_frames) - n_eq),
             usable_ns=usable)
    if usable < MIN_USABLE_NS:
        d['reason'] = (f'{total:.0f} ns run leaves {usable:.0f} ns after a '
                       f'{eq:.0f} ns cut (need {MIN_USABLE_NS:.0f} ns)')
        return d
    d['ok'] = True
    d['thin'] = usable < THIN_USABLE_NS
    return d


def iter_frames(rep_dir, target_frames=None, eq_ns=None):
    """Yield (t_ns, universe) for post-equilibration frames only.

    The stride is chosen PER REPLICATE so that runs of different length each
    contribute about target_frames samples, which keeps a 2 us run from
    outweighing a 1 us run purely by frame count.
    """
    import warnings
    warnings.filterwarnings('ignore')
    import MDAnalysis as mda
    info = describe(rep_dir, eq_ns=eq_ns)
    if not info['ok']:
        raise ValueError(f"{rep_dir}: {info['reason']}")
    u = mda.Universe(info['top'], info['dcd'])
    f, start = info['ns_per_frame'], info['first_frame']
    stride = 1
    if target_frames:
        stride = max(1, (len(u.trajectory) - start) // target_frames)
    for k, ts in enumerate(u.trajectory[start::stride]):
        yield (start + k * stride) * f, u


def survey(set_dir, eq_ns=None):
    """describe() every replicate under a set directory."""
    reps = sorted(d for d in glob.glob(os.path.join(set_dir, '*')) if os.path.isdir(d))
    return [describe(r, eq_ns=eq_ns) for r in reps
            if glob.glob(os.path.join(r, '*.dcd'))]


# ------------------------------------------------------- SAA normalisation ---
# f4_analysis moved into the campaign folder; derive the path from this
# file's own location rather than a home-relative absolute path.
_REF_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         'f4_analysis', 'saa_open_reference.json')


def open_reference(path=_REF_JSON):
    """SAA of each site with ONLY its own domain present (isolated open state).

    Raw SAA is not comparable between sites. On the AlphaFold reference the
    intrinsic values span 0.510 (MD1, a deep cleft) to 0.980 (WWE, barely a
    pocket at all in a CA representation) -- a 1.9x spread that is pocket
    geometry, not context. Dividing it out gives f_open, the fraction of the
    site's own natural opening that survives in context, which is comparable
    across sites and across constructs.
    """
    import json
    with open(path) as fh:
        return {k: v['saa_ref'] for k, v in json.load(fh).items()}


def f_open(saa_value, site, ref=None):
    """Normalise a raw SAA to the site's isolated-domain open state."""
    ref = ref or open_reference()
    r = ref.get(site)
    if not r:
        raise KeyError(f'no open-state reference for site {site!r}')
    return saa_value / r
