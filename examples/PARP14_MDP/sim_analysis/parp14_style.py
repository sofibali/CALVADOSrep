"""Figure scheme for the PARP14 CG-MD campaign.

This module defines NO colours. Every hue comes from ``parp14_colors.py``,
which is the project design system ("PARP14 Figures") and is the single
source of truth across the figures, the E. coli expression viewer and the
tiling-library viewer. If a colour is not in that module it does not belong
in a figure. What lives here is the figure mechanics the design system does
not cover: how a domain is ordered on an axis, which marker shape carries it
as a second channel, and when a domain pair is excluded from a contact
statistic.

Earlier revisions of this file carried an invented five-hue palette. It was
wrong - it recoloured MD1-MD3 away from the project scheme - and it is gone.
"""

import parp14_colors as PC

# --------------------------------------------------------------------------
# Domains: identity, order, names
# --------------------------------------------------------------------------
# The design system's locked N->C order. Note where KH_b falls: the KH module
# is SPLIT by the macrodomains (KH_b is residues 1389-1533, after MD3 ends at
# 1388). Any axis that sorts domain labels alphabetically destroys this and
# must not be used.
DOMAIN = dict(PC.DOMAIN)
DOMAIN_ORDER = list(PC.DOMAIN_ORDER)

# The analysis tree (sim_registry.DOMAIN_UNITS) names its units differently
# from the design system. This is the only place the two vocabularies meet.
# KH note: the registry's 'kh1-kh6' unit spans KH1-KH6 while the design
# system's cloning groups split at KH4/KH5, so the mapping below is by
# position, not by an exact residue match - kh1-kh6 takes the darkest teal
# step, kh7a the mid step, khb-kh8 the lightest. The three-step ramp and the
# N->C reading are preserved; the group boundaries are not.
UNIT_TO_DOMAIN = {
    'rrm1': 'RRM1', 'rrm2': 'RRM2', 'rrm3': 'RRM3',
    'kh1-kh6': 'KH_N', 'kh7a': 'KH_Ca', 'khb-kh8': 'KH_b',
    'md1': 'MD1', 'md2': 'MD2', 'md3': 'MD3',
    'wwe': 'WWE', 'art': 'ART',
}
# Labels as they appear in the committed analysis CSVs, to the same names.
LABEL_TO_DOMAIN = {k.upper(): v for k, v in UNIT_TO_DOMAIN.items()}
LABEL_TO_DOMAIN.update({
    'KH1-KH6': 'KH_N', 'KHb-KH8': 'KH_b', 'KH7a': 'KH_Ca',
    'MD1': 'MD1', 'MD2': 'MD2', 'MD3': 'MD3', 'WWE': 'WWE', 'ART': 'ART',
    'RRM1': 'RRM1', 'RRM2': 'RRM2', 'RRM3': 'RRM3',
})

#: The five catalytic sites, N->C. MD1 erases, MD2/MD3/WWE read, ART writes -
#: which is what the design system's hues say, so the colour already carries
#: the role and the caption does not have to.
SITE_ORDER = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
SITE = {s: DOMAIN[s] for s in SITE_ORDER}

#: Sites reported in ACCESSIBILITY figures. WWE is excluded by project
#: decision: it is assigned by alignment to RNF146 (PDB 3V3L) and has never
#: been observed in PARP14, so an accessibility number for it is a number for
#: a hypothesised pocket. It is still drawn wherever a figure reports what a
#: construct CONTAINS (the architecture ribbon, the construct map) or where
#: domains interact (the contact map) - there the claim is about the chain,
#: not about a catalytic site.
ACC_EXCLUDED = {'WWE'}
ACC_SITES = [x for x in SITE_ORDER if x not in ACC_EXCLUDED]
ACC_NOTE = ('WWE is excluded from every accessibility panel: it is assigned '
            'by alignment to RNF146 (PDB 3V3L), never observed in PARP14, so '
            'an accessibility value for it describes a hypothesised pocket.')

#: Shape is the second channel. The design system notes MD1->MD2 is the one
#: domain pair legal only with a label (CVD dE 6.3); a distinct marker per
#: site satisfies that everywhere, in every panel, without exception.
SITE_MK = {'MD1': 'o', 'MD2': 's', 'MD3': '^', 'WWE': 'D', 'ART': 'v'}

#: WWE is assigned by alignment to RNF146 (PDB 3V3L), not observed. Every key
#: that lists it carries a dagger and every legend says so in words.
SITE_NOTE = {'WWE': 'assigned by alignment to RNF146 (PDB 3V3L), not observed'}


def site_label(site, dagger=True):
    return site + ('†' if dagger and site in SITE_NOTE else '')


def canonical(name):
    """A label from anywhere in the tree -> its design-system domain name.

    The analysis tree spells its units lowercase ('kh1-kh6'), the committed
    CSVs spell them mixed ('KHb-KH8'), and the design system uses its own
    names ('KH_b'). Everything is matched case-insensitively here so no
    caller has to know which spelling it holds.
    """
    if name in DOMAIN:
        return name
    for key in (name, str(name).lower(), str(name).upper()):
        if key in UNIT_TO_DOMAIN:
            return UNIT_TO_DOMAIN[key]
        if key in LABEL_TO_DOMAIN:
            return LABEL_TO_DOMAIN[key]
    low = str(name).lower()
    for k, v in UNIT_TO_DOMAIN.items():
        if k.lower() == low:
            return v
    for k, v in LABEL_TO_DOMAIN.items():
        if k.lower() == low:
            return v
    return name


def order_domains(names):
    """Sort domain labels N->C. Use this instead of sorted() on any axis."""
    rank = {d: i for i, d in enumerate(DOMAIN_ORDER)}
    return sorted(names, key=lambda n: (rank.get(canonical(n), len(rank)),
                                        str(n)))


def domain_color(name, default=None):
    return DOMAIN.get(canonical(name), default or INK_2)


# --------------------------------------------------------------------------
# The tether rule
# --------------------------------------------------------------------------
def tethered(name_i, name_j, order=None):
    """True when the backbone, not the fold, puts two domains in contact.

    Two domains with no other domain between them in the N->C order are
    joined by a linker and their surfaces are held together whatever the
    tertiary architecture does. A contact between them is therefore not
    evidence about architecture, and it is excluded from the contact
    statistic and masked in the contact map.

    This replaces an earlier residue-gap threshold (gap <= 5), which was
    wrong in both directions: it is an arbitrary cut, and it misclassified
    MD2-MD3 as distal because their linker is 13 residues (MD2 ends 1193,
    MD3 starts 1207) even though no domain lies between them.
    """
    seq = list(order or DOMAIN_ORDER)
    rank = {d: i for i, d in enumerate(seq)}
    a = rank.get(canonical(name_i))
    b = rank.get(canonical(name_j))
    if a is None or b is None:
        return False
    return abs(a - b) == 1


def restrained_domain_pairs(restraint_file, domain_spans):
    """Domain pairs that a restraint file welds together, read from the file.

    Maps every restrained residue onto its domain and returns the set of
    domain pairs that carry at least one restrained residue pair. Nothing is
    hardcoded: if the weld moves, this moves with it.
    """
    pairs = set()

    def dom_of(res):
        for u, (lo, hi) in domain_spans.items():
            if lo <= res <= hi:
                return canonical(u)
        return None

    with open(restraint_file) as fh:
        for line in fh:
            parts = [p.strip() for p in line.strip().split('|')]
            if len(parts) != 3:
                continue
            try:
                a = dom_of(int(parts[0].split()[-1]))
                b = dom_of(int(parts[1].split()[-1]))
            except (ValueError, IndexError):
                continue
            if a and b and a != b:
                pairs.add(frozenset((a, b)))
    return pairs


def enforced(name_i, name_j, welded, order=None):
    """How a domain pair's contact is produced, if the model produces it.

    Returns 'backbone' - consecutive domains, held together by their linker
            'weld'     - the two domains are directly restrained together
            None       - free to vary; only this kind is evidence

    One rule covers both: the pair is joined by an edge the model imposes.
    A backbone bond and a Go-model weld are the same thing here - a degree of
    freedom the simulation never had to sample - so a contact across either
    is an input, not a result.
    """
    seq = list(order or DOMAIN_ORDER)
    rank = {d: i for i, d in enumerate(seq)}
    a, b = canonical(name_i), canonical(name_j)
    if a not in rank or b not in rank:
        return None
    if abs(rank[a] - rank[b]) == 1:
        return 'backbone'
    if frozenset((a, b)) in welded:
        return 'weld'
    return None


def weld_adjacent(name_i, name_j, welded, order=None):
    """A pair one step removed from the weld: one member is bonded to a
    welded domain and the other IS its weld partner.

    Not excluded - a second-order consequence is not automatically a forced
    one, and the measured values show it: KH1-KH6/KHb-KH8 saturates at
    0.9996 while MD1/KHb-KH8 sits at 0.59. Flagged so the reader can see
    which distal values stand next to the weld, and the legend reports the
    group mean with and without them.
    """
    seq = list(order or DOMAIN_ORDER)
    rank = {d: i for i, d in enumerate(seq)}
    a, b = canonical(name_i), canonical(name_j)
    if a not in rank or b not in rank:
        return False
    if enforced(a, b, welded, seq):
        return False

    def bonded(x, y):
        return abs(rank[x] - rank[y]) == 1

    for mid in seq:
        if mid in (a, b):
            continue
        if ((bonded(a, mid) and frozenset((mid, b)) in welded)
                or (frozenset((a, mid)) in welded and bonded(mid, b))):
            return True
    return False


TETHER_RULE = ('domains with no other domain between them in the N->C order; '
               'their contact is enforced by the connecting linker')

# --------------------------------------------------------------------------
# Non-domain encodings
# --------------------------------------------------------------------------
# Two-group contrasts that are NOT domains (restraint type, kept vs dropped,
# tethered vs distal) take the two poles of the project diverging ramp plus
# the neutral linker gray. Never use these in a panel that also colours
# domains: the cool pole sits near MD1 blue.
SLOT = {'a': '#2A78D6', 'b': '#EC835A', 'neutral': PC.NEUTRAL['linker']}
KEPT, DROPPED = SLOT['a'], SLOT['neutral']
INFORMATIVE, UNINFORMATIVE = SLOT['a'], SLOT['neutral']
RESTRAINT = {'harmonic': SLOT['a'], 'go': SLOT['b']}
GROUP = {'adjacent': SLOT['neutral'], 'distal': SLOT['a'],
         'tethered': SLOT['neutral']}

# Context bands behind a construct map: present/absent and the non-catalytic
# accessory domains, drawn recessively so the sites read on top of them.
CTX = {'rrm': '#E6E2D8', 'kh': '#DCDCD4', 'flank': PC.NEUTRAL['linker'],
       'linker': PC.NEUTRAL['linker'], 'present': '#ECE9E4',
       'absent': '#FFFFFF', 'masked': '#F2F0EC'}

INK = PC.INK['primary']
INK_2 = PC.INK['secondary']
INK_3 = PC.INK['muted']
RULE = PC.INK['baseline']
GRID = PC.INK['gridline']
SURFACE = '#FFFFFF'
EDGE = '#00000040'
ACTIVE_SITE = PC.NEUTRAL['active_site']

SEQ = list(PC._SEQUENTIAL_STOPS)
DIV = {'low': PC._DIVERGING_STOPS[0], 'mid': PC.DIVERGING_MIDPOINT_LIGHT,
       'high': PC._DIVERGING_STOPS[-1]}
STATUS = dict(PC.STATUS)
STATUS.setdefault('pass', PC.STATUS['good'])
STATUS.setdefault('warn', PC.STATUS['warning'])
STATUS.setdefault('fail', PC.STATUS['critical'])

# --------------------------------------------------------------------------
# Figure chrome
# --------------------------------------------------------------------------
# Mirrors parp14.mplstyle from the design system (fonts, 1 pt lines, spines,
# export defaults), with the colour-bearing entries bound to INK above and
# titles switched off: these figures carry their text in the legend file, so
# a stray title is drawn at size 0.
RC = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 9,
    'axes.labelsize': 9, 'axes.labelcolor': INK,
    'axes.linewidth': 1.0, 'axes.edgecolor': INK,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.facecolor': SURFACE, 'axes.titlesize': 0,
    'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'xtick.major.width': 1.0, 'ytick.major.width': 1.0,
    'xtick.color': INK_2, 'ytick.color': INK_2,
    'text.color': INK,
    'legend.fontsize': 8.5, 'legend.frameon': False,
    'grid.color': GRID, 'grid.linewidth': 0.5,
    'lines.linewidth': 1.0, 'lines.markersize': 6,
    'patch.linewidth': 0.8,
    'figure.facecolor': SURFACE, 'figure.dpi': 150,
    'savefig.facecolor': SURFACE, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
}


def apply():
    """Install the scheme. Call once, before anything is drawn."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(RC)
    return plt



# ---------------------------------------------------------------------------
# Figure proportions.
#
# Every figure's aspect ratio is a ratio of two Fibonacci numbers, so the set
# shares a small family of proportions instead of carrying whatever width and
# height each script happened to be written with. 13:8 and 21:13 are the two
# closest approximations to the golden ratio available from the sequence.
#
# fig_size(a, b, width=W) keeps a figure's established width and moves only
# its height onto the ratio, which is what retrofitting an existing panel
# wants: the column measure stays put and nothing reflows sideways.
# ---------------------------------------------------------------------------
FIB = (1, 2, 3, 5, 8, 13, 21, 34, 55)
FIB_UNIT = 0.57          # inches per Fibonacci unit

#: Named proportions, widest to tallest.
PROPORTION = {
    'frieze':    (34, 8),    # 4.250 - a long row of small panels
    'panorama':  (21, 8),    # 2.625 - a row of three or four panels
    'wide':      (13, 5),    # 2.600
    'golden':    (13, 8),    # 1.625 - the default for a single plot
    'phi':       (21, 13),   # 1.615
    'landscape': (8, 5),     # 1.600
    'square':    (8, 8),     # 1.000
    'portrait':  (5, 8),     # 0.625
    'column':    (8, 13),    # 0.615 - a tall stack
    'tower':     (8, 21),    # 0.381
}


def fig_size(a, b=None, width=None, unit=FIB_UNIT):
    """A figure size on the Fibonacci grid.

    fig_size('golden')            -> (7.41, 4.56)
    fig_size(21, 8)               -> (11.97, 4.56)
    fig_size(21, 8, width=11.6)   -> (11.60, 4.42)   keeps an existing width
    """
    if isinstance(a, str):
        a, b = PROPORTION[a]
    if a not in FIB or b not in FIB:
        raise ValueError('%r:%r is not a ratio of Fibonacci numbers; '
                         'pick from %r' % (a, b, FIB))
    if width is not None:
        return (float(width), float(width) * b / a)
    return (a * unit, b * unit)


def snap_proportion(w, h):
    """The Fibonacci pair whose ratio is closest to this one, and its error."""
    import math
    best, err = None, None
    for a in FIB:
        for b in FIB:
            e = abs(math.log((a / b) / (w / h)))
            if err is None or e < err:
                best, err = (a, b), e
    return best, err


def seq_cmap(n=256):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('parp14_seq', SEQ, N=n)


def div_cmap(n=256):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(
        'parp14_div', list(PC._DIVERGING_STOPS), N=n)


def site_kw(site, filled=True, size=6):
    """Marker keywords for one site: colour AND shape, plus the relief edge."""
    return dict(marker=SITE_MK[site], markersize=size, color=SITE[site],
                markerfacecolor=SITE[site], markeredgecolor=SITE[site],
                markeredgewidth=0.6)


def site_handles(sites=None, dagger=True):
    """Legend handles carrying colour and shape together."""
    from matplotlib.lines import Line2D
    return [Line2D([], [], linestyle='none', label=site_label(s, dagger),
                   marker=SITE_MK[s], markersize=6, markerfacecolor=SITE[s],
                   markeredgecolor=SITE[s], markeredgewidth=1.0)
            for s in (sites or SITE_ORDER)]


def domain_handles(names, labels=None):
    """Legend handles for arbitrary domains, drawn as filled patches."""
    from matplotlib.patches import Patch
    names = order_domains(names)
    labs = labels or {}
    return [Patch(facecolor=domain_color(n), edgecolor='none',
                  label=labs.get(n, n)) for n in names]


def panel_letter(fig, ax, letter, dx=0.0):
    """Panel letters live in figure space, clear of the axes and its labels."""
    fig.text(0.013 + dx, ax.get_position().y1, letter, fontsize=13,
             fontweight='bold', va='top', ha='left', color=INK)


def ref_line(ax, value, axis='y', label=None):
    """A threshold is ink and dashed - never a series colour."""
    f = ax.axhline if axis == 'y' else ax.axvline
    f(value, color=INK, lw=1.0, ls='--', zorder=1, alpha=0.65)
    if label:
        (ax.text(0.995, value, label, transform=ax.get_yaxis_transform(),
                 ha='right', va='bottom', fontsize=7.5, color=INK_2)
         if axis == 'y' else
         ax.text(value, 0.995, label, transform=ax.get_xaxis_transform(),
                 ha='left', va='top', fontsize=7.5, color=INK_2))
