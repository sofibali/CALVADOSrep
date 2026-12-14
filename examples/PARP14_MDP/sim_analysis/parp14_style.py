"""PARP14 figure design scheme - the single source of truth for colour and style.

Every figure in this campaign imports from here. Nothing below is a matter of
taste: the categorical palette was chosen by running the colour validator rather
than by eye, and the output is recorded in VALIDATION at the bottom of this
docstring.

THE RULES
  1. Colour carries identity only for the five catalytic sites. Everything else
     - context domains, thresholds, reference lines, "kept vs dropped" splits -
     is neutral or uses a hue no site owns.
  2. The five site hues are fixed and never cycled or reordered. A sixth series
     does not get a new hue; it folds into a neutral or gets its own panel.
  3. Sites also carry a MARKER SHAPE (SITE_MK). In any panel where sites appear
     as points, shape is drawn as well as colour, so identity never rests on
     colour alone. This is what lets five series share one axis.
  4. Sequential data is ONE hue, light to dark (SEQ). Never a rainbow, never
     viridis/magma - those are multi-hue and read as categorical.
  5. Signed data is the diverging pair (DIV) with a NEUTRAL GREY midpoint.
  6. Thresholds and reference lines are ink, dashed. A threshold is not a series
     and must not wear a series colour.
  7. Text - labels, values, keys - wears ink, never the series colour.
  8. Status colours (PASS/FAIL) are reserved and always ship with a word, never
     colour alone. Note ART red and status-critical measure dE 3.8 apart, so a
     status colour is never drawn in a panel that also draws ART.

VALIDATION (dataviz validate_palette.js, light surface #ffffff, 2026-12-14)
  Palette: #6a4ce2,#00b894,#008a17,#f2a600,#ec4647  (MD1, MD2, MD3, WWE, ART)
    [PASS] Lightness band      all 5 inside L 0.43-0.78
    [PASS] Chroma floor        all 5 >= 0.1
    [PASS] CVD separation      worst all-pairs ART<->MD3 dE 8.3 (protan), 8.8 tritan
    [PASS] Normal-vision floor worst all-pairs MD3<->MD2 dE 17.2
    [WARN] Contrast vs surface MD2 2.54, WWE 2.05 below 3:1
  The WARN is answered by the relief rule: every panel using those two ships
  direct labels or its companion stats CSV as the table view, and filled marks
  carry a thin ink edge so they hold their shape against white.

  The previous palette (#5B2C83 MD1, #2E86AB MD2, #26A96C MD3, #8A8A8A WWE,
  #C8481A ART) FAILED four of the five checks: MD1 outside the lightness band,
  MD2 and WWE below the chroma floor, and WWE<->MD3 at dE 5.0 deutan / 14.4
  normal - below the floor at which full-colour readers can separate a pair.
  Grey for WWE is the specific thing that failed; WWE's status as an inferred
  site is now carried by a footnote and an open marker, not by desaturation.
"""
from __future__ import annotations

# ----------------------------------------------------------------- site identity
SITE_ORDER = ['MD1', 'MD2', 'MD3', 'WWE', 'ART']
SITE = {'MD1': '#6a4ce2',   # violet
        'MD2': '#00b894',   # aqua
        'MD3': '#008a17',   # green
        'WWE': '#f2a600',   # yellow
        'ART': '#ec4647'}   # red
SITE_MK = {'MD1': 'o', 'MD2': 's', 'MD3': '^', 'WWE': 'D', 'ART': 'v'}
# WWE is assigned by alignment to RNF146 (3V3L), not observed. Every key that
# lists it carries a dagger and every legend says so in words. It is NOT drawn
# hollow: a bar cannot be hollow, so that treatment could never have been
# applied in every panel, and a mark that changes between panels is worse than
# one that never changes.
SITE_HOLLOW = set()
SITE_NOTE = {'WWE': 'inferred by alignment to RNF146 (3V3L)'}

# --------------------------------------------------------------- context domains
# Not series: these are the parts of the chain that frame the sites. Deliberately
# desaturated so the figure/ground split is visible at a glance.
CTX = {'rrm': '#dcd8d2', 'kh': '#c3bfb8', 'flank': '#a7a39c',
       'present': '#ece9e4', 'absent': '#ffffff'}

# ------------------------------------------------------------------------- inks
INK = '#191919'          # primary text, reference lines
INK_2 = '#666666'        # secondary text, tick labels
RULE = '#cccccc'         # axis spines
GRID = '#e8e8e8'
SURFACE = '#ffffff'
EDGE = '#19191940'       # thin edge on filled marks (the contrast relief)

# ------------------------------------------------- non-site categorical slots
# Hues no catalytic site owns, for panels where sites are absent.
SLOT = {'a': '#257de0',   # blue
        'b': '#f47230',   # orange
        'c': '#6a4ce2',   # violet (sites absent on these panels)
        'neutral': '#9e9e9e'}
# Named uses, so the same idea is the same colour in every figure.
KEPT, DROPPED = SLOT['a'], SLOT['neutral']          # survives a filter / does not
INFORMATIVE, UNINFORMATIVE = SLOT['a'], SLOT['neutral']
RESTRAINT = {'harmonic': SLOT['a'], 'go': SLOT['b']}
GROUP = {'adjacent': SLOT['a'], 'distal': SLOT['neutral']}

# -------------------------------------------------------------- sequential ramp
# One hue, light to dark. Use SEQ_CMAP for heatmaps.
SEQ = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
DIV = {'low': '#257de0', 'mid': '#efefef', 'high': '#ec4647'}

# ------------------------------------------------------------------- status
STATUS = {'pass': '#0aac23', 'warn': '#fbb315', 'fail': '#dc3c3d'}

RC = {
    'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE,
    'savefig.facecolor': SURFACE, 'savefig.bbox': 'tight',
    'font.size': 9, 'axes.labelsize': 9.5, 'axes.labelcolor': INK,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
    'xtick.color': INK_2, 'ytick.color': INK_2,
    'text.color': INK,
    'legend.fontsize': 8, 'legend.frameon': False,
    'axes.edgecolor': RULE, 'axes.linewidth': 0.8,
    'axes.spines.top': False, 'axes.spines.right': False,
    'grid.color': GRID, 'grid.linewidth': 0.6,
    'lines.linewidth': 1.6, 'lines.markersize': 5,
    'axes.titlesize': 0,   # titles are off by policy; a stray one is invisible
}


def apply():
    """Install the scheme. Call once, before anything is drawn."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(RC)
    return plt


def seq_cmap(n=256):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('parp14_seq', SEQ, N=n)


def div_cmap(n=256):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(
        'parp14_div', [DIV['low'], DIV['mid'], DIV['high']], N=n)


def site_kw(site, filled=True, size=5):
    """Marker keywords for one site: colour AND shape, plus the relief edge."""
    hollow = site in SITE_HOLLOW and filled
    return dict(marker=SITE_MK[site], markersize=size,
                color=SITE[site] if not hollow else SURFACE,
                markerfacecolor=SURFACE if hollow else SITE[site],
                markeredgecolor=SITE[site], markeredgewidth=1.1 if hollow else 0.6)


def site_label(site, dagger=True):
    """The site's name as it appears in a key."""
    return site + ('\u2020' if dagger and site in SITE_NOTE else '')


def site_handles(sites=None, dagger=True):
    """Legend handles carrying colour and shape together."""
    from matplotlib.lines import Line2D
    out = []
    for s in (sites or SITE_ORDER):
        lab = s + ('†' if dagger and s in SITE_NOTE else '')
        out.append(Line2D([], [], linestyle='none', label=lab,
                          marker=SITE_MK[s], markersize=6,
                          markerfacecolor=SURFACE if s in SITE_HOLLOW else SITE[s],
                          markeredgecolor=SITE[s], markeredgewidth=1.0))
    return out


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
