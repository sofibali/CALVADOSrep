"""
PARP14 project color palette — single source of truth (v3).

Domain order (N -> C terminus): RRM1, RRM2, RRM3, KH_N, KH_Ca, MD1, MD2, MD3,
KH_b, WWE, ART.

Colored by functional role: eraser (MD1), reader (MD2, MD3, WWE), writer
(ART). RRM/KH are accessory, non-catalytic RNA-binding domains with their own
hues. Validated for colorblind-safety (CVD Delta E, OKLab) and contrast on
every boundary where two domain families sit next to each other in the real
sequence — see STYLE_GUIDE.md for the numbers.

Usage:
    from parp14_colors import DOMAIN, CONSTRUCT

    ax.plot(x, y, color=DOMAIN["ART"])
    ax.bar(labels, values, color=[CONSTRUCT[name] for name in labels])
"""

import re

from matplotlib.colors import LinearSegmentedColormap

# ---------------------------------------------------------------------------
# 1. Domain identity — locked, in N->C order. Each cross-family boundary in
#    this sequence (RRM3|KH_N, KH_Ca|MD1, MD1|MD2, MD3|KH_b, KH_b|WWE,
#    WWE|ART) is individually validated as an adjacent categorical pair.
#    RRM1-3 and KH_N/KH_Ca/KH_b are each a same-hue ordinal ramp (validated
#    with --ordinal), not independent categorical colors.
# ---------------------------------------------------------------------------
DOMAIN = {
    "RRM1": "#93700F",   # RNA-interacting — gold, darkest step
    "RRM2": "#B88C13",   # RNA-interacting — gold, mid step
    "RRM3": "#DDA816",   # RNA-interacting — gold, lightest step
    "KH_N": "#117C60",   # KH1-KH4 cloning group — teal-green, darkest step
    "KH_Ca": "#16A07B",  # KH5-KH7a cloning group — teal-green, mid step
    "MD1": "#0072B2",    # eraser (macrodomain hydrolase) — blue
    "MD2": "#6A3FA0",    # reader (macrodomain) — purple
    "MD3": "#B31973",   # reader (macrodomain) — magenta
    "KH_b": "#1CC497",   # KH7b-KH8 cloning group — teal-green, lightest step
    "WWE": "#F584CF",    # reader (different fold) — pink
    "ART": "#C8481A",    # writer (catalytic ADP-ribosyltransferase) — warm red-orange
}

# KH copies: modeling uses each copy; cloning groups them. Colour = group.
# (Domain_boundries.csv calls KH7b "KHb".)
KH_GROUPS = {
    "KH_N": ["KH1", "KH2", "KH3", "KH4"],
    "KH_Ca": ["KH5", "KH6", "KH7a"],
    "KH_b": ["KH7b", "KH8"],
}

DOMAIN_ORDER = ["RRM1", "RRM2", "RRM3", "KH_N", "KH_Ca", "MD1", "MD2", "MD3", "KH_b", "WWE", "ART"]

# Role groupings, for coloring/labeling by function rather than specific domain.
ROLE = {
    "eraser": ["MD1"],
    "reader": ["MD2", "MD3", "WWE"],
    "writer": ["ART"],
    "RNA-interacting": ["RRM1", "RRM2", "RRM3", "KH_N", "KH_Ca", "KH_b"],
}

# Structural / accessory elements — never used for domain identity itself.
NEUTRAL = {
    "linker": "#9A9A9A",
    "active_site": "#2B2B2B",
}

# NOTE on MD2 / MD3 / WWE: each reader has its own color NAME — purple,
# magenta, pink — so a talk never needs "the lighter purple". Pink is the
# lightest of the three and takes a black label where the others take white.

# ---------------------------------------------------------------------------
# 2. Constructs — colour says what a construct IS, so the scheme never runs
#    out and never needs re-validating as the library grows:
#      a single domain      -> exactly DOMAIN[name]
#      full length          -> black;  empty vector -> light gray
#      anything else        -> one of four composition classes, below
# ---------------------------------------------------------------------------
CONSTRUCT_EV = "#CFCFCF"
CONSTRUCT_FL = "#000000"

# Muted on purpose: each is >= dE 7 from every DOMAIN colour (normal and
# simulated deuteranope/protanope/tritanope vision), so a class fill is never
# mistaken for a domain. They differ from each other in lightness too.
CLASS = {
    "no_writer": "#623D37",       # brown      — no ART
    "no_eraser": "#2F5E6A",       # deep teal  — no MD1, writer present
    "reader_limited": "#2F2F6A",  # navy       — <=1 reader, writer + eraser present
    "all_roles": "#697E96",       # steel      — all three roles, >=2 readers
}

READERS = ("MD2", "MD3", "WWE")


def construct_class(name):
    """Which composition class a multi-domain construct belongs to.

    Checked in order: a construct missing the writer is 'no_writer' even if it
    is also short on readers — the missing writer is the bigger fact.
    """
    parts = [p for p in re.split(r"[-+_ ]+", name) if p]
    if "ART" not in parts:
        return "no_writer"
    if "MD1" not in parts:
        return "no_eraser"
    if sum(p in READERS for p in parts) <= 1:
        return "reader_limited"
    return "all_roles"


def construct_colors(constructs):
    """Map a figure's construct names to colors.

    Single domains take their domain color, EV/FL are fixed, and every
    combination takes its composition class — the same color in every figure.

        colors = construct_colors(["EV", "MD2", "MD2-ART", "FL"])
        ax.bar(names, values, color=[colors[n] for n in names])
    """
    out = {}
    for name in constructs:
        if name == "EV":
            out[name] = CONSTRUCT_EV
        elif name == "FL":
            out[name] = CONSTRUCT_FL
        elif name in DOMAIN:
            out[name] = DOMAIN[name]
        else:
            out[name] = CLASS[construct_class(name)]
    return out


# Bars never exceed 36 pt, and the gap between bars never exceeds one bar
# width. With few constructs, shrink the axes rather than fattening the bars.
BAR_MAX_WIDTH_PT = 36


def bar_geometry(n_bars, axes_width_pt):
    """Return (bar_width_pt, plot_width_pt) obeying both rules."""
    slot = axes_width_pt / max(n_bars, 1)
    bar = min(slot * 0.5 if slot > 2 * BAR_MAX_WIDTH_PT else slot - 2, BAR_MAX_WIDTH_PT)
    return bar, min(axes_width_pt, 2 * bar * n_bars)

# ---------------------------------------------------------------------------
# 3. Sequential colormap — magnitude (contact maps, distance matrices,
#    expression heatmaps). Replaces 'jet'.
# ---------------------------------------------------------------------------
_SEQUENTIAL_STOPS = [
    "#CDE2FB", "#86B6EF", "#3987E5", "#2A78D6", "#256ABF", "#184F95", "#0D366B",
]
SEQUENTIAL_CMAP = LinearSegmentedColormap.from_list("parp14_sequential", _SEQUENTIAL_STOPS)

# ---------------------------------------------------------------------------
# 4. Diverging colormap — polarity (difference maps, fold-change, residuals).
# ---------------------------------------------------------------------------
_DIVERGING_STOPS = [
    "#0D366B", "#2A78D6", "#86B6EF", "#F0EFEC", "#EC835A", "#E34948", "#8A1F1F",
]
DIVERGING_CMAP = LinearSegmentedColormap.from_list("parp14_diverging", _DIVERGING_STOPS)

DIVERGING_MIDPOINT_LIGHT = "#F0EFEC"
DIVERGING_MIDPOINT_DARK = "#383835"

# ---------------------------------------------------------------------------
# 5. Status palette — fixed meaning, reserved (QC pass/fail, hit/no-hit).
# ---------------------------------------------------------------------------
STATUS = {
    "good": "#0CA30C",
    "warning": "#FAB219",
    "serious": "#EC835A",
    "critical": "#D03B3B",
}

# ---------------------------------------------------------------------------
# Chart chrome / ink (axes, gridlines, text)
# ---------------------------------------------------------------------------
INK = {
    "primary": "#0B0B0B",
    "secondary": "#52514E",
    "muted": "#898781",
    "gridline": "#E1E0D9",
    "baseline": "#C3C2B7",
}


def extend_ramp(base_hex: str, n_steps: int, l_min: float = 0.28, l_max: float = 0.72):
    """Generate `n_steps` same-hue swatches from base_hex, light -> dark.

    Use to grow a ramp (e.g. a fourth RRM copy, or more constructs) while
    staying within the validated ordinal-ramp lightness band. Re-run
    scripts/validate_palette.js --ordinal on the result before shipping.
    """
    import colorsys

    r = int(base_hex[1:3], 16) / 255
    g = int(base_hex[3:5], 16) / 255
    b = int(base_hex[5:7], 16) / 255
    h, _, s = colorsys.rgb_to_hls(r, g, b)
    steps = []
    for i in range(n_steps):
        L = l_max - (l_max - l_min) * i / max(n_steps - 1, 1)
        r2, g2, b2 = colorsys.hls_to_rgb(h, L, s)
        steps.append("#{:02x}{:02x}{:02x}".format(int(r2 * 255), int(g2 * 255), int(b2 * 255)))
    return steps
