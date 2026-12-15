# PARP14 figures — design system

The single source of truth is [`sim_analysis/parp14_style.py`](../sim_analysis/parp14_style.py).
Every figure script in this campaign imports it, and **no figure script may define
a hue of its own**. If a colour is not in that module, it does not belong in a
figure.

```python
import parp14_style as ST
plt = ST.apply()                      # installs rcParams; call before drawing
ax.scatter(x, y, color=ST.SITE['MD1'], marker=ST.SITE_MK['MD1'])
ax.imshow(M, cmap=ST.seq_cmap())      # magnitude: one hue, light to dark
ST.ref_line(ax, 3.0, axis='y', label='DSS/BS3 ceiling, 3.0 nm')
ST.panel_letter(fig, ax, 'A')
```

## Catalytic sites — colour *and* shape

| site | hex | hue | marker |
|------|-----|-----|--------|
| MD1  | `#6a4ce2` | violet | circle `o` |
| MD2  | `#00b894` | aqua   | square `s` |
| MD3  | `#008a17` | green  | triangle `^` |
| WWE† | `#f2a600` | yellow | diamond `D` |
| ART  | `#ec4647` | red    | inverted triangle `v` |

† WWE is assigned by alignment to RNF146 (PDB 3V3L), not observed. Every key that
lists it carries the dagger (`ST.site_label`) and every legend says so in words.
It is **not** drawn hollow: a bar cannot be hollow, so that treatment could never
have been applied in every panel, and a mark that changes between panels is worse
than one that never changes.

Shape is drawn alongside colour wherever sites appear as points. That is what
lets five series share one axis, and it is also what makes the figures survive
greyscale printing.

## Validation — computed, not eyeballed

Run with the `dataviz` skill's validator, light surface `#ffffff`, all-pairs
list (the figures include scatter and small-multiple forms, so adjacent-only is
not enough):

```
node scripts/validate_palette.js "#6a4ce2,#00b894,#008a17,#f2a600,#ec4647" --mode light --pairs all
  [PASS] Lightness band         all 5 inside L 0.43–0.78
  [PASS] Chroma floor           all 5 >= 0.1
  [PASS] CVD separation         worst all-pairs ART<->MD3  dE 8.3 (protan), 8.8 tritan
  [PASS] Normal-vision floor    worst all-pairs MD3<->MD2  dE 17.2
  [WARN] Contrast vs surface    MD2 2.54, WWE 2.05 below 3:1
```

The WARN is answered by the relief rule: every panel that uses those two ships
direct labels or its companion `stats/*.csv` as the table view, and filled marks
carry a thin ink edge (`ST.EDGE`) so they hold their shape against white.

### What this replaced, and why

The previous palette — MD1 `#5B2C83`, MD2 `#2E86AB`, MD3 `#26A96C`, WWE
`#8A8A8A`, ART `#C8481A` — **failed four of the five checks**:

```
  [FAIL] Lightness band   MD1 0.401, outside the band
  [FAIL] Chroma floor     MD2 0.099, WWE 0.000 (reads as grey)
  [FAIL] CVD separation   WWE<->MD3 dE 5.0 (deutan)
  [FAIL] Normal-vision    WWE<->MD3 dE 14.4 — below the floor at which a reader
                          with full colour vision can separate the pair
```

Grey for WWE is the specific thing that failed. WWE's status as an inferred site
is now carried by the dagger and the legend text, not by desaturation.

## Everything that is not a site

A hue means a catalytic site and nothing else. Context, thresholds and groupings
are deliberately drawn in things a site never wears.

| role | value | used for |
|------|-------|----------|
| `CTX['rrm']` | `#dcd8d2` | RRM1–3 bands |
| `CTX['kh']` | `#c3bfb8` | KH1–6 |
| `CTX['flank']` | `#a7a39c` | KH7a, KHb–KH8 |
| `CTX['present']` | `#ece9e4` | residues present in a construct |
| `SLOT['a']` / `KEPT` / `INFORMATIVE` | `#257de0` | the series that survives a filter |
| `SLOT['b']` | `#f47230` | a second non-site group |
| `SLOT['neutral']` / `DROPPED` | `#9e9e9e` | the series that does not |
| `INK` / `INK_2` / `RULE` / `GRID` | `#191919` / `#666666` / `#cccccc` / `#e8e8e8` | text, reference lines, spines, grid |

**Sequential** (`ST.SEQ`, `ST.seq_cmap()`) is one hue, light to dark:
`#cce3fd → #9dc8f7 → #6aabf1 → #338ced → #2370cd → #1757ac → #0e3d7e`.
Never `viridis` or `magma` — they are multi-hue and read as categorical, which is
exactly wrong for a magnitude. **Diverging** (`ST.DIV`, `ST.div_cmap()`) is blue
↔ red with a neutral grey midpoint, for signed quantities only.

**Status** (`ST.STATUS`) is reserved for design-run outcomes and always ships with
the state named in words. ART red and status-critical measure dE 3.8 apart, so a
status colour is never drawn in a panel that also draws ART.

## The rules, in the order they bind

1. Colour carries identity only for the five catalytic sites.
2. The five hues are fixed, never cycled or reordered. A sixth series folds into a
   neutral or gets its own panel; it does not get a new hue.
3. Shape is drawn alongside colour wherever sites appear as points.
4. Sequential is one hue light-to-dark; signed data is the diverging pair with a
   neutral midpoint.
5. A threshold is not a series: reference lines are dashed ink, and labelled.
6. Text wears ink, never the series colour.
7. Status colours are reserved, named in words, and never share a panel with ART.
8. No titles on any canvas — axis labels, tick labels, series keys and panel
   letters only. `axes.titlesize` is 0 so a stray title is invisible rather than
   wrong. Everything else goes in `FIGURE_LEGENDS.md`.

## Changing it

Edit `parp14_style.py`, re-run the validator on the categorical slots, paste the
output into the module docstring and into this file, then regenerate everything:

```bash
python sim_analysis/make_all_figures.py     # all 13; argv filters truncate the legends file
python sim_analysis/fig_constructs.py       # the construct panel
```

Do not run `make_all_figures.py` with an argv filter as the last step: it rewrites
`FIGURE_LEGENDS.md` with only the figures named.

## The dark-surface steps

Figures are published on white, so `parp14_style.py` carries only the light
palette. Screen surfaces that are dark (the design-system artifact, the paper
outline, any slide on a dark ground) need their own steps, because `#f2a600`
sits at OKLCH L 0.779 and the dark band is [0.48, 0.70]. They are **not** an
automatic lightening of the light set; they were re-stepped and re-validated
against surface `#191919`:

| site | light | dark |
|------|-------|------|
| MD1  | `#6a4ce2` | `#6a4ce2` |
| MD2  | `#00b894` | `#00b894` |
| MD3  | `#008a17` | `#008a17` |
| WWE  | `#f2a600` | `#c98c00` |
| ART  | `#ec4647` | `#e34a62` |

```
node scripts/validate_palette.js "#6a4ce2,#00b894,#008a17,#c98c00,#e34a62" \
     --mode dark --pairs all
```

0 FAILs. The worst CVD pair is ΔE 6.5 (protanopia), inside the 6–8 band that is
legal only with a secondary encoding — the marker shapes are that encoding, so
no dark panel may drop them.

ART had to move as well as WWE. Darkening WWE alone collided with the light ART
under deuteranopia (ΔE 4.1–6.0). Candidate sets that were tried and rejected are
listed in the design-system artifact's README.

There is one dark set, these five values. Anything on a dark ground uses them.
