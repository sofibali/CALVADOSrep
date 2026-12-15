# Figure design system

The figures in this directory do not define colours. They consume the PARP14
project design system, which is the same system the E. coli expression viewer
and the tiling-library viewer use.

## Where it lives

| Copy | Role |
|------|------|
| Claude design system **"PARP14 Figures"** | the system itself: README, tokens, components, guidelines |
| `sim_analysis/parp14_colors.py` | the tool-side module, vendored from that system's `assets/Tooling/` |
| `sim_analysis/parp14.mplstyle` | fonts, 1 pt line weights, spines, export defaults |
| `sim_analysis/domain_boundaries.csv` | residue boundaries for all 17 annotated domains |
| `sim_analysis/parp14_style.py` | **no colours** - the figure mechanics built on top |

If a hue is not in `parp14_colors.py` it does not belong in a figure. Never
type a hex into a plotting script.

## Domains

Eleven domains, coloured by functional role, in a locked N->C order:

| | domain | colour | role |
|---|--------|--------|------|
| 1 | RRM1 | `#93700F` | RNA-interacting - gold ramp, darkest |
| 2 | RRM2 | `#B88C13` | gold ramp, mid |
| 3 | RRM3 | `#DDA816` | gold ramp, lightest |
| 4 | KH_N | `#117C60` | RNA-interacting - teal ramp, darkest |
| 5 | KH_Ca | `#16A07B` | teal ramp, mid |
| 6 | **MD1** | `#0072B2` | **eraser** (macrodomain hydrolase) |
| 7 | **MD2** | `#6A3FA0` | **reader** - purple |
| 8 | **MD3** | `#B31973` | **reader** - magenta |
| 9 | KH_b | `#1CC497` | teal ramp, lightest |
| 10 | **WWE** | `#F584CF` | **reader** - pink |
| 11 | **ART** | `#C8481A` | **writer** (ADP-ribosyltransferase) |

The colour already carries the role, so a caption does not have to repeat it.
The three readers are purple / magenta / pink - each nameable in a talk,
never "the lighter purple".

### KH_b sits after MD3

`KH_b` is residues 1389-1533; MD3 ends at 1388. The KH module is **split by
the macrodomains**. Any axis built with `sorted()` destroys this and puts the
KH units together, which is wrong. Use `ST.order_domains()`.

### Name mapping

The analysis tree spells its units lowercase (`kh1-kh6`), the committed CSVs
spell them mixed (`KHb-KH8`), the design system uses its own names (`KH_b`).
`parp14_style.canonical()` matches all three, case-insensitively. The KH
mapping is positional, not an exact residue match: the registry's `kh1-kh6`
spans KH1-KH6 while the design system's cloning groups split at KH4/KH5, so
`kh1-kh6 -> KH_N`, `kh7a -> KH_Ca`, `khb-kh8 -> KH_b` preserves the ramp and
the N->C reading but not the group boundaries.

## Shape as a second channel

Each catalytic site carries a marker as well as a hue: MD1 circle, MD2
square, MD3 triangle, WWE diamond, ART inverted triangle. The design system
records MD1->MD2 as the one domain pair legal only with a secondary encoding
(CVD dE 6.3); a distinct marker in every panel satisfies that everywhere,
without exception. WWE additionally carries a dagger in every key - it is
assigned by alignment to RNF146 (PDB 3V3L), not observed.

## Non-domain encodings

Two-group contrasts that are not domains (restraint class, kept vs dropped,
tethered vs distal) take the two poles of the project diverging ramp plus the
neutral linker grey, in `parp14_style.SLOT`. Never use these in a panel that
also colours domains: the cool pole sits near MD1 blue.

Sequential magnitude uses `SEQUENTIAL_CMAP` (one hue, light to dark); signed
quantities use `DIVERGING_CMAP` with its neutral midpoint; `STATUS` is
reserved for pass/warn/fail and is never a series colour.

## The tether rule

`parp14_style.tethered(i, j)` is true when no other domain lies between two
domains in the N->C order. Their contact is enforced by the connecting
linker whatever the fold does, so it is not evidence about architecture: such
pairs are masked in the contact map and excluded from the distal statistic.

This replaced a `sequence gap <= 5 residues` threshold, which was wrong in
both directions - an arbitrary cut, and it classified MD2-MD3 as *distal*
because their linker is 13 residues (MD2 ends 1193, MD3 starts 1207) even
though nothing lies between them, counting a covalently enforced contact as a
long-range one.

## A superseded palette

An earlier revision of `parp14_style.py` carried an invented five-hue palette
(MD1 violet, MD2 teal-green, MD3 green, WWE amber, ART coral) derived from a
validator rather than from this project's scheme. It recoloured MD1-MD3 away
from the design system and created a second convention. It is gone. Do not
reintroduce a locally derived palette: extend the system instead, following
`guidelines/palette-validation.md` in the design system.

## Regenerating

```
cd sim_analysis
python make_all_figures.py     # the 13 Q and S figures, and FIGURE_LEGENDS.md
python fig_constructs.py       # S0, the construct panel
```

Run `make_all_figures.py` with no arguments. An argv-filtered run rewrites
`FIGURE_LEGENDS.md` with only the figures it drew, truncating the rest.
Run `fig_constructs.py` after it, not before - it does not write legends, so
the order only matters for the figure files.
