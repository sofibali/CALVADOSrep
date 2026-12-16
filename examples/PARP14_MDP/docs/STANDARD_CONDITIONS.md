# Completeness against the project standard

Standard: KH7a-KHb weld at **k = 15 kJ/mol/nm2**, **5 replicates x 1000 ns**.

Regenerate with `python sim_analysis/audit_standard_conditions.py`.

Measured from the trajectories on disk, NOT from `analysis/structure_manifest.csv`,
which is stale for the newer sets.

## Correction, 2026-12-16

An earlier version of this audit picked a run directory's trajectory with an
unsorted `glob("*.dcd")[0]`. A restarted run leaves a `backup_*.dcd` fragment
beside the production trajectory, and that pick landed on the fragment, so five
sets that are complete were reported as 2-of-5 or 4-of-5. Verified against the
DCD headers and file sizes: every replicate of every `_full_go`, `_khr`,
`kh1_`, `core_` and `mka_` set holds 100,000 frames = 1000 ns. No runs are
outstanding. `sim_analysis/figure_lys_exposed_persistence.py` carried the same
bug and is fixed in the same commit.

```
set                    units?       k  runs  ≥1us  median ns  total ns  verdict
----------------------------------------------------------------------------------------------------
core                   yes       none    25     0         30       750  weld k = none, 0 rep(s) >= 1 us
core_full_go           yes         15     5     5       1000      5000  COMPLETE
core_full_go_khr       yes         15     5     5       1000      5000  COMPLETE
core_wwe_full_go       yes         15     5     5       1000      5000  COMPLETE
fl                     yes       none    25     0         35       875  weld k = none, 0 rep(s) >= 1 us
fl_full_go             yes         15     5     5       1000      5000  COMPLETE
fl_full_go_khr         yes         15     5     5       1000      5000  COMPLETE
fl_go                  yes         15    11    11       2000     22000  COMPLETE
fl_optimized           yes        350    25     0        100      2500  weld k = 350, 0 rep(s) >= 1 us
fl_wwe_full_go         yes         15     5     5       1000      5000  COMPLETE
kh1_art_full           yes         15     5     5       1000      5000  COMPLETE
kh1_art_full_khr       yes         15     5     5       1000      5000  COMPLETE
kh1_wwe_full           yes         15     5     5       1000      5000  COMPLETE
md1_md2                no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_art_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_md3                no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md3_art_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md3_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md_full                no        none    25     5        100      7000  N/A weld (no KH7a+KHb)  LENGTH OK
mka_full               no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
mka_full_khr           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
mka_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
noart                  yes       none    25     0         40      1014  weld k = none, 0 rep(s) >= 1 us
norrm                  yes       none    25     0         42      1050  weld k = none, 0 rep(s) >= 1 us

COMPLETE at the standard: core_full_go, core_full_go_khr, core_wwe_full_go, fl_full_go, fl_full_go_khr, fl_go, fl_wwe_full_go, kh1_art_full, kh1_art_full_khr, kh1_wwe_full
```
