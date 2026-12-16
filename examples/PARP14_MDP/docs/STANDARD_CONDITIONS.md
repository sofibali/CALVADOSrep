# Completeness against the project standard

Standard: KH7a-KHb weld at **k = 15 kJ/mol/nm2**, **5 replicates x 1000 ns**.

Regenerate with `python sim_analysis/audit_standard_conditions.py`.

Measured from the trajectories on disk, NOT from `analysis/structure_manifest.csv`,
which is stale for the newer sets: it carries no `fl_go` rows at all and reports 2
runs for sets that have 5. Length per run is frames x wfreq x dt, read from each
run's own config.yaml; the weld k is read from its `input/custom_restraints*.txt`.

```
set                    units?       k  runs  ≥1us  median ns  total ns  verdict
----------------------------------------------------------------------------------------------------
core                   yes       none    25     0         30       750  weld k = none, 0 rep(s) >= 1 us
core_full_go           yes         15     5     5       1000      5000  COMPLETE
core_full_go_khr       yes         15     5     4       1000      4082  k ok, only 4 rep(s) >= 1 us
core_wwe_full_go       yes         15     5     5       1000      5000  COMPLETE
fl                     yes       none    25     0         35       875  weld k = none, 0 rep(s) >= 1 us
fl_full_go             yes         15     5     4       1000      4006  k ok, only 4 rep(s) >= 1 us
fl_full_go_khr         yes         15     5     2         61      2178  k ok, only 2 rep(s) >= 1 us
fl_go                  yes         15    11    11       2000     22000  COMPLETE
fl_optimized           yes        350    25     0        100      2500  weld k = 350, 0 rep(s) >= 1 us
fl_wwe_full_go         yes         15     5     5       1000      5000  COMPLETE
kh1_art_full           yes         15     5     5       1000      5000  COMPLETE
kh1_art_full_khr       yes         15     5     2         68      2198  k ok, only 2 rep(s) >= 1 us
kh1_wwe_full           yes         15     5     5       1000      5000  COMPLETE
md1_md2                no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_art_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_md3                no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md2_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md3_art_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md3_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
md_full                no        none    25     5        100      7000  N/A weld (no KH7a+KHb)  LENGTH OK
mka_full               no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
mka_full_khr           no        none     5     2         91      2266  N/A weld (no KH7a+KHb)  length short
mka_wwe_full           no        none     5     5       1000      5000  N/A weld (no KH7a+KHb)  LENGTH OK
noart                  yes       none    25     0         40      1014  weld k = none, 0 rep(s) >= 1 us
norrm                  yes       none    25     0         42      1050  weld k = none, 0 rep(s) >= 1 us

COMPLETE at the standard: core_full_go, core_wwe_full_go, fl_go, fl_wwe_full_go, kh1_art_full, kh1_wwe_full
```
