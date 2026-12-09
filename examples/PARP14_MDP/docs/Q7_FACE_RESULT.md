# Q7 — is MD1's accessibility loss on its catalytic face, and is KH7a the occluder?

Status: **11 of 13 sets measured** (`kh1_wwe_full`, `fl_wwe_full_go` still running).
Both halves of the prior are confirmed, and the pattern is already stable across
every rung that carries the contrast.

Cohort: the single convention (5 reps x 1000 ns, weld k = 15, k_harm 700, 20 ns
discarded). Faces from the committed `data/sasa_face_per_residue.csv`; surface
residues only. `f_open_face = SAA_face(construct) / SAA_face(isolated domain)`,
so each face is compared only against itself. SAA constants are the production
ones (probe 0.5 nm, 3.0 nm, 200 rays, seq-sep 10). WWE has no face assignment in
that file and is omitted rather than guessed.

## 1. MD1 closes on its active face, and only MD1 does

Change in `f_open_face` from the smallest construct containing the domain to
`kh1_art_full`:

| domain | active | rim | back | active / mean(rim, back) |
|---|---|---|---|---|
| **MD1** | **-0.196** | -0.101 | -0.096 | **1.98** |
| MD2 | -0.089 | -0.067 | -0.106 | 1.03 |
| MD3 | -0.105 | -0.075 | -0.142 | 0.97 |
| ART | -0.019 | -0.021 | -0.013 | 1.10 |

MD1's active face loses twice what its own rim and back lose. Every other site
loses its three faces at the same rate (ratio ~1.0), i.e. uniform burial with no
preference for the catalytic surface. MD3 and MD2 in fact lean slightly toward
their *back* faces.

So the Q3/Q4 headline is not a generic crowding effect. The chain context takes
MD1's catalytic surface specifically.

## 2. The MD1 face ladder

| set | active | rim | back | active - rim |
|---|---|---|---|---|
| md1_md2 | 0.908 +- 0.008 | 0.905 +- 0.005 | 0.828 +- 0.013 | +0.002 |
| mka_full | 0.862 +- 0.015 | 0.872 +- 0.008 | 0.800 +- 0.008 | -0.010 |
| mka_wwe_full | 0.872 +- 0.010 | 0.880 +- 0.006 | 0.805 +- 0.015 | -0.008 |
| **core_full_go** | **0.761 +- 0.031** | 0.834 +- 0.012 | 0.746 +- 0.005 | **-0.072** |
| core_wwe_full_go | 0.761 +- 0.021 | 0.839 +- 0.010 | 0.756 +- 0.010 | -0.078 |
| kh1_art_full | 0.712 +- 0.010 | 0.804 +- 0.013 | 0.732 +- 0.008 | -0.092 |

In `md1_md2` the active face and rim are indistinguishable (+0.002). The split
opens at `core_full_go` and widens from there. The two `mka_*` rungs, which
differ only by WWE, are identical within error — WWE does nothing to MD1.

## 3. KH7a is the occluder

`mka_full` (790-1801) -> `core_full_go` (738-1801) adds exactly one thing:
KH7a (738-789) and its Go weld to KHb. Change in `f_open_face` at that step:

| domain | active | rim | back |
|---|---|---|---|
| **MD1** | **-0.101** | -0.039 | -0.054 |
| MD2 | -0.010 | +0.006 | -0.001 |
| MD3 | -0.002 | +0.011 | -0.006 |
| ART | -0.007 | -0.007 | -0.004 |

52 residues cost MD1's active face 0.101 — over half of MD1's total 0.196 loss
across the whole ladder — while no other domain's active face moves by more than
0.010. Fourteen-fold selectivity for MD1-active over ART-active at the same step.

Adding KH1-KH6 and RRM3 on top (`core_full_go` -> `kh1_art_full`, 423 more
residues) costs MD1-active a further 0.050, rim 0.030, back 0.015. Real, but
smaller and far less face-selective than KH7a's 52 residues. The occlusion is
local, not bulk crowding by the N-terminal half.

## 4. ART's active face is never occluded

ART-active sits at 0.91-0.94 in every construct that contains it, including
full-length-minus-RRMs. Its *back* face is the one that closes (0.77-0.79). The
paired statement for the paper is therefore sharper than "MD1 down, ART flat":
in the assembled chain MD1's catalytic surface is selectively covered while
ART's catalytic surface stays open and only its back is packed.

## 5. The caveat that Tier 1 removes

These 13 sets are the **KH-unrestrained** cohort. KH7a has no internal harmonic
restraint here; it is only Go-welded to KHb. So some unknown part of the -0.101
is a 52-residue coil draping over MD1 rather than a folded KH7a body docking on
it. `core_full_go_khr` vs `core_full_go` is exactly that control and lands in
~2 days; `mka_full_khr` and `kh1_art_full_khr` bracket it. If the step survives
restraining, the claim is structural. If it shrinks toward zero, the headline was
an excluded-volume artefact of free coil and must be restated.

Do not put this figure in the paper before that comparison.
