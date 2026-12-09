# khr campaign shut down — 2026-12-08 17:10 PST

Stopped at your request (pollux having issues). Load fell 164 -> 68.
Nothing of mine is running on pollux. Nothing was ever launched on castor.

Kill order mattered: the Tier 3 chain watcher went first, because it was armed
to launch 40 new replicates the moment it saw Tier 1+2 stop. Then the
`run_all.sh` driver shells (which respawn replicates), then the 20 CALVADOS
processes (SIGTERM, none needed SIGKILL), then Q7.

## FINISHED and usable

**Tier 4a — start-dependence. Complete.** `tier4a_startdep.json`.
R = 0.87-1.20 across all five sites, every one inside the noise floor. The 11
`fl_go` starts are genuinely diverse (Rg 6.63-10.46 nm, pairwise RMSD to
9.58 nm) and f_open still does not care. Tier 4b/4c cancelled on this.

**Q7 — per-domain face accessibility. 12 of 13 sets.** Salvaged from the log
into `data/face_summary.csv` (90 rows); the script writes that CSV only at the
very end, so the kill left it as a bare header until I rebuilt it. Both halves
of the prior are answered:
- MD1's loss is face-selective, active/mean(rim,back) = **1.98**; MD2 1.03,
  MD3 0.97, ART 1.10.
- The single KH7a step costs MD1-active **-0.101** vs ART-active -0.007.
- ART's active face is never occluded (0.91-0.94); only its back face packs.

Missing: `fl_wwe_full_go` only. It would have told us whether the RRMs add
anything to MD1 on top of KH1-KH6. Everything else in the cohort is measured.

## NOT FINISHED — the khr re-runs

All 20 Tier 1+2 replicates were killed mid-flight at 6-9% of 1000 ns:

| set | ns per replicate (5 reps) | of 1000 ns |
|---|---|---|
| mka_full_khr | 90.5, 85.7, 89.9, 86.3, 90.6 | ~8.8% |
| core_full_go_khr | 83.1, 82.3, 78.8, 86.1, 84.9 | ~8.3% |
| kh1_art_full_khr | 65.3, 64.2, 68.4, 64.1, 65.1 | ~6.5% |
| fl_full_go_khr | 58.3, 59.1, 58.8, 60.7, 57.8 | ~5.9% |

**1,480 of 20,000 replicate-ns for Tier 1+2; 1,480 of 60,000 for the campaign.**

**These cannot be resumed.** Every replicate reports `ckpt=no` — no checkpoint
file was ever written, so there is no restart point. The partial DCDs exist and
their last frames could in principle seed new runs, but that would be a
different start convention. Restarting means starting over.

Tier 3's 8 sets (`md3_wwe_full_khr`, `md3_art_full_khr`, `md2_wwe_full_khr`,
`md2_art_full_khr`, `mka_wwe_full_khr`, `core_wwe_full_go_khr`,
`kh1_wwe_full_khr`, `fl_wwe_full_go_khr`) are at 0.0 ns — fully prepared inputs,
never started. Nothing lost there.

## What the khr re-runs were for, still unanswered

The KH-restraint test. No KH domain is restrained in any set in the existing
campaign, while KH1-KH6 sits at AF pLDDT 80.7 — as folded as RRM3, which is
restrained. So the Q7 result above, and the Q3/Q4 headline, rest on an arm where
KH7a is free coil rather than a folded body. `core_full_go_khr` vs
`core_full_go` was the control that decides whether the -0.101 is structural.
Until it runs, the Q7 finding is real but provisional, and should not go in the
paper as a structural claim.

## Why CPU could not deliver it

Measured, not estimated:
- aggregate **541 replicate-ns/day** across all 20 -> **~35 days for Tier 1+2**,
  **~109 days for all three tiers**
- pausing 15 of 20 sped the rest up only **1.8x** (32.5 -> 58.8 ns/day/rep), and
  5 replicates alone produce 294 ns/day against 541 from 20. More concurrency
  gives *higher* aggregate, so cutting replicates or threads makes it slower.
- even uncontended, 58.8 ns/day is ~4x below the 257 ns/day single-job
  benchmark, which points at these sets' own cost (17 restraint boxes + 141 Go
  pairs), not at contention.

Thread retuning will not rescue this. The GPU benchmark on the same 1801-residue
system was 14,300 ns/day.

## Files

- `data/face_summary.csv` — Q7, 12 sets, rebuilt from the log
- `parp14_f4_analysis/tier4a_startdep.json` — Tier 4a
- `parp14_f4_analysis/shutdown_report.txt` — full pre-kill snapshot and kill log
- `docs/Q7_FACE_RESULT.md`, `docs/KHR_THROUGHPUT_PROBLEM_2026-12-08.md`
