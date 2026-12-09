# The khr campaign will not finish on pollux CPU — measured 2026-12-08

## What I got wrong

I told you Tier 1+2 would land in 1.8-2.8 days and the whole campaign in ~10.
That estimate was measured during the first 2.3 h after launch, when throughput
really was ~510 ns/day/replicate. It collapsed after that and I did not
re-measure until now. The corrected numbers are below.

## Measured, not estimated

OpenMM's own log for `mka_full_khr/seed-1_sample-0`:

```
Step        Speed(ns/day)   Elapsed(s)
2000000        544            1587
6000000        516            8364     <- steady ~510 ns/day
7000000        131           39481     <- 10 ns took 31,117 s = 27.8 ns/day
```

Independent 300 s DCD-growth test (ns/frame read from each `config.yaml`:
wfreq 1000, dt 0.01 ps -> 0.01 ns/frame, so 1e8 steps = 1000 ns):

| set | residues | frames/300 s | ns/day/replicate |
|---|---|---|---|
| mka_full_khr | 1012 | 12 | 35 |
| core_full_go_khr | 1064 | 10 | 29 |
| kh1_art_full_khr | 1487 | 9 | 26 |
| fl_full_go_khr | 1801 | 7 | 20 |

Aggregate ~560 replicate-ns/day across all 20 live replicates.

## Therefore

- Remaining work: 58,700 of 60,000 replicate-ns.
- **At the measured rate: ~105 days** for the full campaign;
  **~33 days for Tier 1+2 alone.** Not 10 and 2.8.

## Cause

Two of my own jobs competing, plus OpenMM CPU oversubscription.

1. Q7 (`q7_faces.py`) reached the large constructs and its `rays @ v.T` matmul
   went multi-threaded, taking 60 cores. Timing matches the collapse exactly.
   Capped to 12 cores and reniced to 15 on 2026-12-08 05:39. Helped, did not fix.
2. 20 replicates x 12 threads = 240 threads on 256 cores. Each replicate is
   actually getting ~5.5. OpenMM's CPU platform scales sub-linearly, so the
   oversubscription costs more than it buys.

No other user is implicated: every top consumer on pollux is sbali.

## Options

**A. Move to castor GPUs (recommended).** As of 2026-12-08 05:47 GPUs 1, 3 and 4
are completely free (5-7 MiB, 0%); GPU 2 is aorta's (14 h); 0/5/6/7 hold
ngupta's memory at 0% utilization. Measured benchmark on the 1801-residue
system: **14,300 ns/day on GPU vs ~257 ns/day on 16 CPU threads.** One 1000 ns
replicate = 1.7 h. All 60 replicates across 3 GPUs: **~1.5-3 days**, Tier 3
included. /home is shared, so no data movement. The runs are only 5-7% in, so
restarting them costs almost nothing. Note the runner env `CALVADOS` has no CUDA
platform; the lowercase `calvados` env does.

**B. Stay on CPU with lower concurrency.** Fewer replicates at more threads each
would raise per-replicate speed, but OpenMM CPU scaling is sub-linear, so the
aggregate barely improves. Still weeks.

**C. Shorten the replicates. Rejected.** Tier 4a showed the second microsecond
adds nothing (Rg between-start SD flat after 20 ns, us2/us1 = 0.97), so 300 ns
would probably suffice *scientifically*. But the matched parent cohort is
5 x 1000 ns, and comparing 300 ns khr sets against 1000 ns parents would create
exactly the second convention we agreed not to have. Not worth it when A exists.

## State while this is decided

The 20 CPU replicates are left running. They are making progress and stopping
them would throw away ~1,300 replicate-ns for nothing. Nothing is launched on
castor.
