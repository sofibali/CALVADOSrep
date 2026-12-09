# `*_khr` run plan — what is actually needed to test the KH-restraint difference

**2026-12-07.** Pollux CPU. All 12 sets / 60 replicates will run.
Tier 1+2 (20 replicates) is **running now**; Tier 3 (40 replicates) is
**chained** — a watcher on pollux starts it automatically when Tier 1+2 ends,
so no one has to be present at the handover. Total ≈ 13 days.

---

## The question these runs answer

Q3's result is that MD1 loses ~18% of its open-state accessibility as the
N-terminus is extended while ART loses ~1.5%. In the existing cohort the KH
region is free chain, so "KH domains occlude MD1" and "free coil drapes over
MD1" predict the same thing. The test is whether the trend **survives** when the
KH domains are held as folded bodies.

## The ladder that carries the result

MD1 accessibility is only defined where MD1 is present. The ART-terminated,
MD1-containing constructs are exactly four, and they differ only in how much
N-terminal material is present:

| step | set | FL span | adds | KH content |
|---|---|---|---|---|
| 1 | `mka_full` | 790–1801 | — (MD1, MD2, MD3, WWE, ART) | KHb–KH8 |
| 2 | `core_full_go` | 738–1801 | **KH7a** | + KH7a |
| 3 | `kh1_art_full` | 315–1801 | **KH1–KH6** | + KH1–KH6 |
| 4 | `fl_full_go` | 1–1801 | RRM1–3 | all |

KH content changes only at steps 2 and 3. Those two steps are the entire KH
signal; steps 1→1 and 3→4 add no KH.

**All three parents are complete** — 5 reps × 1003–1005 ns each, verified
2026-12-07 from DCD frame counts. So each `*_khr` set has a finished, matched,
KH-free partner, and the design is a clean 2 × 3:

```
                 KH free (have)        KH restrained (to run)
  +MD1 only      mka_full         vs   mka_full_khr
  +KH7a          core_full_go     vs   core_full_go_khr
  +KH1-KH6       kh1_art_full     vs   kh1_art_full_khr
```

`md1_md2` (790–1193) is the KH-free anchor and contains no KH residues at all —
**it needs no rerun and stays valid as-is**.

## Tier 1 — launch now (3 sets, 15 replicates)

`mka_full_khr`, `core_full_go_khr`, `kh1_art_full_khr`

This is the whole test. Both KH contrasts, each measured with and without KH
restraints, against finished parents.

## Tier 2 — launch now (1 set, 5 replicates)

`fl_full_go_khr` (1–1801)

Not needed for the test, but there is still **no compliant full-length
construct in the campaign** — `fl` is 35 ns, `fl_optimized` has the weld at
k=350, `fl_go` is TICA-seeded, and the KH-free `fl_full_go` was stopped at ~4 ns
and superseded. This fills that gap and extends the ladder to step 4.

It has no KH-free partner. That is fine: the ±KH comparison is carried by
Tier 1; Tier 2 only extends the trend.

## Tier 3 — chained, starts automatically (8 sets, 40 replicates)

`md3_wwe_full_khr`, `md2_wwe_full_khr`, `md3_art_full_khr`, `md2_art_full_khr`,
`mka_wwe_full_khr`, `core_wwe_full_go_khr`, `kh1_wwe_full_khr`,
`fl_wwe_full_go_khr`

These are the WWE-terminated arm plus the two shorter ART-terminated sets. They
carry **no additional KH contrast** — every one of them contains KHb–KH8 and
nothing else varies in KH content. They are needed only to publish a complete
13-set matched panel like the current Q3 figure.

These carry **no additional KH contrast** — every one contains KHb–KH8 and
nothing else varies in KH content. They exist to rebuild the complete 13-set
matched panel.

**They run automatically.** `~/chain_tier3.sh` (armed 2026-12-07 14:16, pid
2804034) polls every 15 min, counts Tier 1+2 replicates by reading each
`python` PID's own `/proc/<pid>/cwd`, and launches all 8 Tier 3 sets at 6
threads when that count reaches zero. Progress goes to
`~/parp14_f4_analysis/tier3_chain.log`.

It deliberately avoids `pgrep -f <pattern>`: a `-f` pattern naming these
directories also matches the watcher's own command line, which is how two
shells in this session killed themselves. It matches process *name* exactly and
decides membership from `/proc/<pid>/cwd`; the watcher is bash, so it cannot
match itself.

**Ordering is free.** Total thread-work is fixed, so running Tier 3 after rather
than alongside costs nothing in wall clock and gets the Tier 1 answer ~8 days
sooner.

## Cost, from measured throughput

Median `Speed (ns/day)` read from each set's own run log at 16 threads:

| set | res | ns/day @16thr |
|---|---|---|
| `md3_wwe_full` | 396 | 432 |
| `md2_wwe_full` | 599 | 388 |
| `core_wwe_full_go` | 865 | 325 |
| `kh1_wwe_full` | 1288 | 288 |
| `kh1_art_full` | 1487 | 261 |
| `fl_wwe_full_go` | 1602 | 257 |

Larger systems parallelise better (171k residue-ns/day at 396 res → 412k at
1602 res), so per-replicate wall time is flatter than size alone suggests.

Thread-days per replicate = residues × 1000 ns / (residue-ns per day per
thread), summed over each tier:

| tier | sets | reps | threads/rep | cores | thread-days | wall |
|---|---|---|---|---|---|---|
| 1 + 2 | 4 | 20 | 12 | 240 | ~1,180 | **≈ 5 days** |
| 3 | 8 | 40 | 6 | 240 | ~2,010 | **≈ 8.4 days** |
| total | 12 | 60 | — | 240 | ~3,190 | **≈ 13 days** |

Thread count affects speed only, not physics. Running all 60 at once at 4
threads gives the same ~13 days — tiering costs nothing and delivers the
decisive answer in the first 5.

## Not changed

Everything in `KH_RESTRAINT_DECISION_2026-12-07.md` §5 still holds: base boxes
identical to parents, `k_harmonic` 700, `cutoff_restr` 0.9, Go weld 141 pairs at
k = 15, seeds 1000–5000, 293 K, I 0.19 M, dt 0.01 ps, 0.01 ns/frame, CPU, same
`input/parp14.pdb` source.


## Status command

```
ssh pollux.fraserlab.com '/home/sbali/miniconda3/envs/calvados/bin/python ~/campaign_status.py'
```

Read-only, safe to run as often as you like. Reports per-tier and per-set
completion bars, live replicate counts, the analysis jobs (Q7, Tier 4a), the
chain watcher's last entries, machine load and disk.

**Rate and ETA are measured from the delta against the previous call**, cached in
`~/parp14_f4_analysis/.status_snapshot.json` — so the *first* call after a gap
prints `--` for ETA and the second one (>2 min later) prints a real figure. This
is deliberate: a DCD's ctime updates on every write, so an ETA derived from
"now − file creation time" reads as ~0 days and is meaningless.


## Analysis

See `KHR_ANALYSIS_PLAN.md` — estimators, error model, clustering and the QC
gates, written before the data lands.
