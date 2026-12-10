# Full-length PARP14: a controlled comparison of every setup tried

**2026-12-09.** Priority set by Sofia: run `fl_full_go` (Go weld, **no** KH
restraints) first, then the matched `fl_full_go_khr`, so the FL setups can be
compared directly.

Everything below was read from each set's own `input/domains.yaml`,
`custom_restraints_go.txt` and `config.yaml` — not from any doc.

---

## 1. What exists today

| set | harmonic boxes | box provenance | Go weld | ns/rep | reps | starts |
|---|---|---|---|---|---|---|
| `fl` | **8** | campaign std | **none** | 35 | 25 | 1 |
| `fl_full_go` | **8** | campaign std (identical to `fl`) | 141 @ **k=15** | **5–7** | 5 | 1 |
| `fl_full_go_khr` | **17** | campaign std + trim_00 KH, KH8 clipped 1462–1522 | 141 @ **k=15** | **58–61** | 5 | 1 |
| `fl_go` | **17** | **pure trim_00** | 141 @ **k=15** | **2005** | 11 | **11 (TICA)** |
| `fl_optimized` | **17** | pure trim_00 (identical to `fl_go`) | 141 @ **k=350** | 100 | 25 | 1 |

Box sets, explicitly:

- **campaign std (8)** — 6-88, 150-223, 227-301, 791-978, 1003-1190, 1216-1387,
  1523-1601, 1605-1801
- **+ KH (khr, 17)** — adds 320-379, 390-449, 460-515, 531-583, 599-660,
  676-727, 738-789, 1389-1461, **1462-1522**
- **pure trim_00 (17)** — 16-78, 156-214, 235-304, 320-379, 390-449, 460-515,
  531-583, 599-660, 676-727, 738-789, **800-968, 1015-1183, 1217-1378**,
  1389-1461, **1462-1533, 1549-1587, 1613-1791**

The KH boxes are **identical** between `khr` and trim_00. What differs is the
macrodomain/RRM/WWE/ART boxes: trim_00 trims them inward (MD1 800-968 vs
791-978; WWE 1549-1587 vs 1523-1601; ART 1613-1791 vs 1605-1801) and ends KH8
at 1533 rather than 1522.

**That matters for accessibility.** A pocket's `f_open` is normalised to a
reference computed on the campaign-standard domain, so a set whose MD1 box is
trimmed to 800-968 is not measuring the same object. `fl_go` and `fl_optimized`
therefore **cannot be dropped into the `f_open` ladder** as-is — a point not
recorded anywhere until now.

---

## 2. The factors, and which pair isolates each

| # | factor | isolated by | status |
|---|---|---|---|
| **1** | **KH restrained?** (8 vs 17 boxes) | **`fl_full_go` vs `fl_full_go_khr`** | **both must be run** |
| 2 | Go weld present? (none vs k=15) | `fl` vs `fl_full_go` | needs `fl_full_go`; match by truncating to 35 ns |
| 3 | weld strength (k=15 vs k=350) | `fl_go` vs `fl_optimized` | **confounded** — also differ in seeding (11 TICA vs 1) and length (2005 vs 100) |
| 4 | box provenance (campaign std vs trim_00) | `fl_full_go_khr` vs `fl_go` | **confounded** by seeding; interpretable only for non-normalised features |
| 5 | starting structure | `fl_go` internally (11 TICA starts) | **ANSWERED** — Tier 4a, R = 0.87–1.20, start does not matter |

**Factor 1 is the clean one**, and it is exactly the priority Sofia set.
`fl_full_go` and `fl_full_go_khr` share box provenance, weld, seed source, box
list for all 8 non-KH domains, and construct span. They differ **only** by the
nine KH boxes. Nothing else in the FL family is this well matched.

Factor 5 being already answered is what makes the rest usable: `fl_go`'s TICA
seeding is not a disqualifier for ensemble-averaged features, so its 11 × 2005 ns
can be pooled as one arm rather than discarded.

---

## 3. The runs — priority order

### Priority 1 — `fl_full_go` (Model A full-length, weld, no KH restraints)

The gap this fills: **there is no compliant full-length Model A construct in the
campaign.** `fl` has no weld and is 35 ns; `fl_full_go` exists but was stopped
at 5–7 ns. Every Model A statement about full-length PARP14 currently rests on
`fl_wwe_full_go`, which is 1–1602 and **has no ART**.

- 5 reps × 1000 ns, 1801 residues = **5,000 replicate-ns**
- inputs already prepared and verified; restart from scratch (no checkpoints)

### Priority 2 — `fl_full_go_khr` (the matched KH-restrained partner)

- 5 reps × 1000 ns = **5,000 replicate-ns**; already at 58–61 ns, not resumable

### Cost, from measured throughput

Per-replicate FL rate was **21.0 ns/day at 20-way concurrency**; pausing 15 of
20 raised the survivors 1.8×, so at 10-way expect ~29–30 ns/day.

| how | wall clock | first result |
|---|---|---|
| **both sets together (10 reps)** | **~34 days** | both land together |
| sequential, P1 then P2 | ~52 days | P1 at ~26 days |

**Run them together.** The comparison needs both, and concurrently is 18 days
cheaper than sequentially.

**Before launching, set `checkpoint_interval: 1000000` (10 ns).** Default is 10
batches = first checkpoint at 100 ns, which is why the last attempt lost
everything at 58–61 ns.

---

## 4. Deconfounding length — free, analysis only

The new runs are 1000 ns; `fl` is 35 and `fl_optimized` is 100. Rather than
compare across unequal lengths, **truncate the long sets to matched windows**:

| window | sets comparable | isolates |
|---|---|---|
| 20–35 ns | `fl`, `fl_full_go`, `fl_full_go_khr`, `fl_go`, `fl_optimized` | all five setups, length held fixed |
| 20–100 ns | all but `fl` | weld strength, KH restraint |
| 20–1000 ns | `fl_full_go`, `fl_full_go_khr`, `fl_go` | the production comparison |

This converts factor 2 from "confounded by length" into a clean contrast at no
simulation cost. Equilibration stays 20 ns per `traj_std` single-chain policy.

---

## 5. The features to compare — six, each diagnostic of one thing

| # | feature | why it is in the list |
|---|---|---|
| 1 | **`f_open` per site** (MD1, MD2, MD3, WWE, ART) | the primary estimator. **Only valid for campaign-std boxes**, so `fl`, `fl_full_go`, `fl_full_go_khr` — not `fl_go`/`fl_optimized` |
| 2 | **MD1 face decomposition** (active / rim / back) | the mechanism. Does the 1.98 face selectivity survive KH restraint? |
| 3 | **Rg and end-to-end distance** | global dimension. The blunt test of whether restraining 620 KH residues compacts the chain |
| 4 | **KH-region Rg**, `_khr` vs parent | **the QC gate.** If this does not differ, the rerun changed nothing and the whole comparison is vacuous. Check first |
| 5 | **KH7a–MD1 contact frequency** (bead min distance, 10 Å, seq-sep > 20) | the direct mechanistic observable behind the −0.101 KH7a step |
| 6 | **weld geometry**: CA–CA deviation of the 141 pairs vs d0 | separates k=15 from k=350 and confirms the weld is an input. `weld_k.py` already written |

Features 3–6 do **not** depend on the `f_open` normalisation, so they are valid
across all five setups including `fl_go` and `fl_optimized`.

Statistics per `KHR_ANALYSIS_PLAN.md`: replicate is the unit, mean ± 2.776·SEM
(t, df = 4), exact permutation with the two-sided floor **2/252 = 0.0079** for
5 v 5. `fl_go` has 11 replicates, so its floor is lower — do not quote a common
floor across arms.

---

## 6. What can be done with zero new simulation

Three of the five setups are already finished: `fl` (25 × 35 ns), `fl_optimized`
(25 × 100 ns), `fl_go` (11 × 2005 ns). Features 3, 4, 5 and 6 can be computed on
all three **today**, which already spans weld strength (none / k=15 / k=350) and
KH restraint (8 vs 17 boxes).

That yields most of the comparison before a single new nanosecond is run — and
it will tell us in advance whether feature 4 (KH-region Rg) separates at all,
which is the gate on the whole exercise. Worth doing first, and cheap.

Not started — pollux is being left alone until the reboot.
