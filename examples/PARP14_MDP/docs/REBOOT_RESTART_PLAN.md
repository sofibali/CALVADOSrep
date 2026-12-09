# Restart plan for the `*_khr` campaign — to run once pollux is back

**Written 2026-12-09. Nothing is started.** Every figure below is an empty slot
with the exact run that fills it and what that run costs.

---

## 0. Pre-flight — do these before launching anything

### 0.1 Checkpointing (blocking — this is why the last attempt lost everything)

All 20 replicates died at 6–9% with `ckpt=no`. **No checkpoint file was ever
written**, so 1,480 replicate-ns could not be resumed and had to be discarded.
A month-long CPU run with no restart point will lose everything to the next
reboot.

**Verified in `calvados/sim.py`.** The runner already supports this and the
key is `checkpoint_interval`, in **steps**, read in the production loop:

```python
ckpt = int(getattr(self, 'checkpoint_interval', 0) or 0)
nbatches = max(1, round(self.steps / ckpt)) if ckpt > 0 else 10
```

Absent or 0 falls back to **10 batches** — one checkpoint per tenth of the run.
For our 1e8-step / 1000 ns runs that puts the first checkpoint at **100 ns**,
and the replicates died at 58–90 ns. They were killed a few hours short of
their first checkpoint. That is the whole explanation for `ckpt=no`.

**Fix:** set `checkpoint_interval: 1000000` (= 10 ns) in every `config.yaml`
before launching. Checkpoints go to `restart.chk`; resume with
`restart: checkpoint` and `frestart: restart.chk`. Two further notes from the
same source: equilibration never writes a checkpoint (deliberate — its System
still carries the slab-centering force and could not be loaded into the
production System), and whatever a SIGTERM lands between checkpoints is lost.

Verify a `.chk` appears in one replicate before launching the other 14.

### 0.2 Clear the dead partials

The 20 Tier 1+2 run directories hold unresumable 58–90 ns DCDs. Archive or
delete them before relaunch so no analysis script picks up a truncated
trajectory. Tier 3's 8 sets are at 0.0 ns with prepared inputs — leave them.

### 0.3 Do not re-arm an auto-chaining watcher

The last one was armed to fire 40 replicates unattended. Launch each tier by
hand after reading the previous tier's QC gates.

### 0.4 Re-verify the machine is healthy

`uptime`, free disk, and that no other user's jobs are on it, before launching.
Baseline: 256 cores, 24 T free. 60 replicates of 1000 ns ≈ 60–100 GB of DCD.

---

## 1. The throughput reality that sets every number below

Measured 2026-12-08, not estimated:

| concurrency | aggregate | per replicate |
|---|---|---|
| 20 replicates | **541 replicate-ns/day** | 20–35 ns/day |
| 5 replicates | 294 replicate-ns/day | 58.8 ns/day |

Aggregate rises with concurrency but **saturates around ~550 replicate-ns/day**
— that is the machine's ceiling for this workload, whatever thread count is
used. Pausing 15 of 20 sped the rest up only 1.8×.

**This falsifies the old run plan's "ordering is free."** That assumed fixed
thread-work, so tiering cost nothing. With a saturated aggregate, whatever runs
*first* finishes proportionally sooner. Tier 1 alone is therefore strictly
better than launching everything at once.

For reference, the measured GPU rate on the 1801-residue system was
**14,300 ns/day** — one 1000 ns replicate in 1.7 h. Both columns are given
below; the CPU column is the plan.

---

## 2. The figures — all empty, with their filling runs

### FIGURE 1 — *[EMPTY]* — the decisive KH-restraint test (H1)

> Paired Δ per site: KH-free arm vs KH-restrained arm across the ladder.
> One panel, five sites (MD1, MD2, MD3, WWE, ART), two arms, 95% CI.
> `Δ_restraint(set, site) = f_open(set_khr) − f_open(set_parent)`

**Decides:** whether "the KH region selectively buries the eraser" is domain
architecture (H1) or 423 residues of free-coil excluded volume (H0). Δ ≈ 0 → the
existing Q3/Q4/Q7 headline stands and is now defensible. Δ large and positive
for MD1 → the claim weakens to "N-terminal mass occludes the eraser," which is
true but generic.

**Filled by — Tier 1, 3 sets × 5 reps × 1000 ns = 15,000 replicate-ns:**

| set | residues | parent (already complete) |
|---|---|---|
| `mka_full_khr` | 1012 | `mka_full` ✓ |
| `core_full_go_khr` | 1064 | `core_full_go` ✓ |
| `kh1_art_full_khr` | 1487 | `kh1_art_full` ✓ |

All three parents are finished (5 reps × 1003–1011 ns, verified 2026-12-07), so
this is a clean paired 2 × 3 design. `md1_md2` is the KH-free anchor, contains
no KH residues, needs no rerun.

**Time: ~28 days CPU** (15,000 ÷ ~540) — **or ~8.5 h on 3 GPUs.**

**Analysis:** `khr_fopen.py` → `data/khr_fopen.csv`, then `khr_figure.py`.

---

### FIGURE 2 — *[EMPTY]* — face specificity under Model B (H2)

> MD1/MD2/MD3/ART × active/rim/back, KH-free arm vs KH-restrained arm.
> The KH-free half is **already measured** (12 of 13 sets, in
> `data/face_summary.csv`, salvaged 2026-12-08).

**Decides:** whether MD1's burial stays concentrated on its catalytic face when
the KH domains are held folded. Current KH-free numbers to beat:
active ÷ mean(rim, back) = **1.98** for MD1, 0.97–1.10 for every other site;
the single KH7a step costs MD1-active **−0.101** vs ART-active −0.007.

**Filled by — no new simulation.** Re-runs `q7_faces.py` over the Tier 1
trajectories from Figure 1.

**Time: ~6–10 h of analysis** after Tier 1 lands. Note `q7_faces.py` took >22 h
for 13 sets while competing with the simulations, and it writes its CSV only at
the very end — **make it write incrementally per set** before re-running, or a
kill again loses everything.

**Also outstanding:** `fl_wwe_full_go` is the one KH-free set Q7 never finished.
Analysis only, ~2–4 h, can run any time.

---

### FIGURE 3 — *[EMPTY]* — the architecture ladder under Model B (H3, H4, F4D)

> The 13-set matched panel: f_open for all five sites across the full
> construct ladder, recomputed in the KH-restrained arm. The companion to the
> existing Q3 figure.

**Decides:** H3 — whether the accessibility hierarchy **MD1 < MD2 < ART < MD3 <
WWE** (0 violations in 19 constructs) is invariant to the restraint model. If it
is, it is the most portable result in the campaign and the fallback headline if
H1 fails. Also settles H4: if Δ_restraint ≈ 0 at every site, the two restraint
models are biologically equivalent and the choice is a methods footnote.

**Filled by — Tier 2 + Tier 3, 9 sets × 5 reps × 1000 ns = 45,000 replicate-ns:**

Tier 2 (fills the ladder's top rung; no KH-free partner, and there is currently
**no compliant full-length construct in the campaign** — `fl` is 35 ns,
`fl_optimized` has the weld at k=350, `fl_go` is TICA-seeded):
- `fl_full_go_khr` (1801 res)

Tier 3 (WWE-terminated arm + two shorter ART-terminated sets; **no additional KH
contrast** — every one contains KHb–KH8 and nothing else varies):
- `md3_wwe_full_khr` (396), `md2_wwe_full_khr` (599), `md3_art_full_khr`,
  `md2_art_full_khr`, `mka_wwe_full_khr`, `core_wwe_full_go_khr` (865),
  `kh1_wwe_full_khr` (1288), `fl_wwe_full_go_khr` (1602)

**Time: ~83 days CPU** — **or ~25 h on 3 GPUs.**

This is the expensive two-thirds of the campaign and it buys panel completeness,
not a new test. **If CPU is the only option, this is the part to cut or defer.**

---

### FIGURE S1 — *[EMPTY]* — clustered representative states

> Silhouette curve, cluster population per replicate, occupancy vs time,
> representative structures.

**Caption must say** these are **geometric** clusters, not metastable states:
Q2 is a negative (implied timescales rise linearly with lag, never plateau), so
PARP14 is a diffusive multidomain chain, not a state machine.

**Filled by — no new simulation.** Tier 1 trajectories. **Time: ~4–8 h analysis.**
`khr_states.py` → `data/khr_clusters.csv` + representative PDBs.

---

### TABLE 1 — *[EMPTY]* — the numbers behind every panel

> Per (set, site): f_open mean, 95% CI (mean ± 2.776·SEM, t, df = 4),
> **N_eff per replicate**, permutation p, BH q.

The unit of replication is the **replicate, not the frame** — 5 replicates give
5 numbers per (set, site). Pooling frames is how `conf_prop.npz` got error bars
too small by √2. Permutation floor for n = 5 vs 5 is two-sided **2/252 =
0.0079**; nothing can be reported below it.

**Filled by** whichever tiers run. **Time: minutes** once the CSVs exist.

---

### QC PAGE — *[EMPTY]* — gates, pass/fail per set

> Run first; interpret nothing until it passes.

| gate | pass criterion |
|---|---|
| restraints held | near-zero variance in per-box native contacts |
| **KH restraint did something** | KH-region Rg must differ `_khr` vs parent — else the rerun changed nothing and Figure 1 is vacuous |
| weld unchanged | 141 welded pairs match parent distribution at k = 15 (`weld_k.py`, written) |
| equilibration | first 500 ns vs last 500 ns agree within CI |
| convergence | Gelman–Rubin R̂ < 1.1 across the 5 replicates |
| where error lives | block averaging vs between-replicate spread |
| length matched | ns/frame read from each replicate's own `config.yaml`, never hardcoded |

**Filled by** `khr_gates.py` → `data/khr_qc.csv`. **Time: ~1–2 h.**

The second gate is the one to check first: if restraining the KH domains does
not change the KH-region Rg, Figure 1 has no contrast to measure.

---

## 2b. Model A figures now exist

`figures_modelA/` + `MODEL_A_RESULTS.md` hold the complete KH-free result:
the 13-construct ladder, the MD1 face decomposition, the KH7a step, exact
permutation tests, and an ordering audit. **Figures 1–3 above are the Model B
counterparts of these**, so when the runs land the plotting code is a
re-parameterisation of `make_modelA_figures.py`, not new work.

One correction came out of building them, and it changes what Figure 3 must
test: the fixed hierarchy **MD1 < MD2 < ART < MD3 < WWE** recorded in
`KHR_HYPOTHESES.md` H3 does **not** reproduce (27 violations in 69 pairwise
checks). What is invariant is that ART is the most open site and MD3 < MD2,
while **MD1's rank moves** — mid-pack in `mka_full`, lowest once KH7a is
present. So H3's "fold-determined hierarchy" fallback is not available as
written; Figure 3 should test whether *that* pattern — a construct-dependent
MD1 rank — survives Model B.

## 3. Already finished — do not re-run

| result | status |
|---|---|
| **Tier 4a** start-dependence | **Complete.** R = 0.87–1.20, all five sites inside the noise floor, from 11 genuinely diverse starts (Rg 6.63–10.46 nm, pairwise RMSD to 9.58 nm). Tier 4b/4c cancelled. Supplementary/methods footnote. |
| **Q7 KH-free arm** | 12 of 13 sets, in `data/face_summary.csv`. Only `fl_wwe_full_go` missing. |
| **3 Tier 1 parents** | `mka_full`, `core_full_go`, `kh1_art_full` — 5 reps × ~1005 ns each. |
| **Q2, Q3, Q5 (KH-free arm)** | measured; Q3 is 0/19 violations, mean CV 0.75%. |

## 4. Scripts still to write

`khr_gates.py`, `khr_fopen.py`, `khr_states.py`, `khr_figure.py` — each writes a
committed CSV so every number in every figure traces to a row. **These can all
be written and tested against the KH-free parents while the cluster is down**,
so that nothing waits on code once the runs land.

---

## 5. Schedule and the decision it forces

| stage | replicate-ns | CPU | 3 GPUs | buys |
|---|---|---|---|---|
| Pre-flight (0.1–0.4) | — | ~1 h | ~1 h | a resumable run |
| Write the 4 scripts | — | ~1 day | ~1 day | no wait later |
| **Tier 1 → Figures 1, 2, S1, QC** | 15,000 | **~28 d** | **~8.5 h** | **the whole H1/H2 test** |
| Tier 2+3 → Figure 3 | 45,000 | ~83 d | ~25 h | panel completeness |
| **total** | 60,000 | **~111 d** | **~1.4 d** | |

**Run Tier 1 first and alone.** It is the decisive test, it has finished matched
parents, and under a saturated aggregate it finishes ~4× sooner alone than
bundled with Tier 3.

The honest position: **Tier 1 at 28 days is defensible; Tier 2+3 at 83 more is
not**, for panels that carry no additional KH contrast. If pollux is the only
machine, the realistic plan is Tier 1 only, and Figure 3 either waits or is
published in the KH-free arm with a stated caveat.

Until Tier 1 lands, the Q7 face result is real but **provisional** — it was
measured in the arm where KH7a is free coil, and should not go in the paper as a
structural claim.
