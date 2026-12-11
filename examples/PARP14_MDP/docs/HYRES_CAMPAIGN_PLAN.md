# A HyRes arm for PARP14 — what it can settle, and what it costs

**2026-12-11. Nothing is started.** Every number below was read off the existing
HyRes runs on disk, not taken from a doc. Three figures in the current notes are
wrong and are corrected in §6.

---

## 1. The one question only HyRes can answer

Every Model A result rests on a restraint we imposed.

The KH7a–KHb weld is 141 Go pairs at k=15 (`fl_go/input/custom_restraints_go.txt`,
residues 738–777 ↔ 1424–1454). The headline — MD1's `f_open` falls **−0.0826**
(−ART) and **−0.1017** (+ART) across the weld step, both at the exact-test floor
— is the response of the chain *to that weld*. CALVADOS at one bead per residue
has no chemistry that could form such an interface on its own, so inside
CALVADOS the weld can never be anything but an input. `MODEL_A_RESULTS.md` says
so; the figures say so; it is the campaign's load-bearing assumption and it has
never been tested.

HyRes has side chains, directional hydrogen bonding and a transferable force
field. Restrain the folded domains (which works — §3) but **leave the weld out**,
and the KH7a–KHb interface is free to hold or to dissolve. That converts the
assumption into a measurement.

**This is the whole reason to run HyRes.** Accessibility at side-chain resolution
is not a reason: at a 0.5 nm probe the extra beads change nothing, which is why
the F4 constants were set at Cα resolution in the first place.

### What the result would mean

| outcome | reading |
|---|---|
| interface holds (arm A ≈ arm B) | the weld is a cheap stand-in for real chemistry; Model A's MD1 result is structural, and the restraint becomes a methods footnote |
| interface dissolves | the weld is an artifact; the −0.10 MD1 step is a consequence of our own restraint and every Model A claim about KH7a needs rewriting |

### The limit, stated up front

All HyRes PARP14 starting structures descend from the AF3 conformer, in which
KH7a and KHb are **already in contact**. So arm A measures **retention**, not
formation. 500 ns cannot sample association from a separated start — the ternary
launch script already records why (a 12.9 nm chain radius will not fit two ways
in a 40 nm box, and association is a rare event). Therefore:

- **HyRes can falsify the weld.** If the interface comes apart under a force
  field with real side chains, that is decisive.
- **HyRes cannot confirm it.** Retention from a modelled contact is consistent
  with the interface being real and also with it being a slowly-decaying AF3
  artifact — exactly the trap F5E fell into, where an "occlusion" with onset
  0.0 ns turned out to be the docked pose decaying.

So the gate on arm A is not "did it hold" but **"did it hold with onset and decay
behaviour unlike F5E"**: contact fraction flat across the run, not monotonically
decaying from frame 0. That check is in §4 and it costs nothing extra.

---

## 2. What already exists — the reason this is cheap

| asset | where | state |
|---|---|---|
| full-length PARP14 in HyRes, residues 1–1801, 11,258 beads | `complex/hyres/runs/prep_ternary/parp14_hyres.pdb` | **built and run** |
| atomistic → HyRes pipeline | `prep_ternary/{addH,charmmify}.py`, `convert.sh` | works |
| restraint generator reading `domains.yaml` | `complex/prepare_hyres_ternary.py` | works; builds intra-block at k=700/0.9 nm and cross-block at k=350, r0 recomputed on the HyRes conformer |
| production runner | `runs/ternary/run_matched.py` | dt 0.004 ps, 50 ps/frame, 293 K — matched to CALVADOS |
| launcher | `runs/ternary/launch_ternary.sh` | one GPU per replicate |
| openmm 8.3.1 in `~/miniconda3/envs/hyres` | — | works |

PARP14 is **already prepared at full length in HyRes**. A construct is a residue
slice of a file that exists. `prepare_hyres_ternary.py` reads domain boxes from a
yaml and emits the restraint file generically; pointing it at the campaign-standard
`domains.yaml` and one chain instead of three is a modest edit, not new work.

---

## 3. Restrained HyRes is the only usable kind

| arm | fold retention | verdict |
|---|---|---|
| unrestrained (`prod_rep1`, all of Vincent's) | median 18–21 Å, Rg ×1.7–1.8 | unusable; never back a structural claim with these |
| restrained `matched` (PARP9/DTX3L) | median 0.79 Å, Rg/Rg₀ 1.014 | usable |
| restrained `ternary` (incl. PARP14) | worst block 0.99 Å on 4 reps | usable; rep5 NaN'd at 9 min, exclude |

So every arm below carries folded-domain restraints at k=700, cutoff 0.9 nm — the
CALVADOS convention, ported with r0 recomputed on the HyRes conformer so the
network is self-consistent. The ternary already does exactly this: 17,204 pairs at
k=700 plus 196 cross-block at k=350.

The weld, where present, goes in as cross-block pairs at k=350. **k=350 not k=15**:
15 is a CALVADOS Go-model number tuned at one bead per residue and does not
transfer. 350 is the convention already in use for HyRes cross-block restraints.
Arm B is a positive control — it is meant to be pinned.

---

## 4. The design — three arms, 5 replicates, 500 ns

Scoped to `core` (738–1801) rather than full length. The weld contrast in Model A
is precisely core (738–) vs mka (790–); the 737 N-terminal residues of RRM1–3 and
KH1–KH6 bear on the chain's dimension, not on whether KH7a binds KHb, and they
would nearly double the cost.

| arm | construct | residues | ≈beads | restraints | asks |
|---|---|---|---|---|---|
| **A** `hy_core_noweld` | 738–1801 | 1064 | ~6,650 | folded domains only | **does KH7a–KHb hold without being told to?** |
| **B** `hy_core_weld` | 738–1801 | 1064 | ~6,650 | + 141 weld pairs @ k=350 | positive control; Model A topology in HyRes |
| **C** `hy_mka` | 790–1801 | 1012 | ~6,330 | folded domains only | architecture control; KH7a absent entirely |

Each arm has a finished, matched CALVADOS partner at 5 × ~1005 ns:
`core_full_go` (A, B) and `mka_full` (C). The paired design is already there.

### Gates, in order — interpret nothing before they pass

1. **Fold gate.** Per-block Cα RMSD to the start conformer, per replicate.
   Pass < 1.0 Å worst block, matching the ternary's 0.99 Å. Any replicate that
   NaNs is excluded, as rep5 was — not rerun with a new seed and quietly pooled.
2. **Weld gate (the measurement).** Cα–Cα distance over the same 141 pairs, arm A
   vs arm B, per replicate. Arm B is pinned by construction; arm A is the answer.
   Report the distribution, not a mean — a bimodal "half the replicates let go" is
   the interesting outcome and a mean hides it.
3. **Onset gate (the F5E check).** Contact fraction vs time in arm A. Flat =
   a held interface. Monotone decay from frame 0 = the AF3 pose relaxing, and the
   arm is a negative regardless of its endpoint value.
4. **SAA transfer gate.** Compute SAA on the **Cα-only projection** of the HyRes
   start conformer with the production constants (probe 0.5 nm, max_dist 3.0 nm,
   200 Fibonacci rays, seq-sep 10, positions/10) and check it reproduces the
   `saa_fl_af` column of `~/parp14_f4_analysis/saa_open_reference.json` (MD1 0.315,
   MD2 0.495, MD3 0.730, WWE 0.915). If it does, the existing `f_open`
   normalisation transfers to HyRes unchanged and arms A–C enter the same ladder
   as the CALVADOS sets. If it does not, HyRes reports geometry only and no
   `f_open` number from it goes in a figure.

Gate 4 is what makes the whole arm comparable rather than a parallel universe, and
it is the one most likely to fail quietly. `analyze_accessibility.py` selects
`u.select_atoms('all')`, which is one bead per residue in CALVADOS and **six** in
HyRes. Every HyRes analysis must select `name CA` explicitly. This is the same
stale-assumption bug class that has already produced wrong figures in this tree.

### Statistics

Unchanged: the replicate is the unit, mean ± 2.776·SEM (t, df = 4), exact
permutation with the two-sided floor 2/252 = 0.0079365 for 5 v 5. Do not compare
a 500 ns HyRes window against a 1005 ns CALVADOS window — truncate CALVADOS to
20–500 ns, which is free.

---

## 5. Cost — measured, and much lower than recorded

Wall times from the runs themselves (`start.pdb` → `system.log` mtime):

| run | beads | reps | wall per rep | ns/day/GPU |
|---|---|---|---|---|
| `ternary` (PARP14+PARP9+DTX3L) | 21,226 | 5 concurrent | 371–383 min | **1,911** |
| `matched` (PARP9/DTX3L) | 9,968 | 6 concurrent | 267–272 min | **2,672** |

Both at 500 ns, dt 0.004 ps, one GPU per replicate, concurrent. Larger systems are
*more* GPU-efficient per bead (40.6 vs 26.6 M bead-ns/day), so these constructs at
~6,500 beads are launch-bound, not compute-bound: expect ~2,500–2,700 ns/day and
do not assume a small construct is fast.

**Budget at 2,500 ns/day/GPU:**

| | |
|---|---|
| per replicate, 500 ns | **4.8 h** |
| 3 arms × 5 reps | 15 GPU-runs, 7,500 ns |
| on 3 GPUs | 5 batches ≈ **24 h** |
| on 5 GPUs | 3 batches ≈ **14 h** |
| disk | ~2.5 GB per 500 ns replicate → **~38 GB** |

Optional arm D, `hy_fl_noweld` (1–1801, 11,258 beads, 5 reps): +2 batches,
~**20 h**, ~25 GB. Worth it only if arm A is positive — then the question becomes
whether the N-terminal 737 residues change the answer.

Compare: the equivalent CALVADOS CPU campaign runs at ~540 replicate-ns/day
saturated, i.e. **~14 days** for the same 7,500 ns. The GPU arm is roughly
**14× faster in wall clock** and does not compete with the CPU campaign at all.

### Machine, as of 2026-12-11 15:00

**castor** — 8 × NVIDIA RTX PRO 5000 Blackwell, 48.9 GB each, up 58 days.

| GPU | util | memory |
|---|---|---|
| 0 | 5 % | 4.5 / 48.9 GB |
| 1 | 60 % | 8.9 GB |
| 2 | 19 % | 9.4 GB |
| 3 | 99 % | 3.2 GB |
| 4 | 99 % | 9.1 GB |
| 5 | 99 % | 9.4 GB |
| 6 | 30 % | 6.1 GB |
| 7 | 98 % | 9.4 GB |

Other users: **aoken** (2 python jobs, 4.0 + 8.8 GB), **aorta** (2 python jobs,
small), **czou** (12 `colabfold_batch` processes, ~376 MB each). Load 41.
Five GPUs are genuinely busy. **GPUs 0, 2 and 6 are the ones to ask for** —
3 GPUs, 24 h, which is the budget above.

**pollux** is untouched by this: the 25 CALVADOS replicates stay on CPU at 49 %
load and the HyRes arm is GPU-only. The two campaigns do not contend.

---

## 6. Three recorded numbers that do not survive checking

1. **"HyRes ≈ 2× CALVADOS per residue-ns, ~33 h for 500 ns at 1,594 residues."**
   The measured time is **4.5 h**, not 33 — off by 7×. The HyRes arm is far
   cheaper than the notes claim, and the "do not switch the campaign to HyRes"
   conclusion drawn from that figure should be re-read in light of it. (The
   argument still stands on its own merits for *accessibility*; it does not stand
   as a cost argument.)
2. **`hyres_fold_gate.py` does not exist.** The note says "always run it first."
   There is no such file anywhere in the tree. The ternary's 0.99 Å gate was run
   ad hoc. It must be written before arm A is interpreted.
3. **The ternary's ported restraints are not what its docstring says.** 111 of
   the 196 cross-block pairs are the PARP14 KH7a–KHb weld, not PARP9's split KH1
   (§7). Every HyRes PARP14 run on disk is therefore welded.
4. **`weld_k.py` does not exist either.** `FL_COMPARISON_PLAN.md` §5 calls it
   "already written". It is not in `sim_analysis/`, `docs/` or `scripts/`.

Same bug class as the stale `DOMAIN_UNITS` duplicates: a doc asserting a file or a
number that nobody re-checked.

---

## 7. Scripts to write — none of these exist

| script | does | against |
|---|---|---|
| `prepare_hyres_parp14.py` | slice `parp14_hyres.pdb` to a construct, emit psf + start.pdb + restraints (with/without weld) | adapt `prepare_hyres_ternary.py` |
| `hyres_fold_gate.py` | per-block Cα RMSD and Rg/Rg₀ per replicate → `data/hyres_gates.csv` | validate on `matched` (expect 0.79 Å) and `ternary` (0.99 Å) |
| `hyres_weld_geometry.py` | the 141 pairs' Cα–Cα distance + contact fraction vs time | validate on `ternary`, whose PARP14 weld is *present* at k=350 — the arm B reference |
| `hyres_saa.py` | SAA/`f_open` on the Cα projection, production constants, `name CA` | gate 4 |

Each writes a committed CSV so every number traces to a row, and **writes
incrementally** — `q7_faces.py` wrote only at the end and a kill lost 22 h.

### There is no free preview — and the reason matters

I expected `runs/ternary/` to be arm A for free: full-length PARP14, restrained,
5 usable replicates of 500 ns already on disk. **It is not.** Mapping the
restraint file's bead indices back to chains and residues:

| cross-block pairs @ k=350 | i residues | j residues | what it is |
|---|---|---|---|
| 111 | **739–776** | **1427–1453** | **the KH7a–KHb weld** |
| 85 | 60–96 | 516–538 | PARP9's split KH1 |

`prepare_hyres_ternary.py`'s docstring says the 196 ported pairs close "PARP9's
split KH1". Only 85 of them do. The other 111 are the PARP14 weld, carried over
from `binding/ternary/input/custom_restraints.txt` without being named.

So **every HyRes PARP14 trajectory that exists is welded**, at k=350. The
assumption did not stay inside CALVADOS; it propagated into the HyRes arm
silently, and nothing on disk tests it.

What the ternary *does* give for free is **arm B's reference**: a measurement of
what a held weld looks like in HyRes, at the same k, on the same conformer. Worth
an hour — it calibrates the arm A comparison and would catch a weld that fails to
hold even when restrained. It is a control, not an answer.

## 8. Order of work

1. `hyres_weld_geometry.py`, run on `runs/ternary/` — the arm B reference, and a
   check that a restrained weld holds in HyRes at all. **~3 h, no GPU.**
2. `hyres_fold_gate.py`, validated on `matched` and `ternary`. **~2 h, no GPU.**
3. Gate 4: SAA on the Cα projection of the start conformer vs `saa_fl_af`. **~1 h.**
4. Decide on arms A–C with step 1 in hand; ask for GPUs 0, 2, 6 on castor.
5. `prepare_hyres_parp14.py`, build the three arms, launch 5 reps at a time.
6. Gates 1–3, then the paired comparison against `core_full_go` / `mka_full`
   truncated to a matched 20–500 ns window.

Steps 1–3 cost nothing and need no booking, but — unlike what I first assumed —
they cannot answer arm A. The no-weld arm has to be run. Step 4 is the first
point at which anything is spent.

---

## 9. Crosslink-satisfying states in the HyRes complex runs

This part needs **no new simulation and no GPU**. The complex trajectories are
finished and the scoring pipeline already exists — it has only ever been pointed
at CALVADOS.

### 9.1 Which crosslink set — this decides everything downstream

| set | usable? | why |
|---|---|---|
| **Ashok et al. 2022, BS3** (`complex/data/published_xlinks_v2.csv`) | **yes** | 300 crosslinks, **51 inter-protein**, four replicates, published and independent of us |
| 2026-08-18 DMTMM in-house screen | **no** | fails target–decoy FDR — 0.82 (SB31), 0.91 (P14-7+ADPr), 12 of the top 20 PSMs are decoys; residue numbering does not fit the stated constructs |

**The consequence is uncomfortable and has to be on the figure: the only usable
crosslinks are PARP9–DTX3L. There are none for PARP14.** So in the ternary, the
PARP9–DTX3L subcomplex can be scored and PARP14's placement cannot. A state
"satisfying the crosslinks" says nothing about where PARP14 sits — it must be
captioned that way, or the session will be read as validating the whole ternary.

Two further caveats carried from `figure_published_crosslinks.py`:

- The 51 inter-protein links come from **three different constructs** (FL+D3,
  FL+D3RD, FL+FL). The truncated-DTX3L ones are the informative ones but they are
  not the simulated construct. **Score per construct; do not pool.**
- The ">=2/4 reproducible" column is blank in the file's cell *values* — the call
  is carried by cell fill colour, unread. Every link is "detected", not
  "detected reproducibly".

### 9.2 Thresholds

BS3 is a Lys–Lys crosslinker: **Cα–Cα ≤ 3.0 nm**, the project's `LYS_LYS_CUTOFF`.
Tiered per IMProv (25 Å rigid–rigid, 40 Å mixed), with all thresholds reported so
nothing hinges on the tiering. If the DMTMM set is ever rescued, note it is
*zero-length* and couples Lys to Asp/Glu, so its cutoff is ~20 Å, not 30 — using
30 for it would manufacture agreement.

### 9.3 What exists already

| script | does |
|---|---|
| `crosslink_satisfaction.py` | % of frames each published crosslink is within threshold |
| `make_crosslink_pse.py` | picks the **best** frame (most links satisfied at once) and **pattern medoids** — frames described by the binary satisfied/not vector, clustered, one medoid per cluster; writes a `.pse` with links drawn green where satisfied, grey where not. Already takes `--root` / `--set` |
| `analysis/pymol/p9_dtx3l_xl_h20_*.pse` | the CALVADOS output, with its `*_states.csv` |

So the deliverable the user asked for already exists for CALVADOS. For HyRes the
work is an adapter, not a new pipeline.

### 9.4 The work

1. **HyRes adapter.** Select `name CA` explicitly — HyRes carries ~6 beads per
   residue, so an `'all'` selection silently scores side-chain beads as if they
   were Cα. Same trap as gate 4 in §4; it is the single most likely way this
   analysis goes quietly wrong.
2. **Fold gate first.** A state drawn from a frame whose domains have come apart
   is not a structure. Only frames passing the per-block Cα RMSD < 1.0 Å gate are
   eligible to be picked. This is why `hyres_fold_gate.py` (§7) has to be written
   before this section, not after.
3. **Score both complex arms:** `matched/` (3 docked + 3 separated, 500 ns) and
   `ternary/` (5 usable reps, 500 ns, rep5 excluded).
4. **The separated arm is the built-in negative control.** Two unassociated chains
   should satisfy ~0 inter-protein links. If they satisfy an appreciable fraction,
   the threshold is too loose and every number in this section is inflated —
   check this before reading anything else. The same conditioning rule as the
   complex campaign: unconditional means over unassociated chains are meaningless.
5. **Frame selection** exactly as `make_crosslink_pse.py` already does it: best
   frame plus one medoid per satisfaction pattern.

### 9.5 The question this actually asks

`make_crosslink_pse.py` was written for one question: **is there a single
conformation satisfying many crosslinks at once, or does the ensemble only ever
satisfy them one at a time in mutually incompatible poses?** For CALVADOS the
answer was that it visits every published crosslink geometry but never weights
any of them.

That is a real, falsifiable advantage HyRes might have. If HyRes concentrates
satisfaction into fewer, higher-occupancy patterns, side chains are buying
something measurable. If it scatters the same way, HyRes buys nothing here
either — and that is worth knowing before anyone writes it into a paper.

Report, per arm: number of distinct satisfaction patterns, the maximum
simultaneously-satisfied count, and the occupancy of each pattern. Per replicate,
not pooled over frames.

### 9.6 The 3D session — two outputs

- **PyMOL `.pse`** via `make_crosslink_pse.py`, written to `analysis/pymol/`
  alongside the CALVADOS ones so the two can be opened side by side. Lab standard.
- **A single-file 3Dmol.js viewer** for sharing without PyMOL: one scene per
  satisfaction pattern, crosslinks as dashes coloured by satisfaction, domain
  colouring from the campaign palette, and each scene labelled with its satisfied
  count and occupancy. Per the viewer conventions: set the camera by quaternion,
  and watch the render race in the bundled build.

Both read the same `*_states.csv`, so the viewer and the session can never
disagree about which frame is which.

### 9.7 Cost

Analysis only. A few hours of CPU on pollux, no GPU, no contention with the
running CALVADOS campaign. **This section can start before any decision about
arms A–C.**
