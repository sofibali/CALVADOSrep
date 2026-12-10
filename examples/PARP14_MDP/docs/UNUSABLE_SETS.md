# Simulation sets that are NOT usable — do not re-check these

**Created 2026-12-07.** Machine-checkable list so nobody re-derives this.
Each entry says *why*, and *what to remove it from*.

Authority for setup facts: each replicate's own `config.yaml` /
`components.yaml` / `input/domains.yaml`, audited into
`~/parp14_f4_analysis/cohort_audit.csv`.

---

## Machine-readable list

Scripts read **this block only**. The prose below explains *why*; it contains
tables, strike-throughs and at least one reversal, so regex over it is wrong.
Keep the two in step by hand.

```yaml
# excluded from any cross-construct accessibility panel
unusable:
  - md            # traj_removed, dead alias
  - mka           # traj_removed, dead alias
  - md3art        # traj_removed, dead alias
  - core          # 10 ns usable, CV 20%
  - noart         # 20 ns usable, CV 12.9%
  - norrm         # 22 ns usable, CV 13.4%
  - fl            # KH region wholly unrestrained + 15 ns usable
  - fl_optimized  # Go weld k=350, comparable to nothing else
  - md_full       # internally unmatched: 20x100 ns + 5x1000 ns pooled
# frag_* : all 30 sets, entirely inside the equilibration transient
usable_with_caveat:
  - fl_go         # complete and compliant; TICA-stratified starts, see Sec. A
```

## A. No trajectory on disk — cannot be analysed at all

| set | reps | state | action |
|---|---|---|---|
| `md` | 25 | `traj_removed`, superseded by `md_full` | remove from all set lists |
| `mka` | 25 | `traj_removed`, superseded by `mka_full` | remove from all set lists |
| `md3art` | 25 | `traj_removed`, superseded by `md3_art_full` | remove from all set lists |
| ~~`fl_go`~~ | **11 dirs, all complete** | **this entry was wrong — corrected 2026-12-07** | see the note below |

These three are the dead aliases (`md`, `mka`, `md3art`) that
`figure_accessibility.py` listed for months while silently plotting three empty
columns. Fixed 2026-12-04; the names should never be reintroduced.

### Correction, 2026-12-07 — `fl_go` is not missing and is not unusable

The entry above said `fl_go` had no run directories. It has **11**, each
**2005 ns** and complete (`fl_go/state-*_tica_seed-*_sample-*_fr*`). The earlier
check looked at `input/parp14.pdb`, which is identical across all 11 — but
`fl_go` sets `restart: pdb` / `frestart: restart.pdb`, so the starting
coordinates arrive in `restart.pdb`, and **those 11 files have 11 distinct
md5s**.

It is fully convention-compliant: 17 restraint boxes with **the KHs restrained**
(pure `trim_00`, the Q1 sweep winner), Go weld 141 pairs at **k = 15**,
`k_harmonic` 700, `cutoff_restr` 0.9, 293 K, I 0.19 M, 0.01 ns/frame.

**It is the campaign's only multi-start dataset** — 22 µs of full-length
sampling from 11 different conformers, against 1 start everywhere else.

Revised classification:
- ✅ usable for start-dependence, decorrelation, per-start statements, and as a
  conservative upper bound on start-driven uncertainty
- ❌ not usable for a pooled equilibrium mean without reweighting — its starts
  are TICA-*stratified*, not equilibrium-weighted. **This, and only this, is
  what the original exclusion was right about.**
- ⚠️ not a member of the `*_khr` ladder: its MD/RRM/WWE/ART boxes are pure
  `trim_00` (MD1 800–968) while the ladder keeps the campaign's (MD1 791–978).

See `KHR_TIER4_PLAN.md`.

## B. Too short to measure accessibility — inside the equilibration transient

The measured single-chain transient is 6–16 ns (90th pct 46 ns); `traj_std`
discards 20 ns. Usable sampling = run length − 20 ns.

| set | run ns | usable ns | mean CV of f_open | verdict |
|---|---|---|---|---|
| `core` | 30 | **10** | 20.0 % | unusable for cross-construct comparison |
| `fl` | 35 | **15** | 2.6 % | unusable (also see C) |
| `noart` | 40 | **20** | 12.9 % | unusable for cross-construct comparison |
| `norrm` | 42 | **22** | 13.4 % | unusable for cross-construct comparison |
| all 30 `frag_*` sets | 2–20 | **0** | — | entirely inside the transient |

Between-replicate CV tracks usable sampling at **r = −0.904** (n = 19). The
matched 1 µs cohort averages **0.75 %**. These sets are 17–27× noisier for a
reason that is sampling, not biology.

**They are not worthless** — they are fine for within-set descriptive work. They
must not appear in a panel alongside the 1 µs sets.

## C. Built differently — not comparable even at matched length

| set | problem |
|---|---|
| `fl` | uses the shared 8-domain `input/domains.yaml`: **the entire KH region (315–737) is unrestrained**. This is the `baseline_current` config that ranked 7/16 in the Q1 trim sweep (Rg dev 0.524 vs 0.155 for the winner). Already in `make_campaign_figures.EXCLUDE_SETS`. |
| `fl_optimized` | the only set on the Q1 sweep's winning boundaries (`trim_00_kh7ab`, 17 boxes, KHs restrained) **and** the only one with the Go weld at **k = 350** instead of 15 — a 23× difference on the same 141 pairs. Comparable to nothing else in the campaign. Its KH boxes are now the source for the `*_khr` cohort — see `KH_RESTRAINT_DECISION_2026-12-07.md`. |
| `md_full` | **internally unmatched**: 20 reps × 100 ns + 5 reps × 1000 ns, pooled silently. README claims "5 × 1000 ns". Split before use, or restrict to the 5 long reps. |

## C2. Superseded by the KH-restrained (`*_khr`) cohort — 2026-12-07

All 11 compliant sets that contain KH residues simulate the KH region as free
chain, because `FL_RESTRAINT_DOMAINS` has no KH box. They remain internally
matched and are **the KH-free baseline**, but they must not be presented as the
structural result on their own: the Q3 MD1 trend cannot be attributed to KH
domains versus 423 residues of free coil until the `*_khr` runs land.

Affected: `md2_wwe_full`, `md2_art_full`, `md3_wwe_full`, `md3_art_full`,
`mka_full`, `mka_wwe_full`, `core_full_go`, `core_wwe_full_go`, `kh1_art_full`,
`kh1_wwe_full`, `fl_wwe_full_go`.

Unaffected and still fully valid: `md1_md2`, `md2_md3` (no KH residues).

| set | state |
|---|---|
| ~~`fl_full_go`~~ | ~~prepared 2026-12-07 on the KH-free scheme, stopped at ~4 ns, **superseded by `fl_full_go_khr`**. Do not analyse.~~ **Reversed 2026-12-09 — see below.** |

### Reversal, 2026-12-09 — `fl_full_go` is now a deliberate arm

Sofia asked for the KH-free full-length arm to be run to full length *precisely
so that it can be compared against* `fl_full_go_khr`. Superseding it defeats
that: the two differ **only** by the nine KH boxes, which makes them the one
clean test of the KH restraint in the whole campaign.

It also closes a real gap. Every Model A statement about full-length PARP14
currently rests on `fl_wwe_full_go`, which is 1–1602 and **contains no ART**.

Both sets relaunched 2026-12-09 at 5 reps x 1000 ns, with
`checkpoint_interval: 1000000` (10 ns). Plan: `FL_COMPARISON_PLAN.md`.

Rationale, boundaries and the one KH8/WWE clip: `KH_RESTRAINT_DECISION_2026-12-07.md`.

## D. Evidence that fails its own QC (pre-existing, unchanged)

- 2026-08-18 DMTMM crosslink screen: target–decoy FDR 0.82 / 0.91; 12 of top 20
  PSMs are decoys; residue numbering does not fit the stated constructs.
  **Do not score a model against it.**
- `conf_prop.npz` rep0–rep49: only 25 unique replicas, 23 bit-identical
  duplicates. n=50 error bars are too small by √2.
- `slab/` `c_dense`/`dG`: empty because c_dilute = 0 at 30–100 chains. Use chain
  counting instead.

---

## Where these still need to be removed from

- [ ] `sim_registry.SETS` — mark A-group with a `usable: False` flag rather than
      deleting (the directories document what was tried).
- [ ] `figure_accessibility.py` — A-group names already removed 2026-12-04.
- [ ] `make_campaign_figures.EXCLUDE_SETS` — currently `{'fl'}`; should become
      `{'fl', 'core', 'noart', 'norrm', 'fl_optimized', 'md', 'mka', 'md3art'}`
      for any cross-construct accessibility panel.
- [ ] `docs/INVENTORY.md` — already stale; regenerate or delete.
- [ ] `data/md_distances_min.npz` — holds only orphaned `fl_go` keys.
