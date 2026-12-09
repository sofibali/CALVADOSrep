# Tier 4 — start-dependence

**2026-12-07.** The fix for the limitation in `KHR_ANALYSIS_PLAN.md` §3b: every
replicate of every set in Tiers 1–3 starts from the same structure, so
between-replicate SEM measures reproducibility of 1 µs of dynamics, not
dependence on where you started.

**The headline: most of Tier 4 is already run.**

---

## 1. `fl_go` is the campaign's only multi-start dataset — and it is compliant

It was excluded from the cohort as "TICA-seeded, not independent". That reason
is right for *pooled equilibrium means* and wrong for everything else. What it
actually is:

| property | `fl_go` | the convention |
|---|---|---|
| starts | **11 distinct** `restart.pdb`, 11 unique md5 | Tiers 1–3 have **1** |
| length | **2005 ns** × 11, all complete | 1000 ns × 5 |
| span | 1–1801 full length | — |
| restraint boxes | **17 — KHs restrained**, pure `trim_00` | ✅ Model B |
| Go weld | 141 pairs, **k = 15** | ✅ |
| `k_harmonic` / `cutoff_restr` | 700 / 0.9 | ✅ |
| T / I / dt / ns-per-frame | 293 K / 0.19 M / 0.01 ps / 0.01 | ✅ |
| registered | `sim_registry.SETS['fl_go']`, complete FL unit list | ✅ |

`restart: pdb`, `frestart: restart.pdb` — the TICA frame enters as coordinates,
which is why all 11 `input/parp14.pdb` files share one md5 and the *starts* are
still different. Checking the input PDB alone (as an earlier pass here did)
makes it look single-start when it is not.

So `fl_go` is 22 µs of full-length, KH-restrained, k=15 sampling from 11
different starting conformers. **It is the thing `fl_full_go_khr` was built to
be, with 2× the length and 11× the start diversity.**

### Reclassify, don't un-exclude

Its starts are TICA-*stratified*, deliberately spread across conformational
space, not drawn from the equilibrium distribution. Therefore:

- ✅ **usable** for start-dependence, per-start statements, decorrelation, and
  as a **conservative upper bound** on start-driven uncertainty (maximally
  spread starts ⇒ maximal between-start spread)
- ❌ **not usable** for a pooled equilibrium mean without reweighting
- ⚠️ its 17 boxes are **pure `trim_00`**, so its MD/RRM/WWE/ART boundaries
  differ from the `*_khr` ladder's (MD1 800–968 vs 791–978, etc.). It is an
  independent cross-check, **not** a member of the ladder.

## 2. Tier 4a — free, decisive, runs on existing data

Two measurements from `fl_go`, no new simulation:

**(a) The start-dependence ratio.** Truncate each of the 11 trajectories to
1000 ns to match the cohort, compute f_open per site per start, then

```
R(site) = SD_between_start(11 starts) / SD_between_seed(5 seeds, same start)
```

taking the denominator from `fl_full_go_khr` once it finishes.

**(b) Decorrelation.** Between-start SD of f_open over the first µs vs the
second µs, plus autocorrelation of Rg and the inter-domain distance vector
against t = 0.

### Decision rule

| result | meaning | action |
|---|---|---|
| **R < 1.5** | start barely matters | inflate Tier 1–3 CIs by R, no reruns |
| **1.5 ≤ R < 2.5**, spread shrinks µs1 → µs2 | chain is decorrelating, just slowly | extend Tier 1 to 2 µs instead of adding starts |
| **R ≥ 2.5**, spread flat µs1 → µs2 | start-dependence is persistent | **run Tier 4b** |

The flat-vs-shrinking test is what separates "needs more time" from "needs more
starts", and it decides which of two very different follow-ups to spend on.

Q2 predicts which way this goes: PARP14 is a diffusive multidomain chain whose
implied timescales never plateau. A diffusive chain started from one point may
well not forget it in 1 µs. **R ≥ 2.5 is the expected outcome**, which is why
this is planned now rather than hoped against.

## 3. Tier 4b — conditional reruns, from real starts

Only if 4a triggers. Re-seed from `fl_go`'s 11 `restart.pdb` conformers, sliced
to each construct's span with the same `slice_source_pdb()` used throughout.

**Scope: the ±KH7a matched pair, because that pair carries H1.**

| set | span | res | starts | thread-days |
|---|---|---|---|---|
| `mka_full_khr_ms` | 790–1801 | 1012 | 11 | 605 |
| `core_full_go_khr_ms` | 738–1801 | 1064 | 11 | 615 |
| | | | **22 reps** | **1,220 → ≈ 5.1 days** at 240 threads |

Optional **4c**, the KH1–KH6 contrast: `kh1_art_full_khr_ms`, 1487 res × 11 =
672 thread-days, **+2.8 days**.

These two sets differ by 52 residues (5%), so a difference between them cannot
be a length artefact — the reason Q7 used matched pairs in the first place.

### The slicing caveat, stated up front

A frame sliced from a full-length trajectory carries an inter-domain
arrangement shaped by domains the truncated construct does not have. That is a
real bias. It is still the best available option: the alternative — frames from
the construct's own single-start parent — samples one basin and would
*understate* start-dependence, which is the exact quantity being measured.
Report 4b as a **lower bound on robustness**: if the H1 contrast survives
starts this diverse, it is not a start artefact.

## 4. What Tier 4 does not fix

- **Force-field error.** CALVADOS3 one bead per residue. Nothing here tests it.
- **Conformational gating.** k = 700 still forbids a pocket closing on itself.
- **Equilibrium weighting.** TICA-stratified starts give spread, not
  populations. A population-weighted FL ensemble needs reweighting or much
  longer runs, and is out of scope.

## 5. Does this change Tiers 1–3?

**No — keep `fl_full_go_khr` running.** It is boundary-matched to the `*_khr`
ladder (campaign base-8 + `trim_00` KH); `fl_go` is pure `trim_00` and is not.
Dropping it would break the ladder's internal consistency, which is the whole
point of the hybrid scheme (`KH_RESTRAINT_DECISION_2026-12-07.md` §6).

It is worth naming the alternative, though: if H1 passes and a single unified
production cohort is wanted, the clean long-term answer is **pure `trim_00`
everywhere** — the sweep's winner, and it would make `fl_go` a direct cohort
member. That is a full rebuild of all 12 sets, and it is not what these runs
answer.

## 6. Order of operations

1. Tier 1+2 finishes (~5 days) → `fl_full_go_khr` gives SD_between_seed.
2. **Tier 4a now, in parallel** — it reads `fl_go` only and needs ~2 threads,
   so it does not compete with the runs.
3. Tier 3 starts automatically.
4. Tier 4b only if the rule in §2 triggers.

---

# RESULT — Tier 4a, 2026-12-07. Start-dependence is not detectable. **Tier 4b cancelled.**

## The starts were genuinely diverse

The test is vacuous if the 11 conformers were similar. They are not:

| | across the 11 starts |
|---|---|
| Rg | mean 7.77 nm, **SD 1.05 nm**, range **6.63 – 10.46 nm** |
| pairwise RMSD | mean **6.51 nm**, max **9.58 nm** |
| inter-domain COM distances | mean SD **2.69 nm**; MD2–ART spans **3.73 → 18.34 nm** |

These are not perturbations of one structure. They are different molecules'
worth of global architecture.

## And f_open does not care

f_open per site, 11 starts, window 20–1000 ns (length-matched to the cohort):

| site | mean | between-start SD | CV | noise floor | SD(µs2)/SD(µs1) | R |
|---|---|---|---|---|---|---|
| MD1 | 0.8122 | 0.0053 | 0.65% | 0.0070 | 1.59 | **0.87** |
| MD2 | 0.8979 | 0.0072 | 0.80% | 0.0061 | 0.84 | **1.07** |
| MD3 | 0.8281 | 0.0065 | 0.79% | 0.0051 | 0.51 | **1.05** |
| WWE | 0.8505 | 0.0066 | 0.77% | 0.0047 | 1.48 | **1.03** |
| ART | 0.9175 | 0.0082 | 0.90% | 0.0048 | 0.67 | **1.20** |

R = CV_between_start / the cohort's measured between-seed CV (0.75%).

**R = 0.87–1.20 — and at every site the between-start SD sits within ~2× the
within-start sampling noise floor, so it is not even resolved.** Eleven
maximally-spread starts give f_open no more variable than five RNG seeds from
one structure.

Rg between-start SD collapses from **1.046 nm in the starting structures to
0.093 nm by 20 ns** — an 11× reduction — and is flat thereafter (µs2/µs1 = 0.97).
The chains forget their starts almost immediately.

## Verdict against the §2 decision rule

R < 1.5 at every site → **inflate nothing beyond ×1.2, run no reruns.**
**Tier 4b and 4c are cancelled**, saving ~8 days of compute.

The single-start design of Tiers 1–3 is sound, and `KHR_ANALYSIS_PLAN.md` §3b
is now a *measured and bounded* caveat rather than an open risk.

This is a conservative test in two ways, which is why it settles the matter:
the starts are TICA-**stratified**, i.e. deliberately maximally spread, and
full-length 1801-residue chains have the most architecture to rearrange and so
are the hardest case. Shorter ladder constructs can only converge faster.

## I predicted the opposite, and the reasoning was wrong

§2 said "R ≥ 2.5 is the expected outcome", arguing from Q2 — a diffusive chain
whose implied timescales never plateau should not forget its start in 1 µs.

That has the implication backwards. Q2's negative means there are **no kinetic
traps**: a chain with no metastable basins has nothing to get stuck in, so it
equilibrates its global dimensions fast. And f_open is a *local* property — what
is packed near a pocket — which converges faster still, and with k = 700 the
domains are rigid so the pocket itself cannot change shape. "No metastable
states" predicts fast convergence, not slow.

## What this does not license

- It bounds **start**-dependence, not force-field error, not conformational
  gating (k = 700 still forbids it), and not equilibrium *populations* — TICA
  stratification gives spread, not weights.
- It is measured on full length. The ladder constructs inherit it by the
  harder-case argument above, not by direct measurement.
