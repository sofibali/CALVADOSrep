# Analysis plan for the `*_khr` cohort

**2026-12-07.** What to compute, how to put errors on it, and what the
deliverable looks like. Written before the data lands so the analysis is not
chosen after seeing it.

---

## 0. The one thing that changed the question

Q4 established that **D — the max difference in f_open between constructs — was
the wrong statistic.** D = 0.122 sounds small, and it is small next to the
*intrinsic* spread between pockets (MD1 0.510 vs WWE 0.980 open-state SAA, a
1.9× range). Comparing a pocket to another pocket is dominated by how deep the
pocket is, not by composition.

Every estimator below is therefore a **paired, within-site** quantity. The
pocket-intrinsic offset cancels by construction.

---

## 1. Primary estimator

For each (set, site): `f_open = SAA / SAA_ref`, SAA_ref = that site's
accessibility with only its own domain present.

**The unit of replication is the replicate, not the frame.** Five replicates →
five numbers per (set, site). Mean ± SEM over those five, 95% CI as
mean ± 2.776·SEM (t, df = 4). Frames inside a replicate are correlated and must
never be counted as independent samples — that is how `conf_prop.npz` ended up
with error bars too small by √2.

**Report N_eff per replicate.** Compute the integrated autocorrelation time of
the per-frame SAA series; N_eff = (1000 − 20) ns / (2·τ_int). If N_eff is below
~10 for a site, 1 µs did not sample it and that site's CI is not trustworthy —
say so in the caption rather than plotting a tight bar.

## 2. The two contrasts that matter

**Contrast A — does the KH restraint change the answer? (the whole point)**

```
Δ_restraint(set, site) = f_open(set_khr) − f_open(set_parent)
```
paired per set and site, three sets: `mka_full`, `core_full_go`,
`kh1_art_full`. If Δ_restraint ≈ 0 everywhere, the KH-free cohort was fine and
the existing Q3 figure stands. If MD1's Δ_restraint is large and positive, the
18% burial was free coil, not domains.

**Contrast B — the Q3 ladder, computed separately within each scheme**

```
Δ_ladder(site) = f_open(kh1_art_full) − f_open(mka_full)
```
once in the KH-free arm, once in the KH-restrained arm. The headline claim is
that Δ_ladder is large for MD1 and ~0 for ART. The test is whether that
*pattern* survives restraint. Report both arms side by side; never pool them.

## 3. Statistics with n = 5

- **Effect sizes with CIs, not p-values as the headline.** The CI on
  Δ is what a reader needs.
- **Exact permutation test** for 5 vs 5: there are only C(10,5) = 252
  arrangements, so enumerate all of them. No distributional assumption. The
  two-sided floor is **2/252 = 0.0079** (`README.md:200-222` states this for
  Mann–Whitney; it is the same combinatorial floor). Nothing at n = 5 can
  survive correction at α = 0.001 — so the deliverable is effect size with CI,
  and p is reported as a secondary. A Welch t-test is the fallback, not the
  primary.
- **Bootstrap over replicates** (resample 5 with replacement, 10,000 draws) for
  any derived quantity — cluster populations, ratios, the ladder slope.
- **Multiplicity:** 5 sites × 3 sets × 2 contrasts. Control FDR by
  Benjamini–Hochberg within each contrast family and state the q threshold.
- Report the per-replicate values in the supplementary table. A mean of five
  numbers that reads 75% when the numbers are {0, 99, 84} has happened in this
  tree before.

## 3b. The limitation that bounds every CI below

> **MEASURED AND CLOSED, 2026-12-07.** Tier 4a tested this on `fl_go`'s 11
> genuinely diverse starts (Rg 6.63–10.46 nm, pairwise RMSD up to 9.58 nm) and
> found **R = 0.87–1.20** — between-start spread is indistinguishable from
> between-seed spread, and below the sampling noise floor at every site. CIs
> below stand as computed; no inflation beyond ×1.2 is warranted. The text that
> follows is kept because it states the reasoning the test was built on.
> See `KHR_TIER4_PLAN.md`.

**All five replicates of every `*_khr` set start from the same structure.**
`prepare_one()` copies one sliced PDB into all five replicate dirs; they differ
only in `random_number_seed`. Verified: `fl_full_go`'s five input PDBs are
byte-identical (one md5, six copies).

`docs/QUESTIONS.md` names this regime explicitly: the 25-replicate original sets
sample *structural* diversity across distinct AF3 seeds (spread ±0.04); the
5-replicate 1 µs sets sample *conformational time from similar starts* (spread
±0.001). **A tight CI in the second regime is precision, not accuracy.**

Consequences that must be stated, not buried:

- Between-replicate SEM **understates** true uncertainty. It measures how
  reproducibly 1 µs of dynamics from one AF3 model gives the same answer — not
  how much the answer depends on which AF3 model you started from.
- So report, alongside every CI, a **decorrelation check**: autocorrelation of
  Rg and of the inter-domain distance vector against t = 0. If the chain has not
  forgotten its starting architecture within 1 µs, the CI is a within-basin
  precision and the claim must be scoped to that.
- Q2 found PARP14 has **no metastable states** — implied timescales rise
  linearly with lag and never plateau, a diffusive multidomain chain. A
  diffusive chain started from one point may well not decorrelate globally in
  1 µs. This is the expected outcome, not a surprise.
- **The fix, if the decorrelation check fails,** is multi-start: re-seed each
  set from distinct AF3 models (26 CIFs exist per complex;
  `prepare_fl_optimized.py` shows the monomer multi-seed pattern). That is a
  Tier 4, not a patch to these runs.

## 3c. The size confound

The ladder is a *length* ladder — constructs differ up to ~5× in residues — so
anything scaling with length correlates with anything else that does. The
campaign has already been bitten by this ([[Q10]] only counts because
`r(XL count, length)` ≈ 0 and the partial correlation survives).

Therefore the **±KH7a matched pairs carry the claim**, not the ladder
correlation: `mka_full` (1012 res) vs `core_full_go` (1064 res) differ by 52
residues — 5% — so a difference between them cannot be a length effect. The
`r = +0.756` of f_open against N-terminal start residue across the whole ladder
is descriptive only, and must be reported with the partial correlation
controlling for length.

## 4. Clustered representative states

**Features:** bead-level **minimum** CA–CA distance for each inter-domain pair,
plus per-site SAA. Never centre-of-mass — MD1–MD2 COM separation is 5.8 nm
while the domains are 3–4 nm across, which is how an earlier contact matrix came
back empty.

**Reduction:** PCA on the standardised distance features. *Not* TICA. Two
reasons: the campaign already had to exclude one TICA-seeded set (`fl_go`) for
non-independence, and more fundamentally **Q2 is a negative** — there are no
metastable states to find. Implied timescales rise linearly with lag and never
plateau; 5 ns → 100 ns of sampling pushed the apparent timescale up in lock-step
rather than revealing a plateau. Per Q2's own conclusion, "representative
states" here means **geometric diversity, not kinetic basins**, and must be
captioned that way. Clusters are a summary of the ensemble's shape, not
long-lived conformers.

**Clustering:** k-means over k = 2…8, k chosen by silhouette; report the chosen
k and the silhouette curve, not just the winner.

**Per cluster, report:**
- population **per replicate** — five numbers, not one pooled number
- mean f_open per site, with CI over replicates
- a representative frame = the frame nearest the cluster centroid, written as a
  PDB for figures
- **occupancy vs time**, per replicate

**The onset gate.** A cluster whose occupancy is front-loaded — high at t = 0 and
decaying — is the *starting structure*, not a sampled state. This exact check
turned the F5E "MD3 occlusion" from a variance-ratio-158 positive into a clean
negative and saved ~1,400 GPU-hours. Any cluster that fails it is reported as a
relaxation artefact.

**The reproducibility gate.** A cluster present in fewer than 3 of 5 replicates
is described, not quantified, and never gets a population number in the figure.

## 5. QC gates — run first, interpret nothing until they pass

| gate | what it checks | pass criterion |
|---|---|---|
| **restraints held** | per-domain RMSD / fraction of native contacts for every harmonic box | near-zero variance; a box that drifts invalidates its site |
| **KH restraint actually did something** | Rg of the KH region, `_khr` vs parent | must differ, else the rerun changed nothing |
| **weld unchanged** | CA–CA deviation of the 141 welded pairs vs d0 (`weld_k.py`, already written) | same distribution as the parent sets at k = 15 |
| **equilibration** | first 500 ns vs last 500 ns per replicate | agree within CI, else extend |
| **convergence** | Gelman–Rubin on the f_open series across the 5 replicates | R̂ < 1.1 |
| **where the error lives** | block averaging (5 × 196 ns) vs between-replicate spread | within ≫ between → need time; between ≫ within → need replicates |
| **length matched** | ns/frame read from each replicate's own `config.yaml` | never hardcode; `fl` has steps/wfreq = 1500 but 3514 frames |

## 6. Deliverable — deliberately small

Four objects, no more:

1. **One main figure.** Paired Δ per site: KH-free arm vs KH-restrained arm
   across the ladder, with CIs. One panel, five sites, two arms.
2. **One table.** f_open mean, 95% CI, N_eff, per (set, site), plus the
   permutation p and BH q for each contrast.
3. **One supplementary figure.** Clusters: silhouette curve, population per
   replicate, occupancy vs time, representative structures.
4. **One QC page.** The table in §5 with pass/fail per set.

Captions state what is a **restraint** and what is a **finding**. The KH7a–KHb
weld scores ~100% contact because it is restrained to; it is drawn as an input.
Likewise MD1–MD2 at 0.59 ± 0.04 nm in all 8 sets — a 24-residue linker makes
adjacency near-inevitable, so it is flagged as possibly geometric.

## 7. Traps, with the receipts

- `--metric com` → empty matrix. Use `min`.
- Pooling frames as independent → CIs too small by √2 or worse.
- Pooling `md_full`'s 25 replicates: it is 20 × 100 ns + 5 × 1000 ns. Restrict
  to `seed-1..5_sample-0` (DCD size 726800276, not 72680276).
- Hardcoded ns/frame. Read `wfreq` × `dt` from each replicate's own config.
- `analyze_accessibility.py` and `sim_registry` disagree on the first
  macrodomain unit (`md1l1` (790,1004) vs `md1` (790,1003)); 17 sets declare
  `md1`. Read definitions from `sim_registry`, never a local copy.
- The site-map remap must be skipped for any construct carrying the complete FL
  unit list, or its ART pocket shifts 13 residues into the fold and SAA reads
  0.004 instead of 0.55.

## 8. Scripts to write

| script | does |
|---|---|
| `khr_gates.py` | §5, writes `data/khr_qc.csv` |
| `khr_fopen.py` | §1–3, writes `data/khr_fopen.csv` with CIs, N_eff, perm p, BH q |
| `khr_states.py` | §4, writes `data/khr_clusters.csv` + representative PDBs |
| `khr_figure.py` | the one main figure + the supplementary |

Each writes a committed CSV; every number in the figure traceable to a row.
