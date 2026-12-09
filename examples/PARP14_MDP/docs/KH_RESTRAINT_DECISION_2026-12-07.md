# KH-domain restraints: the `*_khr` cohort

**2026-12-07.** Why 12 sets are being re-run, what changed, and what did not.

---

## 1. The problem

`FL_RESTRAINT_DOMAINS` in `prepare_and_run_all.py:68` lists **eight** harmonic
boxes — RRM1, RRM2, RRM3, MD1, MD2, MD3, WWE, ART — and **no KH box at all**.
Every production set in the campaign therefore simulates

| unit | FL range | residues | restrained? |
|---|---|---|---|
| KH1–KH6 | 315–737 | 423 | **no** |
| KH7a | 738–789 | 52 | **no** (only the 141-pair Go weld, where present) |
| KHb–KH8 | 1389–1533 | 145 | **no** |

as free chain. That is not supported by the AF2 model the restraints are
derived from:

```
unit       range      mean pLDDT   %>70
KH1-KH6    315-737       80.7       88%    <- as confident as RRM3 (81.2),
KH7a       738-789       71.5       75%       which IS restrained
KHb-KH8  1389-1533       71.8       68%
RRM3       225-314       81.2       91%    <- restrained
```

**Why it matters for the headline result.** Q3's trend — MD1 falls from
f_open 0.903 (`md1_md2`) to 0.741 (`kh1_art_full`) while ART only falls 0.939 →
0.925 — is measured with the KH region modelled as a 423-residue random coil.
"The KH domains occlude MD1" and "423 residues of free chain drape over MD1"
predict the same observation. The `*_khr` cohort is the control that separates
them.

## 2. Scope: 12 sets, not 6

Only `md1_md2` (790–1193) and `md2_md3` (1004–1388) contain no KH residues.
Every other compliant set spans KHb–KH8 (1389–1533) on its way to WWE or ART:

| KH units present | sets |
|---|---|
| none | `md1_md2`, `md2_md3` — **unchanged, still valid** |
| KHb–KH8 | `md2_wwe_full`, `md2_art_full`, `md3_wwe_full`, `md3_art_full`, `mka_full`, `mka_wwe_full` |
| + KH7a | `core_full_go`, `core_wwe_full_go` |
| + KH1–KH6 | `kh1_art_full`, `kh1_wwe_full`, `fl_wwe_full_go` |
| + KH1–KH6 (FL) | `fl_full_go` (prepared 2026-12-07, stopped at ~4 ns, superseded) |

`mka_full`'s prepare script declares `UNITS_PRESENT` without `khb-kh8` while its
own `metadata.json` lists it. It physically contains residues 1389–1533 either
way, so the new KH boxes are selected by **span containment**, not by the unit
list, which is immune to that disagreement.

## 3. Where the KH boundaries come from

**Not** from a fresh pLDDT derivation. They are the nine KH boxes of
`trim_00_kh7ab`, the **winner of the Q1 restraint sweep**
(`restraint_tests/ranking.json`), read verbatim from
`fl_optimized/input/domains.yaml`:

| rank | scheme | Rg deviation | cmap corr | combined |
|---|---|---|---|---|
| **1** | **`trim_00_kh7ab`** (17 boxes + weld) | 0.155 | 0.917 | **0.705** |
| 2 | `trim_00` (17 boxes, no weld) | 0.154 | 0.915 | 0.704 |
| 3 | `trim_05_kh7ab` | 0.197 | 0.877 | 0.703 |
| 7 | `baseline_current` (**the 8-box KH-free scheme in production**) | 0.524 | 0.743 | 0.612 |

"trim_00" means the AF2 boundaries **untrimmed** — the sweep tested trimming
each domain inward by 5/10/15/20/25/30 residues and 0 won.

```
KH1   320-379     KH5   599-660     KHb  1389-1461
KH2   390-449     KH6   676-727     KH8  1462-1522  (clipped, see §4)
KH3   460-515     KH7a  738-789
KH4   531-583
```

Six **separate** KH boxes with flexible linkers between them — not one rigid
body. An earlier pLDDT-block derivation of mine fused KH3/KH4/KH5 into a single
160-residue box (467–626), which would have frozen inter-KH orientation the
sweep deliberately leaves free. It was discarded. **Do not re-derive these from
pLDDT.**

## 4. One clip, and why

`trim_00` ends KH8 at 1533 because `trim_00`'s WWE box starts at 1549. The
campaign's WWE box — which the `*_khr` sets keep, so their base restraints stay
byte-identical to their parents' — starts at **1523**. Left at 1533, KH8 and WWE
would share residues 1523–1533, and those residues would be harmonically tied to
both folds, welding KH8 to WWE. KH8 is clipped to **1462–1522**.

`restraint_cores_khr()` now asserts no two boxes share a residue. The assertion
passes for all 12 sets.

## 5. What is unchanged

Everything else, deliberately — so the only variable is the KH restraint:

- base 8 boxes: **byte-identical to each parent set** (verified, all 12)
- `k_harmonic` 700, `cutoff_restr` 0.9, `restraint_type` harmonic, `use_com`
- KH7a–KHb Go weld: **kept, 141 pairs, k = 15**, unchanged. It encodes the
  inter-domain KH7a:KHb contact, which no intra-domain box supplies.
- 293 K, I = 0.19 M, dt 0.01 ps, `wfreq` 1000 → 0.01 ns/frame, CPU platform
- 5 replicates × 1 µs, seeds 1000/2000/3000/4000/5000
- starting structure sliced from the shared `input/parp14.pdb`

Threads are 4/replicate instead of 16 so all 60 replicates fit in pollux's 256
cores. Thread count affects speed only, not physics.

## 6. Mixed boundary provenance — stated, not hidden

The `*_khr` sets use the **campaign's** boundaries for RRM/MD/WWE/ART and the
**sweep's** boundaries for KH. That is a deliberate trade: adopting `trim_00`
wholesale would also move MD1 (800–968 vs 791–978), MD2, MD3, WWE and ART, so
`*_khr` vs parent would no longer isolate the KH variable, and every `f_open`
reference would shift. A fully `trim_00`-consistent cohort is a separate and
larger question; it is not what these runs answer.

## 7. Status

Prepared and verified on pollux, **not yet launched** — the launch command was
refused by the permission classifier. Resources checked 2026-12-07: 24 TB free
on /home, 1.96 TB RAM free, 256 cores, no other users on compute.

Estimated cost: ~61.6 M residue-ns ≈ 27,000 thread-hours ≈ **5 days** wall clock
on 240 threads.
