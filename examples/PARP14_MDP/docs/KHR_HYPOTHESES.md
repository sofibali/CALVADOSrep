# What this CALVADOS campaign tests — and how it compares to the figure plan

**2026-12-07.** Sources: the figure plan artifact (F4/F5 cards),
`docs/QUESTIONS.md` (Q1–Q10), `CALVADOS_PAPER_INTEGRATION.md`,
`complex/RESULTS.md`.

---

## 1. The models being compared

This is a **restraint-model comparison**, not a force-field comparison. Both
arms are CALVADOS3, 293 K, I = 0.19 M, same AF2 start, same Go weld at k = 15.

| | Model A — *floppy arm* | Model B — *beads on a string* |
|---|---|---|
| sets | the existing 1 µs cohort | `*_khr` |
| macrodomains, RRMs, WWE, ART | harmonic, k = 700 | identical |
| KH1–KH6, KH7a, KHb, KH8 | **free chain** (423 + 52 + 145 res) | harmonic, k = 700, nine boxes |
| KH boundaries | — | `trim_00_kh7ab`, the Q1 sweep winner |
| physical picture | folded catalytic core with a long disordered N-terminal arm | eleven folded domains joined by flexible linkers |

Model A is not a deliberate choice anyone made — `FL_RESTRAINT_DOMAINS` simply
never had KH entries. The Q1 sweep had already ranked Model B's boundary set
first (combined 0.705) and Model A's seventh (0.612), and that ranking was never
propagated into production. **Both are coarse-grained caricatures; the question
is only which one's caricature changes the biology.**

## 2. Hypotheses, in order of how much rests on them

### H1 — load-bearing. The KH array buries MD1 *as folded domains*

The campaign's current headline (Q4, Q7) is that **the KH region selectively
buries the eraser**: adding KH7a then KH1–KH6 drops MD1 accessibility ~22% while
ART moves ~3%, and Q7 localises it — "KH7a sits on MD1's catalytic face."

That was measured with the KH region as free coil.

- **H1:** the burial is specific packing of folded KH domains against MD1.
- **H0:** the burial is excluded volume from ~420 residues of unrestrained
  polymer; any chain of that length would do the same.

**Discriminator:** `Δ_restraint(MD1) = f_open(set_khr) − f_open(set_parent)`.
Near zero → H1, the claim stands and is now defensible. Large and positive →
H0, and the claim weakens from "the KH domains occlude the eraser" to
"N-terminal mass occludes the eraser" — true but generic, and not a
domain-architecture result.

**This is why the reruns exist.** H0 is a live possibility, not a formality: an
unrestrained 423-residue coil is exactly the object that drapes over its
neighbour.

### H2 — face specificity

Q7 claims the burial is on MD1's **catalytic** face, not rim or back. Tested by
re-running the face decomposition under Model B. A burial that is
face-indifferent is excluded volume; one concentrated on the active face is
packing. H2 is the mechanistic half of H1 and fails or survives with it.

### H3 — the accessibility hierarchy is fold-determined

Q3: **MD1 < MD2 < ART < MD3 < WWE**, 0 violations in 19 constructs. If this
ordering is invariant under Model B as well, it is the most portable result in
the campaign — it depends on pocket geometry, not on how the chain is modelled.
H3 is the fallback headline if H1 fails.

### H4 — model selection, which the figure plan does not contain at all

Does the Q1 sweep's ranking (Model B > Model A on Rg deviation and contact-map
correlation against AF) translate into any **biological** difference? If
Δ_restraint ≈ 0 for every site, the two models are biologically equivalent and
the restraint choice is a methods footnote. If not, the campaign has been
reporting Model A's answer without having chosen it.

## 3. What the campaign deliberately does **not** test

Stating these keeps the captions honest.

- **Conformational gating.** With `k_harmonic = 700` a pocket cannot close on
  itself — proven by near-zero variance in fraction-of-native-contacts
  (0.666–0.666). Every accessibility number is **occlusion by other domains**.
- **Kinetics or metastable states.** Q2 is a negative: implied timescales rise
  linearly with lag and never plateau. PARP14 is a diffusive multidomain chain,
  not a state machine. "Representative states" means geometric diversity.
- **Ligand binding or ADPr chemistry.** There is no ADP-ribose bead, and
  `PTMProtein` is incompatible with `restraint: True`.
- **Starting-structure dependence.** All five replicates of every `*_khr` set
  share one starting PDB. See `KHR_ANALYSIS_PLAN.md` §3b — this bounds every CI
  the campaign will report.

## 4. Against the figure plan, panel by panel

| panel | plan says | campaign says | verdict |
|---|---|---|---|
| **F4A** monomer contact map | "modeling done" | computable; KH7a–KHb cell must be drawn as a **restraint**, not a finding (141 Go pairs, and its strength is a 23× dial between sets) | ✅ with a caption fix |
| **F4B** ensemble under XL restraints | blocked on F3D | still blocked — and the 2026-08-18 DMTMM screen **cannot be scored against** (target–decoy FDR 0.82 / 0.91; 12 of top 20 PSMs are decoys; numbering doesn't fit the constructs). Restrict to published BS3 or hold. | ⛔ blocked on *evidence*, not method |
| **F4C** active-site accessibility | "computable now" | computed — and it **inverts the figure's premise**. ART is not the occluded site; **MD1 is**. Ordering WWE > MD3 > ART > MD2 > MD1. | ⚠️ claim must change |
| **F4D** accessibility per architecture | "computable now", matched to F2 constructs | computed, and it is the strongest result in the campaign (mean CV 0.75%) — **but it is the one the `*_khr` reruns put at risk**, because the architecture effect is carried by the KH region | 🔄 under test |
| **F5D** ternary ensemble | "intermediates exist" | exists, AF3-seeded, 20 + 5 reps | ✅ |
| **F5E** accessibility in complex vs monomer — *"the payoff"* | blocked behind D | **computed, and negative.** The striking pooled MD3 loss (0.143) is 4 of 20 replicates; onset 0.0 ns in all four, decaying by 100–350 ns. After discarding 350 ns, no site is occluded by more than ~0.02. | ❌ the payoff panel is a negative |

### Three places the plan's framing no longer matches the data

1. **"Computable now on the unrestrained ensemble."** The ensemble is not
   unrestrained — every folded domain carries k = 700. It was accidentally
   unrestrained *only* in the KH region, which is precisely where the mechanism
   lives. The word was doing the wrong work.

2. **The writer/eraser framing is inverted.** The plan's domain table labels ART
   the writer and MD1 the eraser, and F5E is positioned as the payoff showing
   complexation regulating the writer. The data says the **eraser is the buried
   site in every architecture**, the writer always has more room (Q4), and
   complexation regulates nothing measurable (F5E negative).

3. **"Prior result to carry forward: intermediates showed regulation of PARP14
   active-site accessibility."** That is the superseded observation. It was the
   AF3 docked pose decaying, not a binding mode — `md3_onset.csv`, onset 0.0 ns
   in 4/4 positives. Do not carry it forward.

## 5. The story the campaign actually supports

Three answered questions already cohere, independent of how the `*_khr` test
lands:

> PARP14 is **a flexible chain of domains that rarely touch** (Q5: inter-domain
> contact ~0.003–0.006 against an intra-domain reference of ~0.12–0.13), so it
> has **no metastable conformational states** (Q2) — and yet the catalytic sites
> are **ordered identically in every construct** (Q3, 0/19 violations). Linker
> flexibility coexists with a rigid, fold-determined hierarchy of pocket
> accessibility.

What `*_khr` decides is the **mechanism clause**: whether "the KH region
selectively buries the eraser" is a statement about domain architecture (H1) or
about polymer bulk (H0). The first is a paper-grade mechanism. The second is a
caveat.

Either way F4 stops being "the figure nothing is blocking" and becomes the
figure whose central claim was tested rather than assumed.

## 6. What this does not rescue

F5 remains blocked on an IP that is not capturing, and its modelling payoff
(F5E) is a negative that no amount of further simulation of that protocol will
change — more replicates would re-sample the AF3 seed distribution, not the
physics. The honest framing for F5E is a **bounded negative**: unbiased 500 ns
runs bound only 13–26% of the time exclude a partner *sitting over* a site in
the sampled ensemble; they do not exclude a real interface that unbiased
sampling never reaches.
