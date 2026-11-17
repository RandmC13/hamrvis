# HAMR write transition jitter — what one PRBS-7 run can and cannot give

*Working note (v2, restructured after the v1 review). All numbers are from the
live `write-window-bundle` (`h3-hamr-chain/write-window`), reduced with the
current `hamrvis reduce`. Laser profile: `Tmin = 300 K`, `Tmax = 700 K`,
`σx = σy = 21.233 nm` (FWHM ≈ 50 nm), head field 1.00 T, speed 22 m/s,
bit length 10.7 nm, NPS 15 nm, head-field box 80 × 80 nm. The profile is
applied **directly as atom temperature**
(`src/hamr/temp_profiles.cpp` `apply_temperature_profile` — no heat-flow/TTM
stage), so the gradients used below are the true film gradients, and there is
no separate "medium temperature" to correct for.*

**What the run is.** Atomistic LLG (`sim:integrator = llg-heun`,
`sim:program = hamr-simulation`): every atom carries its own LLG moment.
Thermal noise is present — the LLG-Heun integrator is driven by a per-atom
zero-mean Gaussian random effective field, amplitude ∝ √T, redrawn during the
run (`src/cuda/thermal_fields.cu`, consumed by `llg_heun.cu`). Each
trajectory is **one realization of a stochastic ensemble**, not a
deterministic run.

**Temperature dependence.** The `.mat` specifies temperature-independent
**parameter constants** (exchange 5.6·10⁻²¹ J/bond, uniaxial anisotropy
1.5·10⁻²² J/atom, K/μ = 8.0 T, μ = 2.02 μB, dipolar). That is a choice of
parameterisation, **not** a statement about the physics: in an atomistic
model the temperature dependence **arises naturally**. The fixed per-atom
energy scales (anisotropy, exchange) compete with *k*_B T, and the thermal
noise field (∝ √T) drives the LLG dynamics. As the laser raises a grain's
temperature, the anisotropy/exchange barriers in units of *k*_B T shrink and
the noise per step grows — the grain **softens** and its switching threshold
drops with T. On the cooling edge the barriers rise back above the *k*_B T
scale and the grain **freezes** at the reoriented moment. That temperature
dependence is the whole mechanism of the write, and the **freezing
temperature is a real quantity** — the point on the cooling side where a
grain's energy barrier no longer exceeds *k*_B T and it stops following the
field, not a bookkeeping label.

**What is still numerically open** (affects §5.2, §7E): the model's **Curie
temperature** — derived from the exchange energy, at which thermal energy
overcomes exchange and long-range order breaks — **has not yet been
calculated properly** (owner, 2026-11-13). Until that number exists,
`T_peak − T_Curie` and `T_Curie − T_freeze` can be neither quoted nor used,
and the cold-tail error population (§5.2) cannot be attributed: whether a
470 K "wrong" grain ever actually lost its prior order (incomplete erasure)
depends on its `T_Curie` versus the temperatures it experienced.

## 1. What jitter is, and why this track actually contains it

**Definition (standard, measurement-based):** jitter = std, over transitions,
of *(detected transition position − intended position from the write
clock)*.

**The v1 premise was wrong, and the review changed the whole picture.** v1
argued "one trajectory ⇒ transition-position jitter is not in the data",
because a *single* transition gives one position with no spread. That is a
single-transition picture. The write here is a **127-bit PRBS-7** pattern
(127 = 2⁷−1; 64 transitions inside the track, 65 cyclic) at a 10.7 nm bit
pitch — **64 transitions per run, each landing on a different patch of
grains under the moving spot**. The standard definition is measurable
**from this one run, directly**: no seed sweep, no repeated writes required.

**Components included in that one-run number, automatically:** grain
geometry/size variation along the track (Voronoi, σ = 0.15, spacing 1 nm →
the per-location T_Curie-dispersion term), and thermal noise (one draw per
transition). These are the canonical HAMR jitter contributions (≈
σ_Tc/|dT/dx| + grain-pitch term), and they are **not separable in a single
run** — which is exactly what a seed sweep is *for later* (§4). A seed sweep
is a secondary decomposition, not the measurement.

**Practical measurement points (for the implementation, §7A).**
- *Intended positions*: from the bit sequence and clock — the boundary grid
  at bit pitch (10.7 nm), anchored to the **recorded head trajectory**
  (`h.head(steps)` is stored per grain step in the bundle), offset by the
  NPS (15 nm) non-periodic segment.
- *Detected positions*: reader-like, **not** grain-level. Cross-track average
  ⟨m_z(x)⟩ in a window around each boundary, fit tanh/erf, take the centre.
  A grain-level 50/50 boundary is not comparable to a measured readout.
- *Exclude* the laser/field turn-on transient at the start of the track.
- *Statistical uncertainty*: 64 transitions ⇒ ≈ **±9 %** relative on the
  std (1/√(2·63) ≈ 8.9 %). A few seeds tighten it and isolate the thermal
  term.
- *Pattern-dependent shifts* (the HAMR analogue of NLTS): PRBS-7 run lengths
  span 1–7 bits. Bin the residuals on preceding/following run length and
  report the systematic pattern component **separately** from the random
  part.
- *Expected interference*: the 50 nm FWHM spot covers ≈ 5 bits and the 80 nm
  field box ≈ 7 bits; one bit passes in ≈ 0.5 ns at 22 m/s. Transition
  interaction and erasure-after-write are real possible contributors to the
  measured jitter — they should be expected, and they interact with the
  T_Curie question (§0).

## 2. What the 0.75 nm number actually was (corrections from v1)

v1 reported "jitter proxy 0.75 nm" = σ_t/|dT/dx| and variously called it a
"bound", a "prediction", and "the width of the band where P(correct) between
16 % and 84 %". All three claims are retracted:

1. **The 16–84 % band is 2σ_t wide, not σ_t.** Φ spans 16 %→84 % over
   −σ_t → +σ_t. The undecided width in temperature is **17 K**, and at
   |dT/dx| ≈ 11.2 K/nm (table below) that is **≈ 1.5 nm**, not 0.75 nm.
   0.75 nm = σ_t/|dT/dx| is a **standard-deviation** scale, not a band width.
   Note explicitly: 17 K ≈ 1.5 nm is numerically close to the decision-T
   population spread (§5.2). That near-coincidence must not be papered over;
   it is itself a reason the two numbers cannot both be "the jitter".
2. **"Bound" and "prediction" are both unsupported.** Per-grain coin-flips
   do **not** translate 1:1 into transition-position std. The transition
   position is a cross-track aggregate over the N grains spanning the track
   width: with independent flips the boundary moves ~ (band width)/√N —
   *less* than 0.75 nm; with exchange/dipolar-correlated flips or
   grain-boundary quantization it can be more. Neither direction is
   computable from this data. **Drop the number as a jitter estimate.**
3. **σ_t is not the random variable jitter is built from.**
   P(correct | T_dec) measures how *correctness* depends on *when a grain
   happened to freeze*. Transition jitter needs the variance of the *freezing
   position at the moment of field reversal* —
   σ(T_freeze near the front)/|dT/dx| + a grain-geometry term (§5.2 is the
   raw material; the spread is still undecomposed). Different random
   variables; v1 substituted one for the other without argument.

**What survives:** 0.75 nm (and the 1.5 nm 2σ_t band) remain valid as the
**write-error sensitivity** of this write — the width, at the cold edge,
over which a grain's committed direction is temperature-marginal. Report it
that way only, with the fit's confidence interval (§6).

*Laser-slope table (from the manifest profile
T(x) = Tmin + (Tmax−Tmin)·exp(−x²/2σx²), centre-referenced; arithmetic
re-derived and agreed to the quoted precision):*

| T | x from centre | \|dT/dx\| |
|---|---|---|
| 552.5 K (T_sw) | 20.37 nm | 11.41 K/nm |
| 577.0 K (median T_dec) | 18.21 nm | 11.18 K/nm |
| IQR 567.9–584.4 K | 19.01–17.54 nm | ~11.2 K/nm |

## 3. Where the transition physically forms

The along-track transition forms where the field reversed while the grains
pass the **freezing front** — median T_dec ≈ 577 K, x ≈ 18.2 nm behind the
laser centre (freeze lag 18.53 nm) — **not** at T_sw (552.5 K, x ≈ 20.4 nm).
**T_sw is the temperature at which a grain that freezes cold becomes
unreliable — a write-error threshold, not a transition location.** v1's
proposed figure (a band centred on T_sw as "the transition band") therefore
drew the transition ~2 nm behind where it actually forms; that proposal is
retracted.

Mechanistic caveat, stated honestly: the decision frame used to define T_dec
(§5.1) is a *commit proxy*. The head-field box (80 nm) spans ≈ 7.5 bits and
≈ 3.6 ns at 22 m/s, so an individual grain can still be re-orienting while
hot at the moment the field at its position has already reversed. "Where the
boundary is set" is itself a grain-scale dynamics question; the tanh-fit
detector (§1) measures where it *is*, which is the number that matters.

## 4. What a seed sweep adds — and what it cannot show

The noise chain is fully seedable: input attribute
**`sim:integrator-random-seed`** (`src/vio/match.cpp` →
`mtrandom::integration_seed`, default `2137082040`) seeds the `curand`
states (`initialize.cu` `init_rng` → `curand_init(seed, tid, 0, …)`) that
drive the stochastic √T field. This run did **not** set the attribute →
default seed → one draw.

**Protocol (secondary, on hold):** N ≈ 20–50 copies of this track write with
distinct seeds; identical `create:` geometry (Voronoi structure seed pinned
at 243831 — every seed sees the **same** grain geometry and the same
per-grain parameters; only the noise draw varies). The σ of transition
positions over seeds then isolates the **thermal-only component**.

Important consequence: because geometry and per-grain dispersion are *held
fixed* across seeds, the seed σ is a **lower bound on the physically
relevant jitter**, not the jitter itself. The headline measurement stays the
single-run PRBS std (§1); the seed sweep decomposes it afterwards. (The runs
would be reasonably cheap if the restart/checkpoint chain lets the expensive
`create:`/relax stages be shared — to be confirmed when the campaign is
planned; requires the owner's go-ahead, §7D.)

## 5. Freezing (decision) temperature: definitions, populations, open items

### 5.1 Definitions (from `reduce.py`, current)

- **decision frame** of a grain: one frame after the last frame in which |m|
  was below the decision threshold (**0.05**) *in its final direction* — the
  grain's first sustained recovery into the final polarity.
- **heated**: min |m| dipped below **0.1**, and the grain was below the
  decision threshold at some point (and has magnetic atoms).
- **settled**: |final m_z| ≥ **0.3**.
- **T_dec**: the laser temperature at the grain's (x, y) at its decision
  frame — the analytic profile evaluated at the grain centre (a zero-size
  sample for a ≈6 nm grain; negligible against the other terms, stated
  anyway).
- **T_freeze** (manifest key currently named **`Tc`** — rename pending;
  `Tc` reads as Curie temperature and this quantity is not one): median
  T_dec of the heated & settled & T_dec > 320 K population. Inferred, or
  given via `--tc`.

### 5.2 Two medians of nearly the same quantity — and which one this note uses

| key | value | population |
|---|---|---|
| `Tc` (broad) | **573.4 K** | heated & settled & T_dec > 320 K, **all tracks** (n = **818**) |
| `freeze_t` panel | **577.0 K** | same, **plus on-track** \|y − y_track\| ≤ TW/2 (n = **432**) |

The 3.6 K offset is entirely the on-track filter: **386 off-track but
heated & settled grains** (cross-track wings of the laser, cooler) pull the
broad median down. **Decision for this note and all further work: use the
on-track population (n = 432) throughout** — it is the write population; the
off-track grains are wings the head field/laser may barely address. All
numbers below (spread, lag, |dT/dx|, margin, figures) use the 432-grain
population.

- Spread of T_dec (n = 432): **σ = 17.0 K**, IQR 567.9–584.4 K, min 469.9 K,
  max 598.3 K.
- **The 17 K spread is currently *unattributed*.** The v1 claim that it is
  "the laser footprint" had no support: for a moving spot, grains at every
  cross-track y pass through the same temperatures; y changes the *cooling
  rate*, which shifts the commit temperature only logarithmically — a
  second-order effect. The likelier dominant contributors, each a genuine
  jitter source, are: (a) per-grain variation (size/shape/atom count → local
  fields and noise averaging; Voronoi σ = 0.15, spacing 1 nm); (b) thermal
  fluctuation varying the commit *time*, i.e. where on the cooling edge a
  grain commits. **The test — de-trend T_dec against y and against grain
  volume; the residual is what belongs in the jitter budget — can be run on
  the current bundle with no re-reduce**: per-grain T_dec and dy are in
  `analysis.grains`; y and atom counts in `grains.y`, `grains.atoms`. The
  v1 number "17 K ≈ 1.5 nm of footprint" is retracted: dividing a
  cross-track spread by the along-track gradient produces a number with no
  meaning.
- **The 54 cold-tail error grains** (wrong polarity; T_dec down to 469.9 K,
  where P(correct) ≈ 0): the mechanism is **open** — v1's "the same physics
  jitter draws from" is retracted as an attribution. Candidates:
  (i) *incomplete heating / erasure* — the grain's temperature path, though
  it reached under the spot, never carried it into a soft / demagnetised
  region. Answering this needs the grain's actual temperature range versus
  its `T_Curie` (exchange-derived; value not yet calculated, §0, §7E);
  (ii) *late switching / erasure-after-write* — the field box
  spans ≈ 7 bits, so a grain's fate can be decided by a later bit's field;
  (iii) *thermal flip* at the cold tail. These 54 are the actual error
  population of this write; they must be attributed before any margin or
  jitter number is reported alongside them.
- The **2.9 σ margin**, stated honestly: (median T_dec − T_sw)/σ_t ≈
  **2.6–2.9** (with the 8.5 K LS vs 9.4 K MLE width, §6) is a Gaussian-*core*
  statement (P ≈ 0.998 at the median). It says nothing about the tail, and
  the tail is where **all 54 errors live**. v1's "robust write → 378/432
  correct" is therefore misleading as written; quote the core metric
  *alongside* the attributed error rate, not instead of it.

## 6. Fit quality of the switching response

Current: least-squares probit on the 432 intended on-track
(decision) grains (T_dec vs correct/incorrect) → **T_sw = 552.5 K,
σ_t = 8.5 K**. An MLE re-fit of the same data gives **T_sw ≈ 553.0 K,
σ_t ≈ 9.4 K**. v1 declared the 11 % width difference "statistically the same"
with **no confidence interval** — not defensible: with 54 failures
concentrated in the cold tail, σ_t is set by a handful of grains near the
threshold (the tail dominates the width), and least-squares on binned binary
data also depends on the bin choice.

**Target:** MLE + **bootstrap CI** on (T_sw, σ_t) as the primary fit; persist
per-grain (T_dec, correct) in the bundle so the *measured* binned
P(correct | T_dec) can be plotted against the fit; propagate the CI into any
K→nm conversion. σ_t keeps its role as **write-error sensitivity**, not a
"jitter sibling".

## 7. Plan, ordered by value — nothing implemented yet

- **A. Transition readback from this run's PRBS — the headline jitter (§1).**
  In `reduce`: per bit boundary, cross-track ⟨m_z(x)⟩ profile from the stored
  grain series → tanh/erf fit → detected x; intended x from the clock (§1);
  residual; preceding/following run-length context. Outputs: jitter std with
  the ±9 % statistical bar, the pattern-dependent component binned by run
  length, and a per-transition list. **Data already exists in the bundle**
  (grain series + head trajectory) — no re-simulation; reduce itself is
  re-runnable with resume. *To settle during implementation: the intended-x
  anchor convention (write-head position at write time vs bit-centre
  grid).*
- **B. T_dec spread decomposition (§5.2).** T_dec vs y and T_dec vs grain
  volume, de-trended; report the residual as the spread term that belongs in
  the jitter budget. **No re-reduce — everything needed is in the current
  manifest.**
- **C. MLE + bootstrap switching fit; per-grain (T_dec, correct) persisted
  (§6).**
- **D. Seed-sweep protocol (§4).** On hold — N long writes; needs the
  owner's go-ahead and the restart-chain cost check first.
- **E. T_Curie from the exchange energy.** Needs proper calculation; no time
  now (owner). Unblocks: the §0 caveats, the §5.2 cold-tail attribution, and
  real (T_peak − T_Curie) / (T_Curie − T_freeze) reporting.

## 8. Suggested readout (revised; supersedes v1's block)

```
track write, PRBS-7, 127 bits @ 10.7 nm, 22 m/s
  transitions in track (excl. turn-on)     :  64 (65 cyclic)
  jitter (detected − intended, over 64)    :  [A]   ±9 % stat. bar
    − pattern-dependent (run-length binned):  [A]
    − random component                     :  [A]
  (thermal-only via seeds = lower bound)   :  [D] — on hold

write core (on-track heated·settled, n = 432)
  median freezing T_dec                    :  577.0 K
   (T_peak − T_Curie: open — T_Curie not calculated)
  T_dec spread, de-trended residual        :  [B]   (raw 17.0 K, unattributed)
  P(correct|T_dec) fit, MLE ± CI           :  [C]   (T_sw ≈ 553 K, σ_t ≈ 9 K pending)
  core margin (median − T_sw)/σ_t          : ≈ 2.6–2.9 σ_t   (core only — not a robustness claim)
  error grains (cold tail)                 :  54 / 432 (12.5 %)   mechanism: open (§5.2)

write-error sensitivity scale (NOT a jitter)
  σ_t / |dT/dx| at the cold edge           :  ≈ 0.75 nm   [CI pending]
  2σ_t undecided band (16–84 % of P)       :  17 K ≈ 1.5 nm
```
