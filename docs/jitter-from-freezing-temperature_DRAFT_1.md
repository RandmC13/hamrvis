# Jitter from the freezing / switching temperature (1-track write)

*Working note for review. All numbers are from the live `write-window-bundle`
(`h3-hamr-chain/write-window`), reduced with the current `hamrvis reduce`.
Laser profile: `Tmin = 300 K`, `Tmax = 700 K`, `σx = σy = 21.233 nm`,
`Tc = 573.4 K`, head field 1.00 T, speed 22 m/s.*

## 1. The problem in one sentence

We want a **jitter** value — the repeat-to-repeat spread of a write
transition's position. This is an **atomistic LLG** simulation (`sim:integrator =
llg-heun`, `sim:program = hamr-simulation`): each atomic magnetic moment obeys
LLG. It **includes thermal noise** — the LLG-Heun integrator drives a per-atom
Gaussian random effective field, amplitude ∝ √T, redrawn during the run
(`src/cuda/thermal_fields.cu`, consumed by `llg_heun.cu`). So each trajectory
is **one realization of a stochastic ensemble**, not a deterministic run. Direct measurement of jitter — the std of
a transition's position over **repeated runs with different noise draws** —
is still not in this bundle: it needs repeated writes of the same track and we
have one trajectory only. What a single run *can* give is an independent
estimate of the same quantity from the **temperature at which each grain
commits its final magnetisation direction** (its freezing / decision
temperature), because it is precisely thermal noise that makes the coin-flip
decisions from one run to the next.

## 2. What the data actually contains: two different observables, not two estimates of one curve

The reduce stores the per-grain decision temperatures for the on-track, heated,
settled population (n = 432). From that we get **two distinct σ's** that answer
**two different questions**. They are not two measurements of the same thing.

| quantity | value | what it actually is | domain |
|---|---|---|---|
| decision-T **median** | **577.0 K** | where the grains *actually freeze* (the reliable write core) | temperature |
| decision-T **σ (population)** | **17.0 K** | how far apart the freeze temperatures sit across the footprint (IQR 567.9–584.4 K; tail 469.9–598.3 K) | temperature → **spatial** |
| **T_sw** (50 % correct) | **552.5 K** | the switching **threshold** — the cold edge where the write turns marginal | temperature |
| **σ_t** (response width) | **8.5 K** | how fast correctness collapses per degree = the **outcome-critical** undecided width (16–84 % span) | temperature → **position** |

The switching response is the fitted

$$P(\text{correct}\mid T_f)=\Phi\!\left(\frac{T_f - T_{sw}}{\sigma_t}\right),$$

with `T_sw = 552.5 K`, `σ_t = 8.5 K` (least-squares; a likelihood MLE re-fit
gives 9.4 K — statistically the same).

## 3. Why T_sw sitting *below* the median decision-T population is not a contradiction

- **17 K is not an outcome uncertainty.** It is the fact that grains at
  different (x, y) follow different thermal histories, so the *set of decision
  temperatures* spans 560–594 K (IQR) with a cold tail down to ~470 K. It is a
  statement about the **laser footprint**, not about whether the write is sharp.
- **8.5 K is the sensitivity.** It is the width over which a grain's committed
  direction is genuinely temperature-marginal.
- The reliable core freezes at ~577 K where `P ≈ 0.998`. The 50/50 threshold is
  **colder**, at 552.5 K, by design — that is the cold edge of a robust write.
  The gap is the **write margin**:

$$\text{write margin} = \frac{T_{median}-T_{sw}}{\sigma_t}
   = \frac{577.0 - 552.5}{8.5} \approx 2.9\,\sigma_t.$$

  2.9 σ above the threshold → robust write → 378/432 intended grains correct.
  The 54 wrong ones live down in the cold tail (min `T_dec` ≈ 470 K,
  `P ≈ 0`).

**Net: the numbers agree. The confusion earlier came from wrapping the 17 K
*population* spread around the median and calling that a "band" — that made T_sw
look like it was "sticking out". The σ_t width is the correct reference around
T_sw.**

## 4. Which one is the jitter candidate? → σ_t, converted to position

Because the integrator carries the √T random field, **the same track write run
N times with different RNG draws gives N different transition positions** —
the std of those *is* the jitter we want, and it is what this model supports.
What we lack is N draws: the bundle holds exactly **one trajectory, one sample
of the ensemble**. So the literal σ of transition positions is **not in this
data** — for the reason stated in §1 (one write only), *not* because the
physics is deterministic.

The honest **1-track stand-in** is the width of the **undecided region**, i.e.
`σ_t`, converted to position with the laser's local slope `|dT/dx|`:

$$\delta x_{jitter}^{\,proxy} = \frac{\sigma_t}{|dT/dx|}.$$

From the manifest laser profile (`T(x)=Tmin+(Tmax-Tmin)\exp(-x^2/2\sigma_x^2)`,
centered at 0):

| T | x from centre | \|dT/dx\| |
|---|---|---|
| 552.5 K (T_sw) | 20.37 nm | 11.41 K/nm |
| 577.0 K (median) | 18.21 nm | 11.18 K/nm |
| IQR 567.9–584.4 K | 19.01–17.54 nm | ~11.2 K/nm |

The slope is essentially flat (~11.2–11.4 K/nm) across 550–585 K, so

$$\delta x_{jitter}^{\,proxy} \approx \frac{8.5}{11.4\ \text{K·nm}^{-1}}
   \approx \boxed{0.75\ \text{nm}}.$$

**Interpretation:** 0.75 nm is the width of the band where a grain's committed
direction is **coin-flip from run to run** (P(correct) between 16 % and 84 %).
That is exactly the region whose outcome changes when the noise is redrawn, so
for this write the repeat-run transition-position jitter is expected **of this
order**: the measured σ from repeated seeded runs should be ≈ 0.75 nm, and this
1-run number is its single-realization prediction rather than merely an upper
bound. The observed 54/432 (12.5 %) grain errors in this one run are the noise
acting on the cold-tail grains — the same physics that jitter draws from,
visible grain-by-grain.

The **17 K spread corresponds to ≈ 1.5 nm** of laser footprint — a perfectly
sharp write would still have it. It says nothing about transition wander and
should **not** be mixed into the jitter story (report separately as "write
extent" if at all).

## 4.5 Getting the measured jitter (what is missing)

The RNG chain is fully controllable: the input attribute **`sim:integrator-random-seed`**
(`src/vio/match.cpp` → `mtrandom::integration_seed`, default `2137082040`) seeds the
`curand` states (`initialize.cu` `init_rng` → `curand_init(seed, tid, 0, …)`) that
drive the stochastic √T field in `thermal_fields.cu`. This run did **not** set
the attribute, so it is one draw at the default seed. The measured-jitter campaign
is therefore:

1. N copies of this track write with `sim:integrator-random-seed = s_i` (N ≈ 20–50,
   distinct s_i).
2. Same laser trajectory, same `create:` structure (the Voronoi structure seed is
   already pinned at `243831`, so the film/grain geometry is identical across runs
   and only the noise draw differs).
3. Per seed, locate the transition position (e.g. the write head's x at the
   50/50 bit boundary, or the edge of the flipped-region centroid at the end
   state) → σ of those positions over the N seeds **is** the measured jitter.

This predicts ≈ 0.75 nm (§4). Whether it lands at, below, or above that (e.g.
via correlated flips near the edge) is answerable only from these runs, and they
are cheap relative to a fresh material study (the expensive `create:`/relax stages
would be reused if the restart/checkpoint chain allows).

## 5. Honest caveats

1. **0.75 nm is a predicted width, not a measured std-of-positions.** It is the
   single-trajectory *estimate* of the repeat-run jitter; the literal measured
   σ comes from repeating the same track write with different noise draws
   (different RNG seeds) — the stochastic term is already in the model, so
   only the repeated runs are missing. Whether the measured value lands at,
   below, or above 0.75 nm (e.g. via correlated flips near the transition edge)
   is answerable only from those runs.
2. **The response is a fit, not a stored measured curve.** `reduce` currently
   persists only the model fit (`t_sw`, `σ_t`), not the per-grain
   `(T_dec, correct)` pairs. So the measured `P(correct|T)` cannot currently be
   plotted — only the fit. A small change to `reduce` that persists per-grain
   `(T_dec, correct)` would let the measured (binned) response be drawn next to
   the fit, proving rather than assuming the curve.
3. `σ_t` from least-squares (8.5 K) vs. MLE (9.4 K) — essentially identical for
   this sample; neither changes the 0.75 nm proxy in any meaningful way.

## 6. Proposed reporting & figure (pending sign-off)

- **Report one jitter value:** **≈ 0.75 nm** (1-track write-margin width, bounds
  transition jitter), with **σ_t = 8.5 K** as its temperature-domain sibling.
- **Fix the Decision-positions figure** so it stops implying one distribution:
  the shaded region should be **±σ_t around the T_sw front** (the ~0.75 nm
  undecided band centered on the 50 % threshold), **not** the 17 K population
  spread centered on the median. This directly resolves "T_sw is outside the
  band" — T_sw becomes the *centre* and the band is *its* width.
- **Optionally** show **write margin ≈ 2.9 σ_t** as a robustness readout.

### Suggested final readout set

```
decided grains (on-track, heated, settled) : n = 432   378 correct (87.5 %)
median freezing T                            : 577.0 K    (write core)
switching threshold  T_sw (50 % correct)     : 552.5 K
response width        σ_t (16–84 % span)     : 8.5 K
write margin                            :      2.9 σ_t
jitter proxy (1-track bound)            :   0.75 nm   (σ_t / |dT/dx|)
laser footprint spread (write extent)   :  17 K  ≈ 1.5 nm   (not jitter)
```
