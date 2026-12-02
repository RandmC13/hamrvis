# MARS bundle: reuse the VAMPIRE pipeline and the viewer

Working note, created 2026-11-21. Supersedes the parallel-analysis approach in the
current `llb.py` (`_head_blocks` / `per_write`) and the viewer's `llbJitBlock` /
`drawLlbJit` branches. Read `docs/how-it-works.md` and `docs/decisions.md` first; this
note records how those already-built pieces apply to MARS data.

## Goal

`hamrvis reduce` on a MARS run directory writes a **standard bundle** — the same
manifest schema and bundle files as a VAMPIRE reduction. The analysis
(`reduce.write_analysis`, `jitter.analyse`) and the viewer then run **unchanged**:
no `type == "llb"` branches in the analysis or the viewer, no parallel plot code.

The fundamental data difference: **MARS is not atomistic.** A grain (a cell with a
uniform spin) is the magnetic unit; there is no atom lattice inside a grain and no
per-grain atom count. Everything else about the bundle shape follows from that.

## Why the current approach is wrong (root cause)

`llb.py` built a second implementation of the head model, the write analysis and the
plots instead of fitting the MARS data into the existing pipeline:

- a parallel head model (`_head_blocks`: decisions, T_f, jitter, erasure; sign-median
  boundary detector; |dy| erasure bins) instead of `write_analysis` + `jitter.analyse`;
- a parallel viewer path (`llbJitBlock` / `drawLlbJit`) with erasure on the wrong
  axes (|dy| on x, share on y) because the data it fed was not the standard structure;
- the "transition shape across the track" and "how each transition is found" plots are
  absent because the standard result's `curvature` and `profiles` were never produced.

The fix is structural, not incremental: make the MARS bundle *look like* a VAMPIRE
bundle to the analysis and the viewer.

## Key finding: MARS records what VAMPIRE computes

VAMPIRE never records where its head was, what field it applied or what temperature it
produced, so the `vampire.Hamr` model *reconstructs* them from the input file with
parametric formulas (1 nm step march, step-timed field trapezoid, a 2-D Gaussian).

MARS writes all three out, one row/frame per `sim:output-spins-time` (0.02 ns for the
current runs; **frame n aligns with trajectory row n** — `HAMR.cpp` enforces it):

- `writer_trajectory.dat`: `time, writer_x, writer_y, laser_center_x, laser_center_y,
  field_center_x, field_center_y, track, bit_id, bit_value, field_x, field_y, field_z`
  (one row per frame; `src/Simulations/HAMR.cpp`).
- `GranularMedia_HAMR_<k>.TinyElements` (per frame, `exportTinyElements`,
  `src/GranularMedia/GranularMedia.cpp:877`): per grain `m` (unit vector),
  `Temperature`, `H_appl` (vector, T). The file stores "dynamic fields only" for the
  frame; every grain appears each frame.
- static geometry from `GranularMedia_HAMR.Cells` / `.Elements` (grain polygon,
  position, anchor m), `input.cfg` (structural parameters), `writer_trajectory` check.

So the three "VAMPIRE functions" are not replaced by new physics; they become
**recorded-array lookups indexed by frame**, which is *simpler* than the VAMPIRE
reconstruction:

| the interface the shared code calls | VAMPIRE `Hamr` computes | MARS `MarsHead` looks up |
|---|---|---|
| `head(steps)` → laser x, y, on | 1 nm/step march, `nt` steps/track | `traj[step].laser_x/y`; on = field ≠ 0 |
| `field(per grain, steps)` → B | step-timed trapezoid × bit | recorded `H_appl` per grain, frame (or its compact form, below) |
| `temperature(grain, steps)` → T | 2-D Gaussian at the head | recorded `Temperature` per grain, frame |
| `in_field_box(x, y, steps)` | analytic box at the head | from the recorded field/box at that frame |
| `track_of(y)`, `track_y(t)`, `freeze_lag`, `curved_lag` (isotherm shape, σ) | geometry/parameter formulas | **same** — pure geometry on the same parameters |
| `laser track for a step` (inside `jitter.laser_progress`): `(steps − eq − 1) // nt` | **VAMPIRE timing assumption** | **recorded**: the trajectory's `track` column |

The temperature *shape* is the same kind of model (MARS `HAMRLaser.getSpatialTemp` =
`Tenv + baseT·exp(−dx²/2σx² − dy²/2σy²)`, σ from `spot-fwhm-x/y` with
σ = FWHM/√(8 ln 2), `src/Classes/HAMRLaser.cpp`), so `sigma_x`/`sigma_y` are genuine
model parameters for `curved_lag` and `clear_distance`; only the *time* behaviour is
recorded. Same for the field: within a step the spatial shape is analytic (a rectangle
with edge-width ramps, `writer:rect-*`, `edge-width`, NPS offset, `skew`,
`src/Classes/HdcSpatial.cpp`, `Writer.cpp`); the magnitude per step is recorded
(`writer_trajectory` field column / `H_appl`).

## The interface contract (what the shared code actually uses)

`jitter.analyse` builds its `model` from the manifest's `e["hamr"]` dict
(`jitter.py:~113`: `model = head_model(e); model.__dict__.update(params)`). The
`MarsHead` below has to serve every call the existing code makes on it:

Attributes (the standard `hamr` dict, same keys as `vampire.Hamr.params()`):
`dt, eq, Tmin, Tmax, Hmin, Hmax, Hpeak, field_uz, rise, fall, Lx, Ly, Lz, v, BL, TW,
pad, NPS, fwhm_x, fwhm_y, box_x, box_y, sigma_x, sigma_y, step_nm, nb, ne, nt,
bits_per_track, written, n_tracks, laser_steps, sequence`.

Methods / calls from the shared code (call sites):

- `model.head(steps)` — `jitter.laser_progress` (jitter.py:562)
- `model.nt`, `model.eq` — `jitter.laser_progress` (563–564); for MARS the track
  division is **not** `(steps−eq−1)//nt` (per-track step counts differ, plus seek
  phases) → generalize to `model.laser_tracks(steps)` (Hamr: the division; MarsHead:
  the recorded `track` column)
- `model.sigma_x` — `jitter.clear_distance` (571), `thermal_model` (144), `fit_measured_lag`
- `model.Tmin`, `model.Tmax` — `thermal_model`, `fit_measured_lag` (549–551)
- `model.head` position in `reduce.write_analysis`: `h.field(steps) × h.field_uz`,
  `h.in_field_box(...)`, `h.temperature(gx, gy, steps[dec])` for T_dec and peak T
- `model.track_of(y)`, `model.track_y(t)`, `model.TW` — `on_track_mask` (reduce.py),
  `jitter.erasure` (610, 615)
- `model.bits_per_track`, `model.sequence`, `model.field_uz`, `model.BL` —
  `intended_transitions` (340–341, 359), `intended_bit` (reduce.py)
- `curved_lag(model, lag, dy)` (reduce.py) — uses only `sigma_x/sigma_y` — as is
- `model.freeze_lag(tf)` — isotherm of T_f; same formula (Gaussian), as is
- `model.Lx` — transition window bounds (387, 412)
- `jitter.track_profile` — uses `grain_map` / `map_info` (215–216) → **grain-based
  variant needed** (below)

## Functions to add (MARS side)

### 1. Parsers — already in `llb.py`, keep them

`input.cfg` (structural parameters + `storage:data-sequence`, `sim:output-spins-time`),
`writer_trajectory.dat`, `GranularMedia_HAMR.Cells`/`.Elements` (grain x, y, polygon,
anchor m), `…TinyElements_<k>` (per-frame m, T, H_appl). Today these feed the
non-standard analysis; they will feed the standard bundle files instead. The format
readers are sound; reuse them.

### 2. `MarsHead` — the recorded head, same `HeadLike` interface

A class wrapping the recorded arrays + the structural parameters:

- `__dict__` carries the standard `hamr` attribute set (so `head_model` + `__dict__.update`
  keep working);
- `head(steps)`, `temperature(...)`, `field(...)`, `in_field_box(...)` are recorded
  lookups (above);
- `laser_tracks(steps)` = recorded `track` column;
- `track_of/track_y/freeze_lag` = the shared geometry formulas (from `input.cfg`:
  `storage:track-pitch` → TW + `storage:padding-y`, bit length from BPI — same
  definitions VAMPIRE uses, so numbers stay comparable).

Where `head_model(e)` lives: `jitter.py` constructs the model from the manifest. The
change is a dispatch there: if the run entry carries the recorded arrays
(`llb` block with `traj.f32` + grain T/H), build `MarsHead` over them (loaded from the
bundle files); otherwise build the parametric `Hamr`. No other call site changes.

### 3. `track_profile_grains` — the grain-based cross-track profile

`jitter.track_profile` builds the per-column mean m_z from the **atom** pixel grid
(`grain_map.i16`: pixel → atom → grain). MARS has no atoms. New function:
bin the per-grain m_z by the grain's x within the track's dy band, per column;
columns without a grain are NaN. Signature mirrors `track_profile`:
`(grain_x, grain_y, grain_mz, track, pitch, dy_lo=None, dy_hi=None)`. Feeds transition
detection, curvature and the `result.profiles` (the "how each transition is found"
plot). `jitter()` / `curvature()` call it instead of `track_profile` when the bundle
has no `grain_map` (branch on the bundle, not on the source).

### 4. Recorded field storage (decision: full vs compact)

`H_appl` per grain per frame is in every TinyElements file. Options:

- **full**: `grain_H.f32 [frames, grains, 3]` (≈ 110 MB at 1978×4613). Simplest;
  `MarsHead.field / in_field_box` are pure lookups.
- **compact**: `field_steps.f32 [steps, 4]` = (laser x, y, magnitude) + keep the
  rectangle shape analytic (width/height/edge-width/NPS/skew from `input.cfg`). The
  spatial shape is parametric in MARS anyway, so this is exactly what MARS computes
  per grain, and is ≪ 1 MB.

Prefer **compact** — it mirrors MARS's own computation (recorded magnitudes ×
analytic rectangle), is one order of magnitude smaller, and keeps `in_field_box`
cheap. `H_appl` is never shown per grain in the viewer; `B_dec` in the grain history
is recomputed the same way in both sources.

(Grain T is already stored per frame per grain as `grain_T.f32`; keep it — it is the
recorded check on the temperature shape and the input to the standard analysis's T_dec/peak T.)

### 5. Bundle entry (standard shape)

Same as today's non-standard entry **plus**:

- `e["hamr"]` — the standard dict (already built, keep);
- `e["head_check"]` — analog of VAMPIRE's `h.check`: input.cfg `sequence` vs the
  trajectory's `bit_value` (llb already computes `sequence_check`), BL/TW vs the
  recorded per-bit / per-track travel;
- the `llb` block shrinks to the provenance/recorded data: `traj.f32`, grain T/H
  files, bits (structural; used for `intended` cross-checks), media name;
- `type` stays `"llb"` (honest provenance) but every analysis/viewer consumer must
  branch on **presence of standard fields**, never on `type`.

## Functions to delete

- `llb._head_blocks` — the parallel global + per-write analysis: decisions, T_f,
  per-write jitter (sign-median boundary detector), |dy| erasure bins, `per_write`,
  `llb["writes"]`, the `phys_track` fields;
- `e["per_write"]` and the viewer's **write selector** (`All` / `Track N`): a
  full MARS run writes all tracks in one run, which is exactly what a VAMPIRE
  multi-track run is, so the standard **run-wide** analysis is the correct reuse.
  (The selector was a workaround for the partial Run_001 extract, where only the
  centre track was swept. Partial runs are served by the standard `reach` /
  `written_up_to` mechanism (`jitter.analyse` leaves out transitions the laser had
  not passed by the end) — check it covers this case.)
- Viewer: `llbJitBlock`, `drawLlbJit`, the `per_write` view loop in `loadStage`, the
  `writeview` selector UI, the `physTrack` helper (all of these exist only because of
  the parallel analysis); keep everything else.
- Then `e.jitter` is the standard structure, so `drawAnalysis` takes the existing
  branch (`e.jitter.summary` → `jitterBlock` + `drawJitter` + `drawJitterFit`):
  residual chart (share nothing with the removed code), **erasure across the track
  (signed dy, share on x, y − track centre on y, the track band shaded, ±TW/2 and
  ±3TW/2 edges — same as VAMPIRE)**, **transition shape across the track**
  (`curvature`), **how each transition is found** (`profiles` + erf/centroid detail).

## File map for the implementation

| file | change |
|---|---|
| `hamrvis/llb.py` | keep parsers; drop `_head_blocks`; `_reduce_run` writes the standard entry (standard `hamr`, `head_check`, `grains.i16/f32`, `grain_lead.f64`, `grain_T.f32`, compact field file, `llb` provenance block); call `_red.jitter_stage(out, manifest, …)` at the end of `reduce` |
| `hamrvis/jitter.py` | `head_model(e)` dispatch (MarsHead vs Hamr); new `MarsHead` (or `hamrvis/llb_head.py`); `laser_progress` → `model.laser_tracks(steps)`; `track_profile` grain-based variant + branch; everything else the same code |
| `hamrvis/reduce.py` | `write_analysis` unchanged (it only uses `h.*`); verify `on_track_mask`/`intended_bit` work on MarsHead (pure geometry — expected) |
| `hamrvis/viewer/app.js` | delete the llb analysis/viewer branches listed above; no new plots |
| `hamrvis/__main__.py` | `reduce` on a MARS dir → `llb.reduce`; confirm the jitter stage runs (it does via the call added in `llb.reduce`) |

## Checks before trusting the numbers (acceptance, Run_001 — full run)

Run these before considering the port done (Run_001 is now the full 3-track run, see
below):

1. **Frame/row alignment**: frame k time == `k·dt` == trajectory row k time (MARS
   guarantees row n ↔ frame n); `grain_lead.f64` column 0 is that time.
2. **Structural**: `input.cfg` `sequence` vs trajectory `bit_value` (existing
   `sequence_check`, 0 mismatches expected); per-bit travel `v·(BL/v)` = BL vs the
   recorded writer x motion; track centre y vs `storage:track-pitch` + `padding-y`;
   writer speed 22 m/s vs Δx/Δt of the trajectory.
3. **Temperature shape**: recorded per-grain `T` vs the Gaussian reconstructed from
   `spot-fwhm-x/y`, `Tmin = env`, `Tmax` peak and the recorded laser positions
   (max |ΔT| over heated grains; also `T_f` ≈ 690 K as today's number — the freezing
   population comes from recorded T_dec, so it should reproduce almost exactly).
4. **Field**: recorded `H_appl` (or compact reconstruction) magnitude/position vs
   `input.cfg` `writer:rect-*`, `nps`, field amplitude and sign; `B_dec` signs agree
   with the bits.
5. **End-to-end**: `write_analysis` + `jitter.analyse` on the full run give a T_f
   ≈ 690 K per track (today's non-standard centre-track number: 690 K from 498
   grains; the T_dec-based estimate should reproduce almost exactly since it uses
   the same recorded temperatures), freeze lag ≈ 6 nm and ≈ 3 × 56 ≈ 168
   transitions across the three tracks. The detector changes (standard centroid/erf
   on the grain-based profile, not the sign-median boundary), so transition
   *positions/jitter* will move a little; T_f, lag and erasure should be close.
   Side-track erasure is run-wide in the standard analysis (each grain compared
   with itself before and after the run), so the damage each later write does to
   its neighbours shows up as the adjacent-track bins around every track centre
   — the partial run could not test this at all; the full run can.
6. **Viewer**: the bundle opens in the *generic* viewer with zero llb branches active
   (film, space-time, head overlay, bits lane, write analysis with the standard
   jitter/erasure/curvature/transition-shape plots).

### Results (Run_001 full 3-track run, runs of 2026-11-21)

1. **Frame/row alignment: PASS.** 13670 trajectory rows ↔ 13670 `TinyElements`
   files; frame indices contiguous `0..13669`; `dt` exactly 0.020 ns, uniform.
2. **Structural: PASS** (one nuance).
   - Writer speed exactly 0.44 nm/frame → 22 nm/ns → **22 m/s**. Frames are
     continuous 50-ps steps, not bit-hopped.
   - Bit duration = BL/v/dt = **35 frames/bit** (min 34; max 80 only for
     approach/margin rows).
   - Track centres `writer_y = laser_center_y = field_center_y` =
     17.025 / 38.827 / 60.630 nm; spacing **21.8026 nm = TW exactly**.
   - `field_center_x = writer_x − 35 nm` exactly (= `writer:nps`).
   - Per-track row windows: track 1 = rows `0..4555` (4556 frames — log says
     "4556… frames delivered"), track 0 = `4556..9112`, track 2 =
     `9113..13669`.
   - `bit_id`/`bit_value` reset per track; sequence position =
     `track_id × 127 + bit_id`, with `track_id` from the row window (or
     `argmin |writer_y − track_centre|`). `storage:data-sequence` is
     **track-ID-major** (0, 1, 2); the log lists sequences in write order
     (1, 0, 2). Keep these two orderings straight.
   - Nuance: approach rows (before the first field switch of a track) carry
     `bit_value` = 0 with field ≈ 0 even when the first bit is '1' (e.g. track
     1, seq[127] = '1'). The identity mapping holds exactly on field-stable
     rows (|H| = 1.0); the "0 mismatches" expectation applies to those rows.
3. **Temperature: PASS** (an earlier "OPEN" reading was a parser bug — see
   Probes & tooling notes; the value slice chopped 2 leading digits).
   - Per-grain `TinyElements Temperature` is in **Kelvin**: far-from-laser
     grains read **300.000 exactly** (= ambient; log: "baseline (min) = 300
     K"), peak ≈ **748–750** (= `writer:peak-temperature 750` in input.cfg;
     log: "spot-center peak (max) = 750 K").
   - The profile is the **instantaneous 2-D laser Gaussian, exactly**: pooled
     over ~150 frames (thousands of grains), the fit to
     `T = 300 + 450·exp(−(Δx²+Δy²)/(2σ²))` centred on the recorded laser
     centre of the same frame gives **σx = 17.00 nm, σy = 17.00 nm**
     (FWHM 40.0 nm = `spot-fwhm-x/y`), peak ΔT = 448 ≈ 450, rms residual
     **0.6 / 1.1 K** (x / y). No x-shift, no lag offset.
   - `input.cfg` does carry `writer:cooling-time = 1 ns` (and
     `writer:ambient-cooling-time`, `cool-until-ambient`) — but the recorded
     per-grain T clearly does **not** include that lag: measured σx = σy =
     16.99 and peak 448 K match the instantaneous model, while a 1-ns lag at
     22 m/s would give σx = 27.8 nm and peak 275 K. The exported `T` is the
     laser profile, not a cooled grain state. → the bundle's temperature
     model is the plain VAMPIRE-style Gaussian (σ = 16.99, peak 750, ambient
     300) and no lag correction is needed anywhere.
   - Nuance: the *per-frame* on-track peak ΔT reads ≈ 443–449 K (T ≈
     743–749 K) rather than exactly 448, only because the nearest grain to
     the laser centre is usually offset 1–5 nm in x (grains form chains
     along the track); pooled bins at |Δx| < 0.8 nm read 448 K.
4. **Field: PASS exactly.**
   - Recorded per-grain `H_appl` = `sgn × 1.0 × rect(100×100 about field
     centre, sharp edge) × unit-vector` (0.643, 0, 0.7660) to 4 d.p. inside
     the box, 0 outside; `field_y` ≡ 0.
   - Writer trajectory `field_*` columns are the **un-modulated base field**:
     ±1.0 × u. **Bit 1 → −u (field_z < 0), bit 0 → +u** (MARS source:
     "+WriteAmp for bit 0, −WriteAmp for bit 1") → `field_uz = −1`, polarity
     flips on bit 1.
   - 100 ps switch ramp = 5 frames; `bit_value` flips at ramp start; ramp
     rows carry |H| = 0.93–0.997.

### Probes & tooling notes

- **Probe parser bug (found 2026-11-21): the `Temperature:` value starts at
  character 13, not 15.** `ln[15:]` silently chopped two leading characters
  off every value: `300` → `0`, `748.8` → `8.8`, `749.98` → `9.98…` — which
  was read as "T ≈ 0 far from the laser, ~10 at peak, not Kelvin" and drove
  the whole "T units open / 45 K per unit / σx ≈ 27 nm cooling lag" line of
  reasoning, plus false σx/σy numbers. All those results are void; the
  corrected parse (above) shows T in Kelvin, exact instantaneous Gaussian.
  Use `ln[13:]`. Never slice fixed offsets without printing a raw line to
  verify.
- **numpy 2.2.6: 3-argument `np.hypot` is broken** (returns garbage for arrays
  — observed max |u| read as 0.6429 instead of 1.0; `TypeError` for scalars).
  Use `np.sqrt((arr**2).sum(axis=…))` for 3-component magnitudes. This
  silently corrupted the first magnitude checks; all magnitudes since use
  the sqrt-of-squares form.
- Grain count: **4613 grains, IDs 0..4612** (log: "Generated 4613 grains and
  4613 macrospins"). `.Cells`, `.Elements` and every `TinyElements` frame all
  list exactly those 4613 IDs, every one with a `Pos`. (An earlier probe
  miscounted 4614 and a "grain 4613 with no `Pos`" — void; the files are
  clean, no missing-position tolerance is needed.)
- Sequence↔`bit_value` comparisons need both sides as **int arrays** (Python
  `'0'/'1'` string arrays compare all-False against ints silently).
- Grain film x ≈ 0.3–2000 nm, y ≈ 1.9–77.3 nm; per-frame grain table always
  has all 4613 IDs present.

## Resolved questions (answers from the MARS author, 2026-11-21)

- **`written_up_to` / `reach`**: derive it from the frames. The recorded
  writer/laser positions (per frame) say how far a track's sweep had actually
  progressed by the last frame; that is what `jitter.analyse` uses to leave out
  unwritten transitions (the same mechanism as a partially-written VAMPIRE track).
- **Field direction**: set at the start of the simulation and held constant
  throughout; only the polarity changes (between bits/tracks). One fixed field
  direction per run; `field_uz` derives once from the recorded signs against the
  input sequence (as today's llb does).
- **`m` in LLB/TinyElements is NOT a unit vector.** The vector magnitude is the
  magnetisation: MARS writes `(mx, my, mz)` carrying magnitude |m|. The bundle
  convention stores the **unit direction** in columns 0–2 and the **magnitude**
  in column 3 (VAMPIRE exports mx, my, mz and |m|; the shared analysis reads the
  z magnetisation as col2 × col3 and thresholds on |m| / min |m|). So the MARS
  parser must store `(m/|m|, |m|)` — `(0,0,0,0)` when |m| = 0. This is mandatory,
  not cosmetic: the current non-standard LLB bundle stores the raw components +
  |m|, which would make `mz_at` return mz·|m| (double-scaled).
- **Grain film rendering (MARS)**: do not over-pixelate the grains (a grain is
  one shape, not a field of tiny pixels), but the plotting method must be cheap —
  no per-frame work over per-grain vector polygons, or the interface will lag.
  Drawing the exact cell polygon for every grain every frame is too slow; the film
  view needs a cheap representation (e.g. rasterised grain shapes drawn once into
  an offscreen layer, recoloured per state).
- **(verified 2026-11-22)** Per-grain `H_appl` in `TinyElements` is the
  **spatially rect-modulated** writer field (100×100 box about the moving
  field centre, sharp `edge-width` 0), not the base ±1 field — the writer
  trajectory `field_*` columns carry only the un-modulated base field; do not
  use them as the grain field.
- **(verified 2026-11-22, correcting the voided reading from the same date)**
  `TinyElements
  Temperature` is plain **Kelvin** (ambient exactly 300, peak 748–750);
  the "scaled form peaking at ~10" reading was the slice-2 bug above. The
  recorded T is the **instantaneous** laser Gaussian (σx = σy = 16.99 nm,
  peak Δ450 K), even though `input.cfg` carries `writer:cooling-time = 1
  ns` — the cooling time is not applied to the exported per-grain T. The
  bundle's `grain_T.f32` is therefore directly comparable to the VAMPIRE
  Gaussian model, and `Tf` / isotherm / clearance formulas need no lag
  correction.
- **(corrected)** Grain `ID` 4613 **does not exist**: the run has 4613 grains
  (IDs 0..4612) — log: "Generated 4613 grains and 4613 macrospins"; `.Cells`
  has 4613 `Pos` lines, `.Elements` 4613 rows, and every `TinyElements`
  frame lists exactly those 4613 IDs. The earlier "grain 4613 has no `Pos`"
  note was a miscounted probe — no special handling is needed.
- **(verified 2026-11-22)** Grain `m` magnitudes confirm the non-unit-vector
  rule above: ‖m‖ ≈ 0.01–0.85, mean ≈ 0.81, never near 1.0 on Run_001.

## Full run on hand (Run_001, updated 2026-11-21)

- `writer_trajectory.dat`: 13670 rows, t 0.07 → 273.45 ns, dt = 0.020 ns exactly
  (one row per `sim:output-spins-time` frame).
- Three sweeps, write order 1 → 0 → 2 (as `storage:write-order`): track 1
  t 1.0–89.9 ns, track 0 92.1–181.0 ns, track 2 183.2–272.1 ns; ~4446 field-on
  rows each, writer y 38.83 / 17.03 / 60.63 nm, x ≈ 7 → 1963 nm per track.
- `GranularMedia_HAMR_<k>.TinyElements`: 13670 frames, one per trajectory row —
  frame n ↔ trajectory row n (the alignment `HAMR.cpp` enforces), ~0.47 MB each.

## Implementation results (port completed)

The port follows the file map above. Notes on the choices it made and the numbers
that came out of the full Run_001 reduce.

### Film coordinates and bit origin (verified against the MARS source, 2026-11-22)

**Film frame = the run's SystemMin frame. MARS's bit `b` occupies the film cell
`[P + b·BL, P + (b+1)·BL)` with `P = storage:padding-x` (the whole padding) and
`BL = 25400/storage:bits-per-inch`** — computable from SystemMin, `padding-x` and
BPI alone. Verified in the code (\`C:\Users\946545\Code\mars\MARS\`):

- \`Simulations/HAMR.cpp:69\`: \`StorageMedia.setSystemOffset(sysMin[0], sysMin[1])\` where
  \`sysMin = MagSystem.getSystemMin()\` — the \`.Self\`'s \`_SystemMin\` (Run_001: −3.20542, −3.87649
  in raw coordinates; 0, 0 in the film frame).
- \`Classes/StorageInfo.cpp:407-411\`: *"Padding is a literal shift from the system boundary:
  the first bit starts Padding_X from System_offset_X (**not split on both sides**)"*; the bit
  functions place bit b's **center** at \`offset + Padding_X + (b + 0.5)·Bit_size_X\`, so bit b's
  left edge is \`offset + Padding_X + b·Bit_size_X\`. The constructor default is \`Padding_X(0.0)\`.
- \`Classes/StorageInfo.hpp:247\`: \`Bit_size_X = 25400/BPI\` and \`StorageInfo.cpp:77\`:
  \`Bit_size_Y = 25400/TPI\` — the same 25400/inch convention hamrvis uses for VAMPIRE.
- \`Simulations/HAMR.cpp:313\`: the writer is driven toward the value of
  \`findBitAtFast(writer_pos)\`, so the field first turns on when the writer **enters** bit 0's
  cell (\"outside any bit region (e.g., in padding): head off\"). Measured turn-ons on Run_001
  (10.24 / 10.29 / 10.34 film nm, median 10.2745) sit within one 0.44 nm row step of the MARS
  start at \`SystemMin + padding-x = 10.0\`.

The bundle therefore stores all coordinates in the raw \`writer_trajectory.dat\` / cells
frame (already shifted by SystemMin, so every film x, y is ≥ 0 — **no further rebase**). The
per-track bit origin is carried in the standard head model's \`hamr.bit_x0\` ([10.0, 10.0, 10.0]
on Run_001); \`reduce.bit_origin\` / \`intended_bit\` and the jitter intended positions subtract
it (VAMPIRE's \`bit_x0\` is 0, so the standard 0-based formulae are unchanged for VAMPIRE
bundles). The viewer reads \`p.bit_x0\` where it already uses the origin, so no viewer change.
\`head_check["bit origin"]\` records \`cfg_padding_x_nm\`, \`origin_nm\`, and the recorded
writer turn-on's offset from the origin (+0.2745 nm median, 0.2842 nm max spread on Run_001).

### Per write window (fresh 1.0.1 reduce of Run_001, 2026-11-22)

Run_001 is the run that motivated the per-window analysis: its write sweeps three tracks in three
contiguous windows, and its boundary grains are heated by more than one window. The 1.0.0 pooled bundle
stored one decision per grain and one T_f for all three writes (662.2 K over 2973 grains); the 1.0.1 reduce
computes one block per window. From the fresh `bundle_001`:

- **three windows** (the recorded `track` column): track 1 [0.08, 91.2) ns, track 0 [91.2, 182.34) ns,
  track 2 [182.34, 273.48) ns, 13,670 frames. `entry["analysis"]` is a list of three blocks; `entry["jitter"]`
  three aligned results; no run-level Tc keys.
- **T_f per window**: 658.8 K (1059 grains), 661.0 K (1060), 668.6 K (846) — each over the window's own
  on-track settled population; the pooled 662.2 K sat between them (it mixed the windows' populations).
- **freeze lag per window**: 11.43 / 11.28 / 10.73 nm (from the window's own T_f).
- **per-window score**: correct 961/1047, 959/1053, 767/841 heated grains inside the bit windows (a grain of
  another track gets intended 0 in a window, so it is not counted there).
- **jitter per window** (transitions of the window's own track): 3.859 ± 9 % (59 of 63 detected), 3.232 ± 10 %
  (56/64), 4.479 ± 10 % (52/63); measured lags 10.74 ± 0.39, 10.78 ± 0.28, 9.38 ± 1.37 nm. The pooled 1.0.0
  jitter (4.156 nm over all 160 kept transitions) was a mixture of these three populations.
- **boundary grain 2711** (CellID 2711, on track 2 near the track-1 boundary, (370.75, 53.85) nm): heated by
  the track-1 window (decides at 637.6 K, frame 879, step 883; full-field, but not on that window's band — no
  intended bit there) and by its own track-2 window (decides at 619.3 K, frame 9999, step 10003; ✓ intended
  +z, bit 24). Not heated by the track-0 window (`category unheated` there). The 1.0.0 bundle stored only the
  second decision.
- **per-window erasure**: the track-1 window (written first) has no ordered grains before it (0 ordered), so
  its erasure is n/a as expected for a write onto the randomised film; tracks 0 and 2 write over already
  ordered neighbours (1715 and 4436 grains ordered before the laser came): adjacent-track erased 0.090 / 0.078,
  on-track erased 0.927 / 0.909.

**Origin history (both superseded):** the first bundle anchored the grid on the recorded
writer turn-on (film 10.2745) — +0.2745 nm off from the true start, absorbed by the lag fit
(mean residual −0.050 nm); a second pass used \`storage:padding-x/2 = 5.0\` on a (wrong) reading
of the padding — 5.2745 nm off. This pass, after checking the MARS source (above), is the
full \`padding-x\` value.

### Compact field, recorded T (plan §4 decision, as written)

Per-grain `H_appl` is **not** stored (the viewer never plots per-grain H). The
bundle stores, per run:

- `grains.i16` — grain cell IDs;
- `grain_T.f32` — recorded per-frame T (n_frames × grains), ambient exactly 300 K,
  peak ≈ 750 K;
- `grain_lead.f64` — grain x, y, (m/|m|·|m|), time;
- `traj.f32` — the trajectory (below).

`MarsHead` (`hamrvis/llb_head.py`) serves the `HeadLike` interface with the
recorded arrays: `head(steps)` = (step time from `grain_lead.t`, laser x/y, on =
field_abs > 0); `field(x, y, steps)` / `temperature(x, y, steps)` = per-frame
lookups (field from the recorded box about the field centre, T the recorded
per-grain value); `in_field_box` from the recorded box; `laser_tracks(steps)` =
the recorded `track` column; `track_of` / `track_y` / `freeze_lag` = the shared
geometry. `jitter.head_model(e)` dispatches: a run entry with the `llb` block
→ `MarsHead`; otherwise the parametric `vampire.Hamr`.

### `traj.f32` columns (10)

`time, writer_x, writer_y, laser_center_x, laser_center_y, field_center_x,
field_center_y, track, field_abs, field_z` — x columns in the SystemMin film frame
(raw value − SystemMin; no further rebase), `time` in **s**, positions in nm, field in T.
The `bit_id` / `bit_value` trajectory columns are dropped here; the bits (structural
x0/x1/value per track, shifted by the per-track origin) are in `llb.bits`, and the write
`sequence` in `llb.sequence`.

### `LlbModel` in the viewer (`app.js`)

Rewritten to the 10-column layout above. `head().x` is the **laser centre** (the
film overlay draws the field box at `x − NPS`); `field(step) = field_z /
field_uz`; per-grain T / peak-T come from `grain_T.f32` / `grain_lead`. All the
llb-specific viewer branches were deleted — `llbJitBlock`, `drawLlbJit`, the
`per_write` view loop in `loadStage`, the `writeview` selector, the `physTrack`
helper — so a MARS bundle plots only on the standard VAMPIRE code paths
(`jitterBlock` + `drawJitter`, `drawJitterFit`, film / space-time / bits lanes,
erasure / curvature / profiles).

### End-to-end (acceptance #5), full 3-track Run_001

From `reduce` + the standard `write_analysis` + `jitter.analyse`:

Numbers below are from the corrected-origin bundle (bit grid `[P + b·BL, …)`
with \`P = padding-x = 10.0\`, **not** the superseded turn-on / `padding-x/2`
grids): T_f and the inferred lag are grid-invariant; the measured lag / jitter /
mean offset shift by the origin diff and now agree within the fit noise.

- **T_f = 662.2 K** (inferred, 2973 grains with a settled T_dec and on-track).
  The earlier non-standard centre-track number was 690 K from 498 grains
  (single track, different estimator) — the full-run standard T_dec estimate is
  662 K.
- **freeze lag (inferred) = 11.19 nm** = σx·√(2·ln((Tmax−Tmin)/(Tc−Tmin))) with
  σx 16.99, Tc 662 → 11.21, self-consistent.
- **measured lag = 9.85 ± 0.69 nm** (isotherm 680 ± 9 K), shorter than the
  freeze lag because it is fit on the hotter 680 K isotherm. (Turn-on-anchored
  grid: 9.56 ± 0.81; grid origin −0.2745 nm → measured lag +0.29, consistent.)
- Transitions: **190 detected, 160 kept** (centroid), 30 left out by
  reach / written-up-to. For 3 × 127 written bits the full count is ≈ 378 bit
  edges; the shortfall is the detector keeping only clear crossings plus the
  standard reach mechanism — reported here as measured, not forced to a target.
- **jitter = 4.156 nm** (±6 %), mean offset **−0.334 nm** (sub-row-step, consistent
  with the +0.2745 nm turn-on offset head-check). The turn-on-anchored grid's −0.050 nm
  mean was the grid error being absorbed by the fit, not a sign of correctness.
- thermal-model σT/|dT/dx| = 2.55 nm (33.1 K / 12.98 K/nm at the measured lag, 680 K);
  measured jitter is +63 % of it (turn-on-anchored: 2.61 nm, +50 %).
- side-track erasure: damaged share extends to **|dy| 9.06 nm** (edge
  10.90 nm = 3·TW/2); adjacent-track erased share 0.065 (overwritten 0.064);
  on-track erased 0.597 / overwritten 0.695 (n 3530).
- grain categories (4613): full-field 2907, unheated 1605, zero-field 49,
  reversal 38, undecided 14.

`head_check` also confirms: writer speed ≈ **22.0 m/s** (recorded, Δx/Δt after the
unit fix), peak T ≈ 750 K, field amplitude 1.0 T, field z unit vector (+0.7659),
NPS 35.0 nm, bit length 15.3939 (from `storage:bits-per-inch = 1650`; the fitted
turn-on slope agrees), track pitch 21.8026 nm, and `bit origin`
(cfg_padding_x_nm 10.0, origin_nm 10.0, writer_turnon_offset_nm +0.2745,
max_track_spread_nm 0.2842).

