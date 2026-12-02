# Plan: the write analysed per track write (MARS / VAMPIRE aligned)

Status: IMPLEMENTED in 1.2.0 (2026-11-23). Open item 1 closed (VAMPIRE multi-track writes carry the re-analyses);
the user wording settled "written earlier" (a track is written when the schedule says — earlier in the schedule,
not early). Working document: kept for the record.

## Directives (user, 2026-11-23)

- A **track write is its own contained data set** on which analysis runs. Three track writes → three data
  sets. The organisation applies **regardless of source** (MARS/LLB and VAMPIRE): one analysis path for both.
- A track written earlier is **re-analysed after each later adjacent-track write** (Run_001, order [t1, t0, t2]:
  the centre track t1 re-analysed after track 0's write and after track 2's write). A re-analysis is that
  track's **down-track magnetisation profile at the later frame — and nothing else**: the quick way to see
  the degradation of the profile due to the adjacent write. **No lag** (the lag comes from the write; a
  re-analysis makes no write measurement), no jitter, no transitions, and no T_dec / decision plot: no
  write to that track happens then.
- **No cross-read metric.** Whether a bit reads right or weak is only meaningful after the readback signal has
  passed through the channel code; a fixed threshold on raw magnetisation does not say that. The readback
  counts and the `weak` threshold are therefore out of the design (they exist only in bundles reduced by
  1.1.0 / 1.1.1 under the run's `sets`, and are dropped there too when a bundle is refreshed).
- The **measured lag is the right approach**: measure the transitions and set the lag from the measurement,
  not infer the lag (from the T_f isotherm). Apply it regardless of source; **the default lag is measured,
  everywhere** (`hamrvis reduce` and `hamrvis jitter`).
- The *"Spatial analysis by set"* viewer section is removed (eventually); its genuine content (the per-track
  profile and the re-analyses) moves into the per-track write window view.
- Per-track analysis uses **all grains**: on-track solid, off-track hollow — no concept of other tracks inside
  the per-track analysis. (The word "re-read" is retired; it is re-analysis of the track after an adjacent write.)

## Current state (1.1.1, in progress today)

- One **shared** per-write-window analysis for every source (since 1.0.1): one window per track sweep; each
  window keeps its own T_f, freeze lag, grain decisions (decision positions, solid / hollow by on-track),
  score, freezing distribution and per-window `hamrvis jitter` (transitions, curvature, side-track erasure,
  T_write). VAMPIRE and MARS bundles go through the same viewer section.
- New (1.1.1): the granular (MARS/LLB) per-window jitter runs on the **pixel mesh** (grain outlines
  rasterised at `--pixel`, default 0.5 nm; column = area-weighted m_z|m| at the window's last frame), and its
  lag is the **transition lag** — the search run at the track's own T_f lag, shifted by the mean of
  (detected − intended), re-measured there (`transition_lag`, `lag_source "transition"`). The same estimator
  and profile as the per-set analysis, so a track's window lag equals its set lag (Run_001: 8.74 / 8.85 /
  8.22 nm per track).
- Leftover to remove: the *Spatial analysis by set* section — run-level `sets`, `pixel {…, profile_file}`,
  `<run>/set_profiles.f32`, and the viewer's `drawSets` (set picker, own-set profile chart, and a T_dec scatter
  that duplicates the window's decision plot).
- Granular per-window lag = transition shift; VAMPIRE per-window `--lag measured` = isotherm fit over the
  dy-bands of the transition positions (`fit_measured_lag`). Both are "the lag set from the measured
  transitions"; both remain the source's measured estimator.

## Target model

One organisation for every source: **a track write is one contained analysis; a later adjacent write triggers a
re-analysis of the earlier track (its down-track magnetisation profile — the degradation, visible).**

### Per-window result (one per track write; VAMPIRE and MARS alike)

Existing fields unchanged (T_f, lag, transitions, summary, profiles, thermal_model, erasure, measured_lag,
…). New (no bit readback of any kind):

```
reanalyses        one block per later adjacent-track write (0 for the last-written / non-adjacent tracks):
  after           the track the laser then wrote
  frame           the end of that later sweep (the last trajectory row on it, read at the nearest
                  grain-series frame for MARS; the later window's last frame for VAMPIRE)
  profile         {x0, dx, m[]} — this track's down-track band-averaged magnetisation profile at `frame`
                  (MARS: the 0.5 nm pixel profile; VAMPIRE: the film grain-map profile at that frame)
```

A re-analysis carries nothing but the profile — no lag (the lag comes from the write, and a re-analysis
makes no write measurement: no transitions to locate), no jitter, no T_dec and no bit readback (whether a
bit reads is a property of the read chain past the channel code, not of the recorded magnetisation). Its
purpose is the visual comparison: the track's profile at the later frame against the own-write profile.

### Window lag

The default `--lag measured` gives, per window and per source, the lag set from the measured transitions:

- VAMPIRE: `fit_measured_lag` — the isotherm whose curved intended positions pass through the measured
  transition positions (band-weighted fit across dy; reports T_write and its error). Existing behaviour.
- MARS/LLB: the transition-lag shift on the pixel profile (the track's own T_f lag shifted by the mean
  offset; `lag_source "transition"`, `measured_lag` carrying the lag and the T_write it implies).
- An explicit numeric `--jitter-lag` / `--lag NM` is honoured for both (lag_source "--lag").

### Run level

- MARS/LLB: keep `pixel {x0, y0, nx, ny, pitch}` (documents the mesh the reads use; `weak` and
  `profile_file` go with the readback and the set profiles); `sets` and `set_profiles.f32` are **retired** —
  the own-write profile is the window's `profiles[0]` (already the pixel profile since 1.1.1), re-analysis
  profiles sit in their blocks.
- VAMPIRE: no new run-level keys; window profiles are the film grain-map profiles (existing `profiles`).

### Viewer

- Remove the *Spatial analysis by set* section (`drawSets` / `drawSetProfile` / `drawSetScatter`, `#sets`,
  the `d.setProf` load, the set picker in the toolbar).
- Per-window view (both sources):
  - *How each transition is found*: written bit cells (green + / red −) at the bottom of the track-profile
    chart, at the stored lag — MARS moves here from the set section; new for VAMPIRE. The chart already
    marks the intended / detected transitions and the selected transition's erf fit;
  - a **re-analysis** sub-block (windows that have any): a state selector
    (*own write · after track s wrote · after track s'+ wrote*); the down-track profile chart redrawn from
    the selected state's profile (own write = the window's own profile at the stored lag with its bit
    cells; a re-analysis = its stored later-frame profile, no stats and no cells of its own). It exists to
    be looked at: the shape of the profile after the adjacent write, compared with the own-write profile.
    The decision plot keeps showing the track's own write (a re-analysis has no decisions of its own).
- Legacy bundles (format 2, `sets` present, no window `readback`): the old set section still renders, as a
  fallback, until refreshed by `hamrvis jitter` (which then drops `sets` and the file). This is the
  "eventually" of the removal: no new bundle or refreshed bundle has the section.

### Defaults and CLI

- `hamrvis jitter --lag`: default **measured** (today: tf); help text updated.
- `hamrvis reduce --jitter-lag`: default already measured; unchanged.
- `--pixel` unchanged (ignored for VAMPIRE).

## Implementation steps

1. `hamrvis/jitter.py`
   - restructure `llb_sets` → `llb_reanalyses`: write the window `reanalyses` blocks and the run-level `pixel`
     geometry from the pixel profile; compute the re-analyses (one per (earlier-written track t, later
     adjacent sweep s), adjacent |Δy| ≤ 1.02·TW, sweep end = the last trajectory row on s at the nearest
     grain-series frame) as this track's pixel profile at that frame — nothing else (no lag, jitter,
     transitions or readback). It also clears a legacy `run["sets"]` and removes `<run>/set_profiles.f32`
     when rewriting the result, so a refreshed bundle carries only the new layout.
   - (Open item 1) the VAMPIRE equivalent of re-analyses: same blocks (profile only) from the grain-map
     profile at the later sweep-end frame, adjacency from `model.track_y`.
   - `add_arguments`: `--lag` default "measured"; `analyse` docstring and `report` updated (print each
     re-analysis per window: the later track, the frame and that the profile is stored; the transition-lag
     report line is already in place).
2. `hamrvis/reduce.py`
   - `jitter_stage`: call the restructured llb function; `FORMAT_VERSION` → 3 (the writer-side layout changed);
     docstring updated. The request-hash/resume logic is unaffected (FORMAT_VERSION is part of the request).
3. `hamrvis/export.py`
   - stop inlining `set_profiles.f32` (profiles now live in the manifest); `traj.f32` stays.
4. `hamrvis/viewer/app.js` + `index.html`
   - `HAMRVIS_VERSION` 1.2.0, `ANALYSIS_MODEL` "1.2.0" (so pre-1.2.0 bundles show the "reduced before the
     current analysis model: reduce again / run hamrvis jitter" notice, which brings them to the new layout).
   - remove `drawSets` family + `#sets` + the `setProf`/`setProfiles` load; update every redraw call site
     that calls `drawSets`.
   - window view: bit cells on `jit-prof`; the re-analysis sub-block with state selector (profile only, no
     stats); legacy fallback (render the old section when `e.sets` exists and the window has no `reanalyses`).
   - `REC.*` keys for the viewer tests updated accordingly.
5. Tests
   - `tests/test_llb_two_track.py`: set assertions → the new structure (a `reanalyses` block per later
     adjacent write carrying `{after, frame, profile}`, window profile at the pixel pitch,
     `lag_source "transition"`).
   - `tests/test_hamrvis.py`: single-track VAMPIRE bundles are untouched (a re-analysis exists only where a
     track is written earlier AND a later adjacent track write exists — single-track writes have none, and no
     field is added to the per-window result), so byte-identical / exact-manifest tests pass unchanged;
     version tests at 1.2.0 (app.js + CITATION.cff).
   - viewer JS tests (node/Playwright, skipped locally): `REC`/DOM expectations updated.
   - Fidelity suite: untouched (the independent reader checks the raw files against the bundle's records).
6. Real bundle (safe path — **never** a destructive re-reduce of a valuable bundle):
   `hamrvis jitter C:\Users\946545\Data\hamrvis\bundle_001` (default lag = measured after step 1) → windows
   gain `reanalyses` (track 1: after 0 → frame 9112; after 2 → frame 13669), `sets` dropped,
   `set_profiles.f32` removed. Backup of the manifest first. Expected numbers: the window lags 8.7415 /
   8.8483 / 8.2180 nm; the two re-analysis profiles equal the pixel profiles today stored at the
   corresponding rows of `set_profiles.f32` (the profile is unchanged by dropping the lag/jitter/readback
   that rode with it).
7. Docs
   - CHANGELOG: 1.2.0 (the reorganisation; the measured-lag default for `hamrvis jitter`; the removed section).
   - user-guide: per-track write organisation, the re-analyses in the window view, the measured-lag
     default, the `--pixel` row; the *Spatial analysis by set* section retires.
   - how-it-works: the per-set section is rewritten as **the per-track write + its re-analyses** (both
     sources); the jitter section's granular note carries the source-specific measured-lag estimators.
   - decisions.md: measured lag for every source; per-track-write organisation; re-analysis of an
     earlier-written adjacent track (the down-track profile at the later frame only — the lag is the
     write's, and what a later write can do to a track is visible in its magnetisation; no decisions happen
     then).
   - CITATION.cff 1.2.0.
8. Finish: full suite (expect only the two known local-only errors), fidelity suite, browser validation of
   bundle_001's window view (bit cells, and track 1's re-analysis profile states — after track 0's and after
   track 2's write — selectable against its own-write profile); memory notes updated.

## Open items

1. ~~VAMPIRE re-analyses.~~ **Confirmed (2026-11-23): yes** — multi-track VAMPIRE writes get the
   re-analysis blocks (the track's down-track film grain-map profile at each later adjacent sweep's end).
   The organisation does not depend on the source. VAMPIRE multi-track tests/scenarios carry them; the
   single-track VAMPIRE fixtures are unchanged.
2. Version / format numbers: **1.2.0**, `FORMAT_VERSION` 3, `ANALYSIS_MODEL` "1.2.0".
3. Scope: a re-analysis is the down-track profile at the later frame, nothing else (no lag, jitter,
   transitions or readback); the window's own profile keeps its bit cells and the transition charts.
