# Bundle format (version 3)

A bundle is a directory written by `hamrvis reduce`. All binary files are raw little-endian arrays with no header;
their shapes come from `manifest.json`. Files ending in `.gz` are gzip-compressed (the viewer inflates them with the
browser's `DecompressionStream`).

```
manifest.json
<run>/output.f64              float64 [rows, cols]          the run's 'output' file; column names in the manifest
<run>/grains.i16            int16   [frames, grains, 4]   grain.txt per-grain block: mx, my, mz (direction), |m|; value x 32767
<run>/grain_lead.f64        float64 [frames, n_lead]      grain.txt leading columns (time in s, temperature in K)
<run>/grains_overview.i16   int16   [bins, grains, 4]     series over 512 MB only: per time bin lowest and highest m_z (mz x |m|), lowest and highest |m|, x 32767
<run>/top/NNNNNNNN.i8.gz    int8    [3, ny, nx]           snapshot NNNNNNNN: mean spin of the magnetic atoms in each column, x 127
<run>/vol/NNNNNNNN.i8.gz    int8    [3, nz, vy, vx]       snapshot NNNNNNNN: mean spin per layer on 2x2-site pixels, x 127
<run>/cap/NNNNNNNN.i8.gz    int8    [3, ny, nx]           runs of several components: mean spin of the second component's atoms in each column, x 127
                                                          (then cap2/, cap3/, ... for the third, fourth, ...: each component's `dir`)
<run>/top_count.u8          uint8   [ny, nx]              magnetic atoms per column (capped at 255); with several components, the recording layer's
<run>/cap_count.u8          uint8   [ny, nx]              the second component's atoms per column (cap2_count.u8, ... likewise)
<run>/grains_cap.i16        int16   [frames, grains, 4]   the second component's own grain series (cap2, ...), as grains.i16; with
                                                          grain:material-magnetisation (grains_overview_cap.i16 likewise)
<run>/vol_material.u8       uint8   [nz, vy, vx]          runs of several components: the component with most atoms in each volume pixel (255: none)
<run>/vol_count.u8          uint8   [nz, vy, vx]          magnetic atoms per volume pixel
<run>/min_m.u8              uint8   [ny, nx]              lowest column |mean spin| over all snapshots, x 255
<run>/grain_map.i16         int16   [ny, nx]              grain index of the recording layer's atoms in each column (-1: none)
<run>/dipole.f32              float32 [3, nz, ny, nx]       dipole-field.txt cell fields Bx, By, Bz (T)
<run>/dipole_atoms.u16        uint16  [nz, ny, nx]          atoms per dipole cell (0: a field-probe cell in non-magnetic material)
<run>/traj.f32              float32 [rows, columns]       MARS/LLB runs: the recorded writer trajectory, columns in llb.traj
<run>/grain_T.f32           float32 [frames, grains]      MARS/LLB runs: each grain's temperature (K) at each grain frame
```

With `--precision 16` the snapshot files are `NNNNNNNN.i16.gz` (int16, x 32767, empty -32768), with `--precision 32`
`NNNNNNNN.f32.gz` (float32, empty NaN); `snapshots.dtype` says which. With `--grain-precision 32`, `grains.f32`
(float32, unscaled) replaces `grains.i16` and `grain_series.dtype` is `"f32"`.

`<run>` is the run's id (its folder name, made unique), one per tab. A run without grains (continuous film) has an
empty grain list and no grain files; the viewer then steps through its snapshots. Pixels with no magnetic atom (grain boundaries) hold -128 in the int8
arrays. The first array index of `[3, ...]` arrays is the x, y, z component. An atom at x goes to column
`rint(x / a) // f` (`a`: `atom_pitch_nm`, `f` atoms per pixel, so `pitch_nm = f a`), and likewise in y: column `ix`
spans `ix pitch - a/2` to `(ix + 1) pitch - a/2`, centred on its atoms, and row `iy` counts from the bottom of the film
(the viewer flips it for display). Dipole cell `i` spans `i cell` to `(i + 1) cell`.

A series with an overview is read in blocks by HTTP byte ranges (`hamrvis view` answers them); no other part of the
format depends on its size. While `reduce` runs, a folder `.reduce-work` holds its per-atom indices and progress; a bundle
that still has it is unfinished.

## manifest.json

```
format: "hamrvis-bundle", version: 3, created, name
verify               written by hamrvis verify: {hamrvis_version, date, checks, failed, runs (null: all), every}
runs: [ {                 in run order (the order the runs started), one per tab
   id, title            folder name (unique); tab title from the run type
   type                 hamr | monte-carlo | dipole-read | generic (hamrvis/runs.py TYPES); llb for a MARS/LLB write
   ref                  id of the nearest hamr run before this one (whose bits it is compared with), if any;
                        read-backs of one write with a known state are listed in the order of their states
   monte_carlo          true for Monte Carlo integrators (time axis in MC steps)
   source, segments     run directory; all directories of a run continued over several jobs, in order
   output               {columns, rows, dtype: "f64"}
   input                {key: value} of the input file (flags: ""), input_units {key: unit}
   dt                   time step (s); size_nm [x, y, z]; magnetic_types (0-based material indices); n_atoms
   grains               {id, x, y (nm), atoms, magnetic_atoms, component_atoms, component_moments}; x, y, magnetic_atoms (the
                        recording layer's) from the atoms when the run wrote coordinates, else from grain-coordinates.txt plus
                        outline: [[x, y] ...] (Voronoi, approximate); component_atoms [component][grain]: atoms of each component
                        with the grain's ID; component_moments [component][grain]: atoms x moment (muB), the weights of the whole
                        grain (runs of several components; component_moments only with grain:material-magnetisation)
   components           the magnetic components, the recording layer first (docs/how-it-works.md, section 3): [{name, types
                        (0-based materials), materials (names), height [min, max], core_shell, dir (their columns: top, cap,
                        cap2, ...), moments (muB per material), and with coordinates and several components: atoms, columns,
                        layers [first, last], z_nm [lowest, highest], material_atoms; series (its grain series file, components
                        after the first); with a write analysis and several components: summary {categories, freezing,
                        freeze_lag_nm, T_lost_median, minM_median, correct, written, and after the first parallel {n, of},
                        delay_ps_median, delay_nm_median, delay_n}; after the first, analysis {grains: [...]}, as the run's}]
   components_from      "--components" when the grouping was given on the command line
                        (hamrvis 1.1 bundles have cap_types and cap {materials, atoms, columns, layers, z_nm} instead, and
                        grains.cap_atoms; the viewer reads them as a second component without a series of its own)
   grain_map            {nx, ny, pitch_nm, atom_pitch_nm, mixed_columns, from_run (if copied from another run)}
   atoms_source         {coordinate_files, bytes}: the coordinate files the atoms were read from
   checks               {column_rounding_max, grain_txt_same_step {n, max_diff},
                         grain_txt_one_step_earlier {n, max_diff, median_diff}}
   source_files         {name: [bytes, mtime]} of input, output, grain.txt, dipole-field.txt (MARS/LLB: input.cfg,
                        writer_trajectory.dat, the media's .Cells and .Elements, and the .TinyElements.meta of format 1)
   run_time             {seconds, jobs: [{seconds, how}]}: wall-clock time VAMPIRE ran, from each job's log: how "recorded"
                        (its "Simulation run time [s]") or "stamps" (stopped before writing it: its log's first to last time
                        stamp, a lower bound); absent without logs and in bundles of hamrvis 1.2.0 and earlier
   grain_series         {frames, lead: ["time", "temperature"], dtype: "f32" (if not int16), every: N (if thinned),
                         overview: {bins} (if grains_overview.i16 exists; frames f of bin b: b*frames//bins <= f < (b+1)*frames//bins),
                         components: "apart" (each component alone, from grain:material-magnetisation) | "together"
                         (grain:magnetisation, every component of the grain; runs of several components);
                         hamrvis 1.1: cap: "left out" | "included"}
   snapshots            {grid: {pitch_nm, atom_pitch_nm, layer_pitch_nm, pitch_z_nm, z0_nm, nx, ny, nz, vx, vy}, volume, frames: [{index, time}],
                         skipped: [indices], dtype: "i16" | "f32" (if not int8), components: ["top", "cap", ...] (each
                         component's column grids written; hamrvis 1.1: cap: true)}
   notes                [text] what was left out and why (no grain-coordinates.txt, unreadable grain.txt)
   hamr (hamr runs)         head model parameters (see docs/how-it-works.md), including Hpeak, field_uz, rise, fall,
                        track_order (the track written in each time slot, 0-based; only when not in position order),
                        lead (nm, hamr:lead-in-length) and nl (its steps), absent in bundles of hamrvis 1.1.0 and earlier;
                        bit_x0 (MARS/LLB: each track's bit origin on the film, nm)
   head_check           {B_applied {rows, left_out, max_diff, bad}, positions {lines, max_dx_nm, max_dy_nm, bad}}: the head
                        model against VAMPIRE's record (hamr runs); a MARS/LLB run's holds the recorded head against input.cfg
                        instead: {check name: {its input.cfg and recorded values}}
   freezing             {T (K), kind: "inferred" | "given", n (grains it was inferred from), source} (hamr runs): the
                        freezing temperature T_f, the median decision temperature of the erased, settled on-track
                        grains; bundles of hamrvis 1.1.0 and earlier store it as "Tc", Tc_kind, Tc_source and Tc_n
   freeze_lag_nm, analysis {grains: [...], thresholds, freeze_t} (hamr runs); a grain row: {track, bit, intended,
                        category, correct, final, decision_frame, decision_step, T_dec, B_dec, Bz_dec, lag_dec, dy,
                        m_dec, minM, peakT, T_lost} (a component's rows also delay_steps); freeze_t: {values (T_dec
                        of the freezing population), n, median, min, max, std, t_sw, sigma_t (the switching curve
                        at the reducer's lag), n_correct, n_wrong}; thresholds: {decision, heated,
                        settled, full_field, hot, auto: {floor, cold, n} when decision and heated were set from the
                        write (hot and auto from format 3)}; grain category "unheated" is shown as "not erased";
                        T_lost (K): laser temperature at the grain centre where the stretch of |m| below the erased
                        level that holds the grain's lowest |m| in its hot window began (format 3; before it: the
                        first frame with |m| below the erase threshold). A write of several tracks (format 3) has
                        "analysis" a list of one block per track write: {track, window [t0, t1] (ns), freezing,
                        freeze_lag_nm, analysis {grains, thresholds, freeze_t}, notes, components}; each track write
                        block's components (one per entry of the run's components, the recording layer first) hold
                        {summary} and, for a component with its own grain series, {analysis {grains, thresholds},
                        summary}. A write of one track keeps them on the run's components (analysis, summary)
   jitter               written by hamrvis reduce or hamrvis jitter (hamr runs; a list aligned with the track writes
                        when "analysis" is, each tagged track and window [t0, t1] (ns)): {hamrvis_version, computed_by,
                        date (hamrvis jitter only: a reduce stays reproducible), T_f, lag_nm, lag_source,
                        skip_first, transitions: [{track, bit, direction, run_before, run_after, x_intended,
                        window [lo, hi], x_detected, x_centroid, levels [a, b], step, x_erf, residual, width,
                        amplitude, level, rms, left_out}],
                        profiles: [{track, x0, dx, m: [mean m_z per pixel column, null where none]}], summary {detector, intended_lag_nm, window_shift_nm, transitions, detected,
                        left_out, jitter_nm, relative_uncertainty, offset_nm, median_width_nm, by_run_before,
                        by_run_after, curvature {slices: [{dy_lo, dy_hi, dy, n, mean_nm, sem_nm, model_nm}],
                        a_nm, c_per_nm, bow_nm, radius_nm, model_bow_nm, model_radius_nm, model_mean_position_nm}},
                        measured_lag {lag_nm, err_nm, T_write_K, T_write_err_K, bands, chi2, weights, T_f_lag_nm,
                        T_f} (with --lag measured), note,
                        thermal_model {sigma_T_K, n, at_lag_nm, at_K, gradient_K_per_nm, predicted_nm,
                        difference_pct}, erasure {bin_nm, profile (|dy| bins) and profile_signed (dy bins): [{lo_nm, hi_nm, grains,
                        n_erased, erased, n_written, written}], not_passed, erase_half_width_nm, written_half_width_nm, erased_beyond_edge_nm, on_track,
                        adjacent_track, far ({n, erased, overwritten} each), ordered_before, not_ordered_before, settled, pre_rise, n_tracks},
                        field_follow {n, n_grains, n_reversals, n_followed, n_disordered, bin_K, bins: [{lo_K, n,
                        followed, disordered}], level, t_fw_K, sigma_K, t10_K, t90_K, tail {sigmas, below_K, n,
                        followed}, coldest_followed_K, events {grain, before, start, end, T, followed (1 followed,
                        0 did not, -1 still disordered)}: every test as columns, the frames of its reversal (last
                        of the old field, first and last of the new)}
                        (when a field reversal tested a cooling grain; since 1.3.0),
                        reanalyses: [{after (the later track), frame, profile {x0, dx, m}}] (track writes of a write
                        of several tracks: the track's profile after each later adjacent write; [] for the last-written
                        and non-adjacent tracks)}
   llb                  MARS/LLB runs: {traj {file, columns, rows}, bits [{track, bit, value, x0, x1}], bits_per_track,
                        bit_length_nm, tracks [{track, y, estimated, origin_film, bit_length_nm}], bit_sign (field
                        sign of a 0 and a 1 bit), write_order, swept_tracks, estimated_tracks (not yet written: placed
                        from input.cfg), grain_T (its file)}; the run's grains are the cells, with outline polygons
   pixel                MARS/LLB runs: the pixel mesh the write is read on, {x0, y0, nx, ny, pitch}
   dipole               {nx, ny, nz, cell_nm, cell_nm_xyz [x, y, z] (if the cells are not cubes)}
                        (runs that wrote dipole-field.txt)
   state                {time (s), snapshot, track (0-based by position, or null)}: the state of the ref write a
                        read-back loaded, when exactly one of its snapshots has the read's starting magnetisation;
                        track when that snapshot is the state after a track (hamr:save-track-states)
} ]
```

## Grids

- Top-down columns use the smallest spacing between atom x coordinates (2.5 A in the rocksalt-supercell FePt
  model, so 800 x 240 columns for 200 x 60 nm). Periodic coordinates wrap.
- The per-layer volume uses twice that pitch in-plane (one site per layer per pixel can be empty in non-cubic
  lattices; 2 x 2 sites never are inside a grain) and one layer per distinct atom z.
- Dipole cells are gridded by cell ID: VAMPIRE numbers macrocells x-major with z fastest on
  ceil((L + 0.01 A) / cell size) cells per axis (L: VAMPIRE's film size, rounded up to whole unit cells along a periodic axis), the cell size per axis from cells:macro-cell-size or
  cells:macro-cell-size-x/y/z (the last line wins, as in VAMPIRE; default 10 A). The x, y, z columns of dipole-field.txt are atom centroids, not
  cell centres, so they are not used for gridding.

## Changing the format

Bump `FORMAT_VERSION` in `hamrvis/reduce.py` for incompatible changes and keep the viewer able to read older
bundles (or say in the viewer that the bundle must be reduced again).

## Version 2

Version 2 bundles (hamrvis 1.2.1 and earlier) hold one analysis block per write, with fixed decision and heated
levels (no `hot` or `auto` thresholds) and T_lost taken from the first frame below the erase threshold. The viewer
opens them and notes that they were reduced before the current analysis model; reducing the runs again brings them up to date.

## Version 1

Bundles reduced before the run list (version 1) hold `stages: {relax, write, read}` instead of `runs`, with each
stage's files in `relax/`, `write/`, `read/` and `output.f32` (float32). The viewer opens them as three tabs with
the same titles and links (`#relax`, `#write`, `#read`); `read` is compared with `write`.
