# How hamrvis works

Every number and picture the viewer shows, traced back to the VAMPIRE file it comes from, with the formula hamrvis
applies, a worked example from a real run, the test that checks it, and its known limits. How to use hamrvis is in
[user-guide.md](user-guide.md); the files of a bundle are in [bundle-format.md](bundle-format.md).

Each value is marked by where it comes from, as the viewer marks it on hovering a label:

- **recorded**: written by VAMPIRE, and copied, averaged or rounded by hamrvis;
- **reconstructed**: rebuilt by hamrvis from the run's input, as VAMPIRE computes it (the head model);
- **interpreted**: a definition hamrvis chose (decision, outcome, freezing temperature, freeze lag, bit correctness).

Paths such as `hamrvis/reduce.py` are hamrvis's; paths starting with `src/` are VAMPIRE's.

**Worked examples.** *chain* is the small test scenario in this repository, `tests/scenarios/chain` (12 × 6 × 1.2 nm,
2,624 atoms, 9 grains: a Monte Carlo relax, a write and a read-back made with VAMPIRE by `tests/make_scenarios.py`);
every chain number below can be reproduced with `hamrvis reduce tests/scenarios/chain`. *The large run* is a
200 × 60 × 20 nm granular FePt film of 8,724,701 atoms and 416 grains (Monte Carlo relax, a write of one 33-bit
track at 50 m/s, a dipole read), reduced with hamrvis 0.9.1. *The scale writes* are two later writes of the same system
from a new relax, one with `hamr:active-window` snapshots and one with full snapshots, 430 snapshots each. Their
bundles are not in the repository; their numbers were computed from the bundles while this was written, and their
write-analysis numbers (section 7) by running the current analysis on the grain series the bundles store.

Contents: [1 Overview](#1-from-vampire-files-to-the-screen) · [2 Runs and the input](#2-runs-tabs-and-the-input-file) ·
[3 Grain shape](#3-grain-shape-and-structure) · [4 Snapshots](#4-spin-snapshots) ·
[5 Grain series](#5-the-grain-series-recorded) · [6 Head model](#6-the-head-model-reconstructed) · [7 Write analysis](#7-write-analysis-interpreted) ·
[8 Read-back](#8-read-back-runs-recorded) · [9 Every readout](#9-every-readout) ·
[10 Tests, tolerances, limits](#10-tests-tolerances-and-limits)

## 1. From VAMPIRE files to the screen

hamrvis has two halves. `hamrvis reduce` runs next to the data: it reads the run folders, averages the atoms onto
grids, parses the tables, rebuilds the head, analyses the write and writes a *bundle*, a folder of small binary
arrays plus `manifest.json`. `hamrvis view` serves the bundle to a page (`hamrvis/viewer/app.js`) that loads arrays on
demand and computes the rest of what it shows. Only the bundle is copied home.

```
VAMPIRE run folders            hamrvis reduce (Python)                bundle            viewer (browser)
input, *.mat, log         ->   runs.find: kinds, order, joined jobs   manifest.json     head model (Model),
output, grain.txt              Input: keys and units as VAMPIRE       output.f64        scores at the lag in use,
grain-coordinates.txt          reduce_tables: output, grain.txt       grains.i16        bit cells and polarity,
atoms-coords.meta/.data        write_analysis (stored series)         grain_map.i16     images, read-back waveform
spins-NNNNNNNN.meta/.data      coordinate pass: grid, grain map,      top/*.i8.gz
dipole-field.txt                 centres, per-atom bin indices        vol/*.i8.gz
                               snapshot workers: column and layer     top_count, vol_count,
                                 means, lowest |m|, checks            min_m
                               Hamr: head model and its check         dipole.f32,
                               write_analysis: T_f, lag, outcomes     dipole_atoms.u16
                               reduce_dipole: cells by ID
```

The bundle holds what VAMPIRE recorded, averaged and rounded, plus the reducer's analysis; the viewer recomputes the
head and the scores itself, so that the lag can be changed on screen. `hamrvis verify` re-reads the raw files with a
separate reader and checks the bundle against them ([section 10](#10-tests-tolerances-and-limits)).

## 2. Runs, tabs and the input file

### Finding runs and giving each a tab

A path given on the command line counts as a run if it holds a VAMPIRE input file. In a folder that is scanned, a
subfolder counts only if it holds an input file and an output table, so copies of inputs or source trees next to the
runs are skipped with a message (`runs.candidates`). Each run gets the kind of the first entry in the registry
(`runs.TYPES`) that matches its input:

| Kind | Tab title | Matches when the input has |
|---|---|---|
| `hamr` | Write | `sim:program = hamr-simulation` |
| `dipole-read` | Read-back | `dipole:output-dipole-field` or `dipole:output-atomistic-dipole-field` |
| `monte-carlo` | Monte Carlo | `sim:integrator` containing `monte-carlo` |
| `generic` | the program name | anything else |

**Order.** Runs chained with `sim:load-checkpoint = restart` all start at simulated time 0, so simulated time cannot
order them. hamrvis orders runs by the first time stamp of each `log` (`dd-mm-yyyy [hh:mm:ss]`, `vampire.log_start`),
then by folder name; `--order` overrides. **Reference write**: every run that is not a write takes the nearest write
before it as its reference, the bits it is compared with (a read-back's intended transitions, "m_z vs intended", bit
polarity). Tab ID = folder name with unsafe characters replaced, made unique with `-2`, `-3`.

*Large run*: three tabs in log order, relax (Monte Carlo), write (hamr), read (dipole-read, reference = write). The
relax wrote no coordinates, so its grain map is shared from the write (section 3).

### Jobs continued from checkpoints

Consecutive folders become one run when the later one has `sim:load-checkpoint = continue`, the same input apart from
the checkpoint keys and the keys that only say where it runs or how its files are laid out (`config:output-mode`,
`config:output-nodes`, `gpu:*`), and resumed (log line `Checkpoint file loaded at sim::time N`) at a step the earlier
job's output reached (`runs._continues`). Rows, grain frames and snapshots of the earlier job after the resume step
are dropped; the later job wins where they overlap (`reduce._join_rows`, `run_snapshots`, `_stream_grains`). A
resumed job replays its loop and logs its bits again, so bits are counted as distinct "Written bit N" numbers.

A job continued on another number of processes or GPUs, or with another output mode, lists its atoms in another order.
Each job that wrote its own coordinate files therefore gets its own atom layout: its coordinates are binned again, and
the reduce stops (`its atoms differ from those of the job it continues`) unless they fill the columns exactly as the
first job's did. Each snapshot is read with the layout of the job that wrote it; a job without coordinate files uses
the layout before it. A window snapshot cannot start a job with a new layout, since it updates the previous state
atom by atom.

Checked by `Bundles.test_joined_jobs_equal_one_job` (a write run as two jobs, the first killed mid-write, reduces
byte-identical to the same write in one job), the `mpi-continue` scenario (a write continued from 2 MPI ranks on 1,
every snapshot of both jobs checked against the raw files), `RunDiscovery.test_resumed_log_counts_bits_once` and
`test_order_follows_the_logs_not_the_names`.

### Reading the input as VAMPIRE does

hamrvis copies VAMPIRE's input rules (`vampire.read_keys`, `Input.num`):

- Lines are `key = value !unit`; `#` starts a comment; all whitespace inside a key is removed; the last line setting
  a key wins.
- Units come from VAMPIRE's own table (`src/utility/units.cpp`, copied into `_UNITS`): a value is converted to
  VAMPIRE's internal unit and then to hamrvis's (nm, s, T, m/s). An unknown unit, or one of the wrong kind for the key,
  stops with a message, as VAMPIRE would. A value without a unit is in VAMPIRE's internal unit (a bare
  `hamr:head-speed = 3e11` is 3e11 Å/s = 30 m/s).
- Integer keys ignore any unit. Integer lists (`hamr:bit-sequence`) are read as `vin::integers_from_string` reads
  them: comma separated, each field read with `stream >> int`, so `{1,0,-1}` reads 0, 0, −1.
- `dimensions:system-size` sets all three axes, `-x`/`-y`/`-z` one; the last line wins; default 10 nm.
- Defaults are VAMPIRE's where the input is silent (time step 1 fs, Tmax 300 K, Hmax +1 T, Hmin −1 T, head speed
  30 m/s, FWHM and field box 20 nm, ramps 1 ps).
- File names: `input`, else the name in the log line `Opening main input file "..."`; `output`, else the one file whose
  second line is VAMPIRE's header; `--input-file` / `--output-file` override.
- Magnetic materials: every `material[n]` of the `.mat` file without `:non-magnetic`. Without the `.mat` file every
  material counts as magnetic and the run gets a note.

*Large run, write*: `sim:time-step = 1.0 !fs` gives 1e-15 s; `hamr:head-speed = 50 !m/s` gives 50 m/s;
`hamr:bit-size = 6 !nm`; `cells:macro-cell-size = 1.0 !nm`. Materials 1–3 (FePt) are magnetic, 4 (fill) and 5
(sensor) are `non-magnetic = keep`, so the magnetic types are 0, 1, 2 (0-based, as in the coordinate files). Of the
8,724,701 atoms, 4,856,385 are magnetic; the sensor layer alone is 3,840,000.

Checked by `Parsing.test_units_as_vampire_converts_them`, `test_bad_units_say_what_is_wrong`,
`test_keys_as_vampire_reads_them`, `test_custom_names_and_units_give_the_same_bundle`,
`Bundles.test_defaults_are_vampires`, `test_system_size_sets_every_axis`, and verify's "head parameters" check
(input values in any units against an independent reading).

## 3. Grain shape and structure

Grain shapes come from the atoms. VAMPIRE's `grain_shapes.txt` polygons were tried first and rejected: on a large
run only 85.6 % of magnetic columns lay inside their own grain's polygon. The polygons are the Voronoi cells before
`voronoi-elliptical-rounding`, they miss grains that wrap across the periodic boundary, and some are matched to the
wrong grain ([decisions.md](decisions.md), Accuracy).

### Grain IDs (recorded)

The binary coordinate file of each data file is `u64 n, i32 type[n], i32 category[n], f64 xyz[3n], i32 grain[n]`
(`src/config`; xyz in Å). The grain array is present in newer files: hamrvis takes it when the file is at least
`8 + 36 n` bytes long (`vampire.coord_chunks`). Text coordinate files have the grain in column 6. The grain list
itself (IDs, listed centres, atom counts) comes from `grain-coordinates.txt`, which VAMPIRE writes only for granular
systems; without it a run has atom views only.

### The column grid

The grid is set by the atoms themselves (`reduce.Grid`):

```
a   = smallest spacing between distinct magnetic-atom x values      (coordinates within 1e-3 Å count as equal)
a_z = smallest spacing between distinct z values,   z0 = lowest z
nx0 = round(Lx / a),  ny0 = round(Ly / a),  nz = round((z_max − z0) / a_z) + 1
tf  = max(1, ceil(√(nx0 ny0 / 4e6)))            top map coarsened only above 4M pixels (--top-max)
lf  = max(2, ceil(√(nx0 ny0 nz / 2.5e6)))       layer cells: lf × lf sites per layer (--layer-max, --layer-factor)
column of an atom:  ix = rint(x / a) mod nx0,  iy = rint(y / a) mod ny0,  pixel (iy // tf, ix // tf)
layer cell:         (iz, iy // lf, ix // lf),  iz = clip(rint((z − z0) / a_z), 0, nz − 1)
```

The modulo wraps periodic coordinates. Only magnetic atoms are binned. Layer cells hold 2 × 2 sites because one site
per layer can be empty in non-cubic lattices, while 2 × 2 never is inside a grain.

**Pixel geometry.** Pixel i spans `o + i p` to `o + (i + 1) p` with `o = −a/2` and `p = f a` (viewer: `aGeo`,
`pixOf(g, v) = floor((v − o) / p)`), so a pixel is centred on its atoms. Its centre, used wherever a pixel must be
placed against a bit boundary, is the mean of its atom columns, `a (i f + (f − 1)/2)` (`pixC`).

*Large run*: the FePt lattice has x values every 2.5 Å, so a = 0.25 nm, nx0 = 800, ny0 = 240, tf = 1 (192,000
pixels), 40 atomic layers 0.25 nm apart from z0 = 0, layer grid 400 × 120 × 40 cells of 0.5 nm. Each column holds
25 to 40 magnetic atoms; 61,770 of the 192,000 columns hold none (grain boundaries).
*chain*: a = 3 Å, grid 40 × 20, layer grid 20 × 10 × 4. Atom 137 sits at (84, 27, 6) Å: rint(84/3) = 28,
rint(27/3) = 9, so it lands in column (ix 28, iy 9) with 3 other atoms (4 layers).

### The grain map (recorded)

While reading the coordinates the reducer counts atoms per (column, grain) pair. Each column takes the grain with the
most magnetic atoms in it; a column with no magnetic atom gets −1. `mixed_columns` counts columns holding atoms of
more than one grain, so a reader can see whether the majority rule ever had to choose. Grain IDs not in
`grain-coordinates.txt` fall into a catch-all bin and are mapped to −1.

*Large run*: 0 mixed columns, so the map is exact. 415 of the 416 grains appear on it; the missing one, grain 415,
has no magnetic atoms (section 7). *chain*: 0 mixed columns, 144 of 800 columns empty.

Checked by `Reduce.test_grain_map_matches_atoms`, verify's "grain map" and "mixed columns" checks, and the viewer
hover test (section 10).

### Grain centres and magnetic atom counts (recorded)

The listed values in `grain-coordinates.txt` include non-magnetic atoms VAMPIRE assigns to a grain, so the reducer
replaces them with values from the magnetic atoms. Centres are periodic (circular) means, so a grain wrapped across
the boundary gets its true centre:

```
x_c = (atan2(Σ sin θ, Σ cos θ) mod 2π) · Lx / 2π,     θ = 2π x / Lx     (likewise y)
magnetic_atoms = number of magnetic atoms with that grain ID
```

A grain with no magnetic atom keeps its listed centre. Values are rounded to 1 pm (3 decimals in nm).

*Large run, grain 0*: listed (110.820, 28.656) nm, 48,483 atoms; from the atoms (126.203, 26.908) nm, 13,127
magnetic atoms. The other 35,356 are fill and sensor atoms VAMPIRE assigned to grain 0, which pulled the listed centre
15.5 nm away. Its magnetisation in `grain.txt` is VAMPIRE's own and is not affected. Grain 415: 1,235,400 atoms, none
magnetic, so it keeps its listed centre.

### Without coordinates: shared maps, then Voronoi outlines

A run that wrote no coordinate files (often a relax or a read) takes the grain map, centres and magnetic atom counts
of the nearest run with the same system size and the same grain IDs, preferring earlier runs on a tie
(`share_grain_map`); Run details then says the outlines are drawn from the atom positions of that run. Only if no
such run exists does the viewer fall back to VAMPIRE's Voronoi polygons (`vampire.grain_outlines`). `grain_shapes.txt`
lists every cell made before a geometry cut, in grain order: with as many cells as grains, or one fewer when a material
is continuous (VAMPIRE's extra grain for that layer's atoms over the gaps, which gets no outline), grain g takes cell g.
After a cut the order is lost, and each grain takes the cell that contains its listed centre, or the nearest one, one
grain per cell. The film lane then says "approximate Voronoi outlines".
*Large run*: relax and read share the write's map.

### Magnetic components

VAMPIRE's materials are not what people call a material: a model of FePt grains has one material per unit-cell
sublattice (FePt1, FePt2, FePt3), a cap or a soft layer adds more, and non-magnetic fill or a sensor layer is a material
too. The reducer groups the magnetic materials into *components*: materials with the same
`material[n]:minimum-height`, `maximum-height` and `core-shell-size` (VAMPIRE's defaults 0, 1 and 1) form one, since
VAMPIRE assigns materials to atoms by those numbers. Sublattices and alloy parts of one layer therefore merge, while
layers, and the core and shell of a core–shell grain, stay apart. A component is named by its materials' common stem
(FePt1, FePt2, FePt3: "FePt"), or their names joined with "+" when they share none; two components of one name (one
alloy in two layers) get their heights added. The material element (`material-element`) is only for drawing and is not
used. Components are ordered by height (then core-shell size): the first, the lowest, is the **recording layer**, whose
grains are scored against the bits. `--components NAME=1,2,3 ...` replaces the grouping (material numbers as in the
material file, the recording layer first); every magnetic material must be in exactly one. Non-magnetic materials are
never in a component. A film whose magnetic materials share one height range has one component and nothing below
applies.

VAMPIRE gives an atom in a grain's column that grain's ID, so a layer made per grain carries the IDs of its grains and
the gaps hold none of it. A layer made with `material[n]:continuous` spans the film: its atoms over a grain carry the
grain's ID, those over the gaps one more grain ID of their own (`src/grains/granular_film.cpp`).

The reducer keeps every component's atoms in the layer cells, so the One layer view and the x–z section show each
where it is, and stores the component with most atoms in each layer cell (`vol_material.u8`, the first on a tie). It
bins each component into columns of its own (`top/` for the recording layer, then `cap/`, `cap2/`, ...) and counts
each component's atoms per grain (`component_atoms`). The grain map, centres, magnetic atom counts, lowest |m| and the
grains of the write analysis are the recording layer's. A grain ID holding atoms of other components only (a
continuous layer over the gaps) has no magnetic atoms and gets the category "no magnetic atoms".

The grain series: `grain:magnetisation` holds every component of a grain. With `grain:material-magnetisation` (per
grain and material: direction d and length l, each normalised by its own moment, `src/statistics`), the reducer forms
each component alone as VAMPIRE forms `grain:magnetisation`, with the moment of each (grain, material) pair as weight:

```
m_g,c = Σ_mat∈c W_g,mat · l_g,mat · d_g,mat / Σ_mat∈c W_g,mat,    W = atoms of the material in the grain × its moment
```

The recording layer's series is `grains.i16` as before; each other component's is `grains_<dir>.i16`. The whole grain
is their moment-weighted mean again, `Σ_c W_g,c m_g,c / Σ_c W_g,c` with `W_g,c` stored as `component_moments`, which
gives `grain:magnetisation` back (within the int16 steps). Without that block (or without coordinate files to count the
atoms) the series stays `grain:magnetisation`, which holds every component, and a note says so; the components are
still found and drawn from the coordinates.

Each component with its own series has its own write analysis, made as the recording layer's (decision, erased,
undecided, and a freezing temperature from its own grains), scored against the bits at the recording layer's lag: the
bits are what the recording layer records, and for a cap or soft layer the question is whether it follows its grain,
not where it would record bits on its own (the lag its own freezing temperature would give is listed, but a component
held ordered by exchange is erased in few grains, so its freezing temperature may rest on one or two). And a summary:
the median laser temperature at the grain centre when the component lost its order (the first frame with |m| below
the erase threshold), its median lowest |m|, the share of grains whose final m_z has the sign of the recording layer's
(both settled), and the median delay of its decision after the recording layer's (steps, ps, and nm the head moved).
VAMPIRE's laser has no z dependence, so every component of a grain sees the same temperature: their differences come
from the materials alone. A component held ordered by exchange may never fall below |m| = 0.1 (never "erased"), so
its lowest |m| and whether it ends parallel matter as much as its freezing temperature.

`output:material-magnetisation` (cheap, one set of columns per material) gives each component's M_z against time in
the timeline: the materials' `m<k>M_norm_z × m<k>M_norm_l`, weighted by atoms × moment.

*scenarios/capped-grains*: FePt grains in 4 layers, each with its own 2-layer cap and no cap over the gaps.
*scenarios/capped*: the same film with a continuous cap, 4,432 FePt atoms and 2,720 cap atoms, 504 of them over the gaps
(grain 16). The grains alone reach |m| lower than with their cap: in the cap check film of VAMPIRE's validation suite two
grains drop to 0.043 and 0.025 alone, but only to 0.139 and 0.129 with the cap, which would read as never erased.
*scenarios/three-layers*: a hard FePt layer (3 atomic layers, 3,324 atoms), a soft layer on it (1 layer, 1,108 atoms)
and a continuous cap (2 layers, 2,720 atoms). The soft layer is erased in 14 grains, freezes later than the FePt
(530 K against 422 K) and ends parallel to it in all 14 grains where both settle; the cap's median lowest |m| is 0.37,
so it is erased in one grain only. On a 17-grain film these numbers only show that the method works.

### How the viewer draws grains

Grains view: each pixel of the grain map is painted in its grain's colour at the current grain frame; −1 pixels are
the void colour. Image rows count from the bottom of the film, so the image is flipped for display. Large films:
only the visible window is built, at no more than twice the screen resolution, by taking every n-th pixel, so a
zoomed-out view shows chosen pixels, not averages. Outlines of the hovered and selected grain are its boundary pixels
(pixels of the grain with a 4-neighbour of another value, with periodic wrap), so they lie on grain-map boundaries by
construction. Hover converts the pointer to a pixel with the same geometry and reads the grain map; with Voronoi
outlines it uses a point-in-polygon test.

## 4. Spin snapshots

### Column means and layer means (recorded)

For each snapshot a worker reads the spin files in the coordinate files' order, keeps the magnetic atoms, and sums
each spin component into its column, layer cell and grain, using per-atom bin indices written once by the coordinate
pass and memory-mapped by every worker. The stored value is the mean direction of the atoms in a pixel:

```
top[c, iy, ix]      = Σ s_c / N_column           c = x, y, z;   N_column = top_count
vol[c, iz, iy, ix]  = Σ s_c / N_cell             N_cell = vol_count
min_m[iy, ix]       = min over the bundle's snapshots of |Σ s / N_column|      (stored × 255, uint8)
```

The column value is a through-thickness average, so a column whose layers point different ways shows a small mean.
Atom columns draws top[z]; One layer draws vol[z, layer]; the x–z section draws vol[z] at the layer-grid row
containing the section line. *Smooth* averages these values over 2 × 2 to 8 × 8 neighbouring pixels on screen,
ignoring empty pixels; the stored values and the tooltip are unchanged.

### Quantisation

| `--precision` | Stored as | Value | Empty pixel | Largest rounding error |
|---|---|---|---|---|
| 8 (default) | int8 | rint(127 · mean), clipped to ±127 | −128 | 1/254 = 0.003937 |
| 16 | int16 | rint(32767 · mean) | −32768 | 1/65534 |
| 32 | float32 | mean | NaN | float rounding |

Every snapshot is checked as it is written: the largest difference between a decoded stored column and the exact
float64 mean is kept (`checks.column_rounding_max`) and shown under Run details.

*chain, write, snapshot 5*: column (28, 9) holds 4 atoms with exact mean m_z = −0.444764. 127 × −0.444764 = −56.49,
so the file stores −56, which decodes as −56/127 = −0.440945, a difference of 0.0038, inside 1/254. The run's
largest rounding is 0.003937, the bound itself, as in all three large-run writes.

The viewer's m_z colour map runs blue–grey–red and saturates at |v| = 0.85 (256 entries); values beyond ±0.85 all
draw the end colour. Exact values are in the tooltip.

### Window snapshots (`hamr:active-window`)

With `hamr:active-window`, VAMPIRE writes snapshots holding only the atoms of grains integrated since the previous
snapshot: `u64 n, u64 r`, r × (first, count) ranges, then the spins, marked `Spin data: window` in the `.meta` file.
The reducer reads them in order and changes the column, layer and grain sums by the binned difference of the spins in
the window (new minus old), so only atoms near the head are touched (`_window_series`). The first snapshot must be
complete. Memory: one full spin state (24 bytes per atom). Reading in order makes them slower to reduce: 351 s for
the window scale write against 45 s for its full-snapshot twin.

Checked by `WindowSnapshots.test_series_rebuilds_every_snapshot`, `test_reduce_same_as_full_snapshots`, and verify,
which rebuilds every window snapshot from the complete one before it with its own reader (the window scale write:
430 snapshots, every column and layer within 0.00394).

### Checks against grain.txt, and why they are one step apart

For every snapshot the reducer also forms the per-grain mean spin (Σ s / magnetic atoms) and compares it with
`grain.txt`'s direction × |m| for the same grain: with several components, each component's sums against its own
series. When the grain series holds every component (no `grain:material-magnetisation`), it compares VAMPIRE's
moment-weighted mean over the grain's components instead, Σ_c μ_c Σ_c s / Σ_c μ_c n_c, when the materials of each
component share one moment (else this check is left out). VAMPIRE writes the two on different counters: `grain.txt` when
`sim::time % grain:output-rate == 0` (`src/vio/grain.cpp`), snapshots when
`sim::output_rate_counter % config:atoms-output-rate == 0` (`src/config/config.cpp`), which leads by one step. So a
snapshot is usually written one step after the grain row of the same output. The reducer compares at the same step
when a grain row exists there, else one step earlier, and stores both results separately. At finite temperature the
one-step comparison differs by one step of thermal motion; at 0 K, or at the same step, the two agree to rounding.

| Run | Same step | One step earlier |
|---|---|---|
| chain write (11 snapshots, T > 0) | 0 | 9, median 0.019, max 0.030 (290-atom grains) |
| chain read | 2, max 6.0e-7 (float32 arithmetic) | 0 |
| scale write, window | 329, max 0.0049 | 99, median 0.0028, max 0.0048 |
| scale write, full | 329, max 0.0052 | 99, median 0.0030, max 0.0048 |
| large-run write | none: its one snapshot is at the end of the cool-down, after the last grain row | |

Checked by `Reduce.test_snapshots_match_grain_txt`, `test_snapshot_reading_exact_at_same_step` (`tests/fixture-t0`:
0 K, same step, difference 0) and `test_column_average_matches_spins`.

### Which snapshot the atom views show

Atom views show the snapshot nearest to the current grain frame in steps, before or after it. When it is not at the
current time, the image says `snapshot <t>` and the lane note gives the gap (Δ ps). Snapshots are fetched on demand,
the last 80 kept and the next two prefetched during playback; while one loads, the previous image and its tooltip
values stay up. The grains view, by contrast, is `grain.txt` at every grain frame.

## 5. The grain series (recorded)

`grain.txt`'s columns follow the input's `grain:` keywords in their order (`src/vio/match_grain_list.cpp`): single
columns first (`time-steps` → step, `real-time` → time, `temperature`, field, ...), then blocks per grain, of which
`grain:magnetisation` gives 4 per grain: m_x, m_y, m_z of the direction and |m|. A keyword of unknown width before
`grain:magnetisation` leaves the grain views out with a note naming the table to extend (`vampire.grain_columns`). A
per-material block that may follow is skipped.

```
frame time = the time column; else step × dt; else (row + 1) × grain:output-rate × dt   (with a note)
stored     = rint(clip(v, −1, 1) × 32767) as int16, from grain.txt's float64 value      (error ≤ 1/65534)
m_z shown  = (m_z / 32767) × (|m| / 32767)      the z-magnetisation of the grain, not its direction
|m| shown  = |m| / 32767
```

`grain.txt` is read one row at a time (it can be tens of GB). A short last row from a job stopped mid-write is left
out with a warning; a damaged row anywhere else leaves the grain views out with a note. `--grain-every N` keeps every
N-th frame plus the last; `--grain-precision 32` stores float32. The write analysis uses the kept frames in float32.

**Long series.** Above 512 MB the series also gets an overview: 1,024 time bins, each holding the lowest and highest
m_z and |m| of each grain. Whole-run views (space–time, time bar, lowest |m|) read the overview, so a short reversal
still shows; the current frame and a grain's life story are read by HTTP byte ranges, in blocks of frames on demand.

*Large run, write*: `grain:real-time`, `grain:temperature`, `grain:magnetisation`, `grain:material-magnetisation`,
every 1,000 steps: 4,289 frames 1 ps apart, 416 grains, 4,289 × 416 × 4 × 2 bytes = 14.3 MB, so no overview. The raw
row has 9,986 columns (2 + 4 × 416 + 4 × 5 × 416); the material block is skipped.

Checked by verify's "grain series" check, `Scale.test_grain_series_and_overview_hold_the_known_answer`,
`Parsing.test_half_written_last_row`, `TrackRules.test_grain_columns_follow_the_input`.

## 6. The head model (reconstructed)

VAMPIRE does not write the laser position, laser temperature or head field per step to any file a run need have, so
hamrvis rebuilds them from the input exactly as `src/hamr/hamr_continuous.cpp`, `field_profiles.cpp`,
`temp_profiles.cpp` and `initialize.cpp` compute them (Python `vampire.Hamr`; the viewer's port is `Model` in
`app.js`; `hamrvis/verify/reference.py` has a third, independent `Head`). It is then checked against what VAMPIRE did
record.

### Steps, bits and tracks

```
step_nm        = v · dt                                   head travel per step
nb             = round(BL / step_nm)                      steps per bit
ne             = round(BL/2 / step_nm) + round(NPS / step_nm)    run-out after the last bit (field off)
nl             = round(lead / step_nm)                    lead = hamr:lead-in-length (0 by default)
lead-in        = ne + nl steps before the first bit (field off)
bits_per_track = floor((Lx − 0.1 nm − lead) / BL)
max_tracks     = floor((Ly − 0.1 nm − 2 pad) / TW);  tracks = round(n_bits / bits_per_track) if fewer, else max_tracks
nt             = bits_per_track · nb + 2 ne + nl         steps per track
laser on       for 1 ≤ k ≤ tracks · nt,  k = step − equilibration steps;  then 10 ps cool-down at Tmin
slot s         = (k − 1) // nt,   step in track j = (k − 1) % nt + 1
track t        = order[floor(s · w / bits_per_track)]      w = bits written per track; order = hamr:track-order − 1 (default 0, 1, ...)
laser x        = −BL/2 − NPS + (j + 1) · step_nm
laser y        = TW · (t + 0.5) + pad
bit b of track t takes sequence[t · bits_per_track + b], whatever the slot it is written in
sequence       single-tone: −1, +1, −1, ...;  user-defined: hamr:bit-sequence;  trimmed or padded with 0 (no field)
```

BL = `hamr:bit-size`, TW = `hamr:track-size`, pad = `hamr:track-padding`, NPS = the laser-to-pole distance. The
lead-in brings the laser from half a bit plus NPS before the film to x = lead; during bit b the laser centre crosses
[lead + b·BL, lead + (b + 1)·BL). Bundles of hamrvis 1.1.0 and earlier have no lead (nl = 0).

*Large run, from its input*: v = 50 m/s, dt = 1 fs, so step_nm = 5e-5 nm. nb = 6 / 5e-5 = 120,000.
ne = round(3 / 5e-5) + round(5 / 5e-5) = 160,000. bits_per_track = floor(199.9 / 6) = 33.
max_tracks = floor(59.9 / 58) = 1 and n_bits = 35, so 1 track. nt = 33 × 120,000 + 320,000 = 4,280,000 steps.
Track y = 29 nm. The input asks for 35 single-tone bits; the sequence is trimmed to 33. The laser is on for 4.28 ns,
then 10 ps at 300 K: the run ends at 4.29 ns.

### Laser temperature

```
T(x, y, step) = Tmin + (Tmax − Tmin) · exp(−(x − x_L)² / 2σx² − (y − y_L)² / 2σy²)   while the laser is on, else Tmin
σ = FWHM / √(8 ln 2)
peak T at a point (viewer): the same Gaussian at the closest laser position over the whole run, on any track
```

*Large run*: FWHM 30 nm gives σx = σy = 12.740 nm; Tmin 300 K, Tmax 700 K. Grain 0 lies 2.092 nm off the track
centre: peak T = 300 + 400 · exp(−2.092² / (2 · 12.740²)) = 694.6 K. The reducer's per-grain peak (the maximum over
grain frames at the grain centre) is also 694.6 K: at 50 m/s the laser moves 0.05 nm between frames.

There are two definitions of peak T: the grains view colours a grain by the reducer's per-grain maximum over frames at
its centre; the atom views and the film tooltip use the analytic maximum at each point. They agree to rounding when
frames are dense compared with σ/v.

### Field trapezoid and field box

VAMPIRE's bit loop sets |H| = |H_previous| + increment, with increment (Hmax − Hmin)/rise for the first rise steps and
−(Hmax − Hmin)/fall for the last fall steps of each bit (`update_field_time_trapz_profile`), starting from 0 after the
lead-in. So the plateau is **Hpeak = Hmax − Hmin**, not Hmax:

```
|B| = min((i + 1) / rise, 1) · Hpeak             step i = 0 ... nb − 1 of the bit
|B| = (nb − 1 − i) / fall · Hpeak                over the last fall steps
B   = |B| · sign(bit) · u                        u = sim:applied-field-unit-vector; the z field is B · u_z
```

An input that sets only `sim:applied-field-strength` keeps VAMPIRE's defaults Hmax = +1 T and Hmin = −1 T and writes
at 2 T; the large run is such an input. Its field unit vector is (0, 0, −1), so a sequence entry −1 means a field
along +z.

The field acts only inside a box around the pole, which trails the laser by NPS (`field_profiles.cpp`):

```
|x − (x_L − NPS)| ≤ head-field-x / 2    and    |y − y_L| ≤ head-field-y / 2     (box limited to the film)
```

*Large run*: the box is 14 × 22 nm, centred 5 nm behind the laser, so it spans 12 nm behind to 2 nm ahead of the
laser centre. The track centre cools through the freezing temperature 10.18 nm behind the laser (section 7), inside
the box, so a grain freezing on the track centre does so under the full field of the bit being written. Off the track
centre the freezing isotherm is closer to the laser (it is an ellipse).

### Bits written: from the log, or from the old loop

Earlier VAMPIRE versions started the bit loop after the lead-in but ended it at bits_per_track · nb steps into the
track, so with a lead-in of a bit or more they wrote `ceil((bits_per_track · nb − ne) / nb)` bits per track and left
the field off over the rest; the current loop writes every bit. hamrvis takes the count from the run's own log: the
distinct "Written bit N" lines before the first "Head position at end of track" (`written_source = "log"`). Without a
whole track in the log it uses the old formula and adds a note (`"formula"`). Bit b < w of track t takes sequence
entry t · w + b; cells b ≥ w get 0. VAMPIRE also places each track at floor(bits written so far / bits_per_track), so
with lost bits later tracks fall on earlier ones; hamrvis models that.

*Large run*: the log has 32 "Written bit" lines, and the old formula agrees: ceil((33 × 120,000 − 160,000) / 120,000)
= ceil(31.67) = 32. VAMPIRE printed "Bits to be written: 33". The viewer shows 32 of 33 and the tab "32 bits, 50 m/s";
the 33rd cell has no field. *Scale writes*, made with the current loop: 33 of 33.

### The head model against VAMPIRE's record

At reduce time each write is compared with whatever VAMPIRE recorded (`Hamr.check`), shown under Run details:

- `B_applied` of the output table, at every row whose printed time resolves a single step. VAMPIRE prints 6
  significant digits, so beyond about 10^6 steps a printed time no longer names one step; such rows are left out and
  counted. Agreement within a relative 1e-5.
- Logged head positions: after bit n the log says "Head moving to position: x nm, y nm"; the model gives
  x = −BL/2 − NPS + (j + 1) step_nm with j = ne + (n mod w + 1) nb + 1. In a job continued from a checkpoint only lines
  after "continued from checkpoint" count, since the replayed loop logs a stale head.

With neither the check says there is nothing to compare; any difference also becomes a note on the run and a warning
in the reduce log.

*Large run*: no `B_applied` column; all 32 logged positions agree, largest difference 1.0e-4 nm in x (the log's
printing precision), 0 in y. Scale writes: all 33 positions, the same. *chain*: all 1,953 `B_applied` rows agree,
largest difference 2.2e-16 T; 3 positions, 8.9e-16 nm.

Checked by `FieldModel.test_matches_vampire_output` (to 1e-12 T), `test_bits_lost_to_a_long_lead_in`
(`tests/fixture-leadin`: 6 reported, 4 written), `test_fixed_bit_loop_writes_every_bit`,
`test_default_peak_is_hmax_minus_hmin`, `TrackRules.*`, `HeadCheck.test_a_wrong_model_is_caught`,
`NewScenarios.test_head_field_matches_vampire_in_every_write`, `Reduce.test_viewer_model_matches_python` (`Model`
against `Hamr`, in node), and the viewer readout tests (clock against the independent `Head`).

## 7. Write analysis (interpreted)

The reducer turns each grain's m_z = m_z·|m| trace into an outcome (`reduce.write_analysis`; thresholds
`THRESHOLDS`, changed with `--decision`, `--heated`, `--settled`, `--full-field`). It reads the stored grain series
(`grains.i16` / `grains.f32`) after it is written, a block of frames at a time, in two passes per track write: the
hot windows, the final direction and the lowest |m|, then (once the levels are known) the last frame not yet
decided. `Scale.test_window_statistics_match_the_whole_series` checks the passes against whole-array formulas.

### Track writes: one analysis per track write

A head writes one track at a time. In a run that writes several tracks (the head sweeps one track after
another), `write_analysis` computes the analysis **once per track write** — one contiguous period
during which the head writes a single track: the contiguous runs of one track of the head's `laser_tracks`
(recorded for MARS/LLB; `Hamr.head`'s own track sequence for VAMPIRE), `reduce.write_windows`, over the lead
column's steps. A grain heated in two different track writes (one near the boundary between two tracks, under a
wide laser) keeps a **separate decision for each**: its own final direction within that write, decision frame,
T_dec, B at the decision, category and intended bit — a boundary grain's one decision is no longer conflated
across the two writes. Everything below applies per track write: categories and score over the write's grains
(`write_windows`'s frame range), T_f the write's freezing population (heated and settled **at the write's
last frame**, on its track), the freeze lag, the freezing-temperature distribution and its switching
curve, and `hamrvis jitter` (transitions, erasure and curvature of the write's own track; a grain of another
track is not scored against that write's lag at all).

In the viewer, the film puts the track writes together: each grain is shown with its decision from the write of its own
track (the last one, if a track was written twice), scored at that write's lag, and each track's bit
cells use that write's lag and T_f band. So the film's marks, the Bits lane, the inspector and the run's facts ("grains
correct", "bits correct", one T_f and lag per track) do not depend on which track write the Write analysis shows; a grain's
decisions in other track writes are listed beside its own in the inspector.

Manifest shape. A write of one track keeps the entry's single-write shape: run-level `freezing` and
`freeze_lag_nm` and one `analysis` block (and each component's `analysis` and `summary` on `entry["components"]`).
A write of several tracks has `entry["analysis"]` as a **list** of one block per track write and no run-level `freezing`;
each block carries `track` (the write's track), `window` (its [t0, t1) in **nanoseconds**, so short writes do
not round to 0), `freezing`, `freeze_lag_nm`, `analysis` (grains, thresholds, `freeze_t`), `notes` (e.g. no lag)
and, for a film of several components, `components` (one per component, the recording layer first: its
`summary`, and a component with its own grain series also its `analysis`). `entry["jitter"]` is a list aligned with the blocks, one
`hamrvis jitter` result per track write (each tagged `track` and `window`). The viewer builds one view per track write —
*Track k (t0–t1 ns)* — selectable in the Track write control (*Auto* follows playback); the grain inspector and life story show the
decision of every track write for a grain it heated.

Checked by `tests/test_llb_two_track` (a synthetic two-track MARS/LLB run: two track writes, a boundary grain with
one decision per, the other track's grains scored with no intended bit there, per-write T_f and jitter) and by
`Bundles.test_tf_is_the_on_track_median` / `test_jitter_*` (per-write recomputations on the two-tracks VAMPIRE
scenario).

### No magnetic atoms, erased, decided, undecided

| Quantity | Definition | Default |
|---|---|---|
| no magnetic atoms | a grain with 0 magnetic atoms (from the coordinates; without them, \|m\| = 0 in every frame), such as a non-magnetic layer VAMPIRE gives a grain ID, for which `grain.txt` holds 0. Category `empty`, left out of everything below | |
| final direction | sign of m_z at the last frame | |
| hot window | the frames in which the laser temperature at the grain centre is at least T_min + *hot* · (its peak − T_min), the peak taken over the window's frames. Everything before it is ignored: a run that starts from an unequilibrated, nearly disordered state no longer reads as erased and decided at the ambient temperature | *hot* 0.8 |
| erased | the lowest \|m\| in the hot window is below *heated*, and the peak is above T_min + 5 % of the laser's rise | auto |
| decision moment | the frame after the last frame, from the start of the hot window on, with (final sign) · m_z < *decision*: after it the grain never comes back. A erased grain whose m_z never falls below *decision* there (it kept its direction) decides at its lowest \|m\| in the hot window | auto |
| undecided | erased, and \|final m_z\| < *settled*: still disordered at the end | 0.3 |

**The |m| levels *heated* and *decision* are set from the write itself** (`reduce.auto_thresholds`), unless
`--heated` / `--decision` give them. A grain that is erased right through has |m| near 0 at its peak, but a film with a higher-Curie-temperaturelayer (a cap that stays ordered while the recording layer is erased) keeps the grain's |m| well above it (0.15 to 0.2 in
the CGC writes), so the fixed 0.1 / 0.05 would leave every grain "not erased", and a grain that only warmed to 320 K
was hard to tell from one that erased. Per track write: the *floor* is the 25th percentile of the lowest hot-window
|m| of the hottest grains (on the write's track, peak rise ≥ 90 % of the highest there) and *cold* the median of the
grains' highest |m|; *heated* = floor + 0.1 (cold − floor), *decision* = floor + 0.05 (cold − floor), which for a
film that is erased right through (floor ≈ 0, cold ≈ 0.8) is about the old fixed 0.1 and 0.05. When cold − floor < 25 % of
cold (nothing erased far enough to scale from) the fixed 0.1 and 0.05 are used. The manifest's `thresholds` hold the
levels used, `hot`, and `auto: {floor, cold, n}` when they were set this way. *peakT* and *minM* in the per-grain
results are the window's peak temperature and the lowest |m| in the hot window.

Measured on bundles reduced before this rule, analysed again: a FePt + CGC write had 586 of 2126 decided grains
at T_dec < 320 K, from the unequilibrated first frames; now none (T_dec 488 to 620 K, 1st to 95th percentile; floor
0.15, cold 0.80; T_f 590.7 → 597 K). A plain FePt write had 322 below 320 K, now none, and 193 grains
peaking at only 450 to 500 K whose lowest hot-window |m| is 0.39 to 0.51 are no longer counted as erased. A MARS/LLB
write is erased right through (floor 0.004): T_f 516.5 → 519.2 K, categories almost unchanged. Checked by `HotWindow.*` (a
disordered first frame changes nothing; a 0.2 |m| floor moves the levels and the same grains are erased) and
`Scale.test_auto_levels_follow_the_floor`.

*Large run, grain 0*: the levels set from the write are *heated* 0.081 and *decision* 0.042 (floor 0.004, cold
0.773). The grain has no direction while the laser passes, and its m_z last sits below 0.042 at 2.871 ns. The decision
moment is the next frame, 2.872 ns (frame 2871, step 2,872,000), when the laser centre was 9.397 nm ahead of it and
the laser temperature at its centre was 600.6 K. Final m_z +0.756.

### Categories: the head field at the decision

```
B_head = head field at the decision step (whether or not the box covers the grain)
zero-field ("field off")   if B_head = 0
reversal ("field reversal") if |B_head| < full_field · Hpeak  (0.4: during a ramp)
full-field ("full field")  otherwise
also stored: Bz at the grain (0 outside the box), T at the centre, distance behind the laser x_L − x_g, offset y_g − y_L
```

| Category | Large run | ✓ | Scale, window | ✓ | Scale, full | ✓ |
|---|---|---|---|---|---|---|
| not erased | 261 | | 263 | | 264 | |
| full field | 142 | 95 | 145 | 100 | 144 | 94 |
| field off | 10 | 0 | 4 | 1 | 4 | 1 |
| undecided | 2 | | 3 | | 3 | |
| no magnetic atoms | 1 | | 1 | | 1 | |
| field reversal | 0 | | 0 | | 0 | |

"Full field" means the head field, not the field at the grain: in the large run 12 of the 142 full-field grains
decided outside the box (3 of them ✓). The inspector shows both values and says "(outside the field box)". *chain*:
grain 1 is full field (head −1.5 T) with 0 T at the grain.

### Freezing temperature

```
T_dec = laser temperature at a grain's centre at its decision moment
T_f   = median T_dec over the freezing population: erased grains with |final m_z| ≥ settled, on-track
        (|y_g − track centre| ≤ TW/2, the part of the film the drive aims at), whose T_dec was above
        Tmin + 5 % (Tmax − Tmin) (decisions under the laser, not thermal flips far from it)
        n = number of those grains
--freezing-temperature T replaces it ("given on the command line")
stored as freezing {T, kind: "inferred" | "given", n, source}
```

It is an effective value for this head speed and thermal profile, read from the run, not the equilibrium Curie
temperature T_C of the material: a grain sets its direction as it cools through a temperature that depends on how fast
it cools and on the head field. If it does not lie between Tmin and Tmax, the grains are scored with no lag and the run gets a note.
On a write of several tracks there is one T_f per track write (its own track and own frame range), stored in the
write's block instead of at the run level. Bundles of hamrvis 1.1.0 and earlier store it under `Tc` (and `Tc_n`, `Tc_source`, `Tc_kind`).

In hamrvis 1.0.0 and earlier the median was taken over every track and every dy. Grains off the track sit in the
cooler wings of the laser and pulled it down (in a one-track PRBS-7 write: 573.4 K over 818 grains,
577.0 K over the 432 on-track ones). `hamrvis jitter` brings such a bundle to the on-track T_f (section 7, "Jitter and
side-track erasure").

| | Large run | Scale, window | Scale, full | chain |
|---|---|---|---|---|
| T_f | 590.6 K | 591.7 K | 594.1 K | 567.7 K |
| n | 152 | 149 | 148 | 2 |
| freeze lag | 10.182 nm | 10.124 nm | 9.989 nm | 2.355 nm |

A T_f from two grains (chain) is a weak estimate, which is why Run details gives the number of grains.

### Freeze lag and the intended bit

A grain freezes where the laser has cooled it through T_f, a distance behind the laser centre. On the track centre:

```
lag = σx · √(2 ln((Tmax − Tmin) / (T_f − Tmin)))        0 if T_f is not between Tmin and Tmax (with a note)
lag(dy)             √(lag² − (σx/σy)² dy²), 0 beyond the isotherm's reach   (dy = y_g − centre of the grain's track)
bit of grain g      b = floor((x_g + lag(dy) − lead) / BL)   on its track t = floor((y_g − pad) / TW), clipped
intended direction  = sign(sequence[t · bits_per_track + b] · u_z),   0 outside 0 ≤ b < bits_per_track
```

So bit b's cell covers [lead + b·BL − lag(dy), lead + (b + 1)·BL − lag(dy)): the cells sit a lag upstream of where the
laser was when the bit's field was on, and curve like the T_f isotherm, because off the track centre a grain is cooler
and cools through T_f nearer the laser. In hamrvis 1.0.0 the cells were straight (lag(dy) = lag); a bundle reduced
then is rescored by the viewer, and `hamrvis jitter` stores the curved scores in it. The first cell starts on the film
when lead ≥ lag; when it does not, the reduce adds a note with the lead-in that would have been enough
(`hamr:lead-in-length = ⌈lag⌉ nm`). With lead = FWHM_x / 2 the condition lead ≥ lag reads T_f ≥ (Tmin + Tmax) / 2,
which `hamrvis inspect` reports before a run. (A MARS/LLB run's cells start at its recorded origin `bit_x0` instead
of the lead-in.)

*Large run, grain 0*: lag = 12.740 · √(2 ln(400 / 290.64)) = 10.182 nm; 2.092 nm off the track centre,
lag(dy) = √(10.182² − 2.092²) = 9.965 nm. Grain 0 at x = 126.203 nm: b = floor(136.168 / 6) = 22 (bit 23). sequence[22] = −1 and u_z = −1, so intended +z. At its decision the head was on
the plateau of bit 22 with B = −2 T, so Bz = +2 T inside the box: full field. Final m_z = +0.753: ✓. Its distance
behind the laser at the decision, 9.40 nm, is close to the lag; over all erased grains the median is 8.30 nm, since
grains off the track centre freeze nearer the laser.

### The score

```
correct  = category not unheated, empty or undecided;  intended ≠ 0;  sign(final m_z) = intended
score    = correct / erased grains with intended ≠ 0          "erased grains written as intended"
left out = erased grains with intended = 0 (outside every bit cell), counted beside the score
```

| | Large run | Scale, window | Scale, full | chain |
|---|---|---|---|---|
| erased | 154 | 152 | 151 | 5 |
| left out (outside the bits) | 12 | 5 | 5 | 2 |
| score | 95 / 142 (66.9 %) | 101 / 147 (68.7 %) | 95 / 146 (65.1 %) | 2 / 3 |
| score with no lag | 83 / 149 | 84 / 152 | 87 / 151 | 1 / 4 |

In the large run the 12 left out lie in bit 33 (never written) or beyond the 33 bit slots. Its track is much wider
than the hot band (58 nm against an isotherm reaching 10.2 nm from the centre), so the curved cells matter: with
straight cells at the same lag the score would be 114 / 140 (see Known limits). The two scale writes start
from the same relaxed state and differ only by thermal noise; their scores and lags agree within that.

### The lag control, rescoring and the score-against-lag chart

The viewer scores the write again at the lag chosen in the Write analysis section (`scoreGrains`, a port of the
reducer's assignment): category, decision and final sign do not depend on the lag; only the bit, the intended
direction and "correct" change. Options: *measured* (`jitter.measured_lag`, the default when the bundle has one),
*inferred* (the bundle's lag, or *from the given freezing T*), *none* (0 nm), *custom*,
*from bit centres*: bit b is centred at (b + 0.5)·BL − lag, so given centres x_b the lag is the mean of
(b + 0.5)·BL − x_b. This is viewer state only; the bundle never changes. Every lag-dependent view follows it (grain
outcomes, "m_z vs intended", bit cells, bit polarity, the bits lane, the read-back's intended transitions, Save PNG) and
states the lag and its source.

The chart evaluates 151 lags from 0 to max(3 BL, 2 × inferred lag). *Large run*: highest 126 / 142 at 11.68 nm; the
inferred 10.18 nm gives 95 / 142. Its transitions can be fitted to no isotherm (section 7, "Measured lag"), so it has no
measured lag and opens at the inferred one. The denominator moves with the lag because cells move over the film's ends. An
alternating sequence repeats every 2 BL (12 nm here), so the curve does too: a high score cannot tell lag L from
L + 2 BL. The inferred lag comes from T_f, not from the curve, so it is not affected; a custom or bit-centre lag can
land on the wrong peak.

Checked by `Bundles.test_viewer_scores_grains_as_the_reducer` (every grain's bit, intended direction and outcome at
the bundle's lag), `test_viewer_rescores_at_another_lag`, `ViewerFidelity` (the score at the inferred lag and at none,
recomputed in Python) and `ViewerReadouts` (the chart's series).

### Bit cells and bit polarity

Bit polarity measures a bit, not a grain: the mean m_z over the bit cell inside the band hot enough to be written.

```
band half-width  h = σy · √(2 ln((Tmax − Tmin) / (T_f − Tmin)))      (whole track width TW if there is no T_f)
cell (t, b)      x in [lead + b·BL − lag(dy), lead + (b + 1)·BL − lag(dy)),   dy = y − (pad + (t + 0.5) TW),   |dy| ≤ h
parts            grain-map pixels whose centre lies in the cell, counted per grain: on the film only
cell m_z         Σ pixels_g · m_z,g / Σ pixels_g                     at the current grain frame
bit matches      intended ≠ 0, the cell has pixels, sign(cell m_z) = intended
```

Without a grain map, grains whose centre lies in the cell count, weighted by atom count. The overlay draws the cell
borders shifted by the lag, the band in solid lines and, with *Bit polarity*, each cell's outline in the colour of its
mean (grey below |m_z| 0.05) with ✓ or ✗.

*Large run*: h = 10.182 nm (equal to the lag, as σx = σy). 27 of 32 cells match at the end; 32 because cell 33 was
never written (cell 1 reaches the film off the track centre, where the curved cells start further downstream). At no
lag: 23 of 32. Cell 23 holds 1,330 pixels of several grains (grain 0: 322, grain 321: 222, grain 256: 178, grain 73:
135, ...); mean m_z +0.322, intended +z: ✓. *Scale writes* (all 33 bits written): 30 and 29 of 33; at no lag 23 and 26
of 33.

Checked by `ViewerFidelity`: the page's cell list (every cell's grains and pixel counts) and bit count at the end
equal a Python recomputation from the bundle at both lags.

### Bits lane, "m_z vs intended", space–time, decision positions

- **Bits lane**: one row per track. Each bit at [lead + b·BL − lag, lead + (b+1)·BL − lag) shows the intended arrow and, under it,
  the share of its erased grains (by grain centre) whose current sign matches. Counts stay grey until one of its grains
  has passed its decision step, since before that a grain matches only because of its starting state. The box marks the
  bit under the head. Hover gives "✓ at t" (current sign) and "✓ at end" (the outcome).
- **m_z vs intended**: m_z × intended on a green–ochre map; grains with intended 0 or never erased are grey. In a
  later run it uses the reference write's analysis.
- **Space–time**: one row per erased grain (all grains with the box ticked), sorted by track then x, time left to
  right; the dashed line is the step when the laser centre passed each grain's x, ticks are decision moments, strips
  along the top are the bit windows. Above 16,384 frames or 64M cells it is resampled: each image pixel holds the
  extreme of its frames and grains furthest from the pixel before it.
- **Decision positions**: each decided grain in a cell at (distance behind the laser, offset from the track centre),
  ✓ or ✗ (hollow: off the track, |y − track centre| > TW/2, so not in T_f), with the T_f isotherm (dashed)
  x = σx √(2 ln((Tmax − Tmin)/(T_f − Tmin)) − y²/σy²): where the laser model puts T = T_f, so where a typical grain
  decides. Grains decide a little inside it on average, which is why the median measured distance (8.30 nm in the large
  run) is below the lag. With a measured lag it also shows the T_write isotherm (dotted green), where the transitions
  lie, and with a switching curve that fits at the lag in use (R² ≥ 0.2) the T_sw isotherm. The band of median T_dec
  ± 1σ shown before was dropped: its median front was the T_f isotherm itself, and the spread of T_dec is in the
  freezing-temperature histogram and the thermal model's σ_T.

### Jitter and side-track erasure

`hamrvis/jitter.py` works on a finished bundle alone. `hamrvis reduce` runs it as its last step for every HAMR write
(`reduce.jitter_stage`, at `--jitter-lag`, measured by default; a failure there is noted on the run and leaves the
bundle complete), and `hamrvis jitter <bundle>` runs it on an existing bundle, so a run need not be reduced again. The
result is stored under the run's `jitter` key, and the viewer shows it at the end of the Write analysis section. It first
brings a bundle reduced by hamrvis 1.0.0 or earlier to the on-track T_f: T_f, the lag and every grain's bit, intended
direction and outcome are recomputed from the stored analysis, as the reducer now does (not when T_f was given with
--freezing-temperature, or when --lag gives a lag in nm).

**Transition jitter.** Jitter is the scatter of where the transitions are written, about their mean position. Each
transition is located as a reader sees it: from the cross-track mean of the track's on-track pixels, not grain by grain.

```
profile m(x)        mean m_z of the grain-map pixels with |y − track centre| ≤ TW/2 in column x, last frame
transition          bit b − 1 → bit b of a track, both written (intended ≠ 0) with opposite polarity
intended x_b        b·BL − ⟨lag(dy)⟩: the curved boundary b·BL − lag(dy) averaged over |dy| ≤ TW/2, as a detected
                    transition is (a cross-track mean). The edges of a curved boundary lead its centre, so this lies
                    ahead of b·BL − lag by lag − ⟨lag(dy)⟩ (`intended_lag_nm` is ⟨lag(dy)⟩)
window              x_b + δ − r_before·BL/2 … x_b + δ + r_after·BL/2   (middles of the runs either side; runs in
                    bits). δ = median (detected − intended) of a first pass with δ = 0, so the windows are centred on
                    where the transitions are written, not where the T_f lag puts them
detected x0         --detector centroid (default): the centre of the change between the window's end levels a, b
                    (means of its outer tenth): x0 = x_first + ∫ (m − b)/(a − b) dx. A sharp step gives the step, an
                    erf its centre, a staircase of grain-sized steps the mean of the steps weighted by their heights
                    --detector erf: the centre of the least-squares fit m = B + A erf((x − x0)/(√2 w)); with a few
                    grains across the track the profile is a staircase and the fit is a compromise. The fit is made
                    either way, for the transition width w
left out            window off the film; the laser had not passed the window by σx √(2 ln 20) at the last frame (a
                    partly written track); |a − b|/2 < 0.1 (no transition written); the change the wrong way; x0
                    within a pixel of the window's end; the first --skip-first of the track
residual            x0 − x_b (positive: downstream, the head's direction)
jitter              std(residual) (n − 1), with relative statistical uncertainty 1/√(2(n − 1))
mean position       mean(residual): 0 when the transitions lie on the isotherm of the lag in use. It is subtracted
                    from the jitter; a nonzero value says that isotherm puts the boundaries in the wrong place
pattern             mean residual by the run before and by the run after (NLTS-like shifts)
```

Both detectors resolve half a grain-map pixel (a sharp step lies anywhere between two pixel centres). Checked by
`tests/test_jitter.py`: an erf's centre and width, a staircase's weighted centre, transitions moved by known amounts
(each within half a pixel, the jitter within a quarter pixel), transitions all 3 nm upstream on 1-bit runs (found by
both detectors once the windows follow them), and transitions past the laser's reach left out.

**Granular (MARS/LLB) writes are read on the pixel mesh.** A granular run has no grain map — the film is read on
the pixel mesh instead (`pixel_profile`, the grain cell polygons rasterised at `--pixel`, default 0.5 nm; column x
= the area-weighted m_z|m| of the track's band at the write's last frame, NaN where no grain covers it). The same
transition search runs on it, track write for track write, so MARS and VAMPIRE go through the same analysis on the same kind
of data: pixel columns. And a granular track write's lag is the **transition lag** of the write (`transition_lag`,
`lag_source "transition"`): run the search at the track's own T_f lag, shift by the mean of
(detected − intended), re-measure. It is stored where `measured_lag` sits (the write temperature T_write follows
from it) but has no error band — it is a read, not a fit. VAMPIRE track writes keep the grain-map profile and the
isotherm-fit lag (`--lag measured`, the default for `hamrvis jitter`); an explicit `--lag tf` or a numerical
`--lag` is honoured for both. The per-write curvature, erasure and thermal model all
follow the write's lag as before, so their numbers change with it.

**Transition curvature.** The laser is round, so off the track centre a grain is cooler and cools through T_f nearer
the laser: the freeze lag at a distance dy from the centre is where the T_f isotherm lies,

```
lag(dy)             √(lag² − (σx/σy)² dy²)     (0 beyond the isotherm's reach)
```

and a transition's edges lead its centre. It is measured, not assumed:

```
bands               --slices N (default 6) bands of dy across the track, |dy| ≤ TW/2
per band            every detected transition located again (centre of the change) in the band's own cross-track
                    mean, same window, centred on the whole track's detected position; position − that position
shape               mean and standard error per band over the transitions
fit                 a + c dy² (least squares weighted by the number found): bow c (TW/2)² (how far the track edges
                    lead the centre), radius 1/(2c) at the centre
model               −lag(dy) + its mean across the track: bow lag(0) − lag(TW/2), radius σy² lag / σx²
```

Curvature also moves the track-averaged transition forward of the centre-line lag, by lag − mean lag(dy) over the
track (`model_mean_position_nm`); the intended positions include it. Checked by
`test_jitter.CurvedTransitions`: transitions drawn on the isotherm come out on it in every band (within a pixel), with
the model's bow and mean position.

**Measured lag and write temperature (`--lag measured`).** T_f is when a typical grain starts to order in its final
direction; the boundary between bits is set later, when grains are cold enough that the reversed field no longer moves
them. So the transitions need not lie on the T_f isotherm. `--lag measured` finds the isotherm they do lie on:

```
first pass          everything at the T_f lag; per band of dy the transitions' mean position against b·BL − lag_Tf,
                    P_i = mean position + band mean (the curvature bands above)
model               the isotherm with centre-line lag L: lag_Tf − mean over the band of √(L² − (σx/σy)² dy²)
fit                 L minimising Σ w_i (P_i − model_i(L))², w = 1/sem² (the number found without a sem), on a 0.005 nm
                    grid; error where χ² rises by max(1, χ²_min/(bands − 1))
write temperature   T_write = Tmin + (Tmax − Tmin) exp(−L²/2σx²), its error from dT/dL
then                every lag-dependent result at L: intended positions, windows, curvature model, overwritten
                    (curved cells), thermal model gradient. The bundle's T_f, lag and stored scores are not changed;
                    the viewer's freeze-lag control offers the measured lag, and Score against lag and Decision
                    positions mark it and its isotherm
```

When the best lag is the first or last one tried, no isotherm fits: there is then no measured lag, and the T_f lag is
used, with a note. This happens on a track much wider than the hot band, where most bands lie beyond every isotherm's
reach (the large run and both scale writes: the fit ran to lag 0, T_write = T_max). The mean position fixes where the
transitions sit and the band-to-band shape how they curve, so both enter. Windows
first try the intended positions; if fewer than half the transitions are found, the window shift across ±1 bit that
finds the most is used, so a lag that is off by most of a bit is still recovered. Checked by
`test_jitter.CurvedTransitions.test_measured_lag_is_the_isotherm_drawn` (transitions drawn on a 6 nm isotherm found
from 4, 6 and 8 nm) and `ShiftedTransitions` (transitions 7 nm upstream of their intended places found).

**The switching curve depends on the lag.** P(correct | T_dec) = Φ((T_dec − T_sw)/σ_sw) is fitted to whether each
grain of the freezing population ended in its intended direction, and the intended direction is that of the bit cell
the grain is in, so of the lag. The reducer stores the fit at its own lag (`freeze_t.t_sw`, `sigma_t`); the viewer
refits it (`switchFit`, the same least squares on the same grid) at the lag in use, on the same grains it plots, and
gives R² against a constant. Below R² 0.2 the curve is drawn dotted and no T_sw is marked: no single switching
temperature describes the grains at that lag. Checked by `test_jitter.ViewerSwitchFit` (at the bundle's own lag the
viewer's fit is the reducer's). A step at the T_f lag that disappears at the measured lag says the grains counted wrong
were those between the two boundaries: still soft when the field reversed, they followed the next bit, decided late
(cold) and sit where the transitions really are.

**Thermal model.** The usual model of this jitter is σ_x ≈ σ_T / |dT/dx|: the spread of the temperatures at which
grains freeze divided by the thermal gradient where they freeze. hamrvis jitter computes it and compares it with the
measured jitter (`thermal_model` in the result):

```
σ_T                 standard deviation of T_dec over the freezing population (the grains T_f is the median of)
|dT/dx|             (Tmax − Tmin) exp(−lag²/2σx²) lag/σx²: the laser profile's gradient on the track centre at the
                    freeze lag (where T = T_f)
predicted σ_x       σ_T / |dT/dx|
difference          100 (measured jitter − predicted) / predicted %   (the viewer shows it green within ±25 %)
```

The prediction is the spread of a single grain's freezing position along the track. A transition is the cross-track
mean over the few grains across the track, which narrows that spread, while grain boundaries add their own (about the
grain size / √12 per grain row); the measured jitter is the test of the model. σ_T is not the width σ_sw of the
switching curve P(correct | T_dec) = Φ((T_dec − T_sw)/σ_sw): σ_sw says how sharply a grain's outcome depends on when it
decides, not how far apart grains freeze. Checked by `test_jitter.Bundles.test_thermal_model` (the gradient against a finite
difference of the profile).

**Field following (`field_follow`).** Down to what temperature does a cooling grain still follow the head field? A
grain that still follows a reversal after it has ordered is written late, by the next bit's field, and roughens the
transition; good media stop following at a high temperature, sharply. Every reversal of the head field in the write
window (`field_runs`: opposite field signs either side of a gap of zeros shorter than both, a ramp through zero) is
a test of the grains it finds:

```
tested     erased in this write (not unheated or empty), on the write's track (|dy| <= TW/2), inside the field box
           at the reversal, past its own peak laser temperature (cooling), and with a direction against the new field
           on the frame before the reversal: m_z|m| against it by the level or more. The level is the write
           analysis's decision level (the write's thresholds.decision, set from the write: 0.04 for the FePt film,
           0.18 with the CGC layer's floor), never below 0.02 (FOLLOW_MIN_MZ)
followed   on the last frame before the field next changes sign or turns off: m_z|m| along the new field by the
           level or more. did not follow: still against it by the level or more. still disordered: in between (a
           grain near its Curie temperature has no direction and its sign is noise), left out of the share and the
           fit and counted apart (n_disordered, per bin disordered). Only that frame counts: a grain that flips to
           the new field and back against it while the field is unchanged did not follow, one that flips just before
           that frame did. A flip back when the field reverses again is the next reversal's test: a grain is tested
           at every reversal it meets while cooling. The field keeps its sign over the whole run of same-polarity
           bits after the reversal, so the time to respond is 1 to several bit periods (one bit is BL / v, 0.49 ns in
           the three test writes: FePt, FePt + CGC, FePt + CGC0 + CGC)
T          the laser temperature at the grain centre on the first frame of the new field (head model, as T_dec);
           the grain cools on while it responds, so one that follows late in a long run switched below this T
fit        P(followed | T) = Φ((T − T_fw)/σ) (reduce._fit_switch): T_fw, the field-freezing temperature, where half
           the cooling grains still follow the field; σ how sharply they stop; 10 % and 90 % points T_fw ∓ 1.28σ
tail       the share still following at T <= T_fw − 3σ: late writes beyond the Gaussian
```

Stored per track write as `field_follow` {n, n_grains, n_reversals, n_followed, n_disordered, bin_K, bins [{lo_K, n,
followed, disordered}], level, t_fw_K, sigma_K, t10_K, t90_K, tail {sigmas, below_K, n, followed},
coldest_followed_K, events {grain, before, start, end, T, followed: 1 / 0 / -1 still disordered}}. Why a direction
level: with the first rule (|m_z|m|| >= 0.02 before, the sign alone at the end) the FePt write's 690 to 700 K bin held
10 tests of which 6 were grains still disordered (|m| 0.03 to 0.07), their sign noise, so the hot end read as grains
not following; with the level, every bin from 650 K up follows 100 % in all three writes, and T_fw, sigma and the tail
are unchanged. T_fw is where grains
stop following the field, so it should sit near T_write, where the transitions lie: in the three test writes they
agree to within 1 K (FePt T_fw 535 K, σ 13 K, T_write 536 K; FePt + CGC 540 K, 14 K, 541 K; FePt + CGC0 + CGC 522 K,
21 K, 523 K). The CGC0 stack's lower and wider freezing, and a tail of 1 % of grains still following below 458 K
(coldest at 420 K, against 510 K and 503 K for the other two), go with its larger jitter (1.34 nm against 1.01 and
1.03 nm over the transitions all three wrote). Unlike T_f, it does not depend on the decision level: it reads the
grain's sign only. Checked by `test_jitter.Bundles.test_field_follow_counts_every_reversal` (a plain recount, grain by
grain), `test_field_follow_finds_a_known_freezing_temperature` (a synthetic film freezing at N(550 K, 10 K): the fit
recovers it) and `test_field_runs`.

**Side-track erasure.** Data in the neighbouring tracks is lost wherever a grain's sign after the write no longer
follows its sign before the laser came: whether it was randomised or overwritten with the bits of the track being
written, the old bit cannot be read back. So "erased" counts both; "overwritten" is the part of it that follows the
written track's bits. Comparing with the first frame would not work for a randomised, non-equilibrated start (grains
are disordered then), so each grain is compared with itself just before the laser approached:

```
before frame        last frame with the laser centre ≥ σx √(2 ln 20) upstream of the grain on its track's pass
                    (the track centre at 5 % of the rise there)
passed              the laser centre went ≥ σx √(2 ln 20) past the grain by the last frame (otherwise left out:
                    not_passed, for a partly written track)
ordered             |m_z| ≥ settled at the before frame (the sign at the last frame is then compared)
dy                  y − track centre; bins of dy and of |dy| (default TW/4, --bin). The viewer plots dy upwards, as
                    the film and Decision positions do
erased (per bin)    1 − mean(sign before × sign after) over ordered grains. 0: every grain kept its sign; 1: no trace
                    of the old signs is left (half the grains flipped, as for a randomised or rewritten film); the
                    share of grains that flipped is erased / 2
overwritten         mean(sign after × the track's bit) over grains in a bit cell: 1 all follow the written track, 0
                    no relation to it. A grain's bit is the cell its own freeze lag lag(dy) puts it in (the cells
                    curve like the T_f isotherm; with the centre-line lag, off-track grains written coherently would
                    be compared with the wrong bit). On the track itself this is the write (written on purpose)
half-widths         |dy| where erased (overwritten) falls through 0.5 going out, interpolated between bin centres,
                    from bins of 3 or more grains
erased beyond edge  erased half-width − TW/2: how far into the neighbouring track data is lost
adjacent track      erased (and overwritten) over TW/2 < |dy| ≤ 3TW/2;  far: |dy| > 3TW/2 (thermal background)
```

Where erased is high and overwritten low, the neighbour's grains were heated enough to lose their order but not written
coherently; where both are high, the head wrote its bits into the neighbouring track. Both lose the neighbour's data.
With several tracks, grains off one track lie on the next and are rewritten on purpose; the numbers then mix both.
Grains near the start of the film whose before frame is before the laser starts, or which were not yet ordered then,
are counted as not_ordered_before.

### The re-analysis of the track written earlier: re-read after each later adjacent write (interpreted)

For **every source**. A multi-track write is analysed per track write: each track write's analysis (Jitter above,
the per-write grain decisions under *Track writes*) is that track's write — and a track written **earlier** can be
degraded by a later adjacent-track write, so its track write additionally carries a **re-analysis** of itself after each
such later sweep. A re-analysis is the track's down-track magnetisation profile at the end of that later sweep —
**and nothing else**: no lag (the lag comes from the write; a re-analysis makes no write measurement), no jitter,
no transitions, no T_dec, no decision plot and no readback of its own (whether a bit reads is a property of the read
chain past the channel code, not of a magnetisation frame). It exists to be looked at: the shape of the profile
after the adjacent write, against the own-write shape. Computed in `hamrvis reduce` (last step, from the finished
bundle) and by `hamrvis jitter` (refreshes a bundle in place): `jitter.llb_reanalyses` for the granular run,
`jitter._reanalyses_windows` for the film grain-map run. Shown in the track write's *Jitter and side-track erasure*
section as *The track's profile, re-read after a later adjacent write*, with a state selector (own write, or the
re-read after each later adjacent-track write) and the own-write bit cells beneath at the stored lag.

```
re-analysis of a track t (one block per later adjacent sweep s)
after                s: the track the laser then wrote
adjacent             film grain map:  |track_y[t] - track_y[s]| <= 1.02 x TW
                     granular (MARS):  s later than t in llb.write_order and
                                       |centre_y[t] - centre_y[s]| <= 1.02 x TW (centre y from llb.tracks)
frame                the end of sweep s: for granular runs the last writer-trajectory row the head is on track s,
                     read at the nearest grain-series frame (argmin of the frame-time distance; the two agree when
                     grain_every = 1); for film grain-map runs the later track write's last frame
profile              the down-track band-averaged magnetisation of t at `frame`, stored as {x0, dx, m} (m a column's
                     mean, null where no magnetised pixels): for granular runs the pixel profile of t's band at that
                     frame (the same pixel_profile the write's own analysis reads — the grain cell polygons
                     rasterised at --pixel, default 0.5 nm); for film grain-map runs t's grain-map profile
                     (track_profile) with the grain series' m_z at that frame
storage              the track write's jitter result: `reanalyses: [{after, frame, profile} ...]`; the last-written and
                     non-adjacent tracks carry `reanalyses: []`, a write of one track no key at all
```

Stored on the bundle: the `reanalyses` blocks only (the profiles are JSON-serialised in the manifest); `pixel` is
the mesh geometry `{x0, y0, nx, ny, pitch}` and the own-write profile is the write's `profiles[0]` (already the
pixel profile for granular runs). Everything in a re-analysis is interpreted by hamrvis
(only the grain series and the recorded trajectory are recorded). The same `pixel_profile` and `transition_lag`
feed the per-write jitter (above, "Granular (MARS/LLB) writes are read on the pixel mesh"): the track write and the
re-analyses of its track read the same mesh — the write at its own last frame, a re-analysis at the later sweep's
end.

## 8. Read-back runs (recorded)

A dipole run writes `dipole-field.txt`: one row per macrocell with ID, atoms in the cell, the atoms' centroid
(x, y, z), moment, and Bx, By, Bz in T. The centroid is not the cell centre, so hamrvis grids by cell ID
(`reduce_dipole`):

```
cell size per axis   cells:macro-cell-size or -x/-y/-z (last line wins; default 10 Å)
cells per axis       n = ceil((L + 0.01 Å) / cell)       IDs x-major, z fastest:  id = (ix · ny + iy) · nz + iz
stored               dipole.f32 [3, nz, ny, nx],  dipole_atoms.u16 [nz, ny, nx]    (0 atoms: a field-probe cell)
cell i spans         i · cell to (i + 1) · cell
```

VAMPIRE numbers ceil((L + 0.01 Å)/cell) cells per axis (`src/cells/initialize.cpp`), with L its own film size: along a periodic axis the input size rounded up to whole unit cells (`src/create/create.cpp`). When L is a whole number of cells the last cell per axis starts at the film edge. The viewer draws
(nx − 1) × (ny − 1) cells and offers nz − 1 sensor heights. The reducer refuses a file whose row count or ID order does
not match.

- **Stray B_z**: B_z of one cell layer (*Sensor z*, default round(0.55 Lz / cell)), on a green–purple map scaled to
  the 99.5th percentile of |B_z| in that layer, with the grain boundaries multiplied over it at 18 % for orientation.
  The hover gives Bx, By, Bz of the cell under the pointer.
- **B_z x–z**: B_z of the cell row at the section line, z vertical (stretched), with dashed lines at the sensor height
  and the film top = z0 + (nz − 0.5) · a_z of the snapshot grid (this run's, or the reference write's).
- **Read-back**: for each x cell, the mean B_z over cell rows whose centre lies within half the reader width of the
  section line, at the sensor height. Dotted lines mark the intended transitions of the reference write under the
  section line: x = lead + b·BL − lag wherever sequence entry b differs from entry b − 1, at the lag in use.
- **Bits read** (`fieldBits`): for each bit of the track that "bits correct" counts, lying whole on the film, on a track
  already written in the state read: the waveform at the bit centre x = (b + ½)·BL − lag (linear between cell centres);
  threshold th from th₀ = mean of the samples, then th = (mean above th + mean at or below th)/2 until it settles; field
  direction up where the sample > th. Written: the sign of the mean m_z, at the state read, of the grains in the bit's
  grain-map pixels within the reader band (the same strip as the field). Separation/noise = (mean of the samples of
  intended-up bits − mean of intended-down bits) / √(½ (var_up + var_down)).

*Production capped run* (sensor 16.5 nm, reader 10 nm, lag 12.56 nm, 66 bits per track): separation/noise 6.7 for
track 2 after its own write, 6.9 and 6.0 for tracks 1 and 2 after track 1, 7.4, 4.9 and 6.7 at the end; the one bit
that differs is track 2's bit 34 at the end, written wrong under the reader (by its neighbours) and read as written.

*Large run, read*: 201 × 61 × 21 cells of 1 nm. Cell layers 0–9 hold atoms, 10–20 none (probe cells). The default
sensor height is cell round(0.55 × 20) = 11, shown as 11.5 nm (the cell centre); the film top is 39.5 × 0.25 =
9.875 nm. Colour scale ±289 mT. The default reader band, y = 29 ± 5 nm, takes cell rows 24–33; the waveform runs from
−181.6 to +211.7 mT (scale reads: −203.8 to +213.6 mT after the window write, −209.5 to +206.4 mT after the full one).

Checked by `Parsing.test_dipole_cells_default_to_vampire_size`, `Bundles.test_reads_compare_with_the_write_before_them`,
verify's "dipole cells" checks, `ViewerReadouts` (stray-field tooltips, the waveform series) and `ViewerPixels` (the
stray-field map's pixels).

### Which state a read-back read

A read-back restarted from a checkpoint (`sim:load-checkpoint = restart`) starts its time at 0, and the checkpoint file
it loaded is not named in its files (a job script copies `vampire<rank>-track<n>.chk` to `vampire<rank>.chk`). Its first
output row, the magnetisation of the state it loaded, identifies it: `hamr:save-track-states` writes a spin snapshot of
the write at the moment it saves that checkpoint, and its `.meta` file holds the same magnetisation. The reducer
(`read_state`) takes the write snapshot whose x, y, z agree with the read's within 5 × 10⁻⁶ (both are printed to 6
figures), only when exactly one does. When that snapshot falls at the end of a track time slot,
eq + k · (steps per track), the state is the one after the k-th track written, `track = order[k − 1]`. The read's
Written lane then shows the write's grain frame nearest to that moment; without a state, the write's last frame.
Production run (tracks written 2, 1, 3): the three reads matched snapshots 33, 66 and 99 at 32.32, 64.60 and 96.87 ns,
the states after tracks 2, 1 and 3, and no other snapshot.

## 9. Every readout

"Tested" names the test that compares the printed or drawn value with an independent computation from the bundle.

| Where | Readout | Kind | Comes from | Shown to | Tested |
|---|---|---|---|---|---|
| Header | atoms, grains, size | recorded | atom count from `atoms-coords.meta`; grain count; system size | exact | |
| | run time (after ·) | recorded | the run in view: each job's log, "Simulation run time [s]", or its first to last time stamp when stopped early ("at least") | 0.1 s, minutes, hours | `test_run_time_from_the_logs`, ViewerSmoke |
| Tab | bits and speed / integrator and temperature | recorded / reconstructed | bits written × tracks, v; input keys | exact | |
| Film tooltip | x, y | | pointer position | 0.1 nm | ViewerReadouts |
| | column m_z, atoms in column, lowest column \|m\| | recorded | top[z] at the nearest snapshot; top_count; min_m / 255 | 0.01 | ViewerReadouts |
| | a component's column m_z and atoms; every component's (Whole grain) | recorded | its own columns (`cap/`, `cap2/`, ...); all of them weighted by their atoms | 0.01 | ViewerReadouts, ViewerComponents |
| | laser T now, peak laser T | reconstructed | head model at the pointer | 1 K | ViewerReadouts |
| | bit n mean m_z ✓/✗ | interpreted | cell m_z of the cell under the pointer | 0.001 | ViewerFidelity |
| | grain, m_z, \|m\|, outcome | recorded / interpreted | grain map; grain series at the frame; analysis | 0.001 | ViewerFidelity, ViewerReadouts |
| Bits lane | intended, ✓ counts, written at | interpreted | scoring at the lag in use | exact | ViewerReadouts |
| Inspector (grain) | x, y; magnetic atoms | recorded | centres and counts from the atoms | 0.1 nm | |
| | m_z, \|m\|, final m_z, lowest \|m\| | recorded | grain series (int16); analysis | 0.001 | ViewerFidelity |
| | intended, bit; freeze lag | interpreted | scoring at the lag in use | exact | scoring tests |
| | decided, T then, behind laser, off centre | interpreted / reconstructed | decision step; T, distance and offset at it | 1 K, 0.1 nm | |
| | head B_z then; B_z at grain then | reconstructed | head field · u_z; 0 outside the box | 0.01 T | ViewerFidelity |
| | peak T | reconstructed | reducer's maximum over frames at the centre | 1 K | |
| | each component: atoms, m_z, lowest \|m\|, T decided, outcome | recorded / interpreted | `component_atoms`; its own series and analysis | 0.001 | ViewerComponents |
| | life story: T, \|m\|, m_z, B_z | recorded / reconstructed | around the hottest frame (−3σx/v to +6σx/v) or the whole run, ≤ 300 points | chart | ViewerReadouts |
| Inspector (run) | grains correct now / at end | interpreted | now: current sign; at end: outcome | exact | ViewerFidelity |
| | bits correct now / at end | interpreted | bit polarity over cells with pixels and intended ≠ 0 | exact | ViewerFidelity |
| | freeze lag, freezing T | interpreted | lag in use; T_f and its source | 0.01 nm, 1 K | ViewerFidelity |
| | head field, speed, bits written, bit length, laser T | reconstructed | head parameters | as printed | bundle tests |
| Clock | t / end; laser x; bit; B_z head | reconstructed | frame time; head position, bit and field · u_z | ps or ns, 0.1 nm, 0.01 T | ViewerReadouts |
| Time bar | M_z, M_l, bit windows | recorded / reconstructed | the output table's `M_norm_z × M_norm_l` and `M_norm_l` placed by `Real_time`; bit windows from the head model | chart | ViewerReadouts |
| | M_z of each component | recorded | `output:material-magnetisation`, weighted by atoms × moment (section 3) | chart | ViewerReadouts |
| Space–time | grain, t, m_z | recorded | grain series (or its overview) | chart | ViewerReadouts |
| Read-back lanes | B_x, B_y, B_z, waveform | recorded | dipole cells (section 8) | 0.1 mT | ViewerReadouts |
| Write analysis | score, T_f, lag, head field; outcome table; charts | interpreted | section 7; of the component selected | exact counts | ViewerFidelity, ViewerReadouts, ViewerComponents |
| | components: erased, T_f, lag, order lost at, lowest \|m\|, parallel, delay, ✓ | interpreted | each component's summary (section 3) | as printed | ViewerComponents |
| Run details | source, versions, bits, checks, notes, input | recorded | the manifest; a warning when the bundle's hamrvis is older than the current analysis model (1.3.0) | as stored | `test_viewer_reads_version_1_manifests` |
| Film, section, stray map | every pixel | as its value | the colour map applied to the bundle's value at that film position | one colour step, one screen pixel | ViewerPixels |
| One layer, x–z section | Material colours, material outlines | recorded | `vol_material.u8`: a colour per component; lines between cells of two components | exact | ViewerPixels, ViewerComponents |

The time bar places frames by index while the magnetisation trace is placed by time. That is exact for evenly spaced
frames; after `--grain-every` keeps an extra last frame the two drift slightly. Exported pages (`hamrvis export`) use
a thinned bundle (every 4th grain frame by default), so their grain frames, and any "now" count, are coarser than the
bundle's; the analysis numbers are the bundle's.

## 10. Tests, tolerances and limits

### How fidelity is tested

| Level | What is compared | Where |
|---|---|---|
| 1 · bundle against raw files | every array and number of the bundle against the raw run files, read by `hamrvis/verify/reference.py`, which shares no code with the rest of hamrvis (`hamrvis verify`; table below) | `tests/fidelity/`, CI, and any user's bundle |
| 2 · page against bundle | what the running page computes and prints (lag, cell list, scores, hover grain over a grid of points, inspector values, clock, tooltips, bits lane, chart series), read back from the page in headless Chromium and compared with values worked out from the bundle and the independent head model | `tests/test_viewer_smoke.py` (ViewerFidelity), `tests/test_viewer_readouts.py` |
| 3 · pixels | sampled canvas pixels of the film (every view and colour mode), the x–z section and the stray-field map decoded through the colour map against the bundle's value there; a selected grain's outline on its grain-map boundary | `tests/test_viewer_pixels.py` |
| 4 · known answers | 0 K same-step snapshot = `grain.txt` exactly (`tests/fixture-t0`); a generated large run with a known answer per grain (`tests/make_large.py`); `B_applied` to 1e-12 T | `tests/test_hamrvis.py` |
| 5 · coverage | the scenarios in `tests/scenarios/` (chain, capped and per-grain capped films, continuous film, custom names, file per process, lead-in and a lead-in write split over jobs, LLG relax, rewrite, split write, a write continued on fewer MPI ranks, text snapshots, three layers, two tracks, write only), version 1 and 2 bundles, window runs, and real bundles where present | all of the above |

Levels 2 and 3 run on every scenario and, where the bundles are present, on real runs. At full size the large run's
scale bundles (relax, write and read each) passed every one of their 48 `hamrvis verify` checks.

### Tolerances (`hamrvis verify`)

| Quantity | Tolerance |
|---|---|
| output table | exact (float64); joined jobs: every stored row is a row of one job, in time order |
| grain list | IDs and listed atom counts exact |
| grain centres | periodic mean of the grain's magnetic atoms, stored to 1e-3 nm; a grain without magnetic atoms keeps its listed centre exactly |
| atoms per column and layer cell | exact (capped at 255) |
| grid | pitch, columns, layers and layer cells from the atoms, exactly |
| grain map | the grain with most magnetic atoms in each column, −1 without any, exact |
| grain series | int16: within half a step (0.5/32767); float32: float32 of `grain.txt`'s value |
| snapshot columns and layers | int8: 0.5/127; int16: 0.5/32767; float32: float32 rounding; empty pixels must be empty; window snapshots rebuilt from the complete snapshot before them |
| snapshots left out | none (a bundle that left snapshots out fails) |
| lowest \|m\| | within one step of 1/255 (hamrvis keeps the column \|m\| in float32) |
| dipole cells | float32 of `dipole-field.txt`'s fields; atoms per cell exact |
| head parameters | input values in VAMPIRE's units, relative 1e-12 |

Printed numbers in the viewer tests: the reference value rounded to the digits shown (half a unit of the last digit).
Derived quantities (head, T_f, lag, outcomes, bit polarity): recomputed from their definitions; the head also against
VAMPIRE's `B_applied` and logged positions.

### Known limits

- The bit cells follow the T_f isotherm across the track (lag(dy), section 7), and a grain beyond the isotherm's reach
  is scored with no lag. On a track much wider than the hot band this is most of the track: the large run scores
  95 / 142 with curved cells against 114 / 140 with straight ones at the same lag, and no measured lag can be fitted
  there.
- A grain's centre temperature is a rough proxy for when it froze: the freezing front needs about 0.4 ns to cross a
  grain at 20 m/s.
- Grains deciding during a field reversal can go either way. "Full field" refers to the head field at the decision,
  whether or not the box covers the grain (section 7).
- The score against lag repeats every two bits for an alternating sequence (section 7).
- Lowest |m| in the atom views is the lowest over the bundle's snapshots. A run with one snapshot (the large run's
  write) shows only the final state there; the grains view of the same colour uses the full grain series.
- Multi-track runs from the old bit loop: the head model puts later passes on top of earlier tracks, as VAMPIRE did,
  but the analysis assigns each grain to its nominal track and that track's first pass, although a later pass wrote
  over it. For an alternating sequence with an even number of bits per track both passes ask for the same directions.
  No run of this kind has been tested.
- VAMPIRE prints 6 significant digits, so beyond about 10^6 steps printed times no longer resolve single steps:
  `B_applied` rows there are left out of the head check, and snapshot times lose step precision.
- The time bar places frames by index (section 9); the m_z colour map saturates at |v| = 0.85.
- `atomistic_dipole_field.txt` (the per-atom read-back field) is not reduced.
- Bundles are lossy by design: non-magnetic atoms are dropped, pixels hold means, spins are int8. The analysis uses
  the stored grain series (int16 steps of 1/32767 by default; `--grain-precision 32` keeps `grain.txt`'s values as
  float32), not the atom grids.
