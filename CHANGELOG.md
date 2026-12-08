# Changelog

## 1.3.1 (2026-12-08)

Changed:

- A write of several tracks: the film shows every track as its own write left it, so each track's bit cells, ✓ / ✗
  marks, Bits lane, inspector rows and scores use the T_f and freeze lag of that track's write, whichever one the
  Write analysis shows; the run's facts list each track's T_f and lag. Before, the whole film was scored at the T_f
  and lag of the one write selected, and the other tracks showed as not written until it was switched.
- The *Write window* control is now *Track write* (a "window" was easy to confuse with the active window and the hot
  window), and the manual and printed output say "track write". It chooses only what the Write analysis section
  shows, and its new default, *Auto*, follows playback (the track being written at the frame shown); a track picked
  by hand stays until *Auto* is picked again. The bundle format is unchanged (each block keeps its `window` key).

Fixed:

- `scripts/slurm-reduce.job`: its header gave `--tc 600` as an example option, which 1.3.0 replaced by
  `--freezing-temperature 600`.
- `hamrvis inspect` gave "up to ~1.5 GB for the coordinates" for every run; it now scales with the run's atoms
  (1.5 GB is the most, for 16.8 million atoms or more).

## 1.3.0 (2026-12-07)

This release takes in the per-track write analysis, transition jitter and MARS/LLB support contributed by Ewan
Rannala. The write analysis is a new model: a run reduced again gets different write-analysis numbers (categories,
T_dec, T_f, scores).

Older bundles:

- Bundles are format 3. The viewer still opens formats 1 and 2 and every bundle of an earlier hamrvis, and says in the
  Write analysis that the bundle was reduced before the current analysis model. Reduce the runs again for current
  numbers, or run `hamrvis jitter` on the bundle: it brings T_f to the on-track grains, rescores every grain against
  the curved bit cells, adds the jitter results and stamps the bundle with this version (it cannot redo the hot windows
  and |m| levels, which need a reduce).
- The freezing temperature is stored as `freezing` {T, kind, n, source}, in each write window of a multi-track write;
  `hamrvis jitter` replaces the `Tc` keys of older bundles. `--freezing-temperature` sets it (`--tf` and `--tc` are
  gone).

Added:

- **Transition jitter, curvature and side-track erasure** of every HAMR write, computed by `hamrvis reduce` as its last
  step (`--jitter-lag measured|tf|NM`, `--no-jitter`) and by `hamrvis jitter <bundle>` for an existing bundle or other
  options (`--lag`, `--detector centroid|erf`, `--slices`, `--bin`, `--skip-first`, `--json`, `--no-store`). Jitter:
  the std of detected − intended transition positions, each found in the cross-track mean m_z of the on-track pixels
  (the centre of the change, or with `--detector erf` an erf fit), with its mean position and the dependence on the run
  lengths either side. Curvature: each transition found again in bands across the track, its bow and radius against
  the T_f isotherm's. Side-track erasure: the erased and the overwritten share against the distance from the track
  centre, the erased half-width and the adjacent track's share. The thermal model σ_T / |dT/dx| and the measured
  jitter's difference from it.
- **Measured lag and write temperature** (`--lag measured`, the default): the lag of the isotherm the transitions lie
  on, fitted to their mean position in each band across the track, and the laser temperature T_write on it. When no
  isotherm fits (the best lag is the first or last tried, as on a track much wider than the hot band), there is no
  measured lag and the T_f lag is used, with a note.
- **Field following**: down to what temperature cooling grains still follow a reversal of the head field. Every
  reversal tests the erased on-track grains cooling in the field box with a direction against the new field;
  P(follows | T) is fitted with Φ((T − T_fw)/σ), giving the field-freezing temperature T_fw, σ, the 10 % point, the
  late-write tail below T_fw − 3σ and the coldest follower (`jitter.field_follow`, every test stored).
- **MARS/LLB runs**: `hamrvis inspect` and `hamrvis reduce` recognise HAMR writes of MARS, a coarse-grained LLB code,
  and reduce them (into a bundle of their own) to the standard bundle: a grain is one cell, drawn from its exact
  polygon; the head and field are the recorded writer trajectory; the bits follow `input.cfg`'s `storage:` keys, each
  track's grid starting `storage:padding-x` past the film origin (`hamr.bit_x0`). Snapshots in the named-chunk
  TinyElements format and in format 1 (`# t = <s> s` frame times and a `.TinyElements.meta` sidecar). The write is
  read on a pixel mesh (`--pixel NM`, 0.5 nm), and its lag is the transition lag: the lag whose intended transitions
  match those found on the pixel profile. Run details compares the recorded head with `input.cfg`. A run still in
  progress gets its unwritten tracks placed from `input.cfg`, with a note.
- **Re-reads after a later adjacent write**: in a multi-track write, each track written earlier carries its down-track
  profile at the end of each later adjacent sweep (`jitter.reanalyses`), shown as *The track's profile, re-read after a
  later adjacent write* with a state selector.
- `hamrvis view --host ADDRESS`: 0.0.0.0 (or :: for IPv4 and IPv6) serves the viewer on every interface and prints
  the machine's address, so a colleague on the same network can open it (no authentication; the default stays
  127.0.0.1).
- `hamrvis view` answers conditional requests (ETag, `If-None-Match` → 304), so a reloaded page fetches only what
  changed instead of the whole bundle.
- Viewer: the *Transition shape across the track* chart has a 1:1 aspect option; clicking a grain in the decision
  plots selects it (ringed in both plots, highlighted on the film) without moving the time; an *Axes* row sets the
  decision plot's ranges; *Freezing temperature* (the T_dec distribution with the switching curve) and *Decision
  temperature vs track offset* charts.

Changed:

- **The write analysis per write window**: a write of several tracks is analysed once per write window (one
  contiguous period the head writes one track), each with its own T_f, freeze lag, categories, score, freezing
  distribution and jitter; a grain heated by two windows keeps a separate decision for each. In the manifest a
  multi-window write's `analysis` and `jitter` are lists of one block per window; a single-window write keeps the
  single-block shape. Viewer: a *Write window* control (*Track k (t0–t1 ns)*); the grain inspector and life story show
  every window's decision; Run details lists T_f and the lag per track. With several components, each component with
  its own grain series gets the per-window analysis, scored against the recording layer's bits at its lag.
- **Erasure and the decision are judged over each grain's hot window** (the frames in which the laser temperature at
  its centre is at least 80 % of the way from T_min to its own peak), so a run starting from an unequilibrated,
  nearly disordered state no longer reads as erased and decided at the ambient temperature (a CGC write had 586 of
  2126 decided grains at T_dec < 320 K; now none).
- **The |m| levels *heated* and *decision* are set from the write** by default, between the |m| floor the hottest
  grains reach and the cold |m|, so a film with a layer of higher Curie temperature is analysed on its own scale; a
  film erased right through gets about the old 0.1 and 0.05. `--heated` / `--decision` still set them; the manifest's
  `thresholds` record `hot` and `auto` {floor, cold, n}.
- **T_f is the median over the on-track grains** (|y − track centre| ≤ TW/2), and **grains are scored against bit
  cells curved like the T_f isotherm** (freeze lag √(lag² − (σx/σy)² dy²) at a distance dy from the track centre), in
  the reducer, the viewer, bit polarity and the *Bit cells* overlay. On a track much wider than the hot band, grains
  beyond the isotherm's reach are scored with no lag.
- The write analysis reads the stored grain series after the reduce has written it.
- Viewer: the freeze-lag control starts at the measured lag when the bundle has one; the switching curve (T_sw, σ_sw)
  is refitted at the lag in use, with R², and drawn dotted when the fit is poor; off-track grains are hollow in
  Decision positions, which no longer draws the decision-T band.
- Viewer: the write analysis is laid out as data: the jitter figures in one row with short labels (defined in
  *Terms and metrics*), the explanations in *How these are worked out*, *Score against lag* beside the head-field
  table, and *How each transition is found* folded until opened.
- Industry units show temperatures in K, as the recording industry quotes them (°C is gone); only fields and the
  recording densities change with the units button.
- The switching and field-following curves are fitted with a vectorised erf: `hamrvis jitter` takes about 40 % less
  time (10.3 to 6.3 s on a 3393-grain, three-track write), with the same results.
- `hamrvis view` on Windows reports a port in use as in use (Windows answers "access denied" for it).

Fixed:

- A browser resize while a run was still loading crashed the film view's first fit and left the view blank until the
  next redraw.
- The space–time panel redraws quickly on a large bundle: the head's pass over each grain is computed once per track
  and position instead of for every grain (a 13,670-frame write went from about 0.24 s to 0.01 s per redraw).
- Playback keeps the film and the timeline in step on a long grain series: when the frames of a block are not yet in
  hand, the clock and the time bar wait with the film, and a few blocks ahead are fetched.
- The viewer no longer sends long strings of parallel byte-range requests for the grain series (they failed with
  `net::ERR_INSUFFICIENT_RESOURCES`): a grain's life story fetches a few values at a time, hovering the space–time
  panel reads the overview, and a failed block is asked for again only when the film returns to it.

## 1.2.1 (2026-12-04)

Added:

- The run time: how long VAMPIRE ran (wall clock), at the end of the header line (for the run in view) and under Run
  details, against the simulated time and per job for a run continued over several jobs. From each job's log ("Simulation run time"; a job stopped
  before writing it counts from its log's first to last time stamp, and the total reads "at least"). Reduce a run
  again to see it.

Changed:

- Shift + drag zooms to exactly the box drawn: the film lanes take the box's shape (still at the true aspect ratio), up
  to a lane height of 60 % of the window or the lane's own, whichever is larger; a box beyond that is fitted by its
  larger side as before. 0 (⌂) and F give the lanes their own height back; scrolling keeps the shape the box gave.

Fixed:

- A component never erased (a cap held ordered by exchange) left the space–time panel with no grains, and the error
  stopped the redraw: the grain inspector kept the previous component's plots. The panel now says that no grain was
  erased and offers all grains.

## 1.2.0 (2026-11-30)

Added:

- `hamr:lead-in-length` (VAMPIRE): the head model, the viewer and `hamrvis verify` follow a lead-in before the first
  bit of each track, the bit cells start after it, and Run details says where the first bit is recorded. The reduce
  notes when a write recorded its first bit partly off the film and gives the lead-in that would hold it, and `hamrvis
  inspect` gives the lead-in for a write before it is run (half the laser's FWHM along x holds the first bit for any
  freezing temperature above the middle of the laser's range).
- A units button (**SI units** / **Industry units**): in industry units, temperatures in °C, head fields in kOe,
  read-back fields in Oe, and for writes the linear density (kBPI), track density (kTPI), areal density (Tb/in²) and
  data rate (Gb/s). SI by default; the choice is remembered by the browser for each bundle. The bundle and the command
  line stay in SI.
- Magnetic components: the magnetic materials of the same heights and core-shell size form one component (so
  sublattice copies such as FePt1, FePt2, FePt3 merge, and layers, cores and shells stay apart), named by their common
  stem; the lowest is the recording layer, scored against the bits. `--components NAME=1,2,3 ...` gives the grouping.
  With `grain:material-magnetisation` each component has its own grain series and write analysis, scored against the
  recording layer's bit cells: its freezing temperature, the temperature at which it lost its order, its lowest |m|,
  whether it ends parallel to the recording layer and how long after it it is decided, and its score. Each component
  has its own atom columns, and the component of every layer cell is stored. In the viewer a **Component** selector
  (Whole grain and each component) drives the grain colours, the inspector, the space–time panel, the bits lane, the
  write analysis and the atom columns; *Colour by* **Material** and **Material outlines** tell the components apart in
  One layer and the x–z section; the grain inspector lists every component of the grain; the write analysis has a
  component table; the timeline draws each component's M_z from `output:material-magnetisation`. `hamrvis verify`
  checks every component's series, columns and material map, and `hamrvis inspect` lists the components and the size
  of `grain.txt` with `grain:material-magnetisation`. A test film with three components (hard layer, soft layer, cap).


Changed:

- A cap is the second component: its columns stay in `cap/` and `cap_count.u8`, the manifest describes it under
  `components` (with `grains.component_atoms`, `grain_series.components`, `snapshots.components`) instead of
  `cap_types`, `cap`, `grains.cap_atoms`, `grain_series.cap` and `snapshots.cap`; it gets its own grain series
  (`grains_cap.i16`). The Cap view is replaced by the Component selector with Atom columns. Bundles of hamrvis 1.1
  open as before, their cap a component without a series of its own. The grain analysis rows also give `T_lost`.
- Moving about the film: the wheel zooms about the pointer (no ctrl needed), a drag pans in x and y, shift + drag
  zooms to a box, double-click zooms in; the section line moves when dragged from it (or by a click, as before). The
  film lanes always keep the film's true aspect ratio: zooming out past the opening view, or showing the whole film,
  no longer stretches it in y; a film shorter than its lane is centred in it. New ⌂ button and 0 key: back to the
  opening view; ↔ and the F key show the whole film (the button only when the opening view does not hold all of it). A
  **?** beside the Film lane's title lists the controls while hovered. The overview of the whole film moves from a
  full-width strip under the axis to a thumbnail under the Film lane's title, drawn at the film's true shape (it was
  stretched along x); hovered, it shows larger beside it, with the grains, the head and the part in view in x and y
  (also when only y is cut off); click or drag on it to move the view. A hint over the film says how to move about
  until the first zoom or pan.
- The freezing temperature is called T_f (freezing T) everywhere: Tc would mean the Curie temperature, which it is not
  (it is the temperature at which a grain's direction is set under this head). The command-line option `--tc` is
  replaced by `--freezing-temperature`. Bundles store it as `freezing` {T, kind, n, source}; bundles made by earlier
  versions (`Tc`, `Tc_kind`, `Tc_source`, `Tc_n`) open as before. The lag formula in the Write analysis section showed
  T_c; it now shows T_f.
- Grains whose magnetisation the laser destroyed (|m| below `--heated` and a lost direction) are called *erased*
  instead of *melted*; the category shown as "not melted" is "not erased" (stored as `unheated`, as before), and the
  score reads "erased grains written as intended". Undecided grains are erased grains with no clear direction at the
  end.
- `tests/run.py` runs the test suite in parallel processes (`--quick` leaves out the bundles of real runs), and the
  viewer pixel tests are about four times faster; they check the same pixels.

Fixed:

- The number columns of the write analysis tables: their headers were left-aligned over right-aligned numbers.

## 1.1.0 (2026-11-29)

Added:

- Films with a cap over the grains: the magnetic materials above the lowest magnetic layer (by their heights), made
  per grain or continuous across the film. Cap atoms are binned apart from the grains. The grain map, outlines,
  centres, atom counts and the atom columns hold the grain atoms only; a new *Cap* view shows the cap's own columns;
  the one-layer view says whether a layer is cap or grains and the x–z section marks the cap. A grain ID holding cap
  atoms only (a continuous cap over the gaps) is listed as no grain and left out of the analysis. With
  `grain:material-magnetisation` in the input the grain series and the write analysis use the grains alone (the
  moment-weighted sum of their non-cap materials); without it they use `grain:magnetisation`, which includes the cap,
  and a note says so. `hamrvis verify` checks all of it.
- `hamr:track-order`: the head model, the viewer and `hamrvis verify` follow the order the tracks are written in.
- Read-backs of the states saved after each track (`hamr:save-track-states`): the reducer finds which state of the
  write each read loaded (the write snapshot with the read's starting magnetisation). The read's tab says "after track
  N", the tabs follow the order the states were written, the Written lane shows the write at that state and the read
  opens on that track; the waveform says when the section is on a track not yet written. A read-back without a known
  state shows the end of the write in its Written lane, which was empty before. `hamrvis verify` checks the match.
- With a cap included in the grain series (no `grain:material-magnetisation`), the snapshots are checked against
  `grain.txt` again, as VAMPIRE's moment-weighted mean of each grain and its cap.
- A legend under the time bar says what its lines are (the bit windows, M_l and M_z).
- "Go to track" buttons for multi-track runs: put the section line (x–z section, read-back waveform, bit overlays) on a
  track's centre.
- Bits read (read-backs): under the waveform, the intended bits of the track at the section line, the bits written
  (the grains under the reader band in the state read) and the direction of the magnetic field above each bit (the
  waveform at the bit centre against a threshold midway between the two field levels); differences outlined. The
  waveform marks the samples and the threshold; the read-back panel lists separation/noise and both counts per track.
  *Bits as 1/0* shows them as the 1s and 0s of `hamr:bit-sequence` (+1 and −1) instead of arrows.

Changed:

- The viewer redraws large films faster: images are kept until what they show changes (the stray-field map, the grain
  outlines and boundaries, the space-time panel's marks), and grain maps are coloured without a call per pixel. On a
  32-million-atom film (3393 grains) a redraw on hover went from about 120 to 10 ms in a read-back and from 40 to 23 ms
  in a write; a new frame of a write from 57 to 39 ms. The pictures are unchanged.
- Long input values (e.g. `hamr:bit-sequence`) are shortened in Run details, whole on hover; they made the page wider
  than the window.
- Read-backs computed in the probe cells only (`dipole:field-cells = probe`): the cells VAMPIRE did not compute are drawn
  empty in the field map and the field x–z section, not as a zero field, and the section's note says so.
- "Loading…" shows in the header while data arrive or a tab is built. The space-time image of each tab is kept, so
  going back to a write is quick (production run: 0.3 s instead of 3–4.5 s), and is built faster the first time.
- The x–z sections (write and read-back) stay twice as tall as true at the zoom shown (within 40 px and 45 % of the
  window): zoomed in, the cells are readable; before, the height was set by the whole film and stayed flat.
- The viewer keeps at most 400 MB of snapshot grids of each kind (and at most 80 snapshots, as before), so a fine
  layer grid of a large film (`--layer-factor 2`) cannot fill the browser's memory.
- `hamrvis view` sends the compressed snapshot files as gzip-encoded, so the browser unpacks them away from the page
  (the same bytes): playback of the production run's write no longer pauses for about 0.3 s each time a 39 MB layer
  grid arrives for the x–z section.

Fixed:

- A film with more than 32768 grains would have had its grain map stored with wrapped grain numbers (16-bit), with no
  warning, showing the wrong grains; `reduce` now stops with a message before reading the coordinates.
- The left edge of the bit lanes (e.g. the intended bits of each track) was cut off; every lane and axis now has the
  same margin on both sides.
- `hamrvis view` printed a ConnectionResetError traceback when the browser dropped a download it no longer needed
  (a tab switch or a reload); it now ignores it.
- Runs whose folder holds the snapshot `.meta` files but not the data files (snapshots left on a cluster) made
  `reduce`, `inspect` and `verify` stop with a missing-file error. They now reduce without atom views and say why.
- The Voronoi outlines used when a run has no atom coordinates gave grains split by a periodic boundary the cell of a
  neighbour (only 67–76 % of a grain's atoms lay in its outline on the test films), leaving holes, and the extra grain
  VAMPIRE adds for a continuous layer covered a real grain. With as many cells as grains (plus that extra grain) cell g
  is grain g, as VAMPIRE writes them: every atom lies in its grain's outline. Films cut by a geometry file keep the
  match by centres, now one grain per cell.
- Read-backs computed in probe cells only (`dipole:field-cells = probe`) opened the stray-field map at a height with no
  field; the sensor height now starts at the layer holding the field.
- After the last track (the 10 ps cool-down) the head model moved the head on past the last track, so grains decided
  then had an "off centre" distance off by one or more track pitches in the write analysis. The head now stays on the last
  track, as in VAMPIRE. Nothing else in a bundle of a run without a cap or a track order changes.
- Along a periodic axis VAMPIRE rounds the film size up to whole unit cells and works with that size; hamrvis used the
  size in the input. A read-back of a film whose size is not a whole number of unit cells (e.g. 99.4 nm with 1 nm cells)
  stopped `reduce` with "dipole-field.txt has ... cells", and the grain map lost the last atom row. hamrvis now uses
  VAMPIRE's size and its macrocell count, ceil((L + 0.01 Å) / cell size) per axis.
- A write whose grain.txt had been renamed (e.g. to grain.txt.segment1 by a job script keeping each job's tables
  apart) was reduced without its grain series or write analysis, with no warning: the output table is found by its
  header, but grain.txt has none. The one file named grain.txt.<suffix> is now used when there is no grain.txt.
- A write continued in its own folder (the earlier job's tables renamed to output.segment1, grain.txt.segment1,
  log.segment1, the last job's under their own names) was reduced from the last job only. Each job is now linked apart
  in <run>/.hamrvis-segments/ and the jobs join as when each has a folder of its own.

## 1.0.0 (2026-11-12)

First release, including everything listed below. Checked at full size: an 8.7-million-atom relax, write (with and
without the active window) and read-back reduce to bundles that match the raw files in every stored value, within the
stored precision.

## 0.9.1 (not released)

Added:

- Viewer: *Smooth* in the atom column and layer views (off by default) averages 2 × 2 to 8 × 8 neighbouring pixels
  on screen, so a melted region, whose few atoms per pixel keep a random mean, shows as pale; the data and the
  tooltip are unchanged.
- `hamrvis verify <bundle>` checks every array and number of a bundle against the raw run files with an independent
  reader (formerly `tests/fidelity/bundle_check.py`, which still works), stores the result in the manifest and the
  viewer shows it under Run details.

Changed:

- Viewer: shorter labels in the stage boxes, tooltips and write analysis, without the r/c/i superscripts (the source
  of a readout shows on hovering its label); the explanation of the analysis is one collapsed list with the lag formula
  on its own line; the decision positions plot spans the page and fits the data; the controls stay at the top while
  scrolling, so the sensor height and reader width can be changed next to the field lanes; tooltips no longer
  flicker during playback (in the atom and layer views their column rows disappeared while the next snapshot loaded;
  they now keep the values shown until it arrives, as the film does); Run details gives the number of snapshots, lists
  the checks made when reducing as plain statements of what was compared, and shows a verify result only when there
  is one.

Fixed:

- A run continued in a job on another number of processes (or with another output mode) was split into two tabs,
  and once joined, the later job's snapshots were left out: they were read with the first job's atom coordinates,
  which list the atoms in another order. Each job's snapshots are now read with its own coordinates (checked to
  hold the same atoms), and `hamrvis verify` fails a bundle that left snapshots out.
- A grain with no magnetic atoms (a non-magnetic layer VAMPIRE gives a grain ID, for which `grain.txt` holds 0) is no
  longer counted as a melted, undecided grain: it was part of the score's denominator (the large run read 116 / 143,
  not 116 / 142). Such grains now have the category "no magnetic atoms" and are left out of the write analysis.
  Bundles reduced before this open with the warning that their analysis is older.

## 0.9.0 (not released)

First packaged version.

- One tab per run found, whatever the workflow: writes, Monte Carlo runs, reads and any other VAMPIRE run, with runs
  continued over several jobs joined into one tab.
- Input files read as VAMPIRE reads them, including its units and integer lists; `hamrvis inspect`; options for
  precision, thinning and thresholds.
- Reduction streams its input, so memory does not grow with the size of the run, and an interrupted reduce carries on
  when run again. The viewer handles films and series too large to load at once.
- Reads the window snapshots of `hamr:active-window` runs.
- `pip install` with a `hamrvis` command; the version is stored in each bundle and shown under Run details.
- What is recorded, reconstructed and interpreted is marked on every readout. The freeze lag can be changed in the
  viewer (inferred, none, custom, from bit centres), every lag-dependent view follows it and states it, and a chart
  shows the score against the lag. Each write's head model is checked against VAMPIRE's `B_applied` and logged head
  positions when it is reduced. Bits reported and bits written are shown with the source of the count; fallbacks are
  notes on the run; bundles reduced before the current analysis model open with a warning.

Fixed:

- A write that does not set `sim:maximum-temperature` is now modelled at VAMPIRE's default of 300 K, not 0 K.
- `dimensions:system-size` and VAMPIRE's default size of 10 nm are now understood, instead of stopping the reduce.
- A write without `hamr:bit-size` or `hamr:track-size`, or an output table with no rows, now gets a clear message.
- Bit cells no longer wrap round the edge of the film: a cell before the start of the film held grains from its far
  end, so a bit that lies off the film was counted (the large run's "bits matching intended" read 30 / 33, not 29 / 32).
- Atom grids are drawn centred on their atoms (they were half an atom spacing off), and every grid and dipole cell is
  placed by its own pitch, so the film, the hover readouts and the bit cells agree.
- The inspector gives the head field at the decision (which sets the category) and the field at the grain, which is 0
  outside the field box; it gave only the first, labelled as the second.
- The space-time chart follows the freeze lag; the dipole x–z lane marks the top of the magnetic atoms rather than a fixed
  10 nm; times under 1 ns show 0.01 ps; the x–z section gives the heights of its atom layers.
- The local server can no longer be led outside the bundle by a Windows drive path.
- `export` no longer depends on the system's text encoding, which stopped it on Windows with Python before 3.15.
