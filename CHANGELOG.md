# Changelog

## Unreleased

Developed on a separate branch alongside 1.1.0 and 1.2.0 and merged after 1.2.0 (the branch's own version numbers
are dropped). The merge with 1.2.0:

- Every magnetic component with its own grain series gets the per-track, hot-window write analysis: per write window,
  its own |m| levels (set from its own grains), freezing temperature, rows and summary, scored against the recording
  layer's bits at the recording layer's lag (in the manifest: each window block's `components`, or the components'
  `analysis` and `summary` for a single-window write). *Order lost* (`T_lost`) is where the stretch of |m| below the
  erased level that holds the grain's lowest |m| in its hot window began.
- The write windows, the bit cells and `hamrvis jitter` follow the lead-in (`hamr:lead-in-length`) and the track order
  (`hamr:track-order`); a write window's track is the track by position the head writes.
- The freezing temperature is stored as `freezing` ({T, kind, n, source}) in each write window too; `hamrvis jitter`
  reads the `Tc` keys of older bundles and replaces them. `--freezing-temperature` sets it (`--tf` and `--tc` are gone).
- Bundles are format 3; the viewer still reads formats 1 and 2, and marks bundles before format 3 as reduced before
  the current analysis model.
- The film keeps 1.2.0's navigation (true aspect ratio; wheel, drag and box zoom); the exact x and y window inputs
  stay, a y range zooming to that band.

Added:

- **Field following** (`hamrvis jitter`, and the end of `reduce`): down to what temperature cooling grains still
  follow a reversal of the head field. Each field reversal tests the erased on-track grains it finds cooling in the
  field box and pointing against the new field; P(follows | T at the reversal) is fitted with Φ((T − T_fw)/σ). The
  field-freezing temperature T_fw, σ, the 10 % point, the late-write tail below T_fw − 3σ and the coldest follower are
  stored per write window (`jitter.field_follow`), printed, and shown in the viewer (*Field following while cooling*).
  It needs only the grain series: `hamrvis jitter <bundle>` adds it to an existing bundle. Every test is stored
  (`field_follow.events`); clicking a bar of the chart shows its grains' m_z|m| through their field period.
- The *Transition shape across the track* chart has a **1:1 aspect** option (the same nm per pixel along and across
  the track).
- Clicking a grain in the decision plots selects it (ringed in both plots, highlighted on the film) without moving
  the time.
- MARS/LLB runs whose snapshots are in **TinyElements format 1**: each `<media>_<k>.TinyElements` frame opens
  with a `# t = <s> s` line (its recorded time), carries every element's state in element order without key
  names, and a `<media>.TinyElements.meta` sidecar describes the static per-element data (`fields:` /
  `static:` / `elements:` table). The reader re-indexes the element-order frames into CellID order from the
  meta table, and the grain series' lead stores the **recorded** frame times instead of one output interval
  inferred from `writer_trajectory.dat`; the run's notes and the reduce log say which source the frame times
  came from, and `source_files` covers the meta. Named-chunk TinyElements files (the older format) are still
  read by the legacy path (frame k remains bounded to one output interval of the trajectory).
- **Granular per-set spatial analysis** (MARS/LLB runs only): `hamrvis reduce` now also rasterises the film onto a
  pixel mesh (`--pixel NM`, default 0.5 nm) and writes a stratified, per-*set* read of the write. A set is one track
  read at one frame. A multi-track write yields one **write** set per track — the state that track's own sweep left
  (its T_f, lag, jitter and cross-read are taken from it) — plus one **damage** set for each earlier-written track
  adjacent to a later sweep (a track a track-width away in y), read at that later sweep's end: what the later write
  did to a track already written. For a three-track write the centre track gains one damage set per adjacent
  neighbour (two). Each set's lag is the **transition** one (the centre-line lag shifted so its intended transition
  positions line up with the transitions detected on the set's pixel profile), with the jitter (std of detected −
  intended) and the cross-read (right / weak / wrong at the stored `weak`, plus the per-bit values) measured at that
  lag. The per-set pixel profile (area-weighted down-track column of m_z|m|) is stored as `<run>/set_profiles.f32`;
  the manifest gains `sets` (one block per set) and `pixel` (the mesh geometry and `weak`). VAMPIRE runs are
  untouched, so single-track bundles stay byte-identical.
- Viewer: a **Spatial analysis by set** section (granular runs) — a set selector; per-set T_f, transition lag, jitter,
  transitions detected / intended and the cross-read; a down-track pixel profile with the written bit cells at the
  transition lag; and the decision temperature T_dec of each on-track grain in the laser-offset plane (x = distance
  behind the laser centre, y = off-track, at the grain's own decision; coloured by T_dec, grains that do not follow
  their bit at the set's frame ringed).
- `hamrvis export` inlines the granular run's `traj.f32` and `set_profiles.f32` so an exported page carries the set
  section.

- `hamrvis jitter <bundle>`: transition jitter (std of detected − intended transition position, each detected by an erf
  fit to the cross-track mean m_z of the on-track pixels) with its offset and run-length dependence, and side-track
  erasure (erased and written share against distance from the track centre, erased half-width, adjacent-track share).
  Reads the bundle only; stores the result, which the viewer shows at the end of Write analysis.
- `hamrvis jitter` also gives the thermal model σ_T / |dT/dx| and the measured jitter's difference from it; transitions
  are located by the centre of the change in their window (`--detector erf` for the fit), windows follow where the
  transitions are, and a partly written track counts only what the laser has passed. Viewer: *How each transition is
  found* (the track's profile and each transition's window), erasure plotted against dy upwards, and *Terms and
  metrics*. The switching curve's width is called σ_sw (manifest key `sigma_t`).
- `hamrvis jitter` measures transition curvature (each transition in bands across the track: bow and radius against the
  T_f isotherm's) and scores side-overwriting against bit cells curved like the isotherm.
- `hamrvis reduce` computes the jitter, curvature and side-track erasure of every HAMR write as its last step, at the
  measured lag (`--jitter-lag measured|tf|NM`, `--no-jitter`); `hamrvis jitter` remains for existing bundles and other
  options (`--lag tf` now names the T_f lag).
- `hamrvis jitter --lag measured`: fits the lag of the isotherm the transitions lie on and reports the write
  temperature T_write; the viewer offers it in the freeze-lag control and marks it in Score against lag and Decision
  positions. Transition windows scan ±1 bit when the lag is far off.
- `hamrvis view` binds an interface with `--host` (default 127.0.0.1: local only; 0.0.0.0   makes the viewer reachable at the machine's IP, with no authentication). With 0.0.0.0 the printed URL is the machine's IP, so a colleague can type it.- `hamrvis reduce` reduces a MARS (LLB) run folder alongside VAMPIRE runs into the standard bundle the viewer
  already reads: a grain is one cell with a uniform spin, the film is drawn from the cells' exact polygons and the
  head/field come from the recorded writer trajectory (the standard head model + write analysis, T_f and transition
  jitter run unchanged on the record). Film coordinates are the run's SystemMin frame (every position shifted by the
  `.Self`'s SystemMin, so all x, y are ≥ 0) and the bit grid's per-track origin and pitch are
  `storage:padding-x` past it (`storage:bits-per-inch`, 25400/BPI) — the values MARS's `StorageInfo` uses to place
  the bits (the whole padding shifts each track's grid: the first bit's left edge is the system origin + padding-x),
  carried in the standard head model's new `bit_x0` (0 for VAMPIRE, so nothing there changes); the recorded writer
  turn-on sits at the bit origin within one trajectory row step and is head-checked against it.

Changed:

- Industry units show temperatures in K, as the recording industry quotes them (°C is gone); only fields and the
  recording densities change with the units button.
- **Erasure and the decision moment are judged over each grain's hot window**: the frames in which the laser
  temperature at its centre is at least 80 % of the way from T_min to its own peak. A run that starts from an
  unequilibrated, nearly disordered state no longer reads as erased at frame 0 and decided at the ambient
  temperature (a CGC write had 586 of 2126 decided grains at T_dec < 320 K; now none). *Erased* is the lowest |m| in
  the hot window below *heated*; the decision is the frame after the last one, from the start of the hot window on,
  with m_z|m| in the final direction below *decision*.
- **The |m| levels *heated* and *decision* are set from the write itself** by default, between the |m| floor the
  hottest grains reach and the cold |m|, so a film with a high-T_c layer, whose grains keep |m| well above 0 when the
  rest has erased, is analysed on its own scale; a film that is erased right through gets about the old 0.1 and 0.05.
  `--heated` / `--decision` still set them. The manifest's `thresholds` record the levels used, `hot`, and
  `auto: {floor, cold, n}`; the viewer explains them. Per-grain `peakT` and `minM` are now per write window and
  over the hot window. Bundles reduced again change their write analysis (categories, T_dec, T_f).
- The write analysis reads the stored grain series after the reduce has written it, in place of the one-pass
  `GrainAccumulator` (removed).
- The write analysis of a multi-track write is reorganised **per track write**: a track write is its own contained
  data set, and a track **written earlier** is *re-analysed* after each later adjacent-track write. Manifest: each
  window's `jitter` result gains `reanalyses` — one block `{after, frame, profile {x0, dx, m}}` per later
  adjacent-track write: this track's down-track magnetisation profile at the end of that later sweep (the last
  trajectory row on that track, read at the nearest grain-series frame for MARS/LLB; the later window's last frame
  for VAMPIRE). A re-analysis is a profile only — no lag, jitter, transitions or readback (whether a bit reads at
  that later frame is a channel-code property, not a property of the profile). The last-written and non-adjacent
  tracks' windows carry `reanalyses: []`; a single-window write has no `reanalyses` at all. VAMPIRE and MARS/LLB
  go through the same per-track organisation on the same kind of data. `FORMAT_VERSION` is 3.
- The 1.1.x **per-set spatial analysis retires**: refreshed bundles drop the run-level `sets`, delete
  `<run>/set_profiles.f32`, and the `pixel` key is just the mesh geometry (`x0, y0, nx, ny, pitch` — no `weak` /
  `profile_file`). The viewer's *Spatial analysis by set* section remains as a fallback for bundles that were
  reduced by 1.1.x and not refreshed; `hamrvis jitter <bundle>` refreshes one in place (manifest only; the stored
  numbers are recomputed, the grain data is not touched).
- `--lag` for `hamrvis jitter` (and the reduce default) is now **measured everywhere**: the isotherm fit on the
  film profile for VAMPIRE, the transition-lag shift on the pixel profile for MARS/LLB (what 1.1.1's per-set
  analysis used). `--lag tf`, `--lag NM` and a stored given lag are honoured as before.
- Granular (MARS/LLB) writes are now read **entirely on the pixel mesh**: the per-write-window jitter (transitions,
  curvature, side-track erasure, write temperature) is computed on the same 0.5 nm pixel profile as the per-set
  spatial analysis, instead of a coarse grain-binned one (columns of about TW/8 nm holding whatever grains happened
  to fall in them). MARS and VAMPIRE now go through the same kind of analysis on the same kind of data: pixel
  columns. The per-window *How each transition is found* chart in the viewer draws the pixel profile.
- The per-write-window freeze lag of a granular (MARS/LLB) write is now the **transition lag** its track's write set
  uses — the centre-line lag shifted so its intended transition positions line up with the transitions detected on
  the pixel profile (`lag_source "transition"` in the jitter result, `measured_lag` holding the shifted lag and the
  write temperature it implies; it has no error band, being a read rather than a fit). Before, the per-window lag
  was an isotherm fit computed on the grain-binned profile, so the same track's transitions were measured twice, at
  two different lags (Run_001 track 1: 10.75 nm per window vs 8.74 nm per set; now 8.74 nm in both). VAMPIRE runs
  keep the isotherm-fit lag, and a numerical `--jitter-lag` is honoured for both. A bundle reduced by 1.1.0 (or
  earlier) shows the per-window grain-binned numbers; `hamrvis jitter <bundle>` re-runs the analysis in place.
- The freezing temperature is called T_f (it is not the Curie temperature) and is the median over on-track grains only (|y − track centre| ≤ TW/2), as the freezing-temperature distribution already was. `hamrvis jitter` brings bundles reduced before this to the on-track T_f and rescores their grains.
- The write analysis scores every grain against bit cells curved like the T_f isotherm (freeze lag
  √(lag² − (σx/σy)² dy²) at a distance dy from the track centre), in the reducer, the viewer's rescoring, bit polarity
  and the *Bit cells* overlay. Bundles reduced before are rescored by the viewer and by `hamrvis jitter`.
- Jitter: a transition's intended position is the curved boundary averaged across the track, as it is detected, so
  transitions on the isotherm of the lag in use have a mean position of 0 (before, curvature alone put them about 1 nm
  downstream). Decision positions: the decision-T band and its median front (the T_f isotherm itself) are gone.
- Viewer: off-track grains are hollow in Decision positions; per-grain decision temperatures are labelled T_dec.
- Viewer: the switching curve (T_sw, σ_sw) is refitted at the lag in use, on the grains it plots, with R²; a poor fit
  is drawn dotted. Before, the points followed the lag control but the curve stayed at the reducer's lag.
- Viewer: the freeze-lag control starts at the measured lag when the bundle has one. *Terms and metrics* is grouped
  and left-aligned, with plainer descriptions. Input values too long for the parameter grid (hamr:bit-sequence) are
  listed below it at full width and wrapped. The curvature numbers sit above their chart; the mean position is shown
  only when the lag is not the measured one (there it is 0 by construction).
- `hamrvis view` answers conditional requests (ETag, `If-None-Match` → a 304 without a body) and reads files through a
  small in-RAM cache, so a reloaded page or another client of the same server re-downloads only what changed — a reload
  used to transfer the whole bundle in full (several GB for a large run).
- The write analysis, for a run that writes several tracks (VAMPIRE and MARS/LLB alike), is now per **write
  window**: one contiguous period the head writes one track. Each window gets its own T_f, freeze lag, grain
  categories and score, freezing-temperature distribution and `hamrvis jitter` (transitions, erasure and
  curvature of the window's own track). A grain heated by two windows (one near the boundary between two tracks)
  keeps a separate decision — frame, laser temperature T_dec, field, direction and intended bit — for each,
  instead of one pooled decision; the boundary grain's earlier decision is no longer hidden by the later write.
  A single-window write keeps the old single-block shape, so single-track bundles stay byte-identical.
- Manifest: a multi-window write stores `entry["analysis"]` as a list of one block per window (`track`,
  `window` [t0, t1) in ns, `Tc`, `freeze_lag_nm`, `analysis`, `notes`) with no run-level Tc keys; `entry["jitter"]`
  is a list aligned with the windows. Viewer: a *Write window* control with *Track k (t0–t1 ns)* views, each
  showing that window's T_f, lag, decisions and jitter; the grain inspector and life story show every window's
  decision for a grain the run heated; Run details lists the T_f and lag per track.

Viewer:

- The film's `x (nm)` axis gains number fields for the window's **x0 and x1 (nm)** and the film's shown
  **y range**. They track the current view (wheel-zoom, drag-pan, follow-head, minimap, y scroll) and, entered
  and committed (Enter or focus-out), set it to exactly that: the two pairs define the rectangle of film shown,
  x and y each at their own scale (so the view can be magnified in y as well as x), for putting two runs' film
  views on the same range to compare them. An invalid pair (`x0 >= x1`, `y0 >= y1`) is ignored; the x range is
  clamped to the film, and the y range may extend past it — the empty part shows as the void background — so
  two films of different thickness can share one frame. The film lane's height follows the picked x-by-y
  rectangle, so pixels stay square.
- The per-window analysis section gains *The track's profile, re-read after a later adjacent write*: a state
  selector (the window's own write, or the re-read after each later adjacent-track write, by frame) drawing the
  down-track profile with the window's own-write bit cells beneath as a constant spatial reference; the
  *How each transition is found* whole-track chart draws the written bit cells at the stored lag (VAMPIRE films;
  for MARS/LLB the cells now belong to this chart rather than the retiring set section). The legacy
  *Spatial analysis by set* section still renders for unrefreshed 1.1.x bundles and hides once the bundle carries
  re-analyses.

Fixed:

- A browser **resize while a run was still loading** crashed the film view's first fit (the stage's data
  is assigned only once its arrays have loaded, and the resize handler fitted the window off it anyway),
  leaving the view until the next redraw. The resize handler now waits for the stage to be in hand.
- In the film view of a **multi-window run** (a MARS/LLB multi-track write is one per-track write window), the
  bit cells and their readouts took the lag from the write's top-level manifest entry, which carries no
  per-window lag — so the cells sat at lag 0: never shifting with the freeze-lag control, never curving on the
  T_f isotherm, and the note and bits-lane lines showing a useless `lag 0 nm (none)`. They now follow the
  *active write window's* lag (and T_f), like a single-window VAMPIRE film does: they shift with the
  inferred/measured/custom/centres/none control, curve on the window's T_f isotherm, and per-window values are
  used when the write-window control switches tracks.
- `hamrvis jitter <bundle>` (and thus the refresh path for 1.1.x/`nosnap` bundles) now re-stamps
  `hamrvis_version` and `version` in the manifest, so a refreshed bundle no longer shows *This bundle was
  reduced with an older hamrvis*.
- The viewer's space-time panel redraws are fast on a large bundle: the head's pass step for a frame (where the
  write front is across the track) is now computed once per (track, position) instead of re-scanning every
  trajectory row of the panel for each grain (a 13,670-frame MARS write went from ~0.24 s to ~0.01 s per redraw).
- The viewer's playback keeps the film and the timeline in lockstep on a long grain series: when the frame a block
  holds is not in hand, the clock and the scrubber pause with the film instead of running on while it waits, and a few
  blocks ahead of the playhead are kept fetched, so playback has frames in buffer.
- The viewer no longer sets off long strings of parallel byte-range requests to the grain series (they back the
  browser up and fail with `net::ERR_INSUFFICIENT_RESOURCES`): a grain's life story fetches a few values at a time and
  fills in as they arrive, a mousemove over the space-time panel reads the overview rather than fetching a block, and a
  block whose fetch failed is not re-asked for until the film is sent to it again.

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
