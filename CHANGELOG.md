# Changelog

## Unreleased

Added:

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
- `hamrvis view` binds an interface with `--host` (default 127.0.0.1: local only; 0.0.0.0   makes the viewer reachable at the machine's IP, with no authentication). With 0.0.0.0 the printed URL is the machine's IP, so a colleague can type it.

Changed:

- The freezing temperature is called T_f (it is not the Curie temperature) and is the median over on-track grains only (|y − track centre| ≤ TW/2), as the freezing-temperature distribution already was. `reduce --tf` (`--tc` still works). `hamrvis jitter` brings bundles reduced before this to the on-track T_f and rescores their grains.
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

Fixed:

- The viewer's playback keeps the film and the timeline in lockstep on a long grain series: when the frame a block
  holds is not in hand, the clock and the scrubber pause with the film instead of running on while it waits, and a few
  blocks ahead of the playhead are kept fetched, so playback has frames in buffer.
- The viewer no longer sets off long strings of parallel byte-range requests to the grain series (they back the
  browser up and fail with `net::ERR_INSUFFICIENT_RESOURCES`): a grain's life story fetches a few values at a time and
  fills in as they arrive, a mousemove over the space-time panel reads the overview rather than fetching a block, and a
  block whose fetch failed is not re-asked for until the film is sent to it again.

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
