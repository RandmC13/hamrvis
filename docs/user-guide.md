# hamrvis user guide

This guide covers everything hamrvis does, from the VAMPIRE input to the last control of the viewer. How each
number is worked out, and where it comes from, is in [how-it-works.md](how-it-works.md); the files of a bundle are in
[bundle-format.md](bundle-format.md); the design choices behind it are in [decisions.md](decisions.md).

`hamrvis` below means the installed command; `python3 -m hamrvis` from a clone is the same.

Contents: [Install](#install) · [Quick start](#quick-start) · [Preparing VAMPIRE runs](#preparing-vampire-runs) ·
[inspect](#inspect-what-is-there) · [reduce](#reduce-make-a-bundle) · [On a cluster](#on-a-cluster) ·
[verify](#verify-check-a-bundle-against-the-raw-files) · [view](#view-the-viewer) · [export](#export-one-page-to-share) ·
[Runs and tabs](#runs-and-tabs) · [Workflows](#workflows) · [Runs it adapts to](#runs-it-adapts-to) ·
[How much is kept](#how-much-is-kept) · [Messages](#messages-and-troubleshooting)

## Install

hamrvis needs Python 3.8 or newer and numpy 1.17 or newer; nothing else. The viewer runs in any current browser.

```bash
pip install "git+https://github.com/RandmC13/hamrvis.git@hamrvis-v1.3.1"   # a release
# or from a clone:
git clone https://github.com/RandmC13/hamrvis.git && cd hamrvis && pip install .
```

Without installing, `python3 -m hamrvis ...` works from the top folder of a clone, as long as numpy is installed. On
a cluster without pip access, a clone and the cluster's Python module are enough (see [On a cluster](#on-a-cluster)).
`hamrvis --version` prints the version.

## Quick start

```bash
hamrvis inspect runs/                 # what was found, what each view needs, the estimated size
hamrvis reduce runs/ -o bundles/run   # one tab per run
hamrvis view bundles/run              # opens http://127.0.0.1:8737/
```

The repository's small example chain (a Monte Carlo relaxation, a write and a read-back) tries all of it in a few
seconds: `hamrvis reduce tests/scenarios/chain -o my-first-bundle`.

## Preparing VAMPIRE runs

hamrvis reads only what VAMPIRE writes, so the views a run gets depend on its input. To get every view from a HAMR
write, add:

```
output:column-headers
output:real-time
output:magnetisation
grain:real-time
grain:magnetisation
grain:output-rate = 1000
create:grain-shape-output
config:atoms
config:atoms-output-rate = 5000
config:output-format = binary
```

and `dipole:output-dipole-field` to a read-back run.

| Input keywords | Gives | Why |
|---|---|---|
| `output:column-headers` | Every run (required) | hamrvis finds the columns of `output` by their headers |
| `output:real-time`, `output:magnetisation` | Time line under the film, with the run's M_z and M_l | The time axis of a run; Monte Carlo runs use steps instead |
| `grain:real-time` (or `grain:time-steps`), `grain:magnetisation`, `grain:output-rate` | Grain view, grain life stories, space-time diagram, write analysis | `grain.txt` is the only per-grain time series; a time column is also what lets jobs continued from a checkpoint be joined |
| `create:grain-shape-output` | Grain list and outlines (`grain-coordinates.txt`) | VAMPIRE writes it for granular systems only; a continuous film gets atom views only |
| `config:atoms`, `config:atoms-output-rate`, `config:output-format = binary` | Atom-column view, one-layer view, x–z section, lowest-\|m\| map, exact grain outlines | Spin snapshots; binary is smaller and faster to read than text, and either works |
| `dipole:output-dipole-field` (read-back) | Stray-field map, field section, read-back waveform | The field VAMPIRE computed above the film |
| `hamr:lead-in-length` (writes) | The first bit of each track recorded whole on the film | A grain sets its direction where the laser has cooled it to its freezing temperature, the freeze lag behind the laser centre, so every bit lands that far upstream of where the head writes it; with no lead-in the first bit lands partly or wholly before the film. Half of `hamr:laser-FWHM-x` is enough for any freezing temperature above the middle of the laser's range (`inspect` gives the number for a run, and the reduce says when a run needed more) |
| `output:applied-field-strength` | Not needed | The head field is rebuilt from the input exactly as VAMPIRE applies it; if the column is there it is used to check that |

**Choosing the rates.** `grain:output-rate` sets the time resolution of every grain view and of the write analysis
(the decision moment of a grain is found to one grain frame); `config:atoms-output-rate` sets how often there is an
atom picture. Snapshots dominate the disk use: one binary snapshot of an 8.7M-atom film is about 210 MB. `hamrvis inspect` on a short test job shows what a
choice costs. Keep `hamr:active-window` snapshots as they are: hamrvis reads them (see
[Runs it adapts to](#runs-it-adapts-to)).

**Several magnetic materials.** hamrvis groups the magnetic materials into components (a recording layer, a cap, a soft
layer, a core and a shell; see [Runs it adapts to](#runs-it-adapts-to)) and shows each apart. Add
`grain:material-magnetisation` after `grain:magnetisation` so that each component has its own grain series and write
analysis: VAMPIRE's `grain:magnetisation` holds every component of a grain, so a cap that keeps its direction while the
laser erases the grain under it would hide the erasure. It makes `grain.txt` larger: one more block of the same size per
material (`hamrvis inspect` gives the size). Add `output:material-magnetisation` (cheap) for each component's M_z
against time in the timeline.

**Chained runs.** Run each stage (relax, write, read, anneal, ...) in its own folder and chain them with checkpoints as
usual; hamrvis orders them by the time each started. Keep the same output keywords in jobs that continue one run.

## inspect: what is there

```bash
hamrvis inspect <runs...> [reduce options]
```

Lists every run it finds, in tab order, and for each: its kind and tab title, folder, start time, VAMPIRE program and
integrator, the input and output file names, materials, output columns, whether grain views, atom views, the head
model and the field map are possible (and the input keyword that would add a missing one), for a write the lead-in
before its first bit and whether it holds the first bit on the film, the grid and the snapshots
kept, the memory a reduce would need, and the estimated bundle size and reduce time. It reads only small files, so it
is quick on any run. It takes the same options as `reduce`, so the estimate follows them. Run it first, and include its
output when reporting a problem. Example (the example chain's write):

```
write: hamr tab "Write"
  folder        tests/scenarios/chain/write
  started       2026-11-04 13:27:27
  program       hamr-simulation, integrator llg-heun
  files         input file 'input', output table 'output'
  materials     m.mat
  output table  6 columns (Real_time, B_applied, s0M_norm_x, s0M_norm_y, s0M_norm_z, s0M_norm_l)
  grain views   yes: 9 grains x 390 frames in grain.txt (0.0 MB in the bundle)
  atom views    yes: 2624 atoms in 1 coordinate file(s), 11 snapshots, 0.7 MB of spin files
                grid ~40 x 20 columns of 0.300 nm, layers ~20 x 10 x 4; 11 snapshots kept, ~0.0 MB in the bundle
  memory        11 snapshot worker(s) of ~0.10 GB (one per CPU); up to ~0.2 MB for the coordinates; ...
  head          1 track(s) x 3 bits, 3 written per track, bit 3 nm, track 5 nm, speed 1500 m/s
  lead-in       0 nm: the first bit may be recorded partly off the film (...); hamr:lead-in-length = 2 !nm holds it ...
```

A line reading `NOT USABLE: <reason>` or `no: <reason>` says what is missing and how to add it.

## reduce: make a bundle

```bash
hamrvis reduce <runs...> -o <bundle> [options]
```

`<runs>` are run directories, or folders whose subfolders are run directories, in any mix; every run becomes a tab
(see [Runs and tabs](#runs-and-tabs)). `<bundle>` must be a new or empty directory, or an existing bundle, which is
replaced. The reduce prints a log (`[hamrvis HH:MM:SS] ...`): per run, its kind and folders, the snapshot progress with
the time left, the checks it made on itself, and for a write the inferred freezing temperature, freeze lag and grain
outcomes. It ends with the bundle size.

### Options

All are optional; the defaults suit most runs.

| Option | Default | Effect |
|---|---|---|
| `-o`, `--out DIR` | (required) | Bundle directory |
| `--order DIR ...` | log start time, then name | Tab order by folder name, as `inspect` lists them |
| `--name TEXT` | the runs' common folder name | Name shown at the top of the viewer and in saved file names |
| `--every N` | 1 | Keep every N-th spin snapshot (the last is always kept) |
| `--no-snapshots` | off | Leave the spin snapshots out: grain views and grain shapes only |
| `--no-volume` | off | Leave the per-layer data out (one-layer view and x–z section): about 10 times smaller |
| `--precision 8\|16\|32` | 8 | Snapshot grids as int8 (steps of 1/127), int16 (1/32767) or float32 |
| `--grain-precision 16\|32` | 16 | Grain series as int16 (steps of 1/32767) or float32 (grain.txt's values) |
| `--grain-every N` | 1 | Keep every N-th grain.txt frame (and the last); the write analysis then uses the kept frames |
| `--layer-factor N` | 2, more for large systems | Layer cell size in atomic sites; 1 stores every atom (one site per layer can be empty in non-cubic lattices, so 1 can leave holes) |
| `--top-max P` | 4000000 | Pixels per snapshot before the atom-column map is coarsened |
| `--layer-max C` | 2500000 | Cells per snapshot before the layer grid is coarsened |
| `--components NAME=1,2,3 ...` | materials of the same heights and core–shell size form one | Group the magnetic materials into components yourself: a name and its material numbers each, the recording layer first (see [Runs it adapts to](#runs-it-adapts-to)) |
| `--freezing-temperature K` | inferred from the on-track grains | Freezing temperature T_f for the write analysis (the temperature at which a grain's direction is set under this head, not the Curie temperature); sets the freeze lag through the laser profile |
| `--no-jitter` | jitter computed | Skip the transition jitter, curvature and side-track erasure of HAMR writes (see [jitter](#jitter-transition-jitter-and-side-track-erasure)); `hamrvis jitter` can add them later |
| `--jitter-lag measured\|tf\|NM` | `measured` | Freeze lag for those results: the isotherm the transitions lie on, the T_f lag, or a lag in nm |
| `--pixel NM` | 0.5 | Pixel-mesh pitch (nm): the mesh a granular (MARS/LLB) run is read on — its per-track-write analysis and its re-reads of the earlier-written tracks; ignored for VAMPIRE runs |
| `--decision X` | from the write | Write analysis: m_z/\|m\| below this in the final direction, from the grain's hot window on, counts as not yet decided |
| `--heated X` | from the write | Lowest \|m\| in the grain's hot window below this means the laser erased the grain. By default both are set between the \|m\| floor the hottest grains reach (above 0 with a layer of higher Curie temperature) and the cold \|m\|, for each write window and each component |
| `--settled X` | 0.3 | \|final m_z/\|m\|\| below this means no clear direction at the end (undecided) |
| `--full-field X` | 0.4 | \|B\| / peak field at the decision above this is "full field", below it "field reversal" |
| `-j`, `--workers N` | CPUs − 1, limited by memory | Parallel snapshot workers |
| `--mem GB` | free memory, or what is left of the Slurm job's limit | Memory budget for the snapshot workers |
| `--input-file NAME` | `input`, else the name in the log | The runs' input file name, if VAMPIRE ran with `--input-file` and it is not found |
| `--output-file NAME` | `output`, else the file with VAMPIRE's header | The runs' output table name, if VAMPIRE ran with `--output-file` and it is not found |

The four analysis thresholds are explained in [how-it-works.md](how-it-works.md); they change the analysis only, not
the stored data.

### Size, time and memory

In one 8.7M-atom write, 430 snapshots (90 GB) became a 2.2 GB bundle. `--no-volume`
cuts most of the rest, `--every` and `--grain-every` cut proportionally. `inspect` estimates the size and time.

Snapshots are reduced in parallel, one worker per CPU with one left free, no more than there are snapshots, and no
more than fit the memory budget (the log says which limit applied). The reducer holds at most one frame of `grain.txt`
and 16.8M atoms of a spin file at a time, so a run's size is limited by disk, not memory. If a worker is killed for
lack of memory, the reduce stops with a message; run it again with a lower `-j` or `--mem`.

### Interruptions

An interrupted reduce (time limit, out of memory, Ctrl+C) carries on when the same command is run again: finished runs
and finished snapshots are kept (`carrying on the interrupted reduce ... k of n runs were complete`). The folder
`.reduce-work` inside the bundle holds what it needs meanwhile and is removed at the end. Running it with other runs
or other options starts again.

## On a cluster

Reduce where the data is, then copy only the bundle home. The repository's `scripts/slurm-reduce.job` does this:

```bash
cd hamrvis                                         # a clone on the cluster
sbatch --account=<project> scripts/slurm-reduce.job <runs> <bundle> [reduce options]
PY_MODULE=<python-module> sbatch --account=<project> scripts/slurm-reduce.job ...   # if python3 with numpy needs a module
```

It asks for 16 CPUs, 16 GB and 2 hours (change the `#SBATCH` lines or pass `sbatch` options), prints the Python and
numpy versions, the reduce log, the time taken, the bundle size and an `rsync` line to copy it home. Paths are relative
to the folder you submit from. Workers follow the job's CPUs and memory limit. If the job runs out of time, submit it
again with the same arguments: it carries on. As a guide, the 8.7M-atom write above took 45 s on 32 CPUs with
full snapshots, and 351 s with `hamr:active-window` snapshots (read one after another).

`hamrvis verify` (below) also belongs on the cluster, as it needs the raw files. To look at a bundle on the cluster
without copying it, run `hamrvis view <bundle> --no-browser` there and forward the port:
`ssh -L 8737:127.0.0.1:8737 <cluster>`, then open <http://127.0.0.1:8737/> at home. The viewer reads the bundle in
pieces as it needs them, so this works over a slow connection, but a local copy is faster.

## verify: check a bundle against the raw files

```bash
hamrvis verify <bundle> [--run ID ...] [--every N] [--json FILE]
```

Re-reads the raw run files the bundle was made from (at the paths recorded when it was reduced) with an independent
reader in `hamrvis/verify/` that imports nothing from the rest of hamrvis, and compares every stored array and number:
the output table, head parameters, grain list and series, grid, column and layer atom counts, grain map and centres,
every snapshot's columns and layers, the lowest-|m| map and the dipole cells. Each check prints one line:

```
  ok   snapshot columns (11 snapshots)          21,648 values  max diff 0.00394  (tolerance 0.003937008)
```

and the run ends with `<n> checks, <k> failed, <s> s`. The tolerances are the stored roundings (half a step of the
encoding), listed in `hamrvis/verify/check.py` and in [how-it-works.md](how-it-works.md). The result is stored in the
bundle and shown under Run details.

| Option | Effect |
|---|---|
| `--run ID ...` | Check these runs only (the IDs are the folder names, as in the tabs) |
| `--every N` | Compare every N-th snapshot (the lowest-\|m\| map is then not checked) |
| `--json FILE` | Write every check as JSON |

Exit status: 0 if everything agrees, 1 if anything differs, 2 if it cannot check (not a bundle, an unknown `--run`, or
the run directories are not where they were: a bundle copied away from its runs cannot be verified). It reads every
snapshot again with a simpler reader, so it takes longer than the reduce: about 285 s against 45 s for the 8.7M-atom write.

## jitter: transition jitter and side-track erasure

```bash
hamrvis jitter <bundle> [--run ID ...] [--lag measured|tf|NM] [--skip-first N] [--detector centroid|erf]
               [--slices N] [--bin NM] [--json FILE] [--no-store]
```

`hamrvis reduce` already does this for every HAMR write, at the measured lag, as its last step (unless
`--no-jitter`). Run `hamrvis jitter` to add the results to a bundle reduced before that, or to redo them with other
options (another lag, detector, bands or bins). It reads the bundle only (no raw files, no reduce), for every HAMR
write in it. It reports:

- **Jitter**: the standard deviation, over the track's transitions, of the detected minus the intended position, with
  its statistical uncertainty. Each transition is detected as a reader would see it, in the mean m_z across the
  on-track part of the track (|y − track centre| ≤ TW/2) at the last frame: the centre of the change between the
  levels either side (or, with `--detector erf`, the centre of an erf fit). A MARS/LLB film is read on a pixel mesh
  (`--pixel` of the reduce). The intended position is the bit boundary b·BL − lag, curved like the T_f isotherm and
  averaged across the track as the detection is. The mean of the residuals is printed apart as the mean position,
  with the mean by the run length before and after each transition; at the measured lag it is 0.
- **Transition curvature**: each transition located again in bands across the track; how far the track edges lead
  the centre (the bow) and the radius at the centre, against the T_f isotherm's.
- **Thermal model**: σ_T / |dT/dx|, the spread σ_T of the grains' decision temperatures divided by the laser's
  along-track gradient at the freeze lag, and how far the measured jitter is from it (in %).
- **Field following**: down to what temperature cooling grains still follow a reversal of the head field. At every
  reversal, each erased on-track grain in the field box that is past its peak temperature and has a direction against
  the new field (|m_z|m|| at least the write analysis's decision level) is a test; it follows if it has a direction
  along the new field on the last frame before the field next reverses or turns off (that frame only: as long as the
  run of same-polarity bits after the reversal), and a grain still disordered then is left out. P(follows | T) is
  fitted with Φ((T − T_fw)/σ): T_fw, the field-freezing temperature (high is good), σ (small is good), the 10 % point,
  the share still following below T_fw − 3σ (late writes), and the coldest grain that followed. T_fw should sit near
  T_write. In the viewer, click a bar of *Field following while cooling* to see the tests behind it: each grain's
  m_z|m| through its field period (signed so the new field is up) and a table of them; click one to select the grain.
- **Side-track erasure**: for grains that were ordered before the laser came near them, the share whose sign was lost
  (erased = 1 − mean of sign before × sign after) in bins of distance from the track centre; the half-width where that
  falls through 0.5, how far it reaches past the track edge, and the erased share in the adjacent track's band
  (TW/2 to 3TW/2). The written share (agreement with the intended bit) is given beside it.

A bundle reduced with hamrvis 1.0.0 or earlier took its freezing temperature T_f over all grains; jitter first brings
it to the on-track T_f and rescores its grains (it says so), unless T_f was given with `--freezing-temperature` or
`--lag` gives a lag in nm.
The result is stored in the bundle and shown at the end of the viewer's Write analysis.
[how-it-works.md](how-it-works.md#jitter-and-side-track-erasure) gives every definition.

| Option | Effect |
|---|---|
| `--run ID ...` | These runs only |
| `--lag measured` | The default: fit the lag of the isotherm the transitions actually lie on (from their mean position across the track) and report the write temperature T_write it implies; everything lag-dependent is then taken at it, and the viewer's freeze-lag control offers it. A MARS/LLB film gets the transition lag on its pixel profile |
| `--lag tf` | The lag of the on-track T_f |
| `--lag NM` | A freeze lag in nm for the intended positions; the bundle's T_f is then left as it is |
| `--skip-first N` | Leave out the first N transitions of each track (the turn-on transient) |
| `--detector centroid\|erf` | Transition position: the centre of the change in the window (default), or the centre of an erf fit |
| `--slices N` | Bands across the track for the transition curvature (default 6; 0 for none) |
| `--bin NM` | Bin width in \|dy\| of the erasure profile (default TW / 4) |
| `--json FILE` | Also write the result as JSON |
| `--no-store` | Change nothing in the bundle |

Exit status: 0, or 2 if there is no bundle or no HAMR write with a write analysis in it.

## view: the viewer

```bash
hamrvis view <bundle> [-p PORT] [--host ADDRESS] [--no-browser]
```

Serves the viewer and the bundle on `127.0.0.1:8737` (only this computer can reach it) and opens it in the browser.
`-p` chooses another port, `--no-browser` only prints the address. Ctrl+C stops it. `--host 0.0.0.0` (IPv4) or
`--host ::` (IPv4 and IPv6) serves on every network interface and prints the machine's address, so a colleague on the
same network can open it; there is no password, so do this only on a network you trust. A reloaded page downloads
only the files that changed. With the default address nothing leaves the computer;
the page loads its font from Google Fonts and falls back to a system font offline.

### Layout

From the top: the run name and size (atoms, grains, film size) and, after a ·, how long VAMPIRE ran the run in
view (wall clock), the tabs (one per run), the controls bar (stays at
the top while scrolling), the film axis with the zoom buttons, the lanes, the transport bar, then the inspector beside
the space-time diagram, the write analysis and the Run details. The ◐ button switches between light and dark
(remembered; the default follows the system).

### Industry units

The units button in the header names the units shown, **SI units** or **Industry units**; click it to switch
(SI until you choose otherwise; your choice is remembered for each bundle). Industry units are those of the recording industry. Only what is
shown changes; the bundle, the write analysis and the command line stay in SI.

| Quantity | SI (default) | Industry units |
|---|---|---|
| Temperatures (laser, peak, freezing, isotherms, input temperatures) | K | K |
| Head field, field at a grain | T | kOe (1 T in the gap corresponds to 10 kOe) |
| Read-back (stray) field | mT | Oe (1 mT corresponds to 10 Oe) |
| Bit length, track pitch, positions, lag | nm | nm |

Writes also list, in industry units:

| Readout | Meaning | From |
|---|---|---|
| linear density (kBPI) | thousands of bits per inch along the track; with one flux change per bit cell this is also the flux-change density in kFCI | 25.4 × 10⁶ nm / bit length |
| track density (kTPI) | thousands of tracks per inch across the film | 25.4 × 10⁶ nm / track pitch |
| areal density (Tb/in²) | 10¹² bits per square inch: linear density × track density | |
| data rate (Gb/s) | bits written per second | head speed / bit length |

The head-model check in Run details compares with VAMPIRE's `B_applied` column and stays in T.

### Tabs

One tab per run, in run order. Each shows the kind of run (Write, Read-back, Monte Carlo, or the VAMPIRE program for
other runs) and a line with the folder name and a summary: bits and head speed for a write, integrator and temperature
for a Monte Carlo or other run, "dipole field" for a read-back. Hovering a tab shows its folders (several for a run
continued over jobs). The address ends in `#<folder>`, so a run can be bookmarked; without one the first write opens.
Bundles made before format version 2 use `#relax`, `#write`, `#read`.

### Controls bar

Controls that do not apply to the run or its data are hidden or greyed out.

| Control | Options | Notes |
|---|---|---|
| Film view | Grains · Atom columns · One layer | Grains: one colour per grain from `grain.txt`. Atom columns: the mean spin of each column of atoms through the film (about 40 atoms), of the component selected. One layer: one atomic layer, cells of 2 × 2 sites by default. Atom views show the nearest snapshot |
| Component | Whole grain · one button per component | Runs of several magnetic components: which one the Grains colours, the grain inspector's m_z, the space–time panel, the bits lane, the write analysis and the Atom columns show. Each component has its own grain series and analysis with `grain:material-magnetisation`; Whole grain is their moment-weighted mean (VAMPIRE's `grain:magnetisation`), scored with the recording layer's analysis, and its atom columns hold every component. A component without a series of its own (no `grain:material-magnetisation`) has its atom columns only |
| Layer | slider, `z <x> nm` | One-layer view only: which atomic layer, and the component(s) in it |
| Smooth | off · 2 × 2 · 4 × 4 · 8 × 8 | Atom views coloured by m_z or m_z vs intended. Averages neighbouring pixels on screen (empty pixels stay empty; the data and the tooltip are unchanged). A column averages only ~40 atoms, so an erased region looks speckled rather than white without it |
| Colour by | m_z · m_z vs intended · Peak T · Lowest \|m\| · Material | m_z: blue (down) to red (up). m_z vs intended: green where it matches the bit written there, ochre where not, grey for grains the laser never erased (writes only). Peak T: the highest laser temperature each point reaches in the run (head model needed). Lowest \|m\|: the lowest magnetisation length each grain or column reaches in the run, which shows where the laser erased the film (the recording layer's columns). Material (One layer, runs of several components): a colour per component, also in the x–z section; the inspector lists the colours |
| Material outlines | checkbox | Runs of several components: lines between cells of two components in One layer and the x–z section, over any colouring, so m_z stays readable while showing where each material is |
| Sensor z, Reader width | sliders; width 1–40 nm (default 10) | Read-back runs: the height of the stray-field map (it opens at the layer holding the field when only probe cells were computed, else at 55 % of the film height) and the width of the band the read-back waveform averages |
| Bit cells | checkbox | Writes: every bit's region on every track, shifted upstream by the freeze lag, and the band hotter than the freezing temperature (the part of the track that can be written) |
| Bit polarity | checkbox (after Bit cells) | Outlines each cell's part inside that band in the colour of its mean m_z (atom-weighted over the grain pieces it holds; grey if \|m_z\| < 0.05) and marks ✓ / ✗ against the bit where the cell is wide enough; field-free `0` bits get no mark |

### Film axis and zoom

Every lane shows the same x range of the film, and the film lanes (Film, Stray B_z) always show it at its true aspect
ratio: one nm is as long in y as in x. Scroll on a lane to zoom about the pointer (a trackpad pinch does the same),
drag to pan, shift + drag to zoom to the box drawn, double-click to zoom in; on the film lanes these work in x and y
together, on the others in x. A box on a film lane shows exactly what it holds: the film lanes take its shape (up to
60 % of the window's height, or their own height if that is more; a taller box is fitted by its height), and 0 or F
gives them their own height back. The − + buttons zoom about the middle of the view and ⌂ (or 0) goes back to the view the run
opened on. That view holds the whole film unless the film is too long to read at full width or taller than its lane;
then a ↔ button (or F) shows the whole film, smaller, centred in the lane with the lane's background around it. A film too flat to read at full width opens on its first part; a film
taller than its lane shows part of its height, with a scroll bar at the right edge and its y range under the lane.
While not all of the film is in view, a thumbnail of the whole film appears under the Film lane's title, at the
film's true shape. Hover over it (or focus it with Tab) to show it larger beside it, with its grains, the head and a
box around the part in view: click or drag on it to move there. For a write, *follow head* keeps the head in view (any zoom or pan turns it off). The section line (the
dashed line on the film) moves when you click the film, or drag from the line itself. A short hint over the film says
how to move about until you first zoom or pan; afterwards, hover the **?** beside the Film lane's title for the same
list. Hovering any lane draws one crosshair through all of them with its x.

### Lanes

- **Bits** (writes): the intended bits of every track, one row per track as on the film (more than 8 tracks: 4 at a
  time), shifted upstream by the freeze lag, each marked ↑, ↓ or 0. Under each bit a bar shows the share of its erased
  grains written correctly (green) and wrongly (ochre), with the count; grey until written. A box marks the bit under
  the head. Hover for the bit, track, intended direction, x and when it was written.
- **Film** ("Written" in a read-back): the film in the chosen view and colour. A read-back has no grain data of its own,
  so its Written lane shows the write it read: at the state it loaded when hamrvis could tell which (a read from the
  checkpoint saved after a track, `hamr:save-track-states`; the tab then says "after track N" and opens on that track),
  else at the end of the write. On it: the laser isotherms (solid:
  freezing temperature; dashed, dash-dotted, dotted: 600, 500, 400 K, where they fall between the laser's minimum
  and maximum), the head-field box with its direction and strength (`↑ 0.80 T`; dashed when the field is 0), the
  selected and hovered grain outlines, the dashed section line, the Bit cells and polarity overlays, and the reader
  band in a read-back. When the snapshot shown is not at the current time, its time is printed on the image. Hover for
  the column or grain values (see *Readouts* below). Click a grain to select it (click again to deselect); clicking or
  dragging also moves the section line to that y.
- **x–z section**: a slice through the section line from the nearest snapshot, twice as tall as true at the zoom shown
  (within 40 px and 45 % of the window), so zooming in makes its cells readable (needs the layer data). Multi-track runs
  have **Go to track** buttons in the controls bar: each puts the section line on that track's centre.
- **Stray B_z** (read-back): the field at the sensor height, green (down) to purple (up), scaled to the 99.5th
  percentile shown; click to move the section line. **B_z x–z**: the field in the plane of the section line, dashed
  lines at the film top and the sensor. **Read-back**: the mean B_z across the reader band along x, dotted lines at
  the intended bit transitions, a dot at each bit's centre and the dashed threshold. **Bits read**, for the track the
  section line is on: *Intended*; *Written*, the direction of the grains under the reader band in the state read;
  *The magnetic field above the bit*, up where the read-back at the bit's centre is above the threshold, midway between
  the two field levels (found from the field values alone). Outlined: differs from the row above. *Bits as 1/0*
  shows the bits as 1 and 0, the +1 and −1 of `hamr:bit-sequence` that write them, instead of arrows. No read head is
  modelled: this is the field of the recording itself. The read-back panel lists per track the separation of the two
  field levels over their spread (separation/noise) and both counts.

A lane that cannot draw says `This lane could not be drawn: ...` instead of staying blank; data that cannot be read
gives a banner `Part of the data could not be read: ...`.

### Transport

Directly under the film: start, play/pause, end, the speed (0.1× to 30×, default 3×; frames per update, about 30
updates a second) and the time bar, which shows the bit windows and the run's M_l (grey) and M_z. Click or drag it to
seek. The clock reads `t <time> / <end>` and, for a write, the laser x, the bit being written and the head field. Monte
Carlo runs count MC steps. The bar is hidden when a run has one frame.

### Keys and mouse

| Input | Does |
|---|---|
| Space | Play / pause |
| ← → | One frame back / on (shift: 50 frames) |
| Home, End | First, last frame |
| + (or =), − | Zoom in, out (about the middle of the view) |
| 0 | Reset the view (the one the run opened on) |
| F | Whole film (the same as 0 when the opening view holds all of it) |
| Esc | Deselect the grain |
| Wheel, trackpad pinch | Zoom about the pointer |
| Drag, horizontal wheel | Pan |
| Shift + drag | Zoom to the box drawn |
| Double-click | Zoom in about the point |
| Drag from the section line | Move the section line |
| Click on the film | Select a grain and move the section line |
| Click on a chart (life story, space-time) | Go to that time (and select that grain) |
| Click on a decision plot | Select that grain, without moving the time |

Keys are ignored while typing in a field. On a touchscreen a one-finger drag on a lane pans (scroll the page beside
the lanes); there is no pinch zoom there, use the − + buttons.

### Readouts and marks

Every readout label carries a mark, explained when hovered: **recorded** (VAMPIRE wrote it: m_z, |m|, atom counts,
column values, fields), **reconstructed** (hamrvis rebuilt it from the run's input, as VAMPIRE computes it: laser
temperature, head field, head position) or **interpreted** (hamrvis's write analysis: outcomes, freezing temperature,
freeze lag, bit correctness). [how-it-works.md](how-it-works.md) gives the source of each.

### Inspector

With no grain selected it shows the run's facts: for a write, grains and bits correct now and at the end, freeze lag,
freezing temperature, head field and speed, bits written, bit length and laser temperatures, with a legend for the
isotherms and the head box (and with several components, their colours); for other runs, program, integrator, temperature, steps and grains. Hover a grain or click
to keep it: its outcome (✓ intended, ✗ wrong, outside bits, undecided, not erased), position, magnetic atoms, m_z,
|m|, intended bit, final m_z, decision moment and what it felt then (temperature, head field, field at the grain, how
far behind the laser and off the track centre), peak temperature and lowest |m|. With several components, a table
gives each component of the grain: its atoms, m_z now, lowest |m|, the temperature at its decision and its outcome
(from its own analysis). Below, its life story: laser
temperature, |m|, m_z and field felt against time around its hottest moment (*whole run* shows all of it); the green
line marks the decision, the other line the current time. Click the chart to go there.

### Space–time

One row per erased grain (*all grains* for every grain), sorted by x, time left to right, coloured by m_z; dashed: the
laser centre passes the grain; tick: its decision. Track and bit boundaries are marked. Hover for the grain, time and
m_z; click to select the grain and go to that time. With more frames or grains than pixels, each pixel shows the frame
or grain that differs most from the pixel before it, so a short event stays visible (the time bar does the same).

### Write analysis

For a write, this section scores how the bits were written. A write that sweeps **several tracks** (multi-track
MARS/LLB writes, and VAMPIRE writes of more than one track) is analysed per **track write**: one sweep of the head
along one track, from when it starts writing that track until it moves to the next. Each track write has its own T_f, freeze lag, grain outcomes, score and jitter. The film
always shows every track as its own write left it: its bit cells, ✓ / ✗ marks, the Bits lane, the inspector and the
scores in the run's facts each use the T_f and lag of that track's write (the facts list each track's T_f and lag).
The *Track write* control in the controls bar chooses which track write this section shows: on *Auto* (the default)
the write of the track being written at the frame shown, so that it follows playback; pick a track (*Track k (t0–t1
ns)*) to keep that one until *Auto* is picked again. Near the boundary between two tracks a wide laser can heat one
grain in both tracks' writes; such a grain keeps a separate decision (frame, T_dec, field, direction, intended bit)
for each: the film scores it in its own track's write, and the inspector and its life story also list its decision
in the other. A write of one track has one analysis.

At the top: the erased grains written as intended (grains outside the bits are not counted), the freezing temperature
T_f (from the on-track, settled grains, or given with `--freezing-temperature`), the freeze lag and the head field.
The **freeze lag** control rescores everything in the viewer only (the bundle is unchanged): *measured* (the isotherm
the transitions lie on, with its write temperature T_write; the default when the bundle has one), *inferred* (or *from
the given freezing T*), *none*, *custom* (a number in nm) or *from bit centres* (the x of bit 1, 2, ... as measured
elsewhere, in nm); *in use* shows the value. Grains are scored against bit cells that curve like the T_f isotherm (off
the track centre a grain cools through T_f nearer the laser); the *Bit cells* overlay draws them so. Then the charts:

- *Decision positions*: where each grain froze relative to the laser, ✓ / ✗, hollow if off the track, with the T_f
  isotherm, the T_write isotherm when measured, and T_sw. The *Axes* row under it sets the plot's x and y ranges
  (*auto*, or the nm typed in; *reset axes*).
- *Freezing temperature*: the distribution of T_dec over the settled on-track grains, and P(correct | T_dec) =
  Φ((T_dec − T_sw)/σ_sw) refitted to the grains as scored at the lag in use (dotted when it is a poor fit).
- *Decision temperature vs track offset*: each grain's T_dec against its distance from the track centre, with T_f.
- *Score against lag* (the score for every lag; the lag in use, the inferred one and the measured one marked) beside
  *Outcome by head field at decision* (full field, field reversal, field off).

Click a point of either decision plot to select that grain (ringed in both, highlighted on the film) without moving
the time.

*Jitter and side-track erasure* follows (computed by `reduce`, or added later with `hamrvis jitter`): the lag the
numbers are at, then one row of figures with short labels: T_write and the measured lag, the jitter (± its
uncertainty, and how many transitions were detected), the thermal model σ_T / |dT/dx| and how far the jitter is from
it, the mean position − intended (only when the lag is not the measured one: there it is 0 by construction), how far
erasure reaches past the track edge, and the erased share in the adjacent track. Its charts:

- *Transitions: detected − intended*: every transition (hover for its runs, fit and why it was left out; click to
  select it); the shaded band is the mean ± 1σ, so about a third of the counted points lie outside it.
- *Erasure across the track*: the erased and the overwritten share against y − track centre (upwards, as on the film).
- *Transition shape across the track*: the bow and the radius above it, the mean position in each band with the
  parabola fit and the isotherm; *1:1 aspect* draws it with the same nm per pixel along and across the track.
- *Field following while cooling*: the share of tested grains that followed a field reversal against their
  temperature at it, with the fit Φ((T − T_fw)/σ) (see [jitter](#jitter-transition-jitter-and-side-track-erasure));
  click a bar for the tests behind it.
- *How each transition is found*, folded until opened (clicking a transition opens it): the mean m_z across the
  on-track pixels along the whole track with the intended (top) and detected (bottom) transitions marked, the
  written bit cells of the track beneath (green written `+`, red written `−`, at the stored lag), and below
  it the selected transition's window with each pixel column, the erf fit and the intended and detected positions.
  Click on the track to select the nearest transition.

A track written before an adjacent one also gets
*[the re-read after a later adjacent write](#the-earlier-written-track-re-read-after-a-later-adjacent-write)* here.
With several components, the *Components* table comes next (see below). *How these are worked out* (folded) gives
the rules: the track writes, the bit cells, the freeze lag, T_f and its distribution, the hot window and the |m|
levels, the jitter and erasure, the components and the re-read. *Terms and metrics* (folded) explains every symbol and
number of the section. A bundle reduced before hamrvis 1.3.0 (or before bundle format 3) shows a warning that its
write numbers may differ from the current analysis: reduce it again, or run `hamrvis jitter` on it.

### The earlier-written track, re-read after a later adjacent write

A multi-track write is analysed **per track write**: each track write's analysis above is that track's write — its own
T_f, lag, transitions and jitter. A track written **earlier** can be degraded by a later adjacent write, so after
`hamrvis jitter` each such track carries *The track's profile, re-read after a later adjacent write* at the end of
its *Jitter and side-track erasure*. The **state** selector picks *own write* (the track's own down-track profile
at the last frame of its sweep) or one of the re-reads (*after track k wrote*, at the end of that later sweep — the
last trajectory row on that track, read at the nearest grain-series frame for MARS/LLB; the last frame of the later
track write for VAMPIRE), and the chart draws the selected state's down-track profile (the other states drawn dashed for
comparison) with the own write's bit cells beneath at the stored lag, as a constant spatial reference.

A re-read is **profile only**: no write to the track happens on that frame, so there is no lag there, no jitter, no
transitions and no T_dec — those are all the write's. It exists to be looked at: the degradation the adjacent write
did to the profile, against the own-write shape. For a three-track write in the order 2, 1, 3 the middle track 2
is re-read after track 1's write and after track 3's write; the last-written and non-adjacent tracks have
none. **Both** VAMPIRE and MARS/LLB writes get the re-reads, on the same kind of data (the film grain map / the
pixel mesh).

With several components the analysis is the selected component's (Whole grain, or one without a series of its own,
shows the recording layer's, and the heading says so). Every component is scored against the same bit cells, at the
recording layer's lag, so the bits do not move when you switch component; its own freezing temperature is shown
beside them. A *Components* table lists every component with its own analysis: erased grains, freezing temperature
and the lag it alone would give, the median temperature
at which it lost its order, its median lowest |m|, in how many grains it ends parallel to the recording layer, the
median delay of its decision after the recording layer's (ps, and nm the head moved), and its score. A line under the
table says how each component follows the recording layer.

### Run details

The source folders, when and with which hamrvis it was reduced, the viewer version, the jobs a run was continued in,
the run time (wall clock against the simulated time, and each job's when it was continued over several; VAMPIRE's
"Simulation run time" from each log, or, for a job stopped before it wrote that line, the time from its log's first to
last time stamp, so the total reads "at least"),
bits written and reported, the track order (`hamr:track-order`), the components (each one's materials, height and
atoms, whether the grain magnetisation holds them apart or together, and any grain ID that holds no recording layer),
snapshots (and any
left out as unreadable), the freezing temperature and lag with their
source (per track for a write of several tracks), and every note the reduce made (see [Messages](#messages-and-troubleshooting)). Under *Checks made when
reducing*: the head model against VAMPIRE's head positions and `B_applied` column, the stored column values against the
exact means, the snapshots' grain averages against `grain.txt`, how the grain outlines were drawn, and the result of
`hamrvis verify` if it was run. Then every keyword and value of the run's input.

### Save PNG

Stacks the axis and all lanes, with a header line (run, stage, time, lag), into one PNG named
`<name>-<run>-<frame>.png`. Local viewer only.

### Colours

Magnetisation: blue (down) to red (up). Fields: green (down) to purple (up), so a field never reads as magnetisation.
Written as intended: green; wrong: ochre; not erased: grey.

## export: one page to share

```bash
hamrvis export <bundle> -o page.html [--grain-step N] [--snap-step N] [--no-volume] [--limit-mb MB] [--artifact]
```

Writes one self-contained HTML page (viewer and data) that opens without hamrvis. To keep it small, grain frames are
thinned to every 4th (`--grain-step`, default 4) and snapshots to every N-th (`--snap-step`, default 1; the last is
always kept); `--no-volume` drops the layer data. It refuses to write a page over `--limit-mb` (default 15.5, for
sites with a 16 MB limit) and says what to raise. `--artifact` leaves out the document skeleton, for hosts that supply
their own. Save PNG is not in exported pages.

**Before sharing** a bundle or page: both record the absolute paths of the run folders, shown under Run details.

## Runs and tabs

`reduce` finds every run in the folders given and works out what each one is from its own files; nothing is assumed
about the workflow.

- **Kinds of run** (`hamrvis/runs.py`, `TYPES`): *Write* (`sim:program = hamr-simulation`: head model, bits lane,
  write analysis, space-time), *Read-back* (dipole field output: stray-field map, field section, read-back waveform),
  *Monte Carlo* (Monte Carlo integrators: time in MC steps). Any other run gets a tab titled with its VAMPIRE program,
  showing what it wrote (grain and atom views, time line, run details). Field maps are shown for any run that wrote
  `dipole-field.txt`.
- **Order**: the order the runs started (the first time stamp of each `log`), since chained runs run one after
  another; then folder name. `--order` sets it by hand.
- **Runs continued over several jobs** (`sim:load-checkpoint = continue`, same input otherwise, resuming at a step the
  previous job reached) are one run and one tab; where jobs overlap the later one is used. A job may run on another
  number of processes or GPUs, or with another `config:output-mode` / `output-nodes`: its snapshots are read with its
  own atom coordinates.
- **Comparisons**: a run after a write (a read, an anneal, ...) is compared with the nearest write before it: bit
  cells, bit polarity and "m_z vs intended" use that write's bits.

## Workflows

Relax → write → read is one workflow among many. These were tested end to end (tabs listed in the order they appear):

| Workflow | Folders | Tabs |
|---|---|---|
| Relax, write, read | relax, write, read | Monte Carlo · Write · Read-back |
| Write first, then anneal and read | write, anneal, read | Write · Monte Carlo · Read-back (the anneal and read are compared with the write) |
| Other programs before a write | field-cool, loop, write, read | field-cool · hysteresis-loop · Write · Read-back |
| A write continued over two jobs on 2 then 1 MPI ranks | write-job1, write-job2, read | Write (one tab for both jobs) · Read-back |
| Several reads with different dipole solvers, folder names out of order | z-write, c-read-macrocell, b-read-tensor, a-read-hierarchical | Write · Read-back · Read-back · Read-back (in run order, not name order) |
| Overwrite a written track | write-tracks, overwrite-slow, read | Write · Write · Read-back (the read is compared with the overwrite) |

## Runs it adapts to

Nothing is tied to one run. The reducer reads everything from the run's own files:
- tracks, bits per track and the bit sequence follow VAMPIRE's rules (`hamr:number-of-bits`, `track-size`,
  `track-padding`, single-tone or user-defined sequences, field-free `0` bits), and the tracks are written in the order
  of `hamr:track-order`; the extra snapshots of `hamr:save-track-states` are read like the others;
- several magnetic materials: grouped into components, the materials with the same `minimum-height`,
  `maximum-height` and `core-shell-size` (so FePt1, FePt2, FePt3 of one layer are one component, "FePt"; a cap, a
  soft layer, a core and its shell are each one), named by their common stem; the lowest is the recording layer, scored
  against the bits; `--components NAME=1,2,3 ...` (material numbers, the recording layer first) groups them yourself.
  The grain map, outlines, centres and atom counts are the recording layer's; each component has its own atom
  columns, its place in the layer views and the x–z section, and with `grain:material-magnetisation` its own grain
  series and write analysis (freezing temperature, where it lost its order, lowest \|m\|, whether it ends parallel to
  the recording layer and how long after it it is decided). A continuous layer's atoms over the gaps get a grain ID
  of their own from VAMPIRE, which hamrvis lists as no grain of the recording layer ("no magnetic atoms"). Without
  `grain:material-magnetisation` the grain series is VAMPIRE's grain magnetisation of every component, and a note says so;
- the head field follows `sim:min/maximum-applied-field-strength`, rise/fall times and the field direction;
- `grain.txt` columns follow the input's `grain:` keywords in order (`time-steps` or `real-time` etc.); a `grain.txt`
  hamrvis cannot read (no `grain:magnetisation`, or an unknown keyword before it) leaves out the grain views with a
  note instead of stopping;
- input files are read as VAMPIRE reads them: every unit VAMPIRE knows (`!um`, `!kOe`, `!ps`, `!nm/ns`, ...), values
  without a unit in VAMPIRE's internal units (A, s, T, A/s: a bare `hamr:head-speed = 3e11` is 30 m/s), integer lists
  such as `hamr:bit-sequence` read the way VAMPIRE reads them; an unknown unit or one of the wrong kind is an error
  naming the key;
- file names: the input is `input` or the one the log names (`Opening main input file`); the output table is `output`
  or the file starting with VAMPIRE's `# Output file for vampire simulation` header. A job continued from a checkpoint
  appends to its table without that header, so a custom output name there needs `--output-file`;
- a missing material file: every material counts as magnetic (with a warning); continuous films (no
  `grain-coordinates.txt`) get atom views only, with the snapshots as frames; a last row a stopped job left
  half-written in `output` or `grain.txt` is left out;
- snapshots in binary or text, single file or one file per node or process; truncated copies are skipped with a
  warning;
- window snapshots of `hamr:active-window` runs (only the atoms near the head, `Spin data: window` in the `.meta`
  file) are read in order, each updating the snapshot before it; a truncated window snapshot stops the reduction,
  since the snapshots after it depend on it;
- the grids adapt to the lattice and size: atom columns at the atomic pitch up to 4M pixels, then coarser; layers at
  2 × 2 sites up to 2.5M cells per snapshot, then coarser;
- grain shapes come from the atoms' grain IDs; coordinate files without grain IDs (older VAMPIRE text format) fall
  back to the Voronoi outlines, labelled approximate.

Tested on real runs including 1 track of 33 bits with binary file-per-node snapshots (8.7M atoms), the same with
`hamr:active-window` snapshots, and 2 tracks of 11 bits with field-free edge bits, text snapshots and a film cut by a
geometry file (1.6M atoms).

### MARS/LLB runs

hamrvis also reduces HAMR writes of MARS, a coarse-grained LLB code. A MARS run folder holds `input.cfg`,
`writer_trajectory.dat`, the media's `.Cells` and `.Elements` and its `<media>_<k>.TinyElements` snapshots (the
named-chunk format, or format 1 with a `<media>.TinyElements.meta` sidecar). `inspect` and `reduce` recognise such
folders, given directly or as subfolders; `inspect` prints each run's cells, head, tracks and bits, trajectory and
frames. A bundle holds either MARS or VAMPIRE runs: reduce each kind into its own bundle. A MARS reduce that is
interrupted starts again from the beginning. What differs from a VAMPIRE write:
- a grain is one cell with a uniform spin: there are no atoms, so no atom views and no snapshots; the film is drawn
  from the cells' exact polygons;
- the head is the recorded one: positions and field come from `writer_trajectory.dat`, the temperature is the
  Gaussian laser at the recorded laser centre; *Checks made when reducing* in Run details compares the `input.cfg`
  values with the record (bit origin, bit length, track pitch and padding, writer speed, peak temperature, field);
- the bits follow `input.cfg`'s `storage:` keys (`data-sequence`, `bits-per-track`, `bits-per-inch`,
  `tracks-per-inch`, `padding-x`, `padding-y`, `track-order`); each track's bit grid starts `storage:padding-x` past the
  run's `SystemMin`, the film's origin;
- the write analysis and jitter are the same as for VAMPIRE, per track write, with the jitter read on the `--pixel`
  mesh (see [Write analysis](#write-analysis));
- a run still in progress gets the tracks not yet written estimated from `input.cfg`, and a note says so.

`--grain-precision`, `--grain-every`, the analysis thresholds, `--freezing-temperature`, `--no-jitter`, `--jitter-lag`,
`--pixel` and `--name` apply; the snapshot and volume options do not.

## How much is kept

Everything VAMPIRE writes per grain (`grain.txt`, every frame) and per run (`output`) is kept at full time resolution.
Every spin snapshot is kept (unless `--every` is given), reduced to the mean spin of the magnetic atoms in each column
through the film and in each 2 × 2-site cell of every atomic layer, stored to 1/127 per component. The reducer checks
itself on every run and records the result (Run details): each stored value against the exact mean, and each
snapshot's per-grain average against `grain.txt`. `hamrvis verify` checks everything again with an independent reader.
Keep the VAMPIRE output if you may need the exact values: a bundle holds averages, rounded.

## Messages and troubleshooting

Run `hamrvis inspect` first, and include its output when reporting a problem. Errors stop the command (exit status 1);
warnings are printed in the log and the run goes on; notes are stored in the bundle and shown under Run details.

### Errors

| Message | What to do |
|---|---|
| `no run directories (folders with an 'input' file)` / `no VAMPIRE or MARS/LLB runs in ...` | Point at a run directory or at the folder holding them. If VAMPIRE ran with `--input-file`, pass `--input-file NAME` |
| `<path>: not a directory` | Check the path |
| `no VAMPIRE input file (looked for 'input' and the name in the log ...)` | Pass `--input-file NAME` |
| `no VAMPIRE output table (looked for 'output' ...)` / `several VAMPIRE output tables` | Pass `--output-file NAME` |
| `... has no header row: add output:column-headers to the input` | Rerun with `output:column-headers` |
| `... has no rows: the run stopped before its first output` | Leave that folder out |
| `--order names ..., not among the runs found` | Use folder names exactly as `inspect` lists them |
| `--every must be 1 or more` (also `--grain-every`) | Give a positive number |
| `a HAMR write needs hamr:bit-size and hamr:track-size in its input` | VAMPIRE has no usable default for them: the run could not have written bits |
| `'<unit>' is not one of VAMPIRE's units` / `VAMPIRE reads <key> as a <kind>, but '<unit>' is a <kind> unit` | The input has a unit VAMPIRE would also reject; fix the input |
| `... is not empty and holds no hamrvis bundle` | Choose a new or empty directory for `-o` |
| `A snapshot worker was killed, most likely because memory ran out ...` | Run the same command again with a lower `-j` or `--mem`: it carries on |
| `snapshot numbers repeat across the jobs of this run` | The jobs joined into this run do not continue one another: reduce them as separate folders, or check `--order` |
| `the jobs of this run have different output columns` | Make the joined jobs' output keywords the same, or reduce them separately |
| `grain.txt needs grain:real-time or grain:time-steps to join the jobs` | Add one of them: without a time column the jobs cannot be joined |
| `its atoms differ from those of the job it continues` | The folders are not one run continued: reduce them separately |
| `no magnetic atoms in the coordinate files` | The material file marks no atoms as magnetic, or the coordinate files are not from this run |
| `snapshot N is a window snapshot with no complete snapshot before it` | A window run needs its first, complete snapshot: keep every snapshot of the run |
| `dipole-field.txt has N cells, expected ...` | The file does not belong to this run's cells, or is truncated |
| `<bundle> has no manifest.json` (view) / `is not a hamrvis bundle` (verify) | That folder is not a bundle: make one with `hamrvis reduce` |
| `cannot serve on <host>:<port> (...): another viewer or program is using it` | Stop it, or choose another port with `-p` |
| `cannot serve on <host> (...): give an address of this machine with --host` | The `--host` address is not one of this computer's: use 127.0.0.1, 0.0.0.0 or :: |
| `page.html is X MB, over Y MB: raise --grain-step or --snap-step, or use --no-volume` (export) | As it says, or raise `--limit-mb` if the host allows |
| `run directories not found` (verify, exit 2) | Run verify where the raw runs are, at the paths recorded in the bundle |
| `no run ... in this bundle` (verify, exit 2) | Use run IDs as shown in the tabs |

### Warnings and notes

| Message | Meaning |
|---|---|
| `skipping <dir>: it has an input file but no output table` | That folder is not a run (or needs `--output-file`) |
| `last row incomplete (job stopped while writing it): left out` | A stopped job's half-written row in `output` or `grain.txt` is ignored |
| `material file ... not in <dir>` / `defines no material[n] keys`, note `every material counted as magnetic` | Copy the material file into the run folder, or non-magnetic atoms count in the atom views |
| `snapshot N skipped: ...` | A truncated or damaged snapshot (a copy caught mid-transfer?) is left out; listed under Run details |
| `grain.txt not used, so no grain magnetisation views: ...` | The reason follows (no `grain:magnetisation`, an unknown keyword before it, columns that do not match the grains, a damaged row) |
| `the folder holds atoms-coords.meta but not the data files it lists` | The snapshots stayed where the run was made: no atom views. Copy `atoms-coords*.data` and `spins-*.data` next to their `.meta` files, or reduce on the cluster |
| `the coordinate files hold no grain IDs (older text format)` | Grain shapes stay VAMPIRE's approximate Voronoi outlines |
| note `no grain-coordinates.txt` | Not a granular system: atom views only |
| note `the grain magnetisation of grain.txt holds every component of each grain (...)` | Add `grain:material-magnetisation` (and keep the coordinate files) to see each component alone, with its own analysis |
| `--components ...: each magnetic material (...) must be in exactly one component` and similar | `--components` lists every magnetic material once, as `NAME=1,2,3` with the material numbers of the material file |
| note `grain.txt has no time column: frame times assumed from grain:output-rate` | Add `grain:real-time` for exact times |
| `head model differs from VAMPIRE's record: ...` | hamrvis's head model does not match VAMPIRE's head positions or `B_applied`: report it, with the run's input |
| note `bits written per track (w of n) taken from VAMPIRE's bit loop, as the log has no whole track` | The log stopped before a track ended; the count follows VAMPIRE's code |
| note `no freezing temperature between the laser's minimum and maximum` | No settled grain decided under the laser (or `--freezing-temperature` lies outside it): grains are scored with no freeze lag |

### In the viewer

| What you see | What to do |
|---|---|
| A view or control is missing or greyed | The run lacks that data: `inspect` names the keyword that adds it |
| `No bundle` | Start the viewer with `hamrvis view <bundle>` |
| `... HTTP <n> to a byte range request (use hamrvis view)` | The bundle is served by something other than `hamrvis view`, which the viewer needs for large files |
| `... is not in this exported page` | The page was exported without that data (`--no-volume`, thinning) |
| `This run could not be loaded` / `This lane could not be drawn` | Report it with the browser console's message and `inspect` output |
| The analysis warns of an older analysis model | Reduce the run again with this version, or run `hamrvis jitter` on the bundle |
