// hamrvis viewer: loads a bundle made by `hamrvis reduce` (docs/bundle-format.md) and draws it.
// Data comes from bundle/<path> over HTTP (`hamrvis view`) or from window.HV_EMBED (`hamrvis export`).
"use strict";
const HAMRVIS_VERSION = "1.2.0"; // same as hamrvis/__init__.py (a test checks)
const ANALYSIS_MODEL = "0.9.1";   // first hamrvis version whose write analysis matches the current one (docs/how-it-works.md)
const older = v => !v || v.split(".").map(Number).reduce((c, x, i) => c || x - (+ANALYSIS_MODEL.split(".")[i] || 0), 0) < 0;

// ------------------------------------------------------------------------------------------------ bundle access
const EMB = window.HV_EMBED || null;

async function gunzip(buf) {
  const s = new Blob([buf]).stream().pipeThrough(new DecompressionStream("gzip"));
  return new Response(s).arrayBuffer();
}
// "Loading…" in the header while files arrive or a tab is built, so a long wait on a large run does not look like a hang
let _busy = 0;
function busy(n) { _busy += n; const el = document.getElementById("busy"); if (el) el.hidden = _busy <= 0; }
async function busyWhile(p) { busy(1); try { return await p; } finally { busy(-1); } }
async function getBuf(path) { return busyWhile(getBuf0(path)); }
async function getBuf0(path) {
  if (EMB) {
    if (!(path in EMB)) throw new Error(`${path} is not in this exported page`);
    const bin = atob(EMB[path]), u = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
    return gunzip(u);                                          // export gzips every file
  }
  const r = await fetch("bundle/" + path);
  if (!r.ok) throw new Error(`bundle/${path}: HTTP ${r.status}`);
  const b = await r.arrayBuffer();
  return path.endsWith(".gz") && r.headers.get("Content-Encoding") !== "gzip" ? gunzip(b) : b;   // hamrvis view: unpacked by the browser
}
async function getRange(path, a, n) { return busyWhile(getRange0(path, a, n)); }
async function getRange0(path, a, n) {                            // n bytes from byte a (long grain series)
  const r = await fetch("bundle/" + path, { headers: { Range: `bytes=${a}-${a + n - 1}` } });
  if (r.status !== 206) throw new Error(`bundle/${path}: HTTP ${r.status} to a byte range request (use hamrvis view)`);
  return r.arrayBuffer();
}
const has = path => EMB ? path in EMB : true;
async function tryBuf(path) { try { return await getBuf(path); } catch (e) { return null; } }

// ------------------------------------------------------------------------------------------------ state
const S = { M: null, stage: null, f: 0, fa: 0, view: "grains", colour: "mz", layer: 0, smooth: 1, sel: -1, hov: -1, ysec: 0,
            z: 0, rw: 10, playing: false, storyAll: false, stAll: false, cells: false, pol: false, hx: null,
            win: { x0: 0, x1: 1 }, dspan: 1, y0: 0, laneH: null, follow: true,
            lag: { mode: "inferred", custom: 0, centres: "" },     // freeze lag used to score the write (viewer state only)
            units: "si",                                              // "si" or "industry" (see U)
            comp: null, matLines: false };                            // component selected (null: the run's first with its own analysis); material outlines
const D = {};                                                    // per-stage data, filled by loadStage
const REC = {};                                                  // the values each chart last drew, read back by the tests
const $ = id => document.getElementById(id);
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fmt = (v, d = 1) => (v == null || !isFinite(v)) ? "–" : v.toFixed(d);
const sgn = v => (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v);
// Units of the readouts: SI (K, T, mT) or the units of the recording industry (°C, kOe, Oe, and the recording densities
// kBPI, kTPI, Tb/in² and the data rate in Gb/s beside the bit length, track pitch and head speed). Only what is shown
// changes: the bundle, the analysis and the command line stay in SI. Every temperature and field readout goes through U.
const IND = () => S.units === "industry";
const IN_NM = 25.4e6;                                              // nm per inch
const U = {
  temp: (K, d = 0) => IND() ? `${fmt(K - 273.15, d)} °C` : `${fmt(K, d)} K`,
  tempRange: (a, b) => IND() ? `${fmt(a - 273.15, 0)}–${fmt(b - 273.15, 0)} °C` : `${fmt(a, 0)}–${fmt(b, 0)} K`,
  tempInput: v => IND() ? `${+(+v - 273.15).toFixed(2)} °C` : `${v} K`,       // a temperature as the input file gives it
  tempUnit: () => IND() ? "°C" : "K",
  // head fields: T with 2 decimals, or kOe (1 T = 10 kOe in the gap, where B = μ0 H) with 1
  head: T => IND() ? `${fmt(T * 10, 1)} kOe` : `${fmt(T, 2)} T`,
  headSigned: T => { const v = IND() ? +(T * 10).toFixed(1) : +T.toFixed(2); return `${v === 0 ? "0" : sgn(v)} ${U.headUnit()}`; },
  headUnit: () => IND() ? "kOe" : "T",
  // read-back (stray) fields: mT with d decimals, or Oe (1 mT = 10 Oe) with one decimal fewer
  stray: (T, d = 1) => IND() ? `${fmt(T * 1e4, Math.max(0, d - 1))} Oe` : `${fmt(T * 1e3, d)} mT`,
  strayUnit: () => IND() ? "Oe" : "mT",
  kbpi: BL => IN_NM / BL / 1e3,                                    // bits per inch along the track, thousands
  ktpi: TW => IN_NM / TW / 1e3,                                    // tracks per inch, thousands
  areal: (BL, TW) => IN_NM * IN_NM / (BL * TW) / 1e12,             // Tb per square inch
  rate: (v, BL) => v / BL,                                         // Gb/s: head speed (m/s) over bit length (nm)
};
// where a readout comes from: recorded by VAMPIRE, reconstructed from the run's input, or interpreted by hamrvis
const MARK = { r: "recorded by VAMPIRE", c: "reconstructed by hamrvis from the run's input (head model)", i: "interpreted by hamrvis (write analysis)" };
const mk = (k, t) => `<span title="${MARK[t]}">${k}</span>`;
const kv = rows => `<dl class="facts">${rows.filter(Boolean).map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("")}</dl>`;


// ------------------------------------------------------------------------------------------------ HAMR model
// Port of hamrvis/vampire.py Hamr (itself src/hamr/hamr_continuous.cpp + field_profiles.cpp). Steps count from
// the start of the write run; lengths nm.
// Bit b of a track starts at x = lead + b BL - lag (lead: hamr:lead-in-length, none in bundles of hamrvis 1.1.0 and
// earlier), where the head sets it at lead + b BL and the grains freeze the lag behind the laser; the head is in the
// lead-in for ne + nl steps of each track before the first bit
const bitX = (p, b, lag) => (p.lead || 0) + b * p.BL - lag;
const bitOf = (p, x, lag) => Math.floor((x + lag - (p.lead || 0)) / p.BL);
const leadSteps = p => p.ne + (p.nl || 0);
function Model(p) {
  const w = p.written ?? p.bits_per_track;                         // bits VAMPIRE's loop writes per track
  // hamr:track-order: the track (by position) written in each time slot; slotOf(track) is when it is written
  const order = p.track_order || Array.from({ length: p.n_tracks }, (_, t) => t), slotOf = t => order.indexOf(t);
  const last = Math.max(p.n_tracks - 1, 0);
  const trackY = s => p.TW * (order[Math.min(Math.floor(s * w / Math.max(p.bits_per_track, 1)), last)] + 0.5) + p.pad;
  const head = step => {
    const k = step - p.eq, on = k >= 1 && k <= p.laser_steps, kk = Math.max(k, 1);
    const slot = Math.min(Math.floor((kk - 1) / p.nt), last), j = (kk - 1) % p.nt + 1;
    return { x: -p.BL / 2 - p.NPS + (j + 1) * p.step_nm, y: trackY(slot), on, track: order[slot], j };
  };
  const field = step => {                                         // signed B_applied (T)
    const h = head(step); if (!h.on) return 0;
    const j0 = h.j - 1, b = Math.floor((j0 - leadSteps(p)) / p.nb), i = (j0 - leadSteps(p)) - b * p.nb;
    if (j0 < leadSteps(p) || b >= p.bits_per_track) return 0;
    let mag = Math.min((i + 1) / p.rise, 1);
    if (i >= p.nb - p.fall) mag = (p.nb - 1 - i) / p.fall;
    const pol = p.sequence[Math.min(h.track * p.bits_per_track + b, p.sequence.length - 1)] || 0;
    return mag * p.Hpeak * pol;
  };
  const T = (x, y, step, h = head(step)) => h.on ? p.Tmin + (p.Tmax - p.Tmin) *
    Math.exp(-((x - h.x) ** 2) / (2 * p.sigma_x ** 2) - ((y - h.y) ** 2) / (2 * p.sigma_y ** 2)) : p.Tmin;
  const inBox = (x, y, h) => h.on && Math.abs(x - (h.x - p.NPS)) <= p.box_x / 2 && Math.abs(y - h.y) <= p.box_y / 2;
  const bit = step => {                                           // [track, bit] being written, or null
    const h = head(step), b = Math.floor((h.j - 1 - leadSteps(p)) / p.nb);
    return h.on && h.j - 1 >= leadSteps(p) && b < w ? [h.track, b] : null;
  };
  const peakT = (x, y) => {                                       // hottest laser temperature ever at x, y
    const x0 = -p.BL / 2 - p.NPS + 2 * p.step_nm, x1 = -p.BL / 2 - p.NPS + (p.nt + 1) * p.step_nm;
    const dx = x < x0 ? x - x0 : x > x1 ? x - x1 : 0;
    let best = 0;
    for (let t = 0; t < p.n_tracks; t++) {
      const yt = trackY(t);
      best = Math.max(best, Math.exp(-(dx * dx) / (2 * p.sigma_x ** 2) - ((y - yt) ** 2) / (2 * p.sigma_y ** 2)));
    }
    return p.Tmin + (p.Tmax - p.Tmin) * best;
  };
  const passStep = (x, track) => p.eq + slotOf(track) * p.nt + Math.round((x + p.BL / 2 + p.NPS) / p.step_nm) - 1;
  return { p, head, field, T, inBox, bit, peakT, passStep, slotOf };
}

// ------------------------------------------------------------------------------------------------ write scoring
// Port of reduce.write_analysis's grain-to-bit assignment: grain g lies in bit floor((x + lag) / BL) of its track and
// is intended to point along that bit's field. Category, decision and final state do not depend on the lag.
function scoreGrains(rows, e, lag) {
  const p = e.hamr, seq = p.sequence, n = p.bits_per_track;
  return rows.map((a, g) => {
    const b = bitOf(p, e.grains.x[g], lag), k = a.track * n + b;
    const intended = Math.sign((b >= 0 && b < n && k < seq.length ? seq[k] : 0) * p.field_uz) || 0;
    const scored = a.category !== "unheated" && a.category !== "undecided" && a.category !== "empty";
    return { ...a, bit: b, intended, correct: scored && intended !== 0 && Math.sign(a.final) === intended };
  });
}
// grains the write analysis counts: the ones the laser erased (category not "unheated", nor "empty": no magnetic atoms)
const isErased = a => a.category !== "unheated" && a.category !== "empty";
// erased grains matching their intended bit (ok of n) and erased grains outside every bit cell (left out)
const scoreOf = an => { const m = an.filter(isErased), w = m.filter(a => a.intended);
  return { ok: w.filter(a => a.correct).length, n: w.length, out: m.length - w.length }; };

// ------------------------------------------------------------------------------------------------ colour maps
const hex = c => c.startsWith("rgb") ? c.match(/\d+/g).map(Number) : [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16));
// diverging lo - mid - hi, saturating at |v| = 0.85 (the old explorer's map); 256 entries for v in -1..1
function divLut(lo, mid, hi) {
  const a = hex(css(lo)), m = hex(css(mid)), b = hex(css(hi)), L = new Uint8ClampedArray(256 * 3);
  for (let i = 0; i < 256; i++) {
    const v = Math.max(-1, Math.min(1, (i / 127.5 - 1) / .85)), e = v > 0 ? b : a, t = Math.abs(v);
    for (let c = 0; c < 3; c++) L[3 * i + c] = m[c] + (e[c] - m[c]) * t;
  }
  return L;
}
function seqLut(names) {
  const st = names.map(n => hex(css(n))), L = new Uint8ClampedArray(256 * 3);
  for (let i = 0; i < 256; i++) {
    const t = i / 255 * (st.length - 1), k = Math.min(Math.floor(t), st.length - 2), f = t - k;
    for (let c = 0; c < 3; c++) L[3 * i + c] = st[k][c] + (st[k + 1][c] - st[k][c]) * f;
  }
  return L;
}
let LUT = {};
function buildLuts() {
  LUT.m = divLut("--down", "--mid", "--up");
  LUT.agree = divLut("--bad", "--mid", "--ok");
  LUT.b = divLut("--b-dn", "--b-mid", "--b-up");
  LUT.s = seqLut(["--s0", "--s1", "--s2", "--s3", "--s4"]);
  LUT.void = hex(css("--void"));
  LUT.mid = hex(css("--mid"));
}
const idxDiv = v => Math.max(0, Math.min(255, Math.round((v + 1) * 127.5)));     // -1..1
const idxSeq = v => Math.max(0, Math.min(255, Math.round(v * 255)));             // 0..1
const rgbOf = (L, i) => [L[3 * i], L[3 * i + 1], L[3 * i + 2]];
const rgb = (L, i) => `rgb(${L[3 * i]},${L[3 * i + 1]},${L[3 * i + 2]})`;

// ------------------------------------------------------------------------------------------------ loading
async function loadStage(st) {
  if (D[st]) return D[st];
  const e = S.M.byId[st], d = { e, st };
  d.nG = e.grains.id.length;
  if (e.grain_series) {
    const nF = e.grain_series.frames, nL = e.grain_series.lead.length;
    Object.assign(d, { nF, nL }, await loadSeries(d, "grains", ""));
    d.lead = new Float64Array(await getBuf(`${st}/grain_lead.f64`));
    d.time = Float64Array.from({ length: nF }, (_, f) => d.lead[f * nL]);
    if (d.ov) await loadFrame(d, nF - 1);                      // the final state is always wanted
    d.steps = Float64Array.from(d.time, t => Math.round(t / e.dt));
  } else if (e.snapshots && e.snapshots.frames.length > 1) {   // no grain series (e.g. a continuous film): one frame per snapshot
    const fr = e.snapshots.frames;
    Object.assign(d, { nF: fr.length, time: Float64Array.from(fr, s => s.time) });
    d.steps = Float64Array.from(d.time, t => Math.round(t / e.dt));
  } else Object.assign(d, { nF: 1, time: [0], steps: [0] });
  const f64 = e.output && e.output.dtype === "f64", out = await tryBuf(`${st}/output.${f64 ? "f64" : "f32"}`);
  if (out) { d.out = f64 ? new Float64Array(out) : new Float32Array(out); d.cols = e.output.columns; }
  if (e.grain_map) d.gmap = new Int16Array(await getBuf(`${st}/grain_map.i16`));
  if (e.snapshots) {
    d.snaps = e.snapshots.frames.map(s => ({ ...s, step: Math.round(s.time / e.dt) }));
    d.grid = e.snapshots.grid;
    d.topCount = new Uint8Array(await getBuf(`${st}/top_count.u8`));
    d.minm = new Uint8Array(await getBuf(`${st}/min_m.u8`));
    d.vol = new Map();
    d.counts = { top: d.topCount };
    for (const kind of colKinds(e)) {                          // columns of each component: top (the recording layer), cap, cap2, ...
      d[kind] = new Map();
      if (kind !== "top") d.counts[kind] = new Uint8Array(await getBuf(`${st}/${kind}_count.u8`));
    }
    if (comps(e).length > 1 && has(`${st}/vol_material.u8`)) d.volMat = await tryBuf(`${st}/vol_material.u8`).then(b => b && new Uint8Array(b));
  }
  if (e.dipole) d.B = new Float32Array(await getBuf(`${st}/dipole.f32`));
  if (e.hamr) d.model = Model(e.hamr);
  d.an0 = e.analysis && e.hamr ? e.analysis.grains : null;            // as reduced; d.an is rescored at the lag in use
  d.parts = await loadParts(d);
  D[st] = d;
  useComp(d);
  return d;
}
// snapshot grid encodings (reduce --precision): array type, scale, empty-pixel marker
const SNAP = { i8: [Int8Array, 127, -128], i16: [Int16Array, 32767, -32768], f32: [Float32Array, 1, NaN] };
const snapPath = (d, kind, idx) => `${d.st}/${kind}/${String(idx).padStart(8, "0")}.${d.e.snapshots.dtype || "i8"}.gz`;
const snapVal = (a, i) => { const v = a[i]; return v === a.E || v !== v ? NaN : v / a.S; };   // NaN: no atoms
// Snapshot arrays kept per kind (top, vol, each component's columns): at most 80, and at most SNAP_BYTES of them, so the fine layer grids of a
// large film (tens of MB each) cannot fill the browser's memory; the oldest go first, never the one just loaded
const SNAP_BYTES = 400e6;
function trimSnaps(cache, keep) {
  let bytes = 0;
  for (const a of cache.values()) bytes += a ? a.byteLength : 0;
  for (const [k, a] of cache) {
    if (cache.size <= 80 && bytes <= SNAP_BYTES) break;
    if (k === keep) continue;
    bytes -= a ? a.byteLength : 0; cache.delete(k);
  }
}
// one snapshot array, cached; returns null while loading and redraws when it arrives
function snapArray(d, kind, idx) {
  const cache = d[kind];
  if (cache.has(idx)) return cache.get(idx);
  const path = snapPath(d, kind, idx);
  if (!has(path)) { cache.set(idx, undefined); return undefined; }
  cache.set(idx, null);
  const [T, sc, empty] = SNAP[d.e.snapshots.dtype || "i8"];
  getBuf(path).then(b => { const a = new T(b); a.S = sc; a.E = empty; cache.set(idx, a); trimSnaps(cache, idx); redraw(); })
    .catch(err => { cache.set(idx, undefined); d.err = `snapshot ${idx}: ${err.message}`; redraw(); });
  return null;
}
function nearestSnap(d, step) {
  if (!d.snaps) return null;
  let best = null;
  for (const s of d.snaps) if (has(snapPath(d, "top", s.index)) &&
    (!best || Math.abs(s.step - step) < Math.abs(best.step - step))) best = s;
  return best;
}

// ------------------------------------------------------------------------------------------------ grain helpers
// Long series: a block of frames is fetched when first wanted and values read as NaN until it arrives. drawAll waits for
// the block of the current frame, so nothing drawn for the current frame is ever a placeholder.
const MAX_BLOCKS = 32;
function frameBlock(d, f) {
  const G = d.g, b = Math.floor(f / G.frames), have = G.blocks.get(b);
  if (have !== undefined) return have;
  G.blocks.set(b, null);
  loadBlock(d, b).then(redraw).catch(err => { d.err = `grain series: ${err.message}`; G.blocks.delete(b); redraw(); });
  return null;
}
async function loadBlock(d, b) {
  const G = d.g, sz = d.nG * 4 * G.T.BYTES_PER_ELEMENT, n = Math.min(G.frames, d.nF - b * G.frames);
  const a = new G.T(await getRange(G.path, b * G.frames * sz, n * sz));
  G.blocks.set(b, a);
  const pin = Math.floor((d.nF - 1) / G.frames);
  for (const k of G.blocks.keys()) { if (G.blocks.size <= MAX_BLOCKS) break; if (k !== pin && k !== b && G.blocks.get(k)) G.blocks.delete(k); }
  return a;
}
const loadFrame = (d, f) => loadBlock(d, Math.floor(f / d.g.frames));
const frameReady = (d, f) => !d.ov || !!frameBlock(d, f);
function gv(d, f, g, c) {
  if (!d.g) return NaN;                                           // a component without a grain series of its own
  if (!d.ov) return d.g[(f * d.nG + g) * 4 + c];
  const a = frameBlock(d, f);
  return a ? a[((f % d.g.frames) * d.nG + g) * 4 + c] : NaN;
}
const gmz = (d, f, g) => gv(d, f, g, 2) / d.gs * gv(d, f, g, 3) / d.gs;
const gml = (d, f, g) => gv(d, f, g, 3) / d.gs;
function frameAt(d, step) {                                       // last frame at or before step
  let lo = 0, hi = d.nF - 1;
  while (lo < hi) { const m = (lo + hi + 1) >> 1; if (d.steps[m] <= step) lo = m; else hi = m - 1; }
  return lo;
}
const _minGrain = {};
function minGrainM(d, g) {
  const key = `${d.st}|${d.comp}`;
  if (!_minGrain[key]) {
    const a = new Float32Array(d.nG).fill(1);
    if (d.ov) { for (let b = 0; b < d.ovB; b++) for (let k = 0; k < d.nG; k++) a[k] = Math.min(a[k], d.ov[(b * d.nG + k) * 4 + 2] / 32767); }
    else for (let f = 0; f < d.nF; f++) for (let k = 0; k < d.nG; k++) a[k] = Math.min(a[k], gml(d, f, k));
    _minGrain[key] = a;
  }
  return _minGrain[key][g];
}
// written as intended at frame f: erased at some point in the run, and pointing along its bit's field now
const okAt = (d, f, a, g) => a.intended !== 0 && Math.sign(gmz(d, f, g)) === a.intended;
const erasedInBit = a => isErased(a) && a.intended !== 0;
const refD = d => d.e.ref ? D[d.e.ref] : null;                    // the write before this run, if any
// a read-back has no grain series of its own: it shows the write it read, at the state it loaded (state: matched when
// reducing), else at the write's end; the grain frame nearest to that moment
function writtenFrame(d) {
  const W = refD(d), s = d.e.state;
  if (!s) return W.nF - 1;
  const step = Math.round(s.time / W.e.dt), f = frameAt(W, step);
  return f + 1 < W.nF && Math.abs(W.steps[f + 1] - step) < Math.abs(W.steps[f] - step) ? f + 1 : f;
}
const shownWrite = d => !d.g && refD(d) && refD(d).g ? refD(d) : null;
const stateText = e => e.state ? `${e.state.track != null ? `after track ${e.state.track + 1}, ` : ""}${fmt(e.state.time * 1e9, 2)} ns` : "";
const wantOf = (d, g) => {                                        // intended z direction of grain g (write analysis);
  const an = d.an || (refD(d) && refD(d).an);                     // 0 for grains the laser never erases
  return an && an[g] && isErased(an[g]) ? an[g].intended : 0;
};
// freezing temperature of a write run (entry): {T (K), given on the command line, n grains it was inferred from};
// older bundles store it as Tc, Tc_kind, Tc_source and Tc_n (hamrvis 1.1.0 and earlier)
const freezingOf = e => e.freezing ? { T: e.freezing.T, given: e.freezing.kind === "given", n: e.freezing.n }
  : { T: e.Tc, given: e.Tc_kind === "given" || e.Tc_source === "given on the command line", n: e.Tc_n };
// the freezing temperature of the component selected (information: its bits and score use the recording layer's)
const compFreezing = e => { const c = compOf(e), F = c && c.summary && c.summary.freezing;
  return F ? { T: F.T, given: false, n: F.n, name: c.name } : freezingOf(e); };
// the lag in use for a write run W (entry) and where it comes from
function lagOf(W) {                                              // every component is scored against the recording layer's bits
  const L = S.lag, given = freezingOf(W).given;
  if (L.mode === "none") return { lag: 0, src: "none" };
  if (L.mode === "custom") return { lag: L.custom, src: "custom" };
  if (L.mode === "centres") {   // bit b's cell is centred at (b + 0.5) BL - lag: the mean over the centres given
    const c = L.centres.split(/[\s,;]+/).filter(Boolean).map(Number).filter(isFinite);
    if (c.length) return { lag: c.reduce((s, x, b) => s + bitX(W.hamr, b + .5, 0) - x, 0) / c.length, src: `from ${c.length} bit centre${c.length > 1 ? "s" : ""}` };
  }
  return { lag: W.freeze_lag_nm || 0, src: given ? "from the given freezing T" : "inferred" };
}
const inferredLag = W => W.freeze_lag_nm || 0;
const lagText = W => { const l = lagOf(W); return `lag ${fmt(l.lag, 2)} nm (${l.src})`; };
const writeOf = d => d.e.hamr ? d.e : d.e.ref ? S.M.byId[d.e.ref] : null;
function applyLag() {   // rescore every loaded write and drop what was built from the old lag
  for (const d of Object.values(D)) if (d.an0) useComp(d);
  for (const k in _cells) delete _cells[k];
  _st = null; _stCache.clear();                                   // the space-time image colours against the intended bit
  syncControls(); drawAnalysis(); drawDetails(); redraw();
}
// Pixel geometry along one axis: pixel i spans o + i p to o + (i + 1) p (nm). The reducer puts an atom at x in column
// rint(x / a) // f (a: atom spacing, f atoms per pixel), so atom grids start half an atom spacing below 0 (aGeo);
// dipole cells start at 0 (cGeo).
const atomPitch = d => (d.grid && d.grid.atom_pitch_nm) || (d.e.grain_map && (d.e.grain_map.atom_pitch_nm || d.e.grain_map.pitch_nm)) || 0;
const aGeo = (d, pitch) => ({ p: pitch, o: -atomPitch(d) / 2 });
const cGeo = (P, axis) => ({ p: cellNm(P, axis), o: 0 });
const pixOf = (g, v) => Math.floor((v - g.o) / g.p);
// centre of pixel i of pitch P: the mean of its atom columns k = i f ... i f + f - 1 at x = k a, written as the atoms'
// own positions so that a column exactly on a bit boundary falls on the same side as in the analysis
const pixC = (d, P) => { const a = atomPitch(d) || P, f = Math.round(P / a); return i => a * (i * f + (f - 1) / 2); };
function grainAt(x, y) {                                          // grain index at film position, from the atom map
  const d = cur(), M = d.e.grain_map;
  if (!M) return d.e.grains.outline ? d.e.grains.outline.findIndex(o => o && inPoly(o, x, y)) : -1;
  const gg = aGeo(d, M.pitch_nm), ix = pixOf(gg, x), iy = pixOf(gg, y);
  return ix >= 0 && ix < M.nx && iy >= 0 && iy < M.ny ? d.gmap[iy * M.nx + ix] : -1;
}
function inPoly(o, x, y) {
  let c = false;
  for (let i = 0, j = o.length - 1; i < o.length; j = i++)
    if ((o[i][1] > y) !== (o[j][1] > y) && x < (o[j][0] - o[i][0]) * (y - o[i][1]) / (o[j][1] - o[i][1]) + o[i][0]) c = !c;
  return c;
}
const _edges = new Map();                                         // grain index -> its boundary pixels
function grainPixels(d) {                                         // the grain map's pixels grouped by grain, made once per run
  if (d._gpix) return d._gpix;
  const gm = d.gmap, start = new Int32Array(d.nG + 2);
  for (let i = 0; i < gm.length; i++) if (gm[i] >= 0) start[gm[i] + 2]++;
  for (let g = 2; g < start.length; g++) start[g] += start[g - 1];
  const list = new Int32Array(start[start.length - 1]);
  for (let i = 0; i < gm.length; i++) if (gm[i] >= 0) list[start[gm[i] + 1]++] = i;
  return (d._gpix = { start, list });                                // grain g: list[start[g] .. start[g + 1])
}
function grainEdge(d, g) {
  const key = `${d.st}|${g}`;
  if (_edges.has(key)) return _edges.get(key);
  const M = d.e.grain_map, gm = d.gmap, px = [], { start, list } = grainPixels(d);
  for (let k = start[g]; k < start[g + 1]; k++) {
    const i = list[k], ix = i % M.nx, iy = (i - ix) / M.nx;
    const n = (dx, dy) => gm[((iy + dy + M.ny) % M.ny) * M.nx + (ix + dx + M.nx) % M.nx];
    if (n(1, 0) !== g || n(-1, 0) !== g || n(0, 1) !== g || n(0, -1) !== g) px.push(i);
  }
  _edges.set(key, px);
  return px;
}

// colour of grain g at frame f in the current colour mode (RGB triple)
function grainColour(d, f, g) {
  if (shownWrite(d)) { f = writtenFrame(d); d = shownWrite(d); }
  const e = d.e;
  if (S.colour === "peak" && d.an) return rgbOf(LUT.s, idxSeq((d.an[g].peakT - e.hamr.Tmin) / (e.hamr.Tmax - e.hamr.Tmin)));
  if (S.colour === "minm" && d.g) return rgbOf(LUT.s, idxSeq(1 - minGrainM(d, g)));
  if (!d.g) return LUT.void;
  if (S.colour === "agree") { const w = wantOf(d, g); return w ? rgbOf(LUT.agree, idxDiv(gmz(d, f, g) * w)) : LUT.mid; }
  return rgbOf(LUT.m, idxDiv(gmz(d, f, g)));
}

// ------------------------------------------------------------------------------------------------ components
// The magnetic components of a run (reduce: materials grouped by height range), the recording layer first. A part is
// what the component selector shows: a grain series (null without one), the write analysis it is scored with (its own,
// or the recording layer's), and the atom columns of the atom views (a component's own, or "all" of them together).
const comps = e => e.components || [];
const colKinds = e => (e.snapshots && e.snapshots.components) || ["top"];
async function loadSeries(d, stem, suffix) {                     // grains.i16 or a component's grains_<dir>.i16
  const e = d.e, gt = e.grain_series.dtype || "i16", T = gt === "f32" ? Float32Array : Int16Array, out = { gs: gt === "f32" ? 1 : 32767 };
  if (e.grain_series.overview) {                                 // too long to hold: blocks of frames on demand, overview for whole-run views
    out.g = { blocks: new Map(), T, path: `${d.st}/${stem}.${gt}` };
    out.g.frames = Math.max(1, Math.ceil(16e6 / (d.nG * 4 * T.BYTES_PER_ELEMENT)));
    out.ov = new Int16Array(await getBuf(`${d.st}/grains_overview${suffix}.i16`));
    out.ovB = e.grain_series.overview.bins;
  } else out.g = new T(await getBuf(`${d.st}/${stem}.${gt}`));
  return out;
}
// the whole grain from its components' series: their moment-weighted mean, as VAMPIRE forms grain:magnetisation
function wholeGrain(d, parts) {
  const W = d.e.grains.component_moments, n = d.nF * d.nG, out = new Int16Array(4 * n), sc = parts[0].gs;
  for (let i = 0; i < n; i++) {
    const g = i % d.nG; let x = 0, y = 0, z = 0, w = 0;
    parts.forEach((P, k) => { const o = 4 * i, l = P.g[o + 3] / sc * W[k][g]; x += P.g[o] / sc * l; y += P.g[o + 1] / sc * l; z += P.g[o + 2] / sc * l; w += W[k][g]; });
    if (!w) continue;
    x /= w; y /= w; z /= w; const m = Math.hypot(x, y, z), r = m ? 1 / m : 0;
    out.set([x * r, y * r, z * r, m].map(v => Math.round(Math.max(-1, Math.min(1, v)) * 32767)), 4 * i);
  }
  return { g: out, gs: 32767 };
}
async function loadParts(d) {
  const e = d.e, C = comps(e), base = { g: d.g, ov: d.ov, ovB: d.ovB, gs: d.gs };
  const rec = d.an0, own = k => k === 0 ? rec : rec && C[k].analysis ? C[k].analysis.grains.map((a, g) => ({ track: rec[g].track, peakT: rec[g].peakT, ...a })) : null;
  const kinds = colKinds(e), kind = k => kinds[k] || null;
  if (C.length < 2) return [{ key: 0, label: C[0] ? C[0].name : "", series: base, an0: rec, own: true, kind: "top" }];
  const gs = e.grain_series, apart = gs && (gs.components === "apart" || gs.cap === "left out");
  if (!apart)   // one grain series of every component together (or none): the components only have their atom columns
    return [{ key: "whole", label: "Whole grain", series: base, an0: rec, own: true, kind: "all" },
      ...C.map((c, k) => ({ key: k, label: c.name, series: null, an0: rec, own: false, kind: kind(k) }))];
  const parts = [];
  for (const [k, c] of C.entries())
    parts.push({ key: k, label: c.name, series: k === 0 ? base : c.series ? await loadSeries(d, c.series.replace(/\.\w+$/, ""), `_${c.dir}`) : null,
      an0: own(k) || rec, own: !!own(k), kind: kind(k) });
  // shortcut: the whole grain is built from series held whole; a long series (read in blocks) offers its components only
  if (parts.every(P => P.series && !P.series.ov) && e.grains.component_moments)
    parts.unshift({ key: "whole", label: "Whole grain", series: wholeGrain(d, parts.map(P => P.series)), an0: rec, own: false, kind: "all" });
  return parts;
}
const partOf = d => d.parts.find(P => P.key === S.comp) || d.parts.find(P => P.own) || d.parts[0];
// switch a run to the part selected (S.comp): its series, analysis (scored at its lag) and columns
function useComp(d) {
  const P = partOf(d);
  Object.assign(d, { g: null, ov: null, ovB: 0, gs: 1 }, P.series || {});
  d.comp = P.key; d.part = P;
  d.an = d.an0 ? partRows(d, P) : d.e.analysis ? d.e.analysis.grains : null;
  delete d.bitIdx; delete _cells[d.st];
}
// the component whose numbers (freezing T, lag) apply to write W: the one selected, when it has its own analysis
const compOf = W => { const d = D[W.id], P = d && d.part; return P && P.own && typeof P.key === "number" && P.key > 0 ? comps(W)[P.key] : null; };
// the material palette (Colour by Material): colour-blind-safe categories (Okabe and Ito), by component
const MAT_COLOURS = ["#0072b2", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00", "#f0e442", "#000000"];
const matRgb = k => hex(MAT_COLOURS[k % MAT_COLOURS.length]);
const colKind = d => (d.part && d.part.kind) || "top";           // the atom columns shown: a component's, or "all"
// magnetic atoms per column of the columns shown ("all": every component's; u8 counts, capped at 255)
function colCount(d, kind = colKind(d)) {
  if (kind !== "all") return d.counts[kind] || d.topCount;
  if (!d._allCount) { d._allCount = new Uint16Array(d.topCount.length); for (const c of Object.values(d.counts)) c.forEach((n, i) => { d._allCount[i] += n; }); }
  return d._allCount;
}
// mean m_z (component c = 0, 1, 2) of the columns shown at snapshot idx, i => value (NaN: no atoms); null while loading.
// "all": the atom-weighted mean of every component's column, as one column of all the grain's atoms
function colValue(d, idx, kind = colKind(d), c = 2) {
  const G = d.grid, n = G.nx * G.ny;
  if (kind !== "all") { const a = snapArray(d, kind, idx); return a ? i => snapVal(a, c * n + i) : a; }
  const kinds = colKinds(d.e), arrs = kinds.map(k => snapArray(d, k, idx));
  if (arrs.some(a => !a)) return arrs.some(a => a === null) ? null : undefined;
  return i => { let v = 0, w = 0; kinds.forEach((k, j) => { const m = d.counts[k][i]; if (m) { v += snapVal(arrs[j], c * n + i) * m; w += m; } }); return w ? v / w : NaN; };
}
// boundaries between components on a grid of nx x ny cells (k(ix, iy): component, 255 none), as lines on cell edges
// between two cells of different components; X(i), Y(j): canvas position of cell edge i, j. Only the cells in
// ix0 .. ix1 are looked at (the part in view).
function matLines(ctx, nx, ny, k, X, Y, ix0 = 0, ix1 = nx) {
  ctx.beginPath();
  for (let j = 0; j < ny; j++) for (let i = Math.max(0, ix0); i < Math.min(nx, ix1); i++) {
    const a = k(i, j); if (a === 255) continue;
    if (i + 1 < nx) { const b = k(i + 1, j); if (b !== 255 && b !== a) { ctx.moveTo(X(i + 1), Y(j)); ctx.lineTo(X(i + 1), Y(j + 1)); } }
    if (j + 1 < ny) { const b = k(i, j + 1); if (b !== 255 && b !== a) { ctx.moveTo(X(i), Y(j + 1)); ctx.lineTo(X(i + 1), Y(j + 1)); } }
  }
  ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1.5; ctx.stroke();
}
const compName = (e, kind) => { const k = colKinds(e).indexOf(kind); return k >= 0 && comps(e)[k] ? comps(e)[k].name : ""; };

// ------------------------------------------------------------------------------------------------ canvas helpers
const dpr = () => window.devicePixelRatio || 1;
function fit(c, h) {
  const w = c.clientWidth || c.parentElement.clientWidth, r = dpr();
  if (c.width !== Math.round(w * r) || c.height !== Math.round(h * r)) { c.width = Math.round(w * r); c.height = Math.round(h * r); }
  c.style.height = h + "px";
  const ctx = c.getContext("2d"); ctx.setTransform(r, 0, 0, r, 0, 0);
  return { ctx, w, h };
}
const off = (w, h) => { const c = document.createElement("canvas"); c.width = w; c.height = h; return c; };
// image of nx x ny pixels from a colour function (y flipped: row 0 is the bottom of the film)
function pixImage(nx, ny, colour) {
  const c = off(nx, ny), x = c.getContext("2d"), im = x.createImageData(nx, ny);
  for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
    const col = colour(iy * nx + ix), o = ((ny - 1 - iy) * nx + ix) * 4;
    im.data[o] = col[0]; im.data[o + 1] = col[1]; im.data[o + 2] = col[2]; im.data[o + 3] = 255;
  }
  x.putImageData(im, 0, 0); return c;
}

// The part of an nx x ny grid inside the x window and between ylo and yhi (nm along gy), at no more than twice the
// screen resolution: canvases stay within the browser's limits on any film. gx, gy: pixel geometry (aGeo, cGeo).
function gridImage(nx, ny, colour, gx, gy, ylo, yhi, w, h) {
  const r = dpr();
  const ix0 = Math.max(0, Math.min(nx - 1, pixOf(gx, S.win.x0))), ix1 = Math.max(ix0 + 1, Math.min(nx, Math.ceil((S.win.x1 - gx.o) / gx.p)));
  const iy0 = Math.max(0, Math.min(ny - 1, pixOf(gy, ylo))), iy1 = Math.max(iy0 + 1, Math.min(ny, Math.ceil((yhi - gy.o) / gy.p)));
  const stepx = Math.max(1, Math.floor((ix1 - ix0) / (2 * w * r))), stepy = Math.max(1, Math.floor((iy1 - iy0) / (2 * h * r)));
  const cw = Math.ceil((ix1 - ix0) / stepx), ch = Math.ceil((iy1 - iy0) / stepy);
  const c = off(cw, ch), x = c.getContext("2d"), im = x.createImageData(cw, ch), px = new Uint32Array(im.data.buffer);
  const pack = col => (0xff000000 | col[2] << 16 | col[1] << 8 | col[0]) >>> 0;
  if (colour.index) {   // a map of indices into a palette (grain map): no colour call per pixel
    const { index, pal, none } = colour, p32 = Uint32Array.from(pal, pack), n32 = pack(none);
    for (let jy = 0; jy < ch; jy++) {
      const row = (iy0 + jy * stepy) * nx + ix0, o = (ch - 1 - jy) * cw;
      for (let jx = 0; jx < cw; jx++) { const k = index[row + jx * stepx]; px[o + jx] = k < 0 ? n32 : p32[k]; }
    }
  } else for (let jy = 0; jy < ch; jy++) {
    const row = (iy0 + jy * stepy) * nx + ix0, o = (ch - 1 - jy) * cw;
    for (let jx = 0; jx < cw; jx++) px[o + jx] = pack(colour(row + jx * stepx));
  }
  x.putImageData(im, 0, 0);
  return { c, x0: gx.o + ix0 * gx.p, x1: gx.o + Math.min(ix0 + cw * stepx, nx) * gx.p, y0: gy.o + iy0 * gy.p, y1: gy.o + Math.min(iy0 + ch * stepy, ny) * gy.p };
}
// an image kept on its owner until its key (everything it is drawn from) changes: hover and other redraws reuse it
function cached(owner, key, make) {
  if (owner._ck !== key) { owner._ck = key; owner._ci = make(); }
  return owner._ci;
}
const viewKey = (V, w, h) => [S.win.x0, S.win.x1, V.y0, V.y1, w, h, dpr(), document.documentElement.dataset.theme || ""].join();
// draw a gridImage: x from the window, y from the lane's screen positions of its rows
function putImage(ctx, im, w, yTop, yBot, smooth = false) {
  ctx.imageSmoothingEnabled = smooth;
  ctx.drawImage(im.c, X(im.x0, w), yTop, X(im.x1, w) - X(im.x0, w), yBot - yTop);
}

// ------------------------------------------------------------------------------------------------ film window
// One x window (S.win, nm) for every lane on the film axis. Lanes on the film show it at the true aspect ratio (one
// scale in x and y): a film taller than its lane scrolls in y (S.y0: y at the bottom of the lane), one shorter than its
// lane is centred in it, with the lane's background above and below.
const MIN_FILM_PX = 120;
const span = () => S.win.x1 - S.win.x0;
const laneW = () => $("axis-top").clientWidth || 1000;            // width of the lanes (the axis has the same)
const isDefaultWindow = () => S.win.x0 === 0 && S.win.x1 === S.dspan && S.y0 === 0 && !S.laneH;
function fitWindow() {                                            // the view a run opens on: all of it if readable
  S.dspan = Math.min(Lx(), laneW() * Ly() / MIN_FILM_PX);
  S.win = { x0: 0, x1: S.dspan };
  S.y0 = 0; S.laneH = null;
}
// widest window: the whole film in x, or wider (centred, blank at the sides) when the film is too tall for its lane
const maxSpan = () => Math.max(Lx(), Ly() * laneW() / filmH(laneW()));
function setWindow(x0, x1) {
  const L = Lx(), n = Math.min(maxSpan(), Math.max(x1 - x0, 2 * pixelNm()));
  x0 = n >= L ? (L - n) / 2 : Math.max(0, Math.min(L - n, x0));
  S.win = { x0, x1: x0 + n };
  redraw();
}
const setY = y0 => { const V = filmScale(laneW(), filmH(laneW())); S.y0 = Math.max(0, Math.min(Ly() - (V.y1 - V.y0), y0)); };
const pixelNm = () => { const d = cur(); return d.grid ? d.grid.pitch_nm : d.e.grain_map ? d.e.grain_map.pitch_nm : 0.25; };
// zoom by factor about film point x (and y, on a lane on the film: that point stays under the pointer)
function zoomAt(x, factor, y = null) {
  const V = filmScale(laneW(), filmH(laneW()));
  setWindow(x - (x - S.win.x0) * factor, x + (S.win.x1 - x) * factor);
  if (y != null) setY(y - (y - V.y0) * span() / (V.x1 - V.x0));   // the window's actual change (setWindow clamps it)
  redraw();
}
const resetView = () => { fitWindow(); redraw(); };                         // the opening view
function wholeFilm() { S.follow = false; S.laneH = null; const n = maxSpan(); S.win = { x0: (Lx() - n) / 2, x1: (Lx() + n) / 2 }; S.y0 = 0; redraw(); }
// zoom to a box (film coordinates) at the true aspect ratio: the film lanes take the box's shape, so the box fills
// them; within the height limits of a lane, else the larger of its width and its height decides. The opening view
// (⌂) and the whole film give the lanes their own height back.
function zoomBox(xa, xb, ya, yb) {
  S.follow = false;
  const w = laneW(), bw = Math.abs(xb - xa), bh = Math.abs(yb - ya), cx = (xa + xb) / 2, cy = (ya + yb) / 2;
  const want = Math.round(w * bh / Math.max(bw, 2 * pixelNm()));
  const h = S.laneH = Math.max(MIN_FILM_PX / 2, Math.min(Math.max(ownFilmH(w), Math.round(.6 * innerHeight)), want));
  const n = h === want ? bw : Math.max(bw, bh * w / h);           // y takes the rounding of the height to whole pixels
  setWindow(cx - n / 2, cx + n / 2);
  setY(cy - h / (w / span()) / 2);
  redraw();
}
function ownFilmH(w) {                                           // a film lane's height in the opening view
  const h = Math.round(w * Ly() / S.dspan);
  return Ly() > Lx() ? Math.min(h, Math.round(.6 * innerHeight)) : h;
}
const filmH = w => S.laneH || ownFilmH(w);                        // after a zoom box: the box's shape
function filmScale(w, h) {
  const sx = w / span(), sy = sx, vis = h / sy, fits = Ly() * sy <= h + 1;
  const y0 = fits ? (Ly() - vis) / 2 : Math.max(0, Math.min(Ly() - vis, S.y0));
  return { sx, sy, y0, y1: y0 + vis, x0: S.win.x0, x1: S.win.x1, scrolled: !fits, py: y => h - (y - y0) * sy };
}
function filmImage(V, nx, ny, colour, w, h, smooth, gx, gy = gx) {
  const im = gridImage(nx, ny, colour, gx, gy, V.y0, V.y1, w, h);
  im.top = V.py(im.y1); im.bot = V.py(im.y0); im.smooth = smooth;
  return im;
}
const putFilm = (ctx, im, w) => putImage(ctx, im, w, im.top, im.bot, im.smooth);
// lane background, then the film's own area (film coordinates 0..Lx, 0..Ly) in colour col
function filmGround(ctx, V, w, h, col) {
  ctx.fillStyle = css("--lane"); ctx.fillRect(0, 0, w, h);
  ctx.fillStyle = col; ctx.fillRect(-S.win.x0 * V.sx, V.py(Ly()), Lx() * V.sx, Ly() * V.sy);
}
function drawScrollBar(ctx, V, w, h) {                            // where the lane is in a film taller than it
  if (!V.scrolled) return;
  const y = h * (1 - V.y1 / Ly()), hh = Math.max(12, h * (V.y1 - V.y0) / Ly());
  ctx.fillStyle = css("--ink"); ctx.globalAlpha = .55; ctx.fillRect(w - 5, y, 4, hh); ctx.globalAlpha = 1;
}
const scrollNote = V => V.scrolled ? `y ${fmt(V.y0, 0)}–${fmt(V.y1, 0)} of ${fmt(Ly(), 0)} nm` : "";
// keep the head in view while it moves
function followHead(d) {
  if (!S.follow || !d.model) return;
  const h = d.model.head(d.steps[S.f]), w = laneW(), lane = filmH(w);
  if (!h.on) return;
  const n = span();
  if (n < Lx() && (h.x < S.win.x0 + .15 * n || h.x > S.win.x0 + .85 * n)) { const x0 = Math.max(0, Math.min(Lx() - n, h.x - .35 * n)); S.win = { x0, x1: x0 + n }; }
  const V = filmScale(w, lane);
  if (V.scrolled && (h.y < V.y0 + .15 * (V.y1 - V.y0) || h.y > V.y1 - .15 * (V.y1 - V.y0))) setY(h.y - .5 * (V.y1 - V.y0));
}
// the whole film at a glance, at its true shape, with the head and the part in view boxed, while not all of it is in
// view: a thumbnail in the Film lane's gutter, and over the film while it is hovered or focused a larger copy to click
// or drag on. Size: wmax wide at most and hmax tall at most, whichever binds first (true shape either way)
function miniSize(wmax, hmax) {
  const h = wmax * Ly() / Lx();
  return h <= hmax ? [wmax, Math.max(6, Math.round(h))] : [Math.max(12, Math.round(hmax * Lx() / Ly())), hmax];
}
function drawMinimap() {
  const V = filmScale(laneW(), filmH(laneW())), show = !!$("lane-map") && (span() < Lx() - 1e-9 || V.scrolled);
  $("zoom-fit").hidden = maxSpan() <= S.dspan + 1e-9;               // the opening view already shows the whole film: ⌂ does it
  $("overview").hidden = !show;
  if (!show) return;
  const head = $("overview").parentElement, gw = Math.max(40, head.clientWidth - 10);   // the gutter, less the head's padding
  drawOverview($("mini-thumb"), ...miniSize(gw, 90), V);
  if ($("overview").matches(":hover, :focus-within, .held")) drawOverview($("minimap"), ...miniSize(Math.min(640, Math.max(240, 0.6 * laneW())), 260), V);
  $("follow").checked = S.follow;
  $("follow").parentElement.hidden = !cur().model;
}
function drawOverview(c, w, h, V) {
  const d = cur(), r = dpr();
  c.style.width = w + "px"; c.style.height = h + "px";
  if (c.width !== Math.round(w * r) || c.height !== Math.round(h * r)) { c.width = Math.round(w * r); c.height = Math.round(h * r); }
  const ctx = c.getContext("2d"); ctx.setTransform(r, 0, 0, r, 0, 0);
  const L = Lx(), sy = h / Ly(), M = d.e.grain_map;
  ctx.clearRect(0, 0, w, h); ctx.fillStyle = css("--lane"); ctx.fillRect(0, 0, w, h);
  if (M && d.gmap) {                                               // the grains in the colours of the film lane
    const pal = Array.from({ length: d.nG }, (_, g) => grainColour(d, S.f, g)), r = dpr(), W = Math.round(w * r), H = Math.round(h * r);
    const img = cached(c, `${d.st}|${W}|${H}|${LUT.void}|${pal.join(";")}`, () => {
      const o = off(W, H), x = o.getContext("2d"), im = x.createImageData(W, H), gg = aGeo(d, M.pitch_nm);
      const ix = Array.from({ length: W }, (_, i) => Math.min(M.nx - 1, Math.max(0, pixOf(gg, (i + .5) / W * L))));
      for (let j = 0; j < H; j++) {
        const iy = Math.min(M.ny - 1, Math.max(0, pixOf(gg, (1 - (j + .5) / H) * Ly())));
        for (let i = 0; i < W; i++) {
          const g = d.gmap[iy * M.nx + ix[i]], col = g >= 0 ? pal[g] : LUT.void, k = (j * W + i) * 4;
          im.data[k] = col[0]; im.data[k + 1] = col[1]; im.data[k + 2] = col[2]; im.data[k + 3] = 255;
        }
      }
      x.putImageData(im, 0, 0); return o;
    });
    ctx.globalAlpha = .55; ctx.drawImage(img, 0, 0, w, h); ctx.globalAlpha = 1;   // faded, so the box stands out
  }
  if (d.model) {
    const hd = d.model.head(d.steps[S.f]);
    if (hd.on) { ctx.fillStyle = css("--ink"); ctx.fillRect(hd.x / L * w - 1, h - hd.y * sy - 3, 2, 6); }
  }
  const y0 = Math.max(0, V.y0), y1 = Math.min(Ly(), V.y1), x0 = Math.max(0, S.win.x0), x1 = Math.min(L, S.win.x1);
  ctx.beginPath(); ctx.rect(x0 / L * w + .75, h - y1 * sy + .75, Math.max(3, (x1 - x0) / L * w - 1.5), Math.max(3, (y1 - y0) * sy - 1.5));
  haloStroke(ctx, css("--ink"), 1.5);
}

// ------------------------------------------------------------------------------------------------ lanes
let LANES = [];
const cur = () => D[S.stage];
const Lx = () => cur().e.size_nm[0], Ly = () => cur().e.size_nm[1];
const X = (x, w) => (x - S.win.x0) / span() * w;
const XI = (px, w) => px / w * span() + S.win.x0;

function filmLane(title) {
  return {
    id: "map", group: "top", title,
    head: () => `<span class="navhelp"><button type="button" class="navhelp-btn" aria-label="How to move about the film" aria-describedby="navhelp-pop">?</button>` +
      `<span class="navhelp-pop" id="navhelp-pop" role="tooltip"><b>Moving about the film</b>${NAV_HELP.map(([k, v]) => `<kbd>${k}</kbd><span>${v}</span>`).join("")}</span></span>`,
    height: filmH, scroll: true,
    draw: drawFilm,
    hover: filmTip,
    click(x, y) { const g = grainAt(x, y); S.sel = g === S.sel ? -1 : g; S.ysec = y; redraw(); },   // clicking the selected grain deselects it
    drag: dragSection,
  };
}

const dragSection = (x, y) => { S.ysec = Math.min(Ly(), Math.max(0, y)); };   // section line follows a held mouse button
let _lastPix = null;
function drawFilm(ctx, w, h) {
  const d = cur(), e = d.e, V = filmScale(w, h), sx = V.sx, sy = V.sy, M = e.grain_map;
  filmGround(ctx, V, w, h, `rgb(${LUT.void})`);
  const view = d.snaps ? S.view : "grains", world = () => { ctx.save(); ctx.translate(-S.win.x0 * sx, V.y0 * sy); };
  let note = "";
  if (view === "grains") {
    if (M) {
      const pal = Array.from({ length: d.nG }, (_, g) => grainColour(d, S.f, g));
      putFilm(ctx, cached(drawFilm, `${d.st}|${viewKey(V, w, h)}|${LUT.void}|${pal.join(";")}`,
        () => filmImage(V, M.nx, M.ny, { index: d.gmap, pal, none: LUT.void }, w, h, false, aGeo(d, M.pitch_nm))), w);
    } else if (e.grains.outline) {   // no atom coordinates in the bundle: VAMPIRE's Voronoi outlines (approximate)
      world();
      e.grains.outline.forEach((o, g) => { if (!o) return; const c = grainColour(d, S.f, g); ctx.fillStyle = `rgb(${c})`; ctx.beginPath();
        o.forEach(([x, y], i) => i ? ctx.lineTo(x * sx, h - y * sy) : ctx.moveTo(x * sx, h - y * sy)); ctx.fill(); });
      ctx.restore();
      note = "approximate Voronoi outlines (no atom coordinates)";
    }
    if (shownWrite(d)) note = [note, `${S.M.byId[e.ref].title}, ${e.state ? stateText(e) : "final state"}`].filter(Boolean).join("; ");
  } else {
    let img = pixelImage(d, view, V, w, h);
    const key = `${d.st}|${view}|${S.colour}|${S.layer}|${S.smooth}|${d.comp}`;
    if (img) _lastPix = { img, key };
    else if (_lastPix && _lastPix.key === key) img = _lastPix.img;   // next snapshot still loading: no blank frame
    if (img) putFilm(ctx, img, w);
    const s = nearestSnap(d, d.steps[S.f]);
    if (s) note = snapLabel(d, s);
    if (comps(e).length > 1 && view === "atoms") note = [note, colKind(d) === "all" ? "atoms of every component" : `${compName(e, colKind(d))} atoms only`].filter(Boolean).join("; ");
  }
  // overlays below are in film coordinates: x * sx, h - y * sy
  world();
  const fw = Lx() * sx;
  // hovered and selected grain outlines, from the atom map
  if (M) for (const [g, col, lw] of [[S.hov, "--muted", 1], [S.sel, "--ink", 1]]) {
    if (g < 0) continue;
    const gg = aGeo(d, M.pitch_nm), cw = gg.p * sx, ch = gg.p * sy;
    ctx.fillStyle = css(col); const pw = Math.max(cw * (lw + .2), cw < 1 ? 1 : 0), ph = Math.max(ch * (lw + .2), ch < 1 ? 1 : 0);
    for (const i of grainEdge(d, g)) ctx.fillRect((gg.o + (i % M.nx) * gg.p) * sx, h - (gg.o + (Math.floor(i / M.nx) + 1) * gg.p) * sy, pw, ph);
  }
  else if (e.grains.outline) for (const [g, col, lw] of [[S.hov, "--muted", 1.2], [S.sel, "--ink", 2]]) {   // Voronoi fallback
    const o = g >= 0 && e.grains.outline[g]; if (!o) continue;
    ctx.beginPath(); o.forEach(([x, y], i) => i ? ctx.lineTo(x * sx, h - y * sy) : ctx.moveTo(x * sx, h - y * sy)); ctx.closePath();
    haloStroke(ctx, css(col), lw);
  }
  if (view === "layer" && S.matLines && d.volMat) {   // boundaries between components in this layer
    const G = d.grid, gg = aGeo(d, lp(G)), n = G.vx * G.vy, o = S.layer * n;
    if (gg.p * sx >= 2) matLines(ctx, G.vx, G.vy, (i, j) => d.volMat[o + j * G.vx + i], i => (gg.o + i * gg.p) * sx, j => h - (gg.o + j * gg.p) * sy,
      pixOf(gg, S.win.x0) - 1, pixOf(gg, S.win.x1) + 2);
    else note = [note, "material outlines: zoom in to see them"].filter(Boolean).join("; ");
  }
  ctx.setLineDash([5, 4]); ctx.lineWidth = 1; ctx.strokeStyle = css("--ink"); ctx.globalAlpha = .5;
  const yl = h - S.ysec * sy; ctx.beginPath(); ctx.moveTo(0, yl); ctx.lineTo(fw, yl); ctx.stroke();
  ctx.setLineDash([]); ctx.globalAlpha = 1;
  if (S.cells && cellGeom(d)) note = [note, drawCells(ctx, sx, sy, h)].filter(Boolean).join("; ");
  if (d.model) drawHead(ctx, d, sx, sy, h);
  if (e.dipole) drawReaderBand(ctx, fw, h, sy);
  ctx.restore();
  drawScrollBar(ctx, V, w, h);
  if (view !== "grains") {   // atom views show the nearest snapshot: say so on the image when it is not this time
    const s = nearestSnap(d, d.steps[S.f]);
    if (s && Math.abs(s.step - d.steps[S.f]) * e.dt > 1e-13) {
      const txt = `snapshot ${timeText(d, s.time)}`;
      ctx.font = `600 12px ${css("--font")}`; const tw = ctx.measureText(txt).width;
      ctx.fillStyle = css("--ink"); ctx.globalAlpha = .8; ctx.fillRect(6, h - 26, tw + 12, 20); ctx.globalAlpha = 1;
      ctx.fillStyle = css("--lane"); ctx.textAlign = "left"; ctx.fillText(txt, 12, h - 12);
    }
  }
  setNote("map", [note, `section y ${fmt(S.ysec)} nm`, scrollNote(V)]);
}
// bit cells: each bit's region (shifted upstream by the freeze lag) on every track; the band hotter than the freezing T
function cellGeom(d = cur()) {
  const W = d.e.hamr ? d.e : d.e.ref && S.M.byId[d.e.ref]; if (!W || !W.hamr) return null;
  const p = W.hamr, lag = lagOf(W).lag, Tf = freezingOf(W).T;
  const half = Tf > p.Tmin && Tf < p.Tmax ? p.sigma_y * Math.sqrt(2 * Math.log((p.Tmax - p.Tmin) / (Tf - p.Tmin))) : 0;
  return { p, lag, Tf, half };
}
// atom-weighted grain shares of every bit cell, inside the writable band (|y - track centre| <= half, or the
// whole track without a freezing T): [{t, b, want, parts: [[grain, weight], ...]}], from the grain map when there is one
const _cells = {};
function cellParts(d) {
  if (_cells[d.st]) return _cells[d.st];
  const C = cellGeom(d), p = C.p, out = [], M = d.e.grain_map, e = d.e;
  for (let t = 0; t < p.n_tracks; t++) for (let b = 0; b < p.bits_per_track; b++) {
    const yc = p.pad + (t + .5) * p.TW, hw = C.half || p.TW / 2, x0 = bitX(p, b, C.lag), x1 = x0 + p.BL;
    const w = new Map();
    if (M && d.gmap) {
      const gg = aGeo(d, M.pitch_nm), cx = pixC(d, M.pitch_nm);
      for (let iy = Math.max(0, pixOf(gg, yc - hw)); iy < Math.min(M.ny, pixOf(gg, yc + hw) + 1); iy++) if (Math.abs(cx(iy) - yc) <= hw)
        for (let ix = Math.max(0, pixOf(gg, x0)); ix < Math.min(M.nx, pixOf(gg, x1) + 1); ix++) if (cx(ix) >= x0 && cx(ix) < x1) {
          const g = d.gmap[iy * M.nx + ix]; if (g >= 0) w.set(g, (w.get(g) || 0) + 1);
        }
    } else e.grains.x.forEach((x, g) => { const y = e.grains.y[g]; if (x >= x0 && x < x1 && Math.abs(y - yc) <= hw) w.set(g, e.grains.atoms[g]); });
    out.push({ t, b, want: Math.sign(p.sequence[t * p.bits_per_track + b] * p.field_uz), parts: [...w] });
  }
  return (_cells[d.st] = out);
}
const cellMz = (d, c, f) => { let s = 0, n = 0; for (const [g, w] of c.parts) { s += w * gmz(d, f, g); n += w; } return n ? s / n : 0; };
const bitOk = (d, c, f) => c.want !== 0 && c.parts.length > 0 && Math.sign(cellMz(d, c, f)) === c.want;
function drawCells(ctx, sx, sy, h) {
  const C = cellGeom(); if (!C) return "";
  const { p, lag, Tf, half } = C;
  ctx.font = `600 10.5px ${css("--font")}`; ctx.textAlign = "center";
  for (let t = 0; t < p.n_tracks; t++) {
    const y0 = p.pad + t * p.TW, y1 = y0 + p.TW, yc = y0 + p.TW / 2;
    ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1; ctx.globalAlpha = .7; ctx.setLineDash([3, 3]);
    for (let b = 0; b <= p.bits_per_track; b++) { const x = bitX(p, b, lag) * sx; ctx.beginPath(); ctx.moveTo(x, h - y1 * sy); ctx.lineTo(x, h - y0 * sy); ctx.stroke(); }
    ctx.setLineDash([]); ctx.strokeRect(bitX(p, 0, lag) * sx, h - y1 * sy, p.bits_per_track * p.BL * sx, p.TW * sy);
    if (half) { ctx.lineWidth = 1.6; ctx.globalAlpha = .9;
      for (const yy of [yc - half, yc + half]) { ctx.beginPath(); ctx.moveTo(bitX(p, 0, lag) * sx, h - yy * sy); ctx.lineTo(bitX(p, p.bits_per_track, lag) * sx, h - yy * sy); ctx.stroke(); } }
    ctx.globalAlpha = 1; ctx.fillStyle = css("--ink");
    for (let b = 0; b < p.bits_per_track; b++) if (p.BL * sx > 14) ctx.fillText(b + 1, bitX(p, b + .5, lag) * sx, h - y1 * sy + 12);
  }
  const d = cur();
  if (S.pol && d.g) {   // outline each cell's writable part in the colour of its mean m_z; mark it against the bit
    const hw = half || p.TW / 2;
    for (const c of cellParts(d)) {
      const v = cellMz(d, c, S.f), yc = p.pad + (c.t + .5) * p.TW, x0 = bitX(p, c.b, lag) * sx;
      const rx = x0 + 2, ry = h - (yc + hw) * sy + 2, rw = p.BL * sx - 4, rh = 2 * hw * sy - 4;
      ctx.strokeStyle = css("--ink"); ctx.lineWidth = 5; ctx.strokeRect(rx, ry, rw, rh);              // halo
      ctx.strokeStyle = Math.abs(v) < .05 ? css("--mid") : css(v > 0 ? "--up" : "--down"); ctx.lineWidth = 3; ctx.strokeRect(rx, ry, rw, rh);
      if (c.want && p.BL * sx > 10) {
        const ok = bitOk(d, c, S.f), tx = x0 + p.BL * sx / 2, ty = h - (yc - hw) * sy + 16;
        ctx.font = `800 14px ${css("--font")}`; ctx.lineWidth = 3; ctx.strokeStyle = css("--lane");
        ctx.strokeText(ok ? "✓" : "✗", tx, ty); ctx.fillStyle = css(ok ? "--ok" : "--bad"); ctx.fillText(ok ? "✓" : "✗", tx, ty);
      }
    }
  }
  return `bit cells shifted ${fmt(lag)} nm upstream (${lagOf(writeOf(cur())).src}); solid: ${U.temp(Tf)} band, ±${fmt(half)} nm` +
    (S.pol ? "; outline: sign of the cell's mean m_z inside the band (grey: |m_z| < 0.05)" : "");
}
// laser isotherms drawn on the film and keyed in the legend: freezing T solid, then dashed, dash-dot, dotted with falling T
function isotherms(d) {
  const p = d.model.p, Tf = freezingOf(d.e).T, dashes = [[10, 4], [6, 3, 1.5, 3], [1.5, 3]];
  // round values in the units shown: 600, 500, 400 K, or 300, 200, 100 °C
  const others = (IND() ? [300, 200, 100].map(c => c + 273.15) : [600, 500, 400]).filter(T => T > p.Tmin && T < p.Tmax && Math.abs(T - Tf) > 15);
  return [...(Tf > p.Tmin && Tf < p.Tmax ? [{ T: Tf, w: 2.4, dash: [] }] : []), ...others.map((T, i) => ({ T, w: 1.4, dash: dashes[i] }))];
}
// a line over the grain imagery: a wider stroke in the lane colour underneath keeps it readable on red and blue
function haloStroke(ctx, colour, w) {
  ctx.strokeStyle = css("--lane"); ctx.lineWidth = w + 3; ctx.globalAlpha = .85; ctx.stroke();
  ctx.strokeStyle = colour; ctx.lineWidth = w; ctx.globalAlpha = 1; ctx.stroke();
}
function drawHead(ctx, d, sx, sy, h) {
  const m = d.model, p = m.p, step = d.steps[S.f], hd = m.head(step);
  if (!hd.on) return;
  const px = x => x * sx, py = y => h - y * sy, ink = css("--ink");
  for (const { T, w, dash } of isotherms(d)) {
    const r = Math.sqrt(2 * Math.log((p.Tmax - p.Tmin) / (T - p.Tmin)));
    ctx.setLineDash(dash);
    ctx.beginPath(); ctx.ellipse(px(hd.x), py(hd.y), r * p.sigma_x * sx, r * p.sigma_y * sy, 0, 0, 2 * Math.PI); haloStroke(ctx, ink, w);
  }
  ctx.setLineDash([]);
  ctx.beginPath(); ctx.arc(px(hd.x), py(hd.y), 3, 0, 2 * Math.PI); haloStroke(ctx, ink, 1); ctx.fillStyle = ink; ctx.fill();
  const B = m.field(step) * p.field_uz, bx = hd.x - p.NPS, colour = css(B > 0 ? "--up" : B < 0 ? "--down" : "--muted");
  ctx.setLineDash(B === 0 ? [3, 3] : []);
  ctx.beginPath(); ctx.rect(px(bx - p.box_x / 2), py(hd.y + p.box_y / 2), p.box_x * sx, p.box_y * sy); haloStroke(ctx, colour, 2.4);
  ctx.setLineDash([]);
  const label = B === 0 ? `0 ${U.headUnit()}` : `${B > 0 ? "↑" : "↓"} ${U.head(Math.abs(B))}`, ly = py(hd.y + p.box_y / 2) - 6;
  ctx.font = `600 12px ${css("--font")}`; ctx.textAlign = "center"; ctx.lineJoin = "round";
  ctx.strokeStyle = css("--lane"); ctx.lineWidth = 4; ctx.strokeText(label, px(bx), ly);
  ctx.fillStyle = colour; ctx.fillText(label, px(bx), ly); ctx.lineJoin = "miter";
}
function drawReaderBand(ctx, w, h, sy) {
  ctx.fillStyle = css("--ink"); ctx.globalAlpha = .1;
  ctx.fillRect(0, h - (S.ysec + S.rw / 2) * sy, w, S.rw * sy); ctx.globalAlpha = 1;
}

// display-only smoothing of a pixel grid: each pixel shows the mean of the non-empty pixels in the k x k box around it
// (empty pixels stay empty), so the few atoms of a pixel average out; the stored values and the tooltip are unchanged
const _smooth = new Map();
function smoothed(key, val, nx, ny, k) {
  if (_smooth.has(key)) return _smooth.get(key);
  const W = nx + 1, sum = new Float64Array(W * (ny + 1)), cnt = new Float64Array(W * (ny + 1)), out = new Float32Array(nx * ny);
  for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {      // 2D prefix sums of the values and of the non-empty pixels
    const v = val(y * nx + x), ok = v === v, i = (y + 1) * W + x + 1;
    sum[i] = (ok ? v : 0) + sum[i - 1] + sum[i - W] - sum[i - W - 1];
    cnt[i] = (ok ? 1 : 0) + cnt[i - 1] + cnt[i - W] - cnt[i - W - 1];
  }
  const r0 = Math.floor(k / 2), r1 = k - r0;                         // box x - r0 .. x + r1 - 1
  for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {
    if (val(y * nx + x) !== val(y * nx + x)) { out[y * nx + x] = NaN; continue; }
    const xa = Math.max(0, x - r0), xb = Math.min(nx, x + r1), ya = Math.max(0, y - r0), yb = Math.min(ny, y + r1);
    const box = A => A[yb * W + xb] - A[ya * W + xb] - A[yb * W + xa] + A[ya * W + xa];
    out[y * nx + x] = box(sum) / box(cnt);
  }
  if (_smooth.size > 8) _smooth.delete(_smooth.keys().next().value);
  _smooth.set(key, out);
  return out;
}

// pixel images (atom columns or one layer) at data resolution
function pixelImage(d, view, V, w, h) {
  const G = d.grid, vc = LUT.void;
  const count = colCount(d);
  if (S.colour === "peak" && d.model) {
    const p = d.model.p;
    const gg = aGeo(d, G.pitch_nm), cx = pixC(d, G.pitch_nm);
    return filmImage(V, G.nx, G.ny, i => count[i] ? rgbOf(LUT.s, idxSeq((d.model.peakT(cx(i % G.nx), cx(Math.floor(i / G.nx))) - p.Tmin) / (p.Tmax - p.Tmin))) : vc, w, h, false, gg);
  }
  if (S.colour === "minm") return filmImage(V, G.nx, G.ny, i => d.topCount[i] ? rgbOf(LUT.s, idxSeq(1 - d.minm[i] / 255)) : vc, w, h, false, aGeo(d, G.pitch_nm));
  if (S.colour === "material" && view === "layer" && d.volMat) {   // the component of each layer cell
    const n = G.vx * G.vy, o = S.layer * n;
    return filmImage(V, G.vx, G.vy, i => d.volMat[o + i] === 255 ? vc : matRgb(d.volMat[o + i]), w, h, false, aGeo(d, lp(G)));
  }
  const s = nearestSnap(d, d.steps[S.f]);
  if (!s) return null;
  const agree = S.colour === "agree" && d.gmap;
  const col = (v, i) => {
    if (v !== v) return vc;
    if (agree) { const g = d.gmap[i], w = g >= 0 ? wantOf(d, g) : 0; return w ? rgbOf(LUT.agree, idxDiv(v * w)) : LUT.mid; }
    return rgbOf(LUT.m, idxDiv(v));
  };
  const k = S.smooth, sm = (key, val, nx, ny) => { if (k < 2) return val; const o = smoothed(`${d.st}|${key}|${k}`, val, nx, ny, k); return i => o[i]; };
  if (view === "atoms") {
    const kind = colKind(d), v = colValue(d, s.index, kind); if (!v) return null;
    const val = sm(`${kind}|${s.index}`, v, G.nx, G.ny);
    return filmImage(V, G.nx, G.ny, i => col(val(i), i), w, h, false, aGeo(d, G.pitch_nm));
  }
  const a = snapArray(d, "vol", s.index); if (!a) return null;
  const n = G.vx * G.vy, o = 2 * G.nz * n + S.layer * n, r = lp(G) / G.pitch_nm;
  const val = sm(`vol|${s.index}|${S.layer}`, i => snapVal(a, o + i), G.vx, G.vy);
  return filmImage(V, G.vx, G.vy, i => col(val(i), Math.min(G.ny - 1, Math.floor((Math.floor(i / G.vx) + .5) * r)) * G.nx + Math.min(G.nx - 1, Math.floor((i % G.vx + .5) * r))), w, h, false, aGeo(d, lp(G)));
}
const lp = G => G.layer_pitch_nm || 2 * G.pitch_nm;
function snapLabel(d, s) {
  const dt = Math.abs(s.step - d.steps[S.f]) * d.e.dt;
  return `snapshot ${timeText(d, s.time)}` + (dt > 1e-13 ? ` (Δ ${fmt(dt * 1e12, 0)} ps)` : "");
}

function filmTip(x, y) {
  const d = cur(), e = d.e, g = grainAt(x, y);
  S.hov = g;
  const rows = [[`x, y`, `${fmt(x)}, ${fmt(y)} nm`]];
  if (d.snaps && S.view !== "grains") {
    const G = d.grid, gg = aGeo(d, G.pitch_nm), ix = pixOf(gg, x), iy = pixOf(gg, y);
    const s = nearestSnap(d, d.steps[S.f]);
    const kind = S.view === "atoms" ? colKind(d) : "top", tipKey = `tip|${kind}`, many = comps(e).length > 1;
    let a = s && colValue(d, s.index, kind);
    if (a) d[tipKey] = a; else a = d[tipKey];   // while the next snapshot loads (playback), keep the one shown, as the film does
    if (a && ix >= 0 && ix < G.nx && iy >= 0 && iy < G.ny) {
      const v = a(iy * G.nx + ix), i = iy * G.nx + ix, who = !many ? "" : kind === "all" ? "" : `${compName(e, kind)} `;
      rows.push([mk(`${who}column m<sub>z</sub>`, "r"), v !== v ? "–" : fmt(v, 2)], [mk(many ? `${kind === "all" ? "magnetic" : who.trim()} atoms in column` : "atoms in column", "r"), colCount(d, kind)[i]]);
      if (kind === "top") rows.push([mk("lowest column |m|", "r"), fmt(d.minm[i] / 255, 2)]);
    }
    if (S.view === "layer" && d.volMat) {
      const ix2 = pixOf(aGeo(d, lp(G)), x), iy2 = pixOf(aGeo(d, lp(G)), y), k = ix2 >= 0 && ix2 < G.vx && iy2 >= 0 && iy2 < G.vy ? d.volMat[(S.layer * G.vy + iy2) * G.vx + ix2] : 255;
      if (k !== 255) rows.push(["component", comps(e)[k].name]);
    }
  }
  if (d.model) rows.push([mk("laser T now", "c"), U.temp(d.model.T(x, y, d.steps[S.f]))], [mk("peak laser T", "c"), U.temp(d.model.peakT(x, y))]);
  if (S.cells && S.pol && d.g && cellGeom(d)) {
    const C = cellGeom(d), p = C.p, t = Math.min(p.n_tracks - 1, Math.max(0, Math.floor((y - p.pad) / p.TW))), b = bitOf(p, x, C.lag);
    const c = b >= 0 && b < p.bits_per_track ? cellParts(d)[t * p.bits_per_track + b] : null;
    if (c) rows.push([mk(`bit ${b + 1} mean m<sub>z</sub>`, "i"), `${fmt(cellMz(d, c, S.f), 3)} ${c.want ? (bitOk(d, c, S.f) ? "✓" : "✗") : ""}`]);
  }
  if (g >= 0) {
    rows.push(["grain", e.grains.id[g]]);
    if (e.grains.component_atoms) comps(e).forEach((c, k) => { if (k) rows.push([`${c.name} atoms`, e.grains.component_atoms[k][g]]); });
    if (d.g) rows.push([mk("m<sub>z</sub>", "r"), fmt(gmz(d, S.f, g), 3)], [mk("|m|", "r"), fmt(gml(d, S.f, g), 3)]);
    if (d.an) rows.push([mk("outcome", "i"), outcome(d.an[g])]);
  }
  return kv(rows);
}
const CAT = { "decided": "decided", "full-field": "full field", "reversal": "field reversal", "zero-field": "field off", "unheated": "not erased", "undecided": "undecided", "empty": "no magnetic atoms" };
const outcome = a => !isErased(a) || a.category === "undecided" || !a.intended ? CAT[a.category]
  : `${a.correct ? "✓" : "✗"} ${CAT[a.category]}`;

// ---- cross-section lane (x–z through the section line, from the per-layer volume)
// an x-z section twice as tall as true at the x span shown, so zooming in makes its cells readable, within 40 px and 45 %
// of the window
const sectionH = (w, z) => Math.max(40, Math.min(Math.round(.45 * innerHeight), Math.round(w * z / span() * 2)));
function xzLane() {
  return {
    id: "xz", group: "bottom", title: "x–z section",
    height: w => { const G = cur().grid; return sectionH(w, G.nz * G.pitch_z_nm); },
    draw(ctx, w, h) {
      const d = cur(), G = d.grid;
      ctx.fillStyle = `rgb(${LUT.void})`; ctx.fillRect(0, 0, w, h);
      const s = nearestSnap(d, d.steps[S.f]), a = s ? snapArray(d, "vol", s.index) : null;
      if (!a) {   // still loading: keep showing the last section drawn instead of a blank frame
        if (this._last && this._last.st === d.st) { putImage(ctx, this._last.img, w, 0, h); setNote("xz", [`y ${fmt(S.ysec)} nm`, snapLabel(d, this._last.s), "loading next snapshot"]); }
        else setNote("xz", [s ? "loading" : "no snapshot"]);
        return;
      }
      const n = G.vx * G.vy, iy = Math.max(0, Math.min(G.vy - 1, pixOf(aGeo(d, lp(G)), S.ysec))), M = d.volMat;
      const mat = S.colour === "material" && M, lines = S.matLines && M;
      const img = gridImage(G.vx, G.nz, i => { const ix = i % G.vx, iz = Math.floor(i / G.vx), j = iz * n + iy * G.vx + ix;
        if (mat) return M[j] === 255 ? LUT.void : matRgb(M[j]);
        const v = snapVal(a, 2 * G.nz * n + j);
        return v !== v ? LUT.void : rgbOf(LUT.m, idxDiv(v)); }, aGeo(d, lp(G)), { p: 1, o: 0 }, 0, G.nz, w, h);
      putImage(ctx, img, w, 0, h);
      this._last = { img, s, st: d.st };
      if (lines) { const gg = aGeo(d, lp(G)), xp = i => X(gg.o + i * gg.p, w);
        matLines(ctx, G.vx, G.nz, (i, z) => M[z * n + iy * G.vx + i], xp, z => h * (1 - z / G.nz), pixOf(gg, S.win.x0) - 1, pixOf(gg, S.win.x1) + 2); }
      const layered = comps(d.e).filter(c => c.layers);
      if (layered.length > 1) {   // each component's layers: a dashed line at the bottom of each above the lowest, its name in its layers
        ctx.setLineDash([5, 4]); ctx.strokeStyle = css("--ink"); ctx.globalAlpha = .8; ctx.lineWidth = 1;
        const lows = [...new Set(layered.map(c => c.layers[0]))].filter(z => z > Math.min(...layered.map(c => c.layers[0])));
        for (const z of lows) { const yc = h * (1 - z / G.nz); ctx.beginPath(); ctx.moveTo(0, yc); ctx.lineTo(w, yc); ctx.stroke(); }
        ctx.setLineDash([]); ctx.globalAlpha = 1;
        ctx.font = `600 11px ${css("--font")}`; ctx.textAlign = "right"; ctx.lineJoin = "round";
        const used = [];
        for (const c of layered) {
          const y = Math.max(11, Math.min(h - 3, h * (1 - (c.layers[0] + c.layers[1] + 1) / 2 / G.nz) + 4));
          if (used.some(u => Math.abs(u - y) < 11)) continue;   // core and shell in the same layers: one name
          used.push(y);
          ctx.strokeStyle = css("--lane"); ctx.lineWidth = 3; ctx.strokeText(c.name, w - 6, y); ctx.fillStyle = css("--ink"); ctx.fillText(c.name, w - 6, y);
        }
        ctx.lineJoin = "miter";
      }
      setNote("xz", [`y ${fmt(S.ysec)} nm`, layered.length > 1 && "dashed: where each component's layers start", mat && "coloured by component", lines && "solid: boundaries between components", `atom layers z ${fmt(G.z0_nm || 0, 2)}–${fmt((G.z0_nm || 0) + (G.nz - 1) * G.pitch_z_nm, 2)} nm, ×${+(h / (G.nz * G.pitch_z_nm) / (w / span())).toFixed(1)}`, snapLabel(d, s)]);
    },
    hover(x, y, ev, h) {
      const d = cur(), G = d.grid, iz = Math.max(0, Math.min(G.nz - 1, Math.floor((1 - y / h) * G.nz)));
      const ix = pixOf(aGeo(d, lp(G)), x), iy = Math.max(0, Math.min(G.vy - 1, pixOf(aGeo(d, lp(G)), S.ysec)));
      const k = d.volMat && ix >= 0 && ix < G.vx ? d.volMat[(iz * G.vy + iy) * G.vx + ix] : 255;
      return kv([["x", `${fmt(x)} nm`], ["z", `${fmt((G.z0_nm || 0) + ((1 - y / h) * G.nz - .5) * G.pitch_z_nm)} nm`], k !== 255 && ["component", comps(d.e)[k].name]]);
    },
    yMode: "px",
  };
}

// ---- bits lane: intended bits shifted back by the freeze lag, with the per-bit outcome
const trackOfSection = p => Math.min(p.n_tracks - 1, Math.max(0, Math.floor((S.ysec - p.pad) / p.TW)));
// one row per track, stacked as on the film (last track on top)
function bitsLane() {
  const head = p => p.n_tracks > 1 ? 13 : 0, row = p => 40 + head(p);   // multi-track rows get a label line
  const MAX_ROWS = 8, shown = p => p.n_tracks > MAX_ROWS ? 4 : p.n_tracks;   // more tracks: 4 around the head or the section line
  const firstTrack = (d, p) => {
    if (p.n_tracks <= MAX_ROWS) return 0;
    const hd = d.model.head(d.steps[S.f]), t = hd.on ? hd.track : trackOfSection(p);
    return Math.max(0, Math.min(p.n_tracks - shown(p), t - 1));
  };
  const rowTrack = (d, p, py) => firstTrack(d, p) + Math.min(shown(p) - 1, Math.max(0, shown(p) - 1 - Math.floor(py / row(p))));
  const bitIndex = d => {                                               // erased grains of each bit
    if (d.bitIdx) return d.bitIdx;
    d.bitIdx = new Map();
    d.an.forEach((a, g) => { if (erasedInBit(a)) { const k = a.track * d.model.p.bits_per_track + a.bit; if (!d.bitIdx.has(k)) d.bitIdx.set(k, []); d.bitIdx.get(k).push(g); } });
    return d.bitIdx;
  };
  const bitGrains = (d, t, b) => bitIndex(d).get(t * d.model.p.bits_per_track + b) || [];
  // written once one of its grains has frozen: before that a grain "agrees" only because of the starting state
  const written = (d, f, gs) => f === d.nF - 1 || gs.some(g => d.an[g].decision_step != null && d.an[g].decision_step <= d.steps[f]);
  return {
    id: "bits", group: "top", title: "Bits", yMode: "px",
    height: () => row(cur().model.p) * shown(cur().model.p),
    draw(ctx, w, h) {
      const d = cur(), p = d.model.p, lag = lagOf(d.e).lag, bt = d.model.bit(d.steps[S.f]), f = S.f;
      ctx.clearRect(0, 0, w, h);
      ctx.font = `600 11.5px ${css("--font")}`; ctx.textAlign = "center"; ctx.textBaseline = "middle";
      const t0 = firstTrack(d, p);
      for (let t = t0; t < t0 + shown(p); t++) {
        const y0 = (shown(p) - 1 - (t - t0)) * row(p) + head(p);
        for (let b = 0; b < p.bits_per_track; b++) {
          const want = Math.sign(p.sequence[t * p.bits_per_track + b] * p.field_uz), x0 = X(bitX(p, b, lag), w), x1 = X(bitX(p, b + 1, lag), w);
          if (x1 < 0 || x0 > w) continue;
          ctx.fillStyle = want ? rgb(LUT.m, idxDiv(want * .45)) : css("--rule"); ctx.fillRect(x0 + .5, y0 + 2, x1 - x0 - 1, 18);
          const gs = bitGrains(d, t, b), ok = gs.filter(g => okAt(d, f, d.an[g], g)).length;
          if (gs.length && written(d, f, gs)) {
            const fw = (x1 - x0 - 1) * ok / gs.length;
            ctx.fillStyle = css("--ok"); ctx.fillRect(x0 + .5, y0 + 24, fw, 4);
            ctx.fillStyle = css("--bad"); ctx.fillRect(x0 + .5 + fw, y0 + 24, x1 - x0 - 1 - fw, 4);
            if (x1 - x0 > 26) { ctx.fillStyle = css("--muted"); ctx.fillText(`${ok}/${gs.length}`, (x0 + x1) / 2, y0 + 35); }
          } else if (gs.length) {
            ctx.fillStyle = css("--rule"); ctx.fillRect(x0 + .5, y0 + 24, x1 - x0 - 1, 4);
            if (x1 - x0 > 26) { ctx.globalAlpha = .45; ctx.fillStyle = css("--muted"); ctx.fillText(`${ok}/${gs.length}`, (x0 + x1) / 2, y0 + 35); ctx.globalAlpha = 1; }
          }
          if (x1 - x0 > 9) { ctx.fillStyle = css("--ink"); ctx.fillText(want > 0 ? "↑" : want < 0 ? "↓" : "0", (x0 + x1) / 2, y0 + 11); }
        }
        if (bt && bt[0] === t) { ctx.strokeStyle = css("--ink"); ctx.lineWidth = 2; ctx.strokeRect(X(bitX(p, bt[1], lag), w) + 1, y0 + 1, X(p.BL, w) - 2, 20); }
        if (p.n_tracks > 1) {
          const label = `track ${t + 1}`;
          ctx.save(); ctx.font = `600 10.5px ${css("--font")}`; ctx.textAlign = "left";
          ctx.fillStyle = css(bt && bt[0] === t ? "--ink" : "--muted"); ctx.fillText(bt && bt[0] === t ? `${label} · writing` : label, 4, y0 - 6); ctx.restore();
        }
      }
      setNote("bits", [p.n_tracks > MAX_ROWS ? `tracks ${t0 + 1}–${t0 + shown(p)} of ${p.n_tracks}` : "", p.n_tracks > 1 ? `${p.n_tracks} tracks, as on the film; box: bit under the head` : "", `✓ / erased grains at ${timeText(d, d.time[S.f])}`, lagText(d.e), "grey: not yet written"]);
    },
    hover(x, py) {
      const d = cur(), p = d.model.p, lag = lagOf(d.e).lag, t = rowTrack(d, p, py), b = bitOf(p, x, lag);
      if (b < 0 || b >= p.bits_per_track) return "";
      const want = Math.sign(p.sequence[t * p.bits_per_track + b] * p.field_uz), gs = bitGrains(d, t, b);
      return kv([["bit", `${b + 1} / ${p.bits_per_track}`], p.n_tracks > 1 && ["track", t + 1], [mk("intended", "i"), want > 0 ? "up (+z)" : want < 0 ? "down (−z)" : "no field"],
        [mk("x", "i"), `${fmt(bitX(p, b, lag))}–${fmt(bitX(p, b + 1, lag))} nm`], !written(d, S.f, gs) && ["written", "not yet"], [mk(`✓ at ${timeText(d, d.time[S.f])}`, "i"), `${gs.filter(g => okAt(d, S.f, d.an[g], g)).length} / ${gs.length}`],
        [mk("✓ at end", "i"), `${gs.filter(g => d.an[g].correct).length} / ${gs.length}`], ["", lagText(d.e)]]);
    },
  };
}

// ---- read stage lanes
function dipoleLayer(d, iz) {
  const P = d.e.dipole, n = P.nx * P.ny, o = 2 * P.nz * n + iz * n;
  return d.B.subarray(o, o + n);
}
function bScale(arr) {
  const v = Array.from(arr).filter(isFinite).map(Math.abs).sort((a, b) => a - b);
  return v[Math.floor(v.length * .995)] || 1e-3;
}
// with dipole:field-cells = probe VAMPIRE computes the field only in the probe cells and writes 0 elsewhere; those cells
// (B exactly 0 in x, y and z, which a computed field never is) are drawn empty, not as a zero field
const fieldColour = (P, val, sc, none) => i => { const r = Math.floor(i / (P.nx - 1)), c = i % (P.nx - 1);
  return none && none(r, c) ? LUT.void : rgbOf(LUT.b, idxDiv(val(r, c) / sc)); };
const probeOnly = d => d.e.input["dipole:field-cells"] === "probe";
const noField = (d, o) => { const n = d.e.dipole.nx * d.e.dipole.ny * d.e.dipole.nz; return !d.B[o] && !d.B[n + o] && !d.B[2 * n + o]; };   // o: cell offset in one component
function sensorLane() {
  return {
    id: "bmap", group: "bottom", title: "Stray B<sub>z</sub>",
    height: filmH, scroll: true,
    draw(ctx, w, h) {
      const d = cur(), P = d.e.dipole, Bz = dipoleLayer(d, S.z), V = filmScale(w, h), vk = `${d.st}|${viewKey(V, w, h)}`;
      filmGround(ctx, V, w, h, css("--lane"));
      const sc = cached(this.scale = this.scale || {}, `${d.st}|${S.z}`, () => bScale(Bz));
      putFilm(ctx, cached(this, `${vk}|${S.z}`, () => filmImage(V, P.nx - 1, P.ny - 1, fieldColour(P, (iy, ix) => Bz[iy * P.nx + ix], sc, probeOnly(d) && ((iy, ix) => noField(d, S.z * P.nx * P.ny + iy * P.nx + ix))), w, h, true, cGeo(P, 0), cGeo(P, 1))), w);
      if (d.gmap) {   // grain boundaries (pixels without magnetic atoms) for orientation
        const M = d.e.grain_map, c = cached(this.edges = this.edges || {}, vk, () => filmImage(V, M.nx, M.ny, { index: d.gmap, pal: Array(d.nG).fill([255, 255, 255]), none: [0, 0, 0] }, w, h, false, aGeo(d, M.pitch_nm)));
        ctx.globalCompositeOperation = "multiply"; ctx.globalAlpha = .18; putFilm(ctx, c, w); ctx.globalAlpha = 1; ctx.globalCompositeOperation = "source-over";
      }
      ctx.save(); ctx.translate(-S.win.x0 * V.sx, V.y0 * V.sy);
      drawReaderBand(ctx, Lx() * V.sx, h, V.sy);
      ctx.restore();
      drawScrollBar(ctx, V, w, h);
      d.bscale = sc;
      setNote("bmap", [`z ${zText(S.z)}`, `±${U.stray(sc, 0)} (99.5 %)`, scrollNote(V)]);
    },
    hover(x, y) {
      const d = cur(), P = d.e.dipole, ix = Math.floor(x / cellNm(P, 0)), iy = Math.floor(y / cellNm(P, 1)), n = P.nx * P.ny;
      const B = c => d.B[c * P.nz * n + S.z * n + iy * P.nx + ix];
      return kv([["x, y, z", `${fmt(x)}, ${fmt(y)}, ${zText(S.z)}`], ["B<sub>x</sub>", U.stray(B(0))], ["B<sub>y</sub>", U.stray(B(1))], ["B<sub>z</sub>", U.stray(B(2))]]);
    },
    click(x, y) { S.ysec = y; redraw(); },
    drag: dragSection,
  };
}
const cellNm = (P, a) => P.cell_nm_xyz ? P.cell_nm_xyz[a] : P.cell_nm;   // dipole cell size along x, y, z (nm)
const zText = iz => `${fmt((iz + .5) * cellNm(cur().e.dipole, 2), 1)} nm`;
function bxzLane() {
  return {
    id: "bxz", group: "bottom", title: "B<sub>z</sub> x–z",
    height: w => sectionH(w, cur().e.size_nm[2]),
    draw(ctx, w, h) {
      const d = cur(), P = d.e.dipole, n = P.nx * P.ny, iy = Math.min(P.ny - 1, Math.floor(S.ysec / cellNm(P, 1)));
      const yz = z => h - z / cur().e.size_nm[2] * h;
      ctx.fillStyle = `rgb(${LUT.void})`; ctx.fillRect(0, 0, w, h);
      const im = gridImage(P.nx - 1, P.nz - 1, fieldColour(P, (iz, ix) => d.B[2 * P.nz * n + iz * n + iy * P.nx + ix], d.bscale || .05, probeOnly(d) && ((iz, ix) => noField(d, iz * n + iy * P.nx + ix))), cGeo(P, 0), cGeo(P, 2), 0, d.e.size_nm[2], w, h);
      putImage(ctx, im, w, yz(im.y1), yz(im.y0), true);
      // dashed: the sensor height, and the top of the magnetic atoms (top atom layer + half a layer) of this run or the write
      const G = d.grid || (refD(d) && refD(d).grid), top = G ? (G.z0_nm || 0) + (G.nz - .5) * G.pitch_z_nm : null;
      ctx.strokeStyle = css("--ink"); ctx.setLineDash([4, 3]); ctx.globalAlpha = .6;
      for (const z of [top, (S.z + .5) * cellNm(P, 2)]) if (z != null) { ctx.beginPath(); ctx.moveTo(0, yz(z)); ctx.lineTo(w, yz(z)); ctx.stroke(); }
      ctx.setLineDash([]); ctx.globalAlpha = 1;
      setNote("bxz", [`y ${fmt(S.ysec)} nm`, `z 0–${fmt(d.e.size_nm[2], 0)} nm, ×${+(h / d.e.size_nm[2] / (w / span())).toFixed(1)}`, top != null ? `dashed: film top ${fmt(top, 2)} nm, sensor` : "dashed: sensor",
        probeOnly(d) && "field computed in the probe cells only (dipole:field-cells = probe): the sensor layer and the cells without magnetic atoms; empty elsewhere"]);
    },
    hover(x, y, ev, h) { return kv([["x", `${fmt(x)} nm`], ["z", `${fmt((1 - y / h) * cur().e.size_nm[2])} nm`]]); },
    yMode: "px",
  };
}
function waveLane() {
  return {
    id: "wave", group: "bottom", title: "Read-back",
    height: () => 160,
    draw(ctx, w, h) {
      const d = cur(), wv = waveform(d), lim = Math.max(...wv.map(Math.abs)) * 1.15 || 1e-3, P = d.e.dipole;
      REC.wave = { ysec: S.ysec, rw: S.rw, z: S.z, v: wv };
      ctx.clearRect(0, 0, w, h);
      const y = v => h / 2 - v / lim * (h / 2 - 8);
      ctx.strokeStyle = css("--rule"); ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(0, y(0)); ctx.lineTo(w, y(0)); ctx.stroke();
      const wr = cellGeom(d) && (d.e.hamr ? d.e : S.M.byId[d.e.ref]);
      if (wr) {
        const p = wr.hamr, lag = lagOf(wr).lag, t = trackOfSection(p);
        ctx.strokeStyle = css("--muted"); ctx.setLineDash([2, 3]);
        for (let b = 1; b < p.bits_per_track; b++) if (p.sequence[t * p.bits_per_track + b] !== p.sequence[t * p.bits_per_track + b - 1]) {
          const xx = X(bitX(p, b, lag), w); ctx.beginPath(); ctx.moveTo(xx, 4); ctx.lineTo(xx, h - 4); ctx.stroke();
        }
        ctx.setLineDash([]);
      }
      ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1.6; ctx.beginPath();
      wv.forEach((v, ix) => { const xx = X((ix + .5) * cellNm(P, 0), w); ix ? ctx.lineTo(xx, y(v)) : ctx.moveTo(xx, y(v)); }); ctx.stroke();
      const fb = wr && fieldBits(d, trackOfSection(wr.hamr));   // the bits read: samples at the bit centres and the threshold
      if (fb && !fb.unwritten) {
        ctx.strokeStyle = css("--muted"); ctx.lineWidth = 1; ctx.setLineDash([6, 4]); ctx.beginPath(); ctx.moveTo(0, y(fb.th)); ctx.lineTo(w, y(fb.th)); ctx.stroke(); ctx.setLineDash([]);
        for (const c of fb.bits) { ctx.fillStyle = css(c.wr && c.fd !== c.wr ? "--bad" : "--ink"); ctx.beginPath(); ctx.arc(X(c.x, w), y(c.v), 2.5, 0, 7); ctx.fill(); }
      }
      ctx.fillStyle = css("--muted"); ctx.font = `500 11px ${css("--font")}`; ctx.textAlign = "left";
      ctx.fillText(`+${U.stray(lim, 0)}`, 4, 12); ctx.fillText(`−${U.stray(lim, 0)}`, 4, h - 4);
      const st = d.e.state, W = st && st.track != null && refD(d), later = W && W.model && wr && W.model.slotOf(trackOfSection(wr.hamr)) > W.model.slotOf(st.track);
      setNote("wave", [`mean B_z, y ${fmt(S.ysec)} ± ${fmt(S.rw / 2)} nm`, `z ${zText(S.z)}`, "dotted: intended transitions", "dashed: threshold; dots: bit centres",
        later && `track ${trackOfSection(wr.hamr) + 1} is not written yet in this state`]);
    },
    hover(x) { const d = cur(), wv = waveform(d), ix = Math.floor(x / cellNm(d.e.dipole, 0)); return kv([["x", `${fmt(x)} nm`], ["B<sub>z</sub>", U.stray(wv[ix] || 0)]]); },
  };
}
// The bits of track t as the read-back field gives them: the waveform at y (the reader band, sensor height) sampled at each
// bit's centre (cells shifted by the lag in use), up where it is above the midpoint of the two field levels (found from the
// samples alone). The bits counted are those of the write's "bits correct" lying whole on the film, on a track already
// written in the state read. written: sign of the mean m_z, in that state, of the grains under the reader band (the cell's
// grain-map pixels within y ± reader width / 2), so that it describes the same grains the field comes from.
function underReader(W, x0, y) {   // grains of the cell from x0 (one bit long) under the reader band at y: {parts: [[g, pixels]]}
  const M = W.e.grain_map, gm = W.gmap, w = new Map(), p = cellGeom(W).p, gg = aGeo(W, M.pitch_nm), cx = pixC(W, M.pitch_nm);
  for (let iy = Math.max(0, pixOf(gg, y - S.rw / 2)); iy < Math.min(M.ny, pixOf(gg, y + S.rw / 2) + 1); iy++) if (Math.abs(cx(iy) - y) <= S.rw / 2)
    for (let ix = Math.max(0, pixOf(gg, x0)); ix < Math.min(M.nx, pixOf(gg, x0 + p.BL) + 1); ix++) if (cx(ix) >= x0 && cx(ix) < x0 + p.BL) {
      const g = gm[iy * M.nx + ix]; if (g >= 0) w.set(g, (w.get(g) || 0) + 1);
    }
  return { parts: [...w] };
}
function fieldBits(d, t, y = S.ysec) {
  const C = cellGeom(d); if (!C) return null;
  const p = C.p, W = d.g ? d : refD(d), st = d.e.state, wm = W && W.model;
  if (st && st.track != null && wm && wm.slotOf(t) > wm.slotOf(st.track)) return { t, unwritten: true };
  const f = d.g ? d.nF - 1 : writtenFrame(d), P = d.e.dipole, cw = cellNm(P, 0), wv = waveform(d, y);
  const at = x => { const u = Math.max(0, Math.min(wv.length - 1, x / cw - .5)), i = Math.min(wv.length - 2, Math.floor(u)); return wv[i] + (wv[i + 1] - wv[i]) * (u - i); };
  const bits = cellParts(W).filter(c => c.t === t && c.want && c.parts.length && bitX(p, c.b, C.lag) >= 0 && bitX(p, c.b + 1, C.lag) <= Lx())
    .map(c => { const x = bitX(p, c.b + .5, C.lag); return { b: c.b, x, v: at(x), want: c.want, wr: W.g ? Math.sign(cellMz(W, underReader(W, bitX(p, c.b, C.lag), y), f)) : 0 }; });
  if (bits.length < 2) return null;
  const vs = bits.map(c => c.v), mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  let th = mean(vs);
  for (let k = 0; k < 50; k++) { const hi = vs.filter(v => v > th), lo = vs.filter(v => v <= th); if (!hi.length || !lo.length) break; th = (mean(hi) + mean(lo)) / 2; }
  bits.forEach(c => { c.fd = c.v > th ? 1 : -1; });
  const up = bits.filter(c => c.want > 0).map(c => c.v), dn = bits.filter(c => c.want < 0).map(c => c.v), vr = a => { const m = mean(a); return mean(a.map(v => (v - m) ** 2)); };
  const sep = up.length && dn.length ? (mean(up) - mean(dn)) / Math.sqrt(.5 * (vr(up) + vr(dn))) : null;
  return { t, th, bits, sep, writeErr: bits.filter(c => c.wr && c.wr !== c.want).length, fieldErr: bits.filter(c => c.wr && c.fd !== c.wr).length };
}
// 1 or 0 of a magnetisation direction: the hamr:bit-sequence entry (+1 or −1) that writes it with this field direction
const dataBit = (dir, p) => dir * Math.sign(p.field_uz || 1) > 0 ? "1" : "0";
function fieldBitsLane() {
  const ROWS = [["Intended", "want"], ["Written", "wr"], ["The magnetic field above the bit", "fd"]], RH = 34;
  return {
    id: "fbits", group: "bottom", title: "Bits read", yMode: "px",
    head: () => `<label class="lane-opt" title="1 and 0 as in hamr:bit-sequence (+1 and −1) instead of arrows"><input type="checkbox" id="bin"${S.binary ? " checked" : ""}> Bits as 1/0</label>`,
    bind: el => { el.querySelector("#bin").onchange = ev => { S.binary = ev.target.checked; redraw(); }; },
    height: () => RH * ROWS.length + 4,
    draw(ctx, w, h) {
      const d = cur(), C = cellGeom(d), t = trackOfSection(C.p), r = fieldBits(d, t);
      REC.fbits = r;
      ctx.clearRect(0, 0, w, h);
      ctx.font = `600 10.5px ${css("--font")}`; ctx.textBaseline = "middle";
      if (!r || r.unwritten) { ctx.fillStyle = css("--muted"); ctx.textAlign = "left"; ctx.fillText(r ? `track ${t + 1} is not written yet in this state` : "no bits on this track", 4, 14); setNote("fbits", [`track ${t + 1}`]); return; }
      ROWS.forEach(([label, k], i) => {
        const y0 = i * RH + 13;
        ctx.textAlign = "left"; ctx.fillStyle = css("--muted"); ctx.fillText(label, 4, y0 - 6);
        for (const c of r.bits) {
          const v = c[k], x0 = X(c.x - C.p.BL / 2, w), x1 = X(c.x + C.p.BL / 2, w);
          if (x1 < 0 || x0 > w || (k === "wr" && !v)) continue;
          ctx.fillStyle = rgb(LUT.m, idxDiv(v * .45)); ctx.fillRect(x0 + .5, y0 + 1, x1 - x0 - 1, 18);
          const wrong = (k === "wr" && v !== c.want) || (k === "fd" && c.wr && v !== c.wr);
          if (wrong) { ctx.strokeStyle = css("--bad"); ctx.lineWidth = 2; ctx.strokeRect(x0 + 1.5, y0 + 2, x1 - x0 - 3, 16); }
          if (x1 - x0 > 9) { ctx.textAlign = "center"; ctx.fillStyle = css("--ink"); ctx.fillText(S.binary ? dataBit(v, C.p) : v > 0 ? "↑" : "↓", (x0 + x1) / 2, y0 + 10); }
        }
      });
      setNote("fbits", [`track ${t + 1}`, `threshold ${U.stray(r.th, 0)}, midway between the two field levels`, `written ≠ intended: ${r.writeErr}`,
        `field ≠ written: ${r.fieldErr}`, r.sep != null && `separation/noise ${fmt(r.sep, 1)}`, "outlined: differs from the row above"]);
    },
    hover(x) {
      const d = cur(), C = cellGeom(d), r = fieldBits(d, trackOfSection(C.p)); if (!r || r.unwritten) return "";
      const c = r.bits.find(c => Math.abs(x - c.x) <= C.p.BL / 2); if (!c) return "";
      const dir = v => v > 0 ? `up (+z) · ${dataBit(v, C.p)}` : v < 0 ? `down (−z) · ${dataBit(v, C.p)}` : "–";
      return kv([["bit", `${c.b + 1} / ${C.p.bits_per_track}`], ["track", r.t + 1], ["intended", dir(c.want)], ["written", dir(c.wr)],
        ["B<sub>z</sub> at the bit centre", U.stray(c.v)], ["threshold", U.stray(r.th)], ["field", dir(c.fd)]]);
    },
  };
}
function waveform(d, y = S.ysec) {
  const P = d.e.dipole, Bz = dipoleLayer(d, S.z), out = new Array(P.nx - 1).fill(0);
  let n = 0;
  for (let iy = 0; iy < P.ny - 1; iy++) {
    if (Math.abs((iy + .5) * cellNm(P, 1) - y) > S.rw / 2) continue;
    n++; for (let ix = 0; ix < P.nx - 1; ix++) out[ix] += Bz[iy * P.nx + ix];
  }
  return out.map(v => v / Math.max(n, 1));
}

// ------------------------------------------------------------------------------------------------ lane DOM
function setNote(id, parts) { const n = $("note-" + id); if (n) n.innerHTML = parts.filter(Boolean).map(p => `<span>${p}</span>`).join(""); }
function buildLanes() {
  const d = cur();
  $("ov-park").appendChild($("overview"));                         // keep the overview (and its listeners) while the lanes go
  for (const id of ["lanes-top", "lanes-bottom"]) $(id).querySelectorAll(".lane").forEach(n => n.remove());
  LANES = []; S.tip = null;
  if (d.e.hamr && d.an) LANES.push(bitsLane());
  LANES.push(filmLane(d.e.type === "dipole-read" ? "Written" : "Film"));
  if (d.snaps && d.e.snapshots.volume) LANES.push(xzLane());
  if (d.e.dipole) LANES.push(sensorLane(), bxzLane(), waveLane());
  if (d.e.dipole && cellGeom(d)) LANES.push(fieldBitsLane());
  for (const L of LANES) {
    const el = document.createElement("div"); el.className = "lane"; el.id = "lane-" + L.id;
    el.innerHTML = `<div class="lane-head">${L.title}${L.head ? L.head() : ""}</div><canvas aria-label="${L.title.replace(/<[^>]+>/g, "")}"></canvas><div class="note" id="note-${L.id}"></div>`;
    $("lanes-" + L.group).appendChild(el);
    if (L.bind) L.bind(el);
    L.canvas = el.querySelector(":scope > canvas");
    if (L.id === "map") el.querySelector(".lane-head").appendChild($("overview"));   // the whole film, under the Film title
    const pos = ev => { const c = L.canvas, r = c.getBoundingClientRect(); return [ev.clientX - r.left - c.clientLeft, ev.clientY - r.top, c.clientWidth, r.height]; };   // inside the canvas's side margins
    const xy = ev => { const [px, py, w, h] = pos(ev), V = filmScale(w, h); return [XI(px, w), L.yMode ? py : (h - py) / V.sy + V.y0, h]; };
    // film lanes (L.scroll) zoom and pan in x and y; the others in x. Drag: pan, or move the section line when the
    // drag starts on it; shift + drag: zoom to the box drawn; wheel: zoom about the pointer; double-click: zoom in
    const onLine = ev => { if (!L.scroll || !L.drag) return false; const [, py, w, h] = pos(ev); return Math.abs(py - filmScale(w, h).py(S.ysec)) <= 6; };
    const box = document.createElement("div"); box.className = "zoombox"; box.hidden = true; el.appendChild(box);
    let drag = null;
    L.canvas.addEventListener("pointerdown", ev => {
      if (ev.button !== 0) return;
      const [px, py, w, h] = pos(ev), V = filmScale(w, h);
      drag = { mode: ev.shiftKey ? "box" : onLine(ev) ? "line" : "pan", cx: ev.clientX, cy: ev.clientY, px, py, w, h, x0: S.win.x0, y0: V.y0, moved: false };
      L.dragged = false; L.canvas.setPointerCapture(ev.pointerId); ev.preventDefault();   // no text selection while dragging
    });
    L.canvas.addEventListener("pointermove", ev => {
      if (!drag) return;
      const dx = ev.clientX - drag.cx, dy = ev.clientY - drag.cy;
      if (!drag.moved && Math.hypot(dx, dy) < 3) return;          // a click, not yet a drag
      drag.moved = L.dragged = true; S.follow = false; hideNavHint();
      if (drag.mode === "pan") {
        const k = span() / drag.w;
        setWindow(drag.x0 - dx * k, drag.x0 - dx * k + span());
        if (L.scroll) setY(drag.y0 + dy * k);
        L.canvas.style.cursor = "grabbing";
      } else if (drag.mode === "line") { const [x, y] = xy(ev); L.drag(x, y); redraw(); }
      else {                                                       // the box, drawn over the lane in screen pixels
        const [px, py] = pos(ev), c = L.canvas.getBoundingClientRect(), o = el.getBoundingClientRect(), left = c.left - o.left + L.canvas.clientLeft;
        const ya = L.scroll ? Math.min(py, drag.py) : 0, yb = L.scroll ? Math.max(py, drag.py) : drag.h;
        Object.assign(box.style, { left: `${left + Math.min(px, drag.px)}px`, top: `${c.top - o.top + ya}px`, width: `${Math.abs(px - drag.px)}px`, height: `${yb - ya}px` });
        box.hidden = false;
      }
    });
    const endDrag = ev => {
      if (!drag) return;
      const d0 = drag; drag = null; box.hidden = true; L.canvas.style.cursor = "";
      if (d0.mode !== "box" || !d0.moved) return;
      const [px, py] = pos(ev), V = filmScale(d0.w, d0.h), fy = q => (d0.h - q) / V.sy + V.y0;
      if (Math.abs(px - d0.px) < 4 && (!L.scroll || Math.abs(py - d0.py) < 4)) return;   // too small to mean a box
      if (L.scroll) zoomBox(XI(d0.px, d0.w), XI(px, d0.w), fy(d0.py), fy(py));
      else { S.follow = false; setWindow(Math.min(XI(d0.px, d0.w), XI(px, d0.w)), Math.max(XI(d0.px, d0.w), XI(px, d0.w))); }
    };
    L.canvas.addEventListener("pointerup", endDrag);
    L.canvas.addEventListener("pointercancel", endDrag);
    L.canvas.addEventListener("wheel", ev => {
      const [px, , w] = pos(ev), unit = ev.deltaMode === 1 ? 16 : ev.deltaMode === 2 ? 400 : 1;   // lines or pages: in pixels
      const dX = ev.deltaX * unit, dY = ev.deltaY * unit;
      ev.preventDefault(); S.follow = false; hideNavHint();
      if (!ev.ctrlKey && Math.abs(dX) > Math.abs(dY)) { setWindow(S.win.x0 + dX * span() / w, S.win.x1 + dX * span() / w); return; }   // sideways: pan
      const [x, y] = xy(ev);
      zoomAt(x, Math.exp(Math.max(-1, Math.min(1, dY * (ev.ctrlKey ? .01 : .002)))), L.scroll ? y : null);   // wheel, pinch, ctrl + wheel
    }, { passive: false });
    L.canvas.addEventListener("dblclick", ev => { const [x, y] = xy(ev); S.follow = false; zoomAt(x, .5, L.scroll ? y : null); });
    L.canvas.addEventListener("mousemove", ev => {
      if (drag && drag.moved) return;
      const [x, y, h] = xy(ev);
      L.canvas.style.cursor = ev.shiftKey ? "crosshair" : onLine(ev) ? "ns-resize" : "grab";
      S.tip = () => showTip(ev, L.hover ? L.hover(x, y, ev, h) : "");   // re-run by drawAll so the tip follows the timeline
      S.hx = x; placeXhair(ev.clientX); redraw();
    });
    L.canvas.addEventListener("mouseleave", () => { S.tip = null; hideTip(); S.hov = -1; S.hx = null; document.querySelectorAll(".xhair").forEach(x => x.hidden = true); redraw(); });
    if (L.click) L.canvas.addEventListener("click", ev => { if (L.dragged) { L.dragged = false; return; } const [x, y, h] = xy(ev); L.click(x, y, ev, h); });
  }
  $("lanes-bottom").hidden = !LANES.some(L => L.group === "bottom");
  showNavHint();
}
// how to move about the film: the ? beside the lane's title shows it on hover; it is also shown over the film until
// the first zoom or pan (remembered by the browser)
const NAV_HELP = [["scroll", "zoom about the pointer"], ["drag", "pan"], ["shift + drag", "zoom to a box"],
  ["double-click", "zoom in"], ["drag the dashed line", "move the section"], ["−  +", "zoom out, in"],
  ["⌂  or  0", "back to the opening view"], ["↔  or  F", "the whole film (when it is not the opening view)"]];
const NAV_HINT = "hamrvis-nav-hint-seen";
function showNavHint() {
  let seen = false;
  try { seen = localStorage.getItem(NAV_HINT) === "1"; } catch (err) { /* storage blocked: show it */ }
  if (seen || $("nav-hint") || !$("lane-map")) return;
  const n = document.createElement("div"); n.id = "nav-hint"; n.className = "nav-hint"; n.setAttribute("role", "note");
  n.innerHTML = "Scroll to zoom · drag to pan · shift + drag to zoom to a box · double-click to zoom in · <b>⌂</b> resets the view · hover <b>?</b> beside Film to see this again";
  $("lane-map").appendChild(n);
}
function hideNavHint() {
  const n = $("nav-hint"); if (!n) return;
  n.remove();
  try { localStorage.setItem(NAV_HINT, "1"); } catch (err) { /* storage blocked: shown again next time */ }
}
function placeXhair(clientX) {
  for (const box of [$("lanes-top"), $("lanes-bottom")]) {
    const r = box.getBoundingClientRect(), xh = box.querySelector(".xhair");
    xh.hidden = box.hidden; xh.style.left = (clientX - r.left) + "px";
    xh.querySelector("span").textContent = `${fmt(S.hx)} nm`;
  }
}

// ------------------------------------------------------------------------------------------------ drawing
let _raf = 0;
function redraw() { if (!_raf) _raf = requestAnimationFrame(() => { _raf = 0; drawAll(); }); }
// a lane that cannot draw says why instead of staying blank; the others still draw
function laneError(L, ctx, w, h, err) {
  console.error(err);
  ctx.setTransform(dpr(), 0, 0, dpr(), 0, 0);
  ctx.fillStyle = css("--lane"); ctx.fillRect(0, 0, w, h);
  ctx.fillStyle = css("--bad"); ctx.font = `600 13px ${css("--font")}`; ctx.textAlign = "left";
  ctx.fillText(`This lane could not be drawn: ${err.message}`, 10, Math.min(20, h - 4));
  setNote(L.id, ["See the browser console for details"]);
}
function drawAll() {
  const d = cur();
  if (!d) return;                                                  // no run loaded yet
  if (d.err) { $("data-error").hidden = false; $("data-error").textContent = `Part of the data could not be read: ${d.err}`; }
  else $("data-error").hidden = true;
  if (!frameReady(d, S.f)) { drawScrub(); drawClock(); return; }   // its block arrives shortly and redraws: keep the last picture
  followHead(d);
  for (const L of LANES) {
    const w = L.canvas.clientWidth; let g = null;
    if (!w) continue;                                              // not laid out yet
    try { g = fit(L.canvas, L.height(w)); L.draw(g.ctx, w, g.h); }
    catch (err) { if (g) laneError(L, g.ctx, w, g.h, err); else console.error(err); }
  }
  drawMinimap();
  drawAxis("axis-top"); if (!$("lanes-bottom").hidden) drawAxis("axis-bottom");
  drawScrub(); drawClock(); drawSt(); drawInspector();
  if (S.tip) S.tip();
}
function drawAxis(id) {
  const c = $(id), { ctx, w, h } = fit(c, 20), n = span();
  ctx.clearRect(0, 0, w, h); ctx.fillStyle = css("--muted"); ctx.strokeStyle = css("--rule"); ctx.font = `500 11px ${css("--font")}`;
  const steps = n < Lx() - 1e-9 ? [.5, 1, 2, 5, 10, 20, 25, 50, 100, 200, 500, 1000] : [5, 10, 20, 25, 50, 100, 200];
  const step = steps.find(s => w / (n / s) > 44) || (n > 1e4 ? 2000 : 500);
  ctx.textAlign = "center";
  for (let i = Math.ceil(S.win.x0 / step); i * step <= S.win.x1 + 1e-9; i++) { const x = +(i * step).toFixed(3), px = X(x, w); ctx.beginPath(); ctx.moveTo(px, 0); ctx.lineTo(px, 4); ctx.stroke(); ctx.fillText(x, Math.min(Math.max(px, 8), w - 12), 14); }
}
// a wall-clock duration: 27.7 s, 12 min 5 s, 3 h 14 min, 2 d 3 h
function durText(s) {
  if (s < 60) return `${+s.toFixed(1)} s`;
  const m = Math.round(s / 60), h = Math.floor(m / 60), dd = Math.floor(h / 24);
  return s < 3600 ? `${Math.floor(s / 60)} min ${Math.round(s % 60)} s` : h < 24 ? `${h} h ${m % 60} min` : `${dd} d ${h % 24} h`;
}
// how long VAMPIRE ran (wall clock, from the jobs' logs; "at least" when a job stopped before recording it)
const runTimeText = e => { const R = e.run_time; if (!R) return null;
  return `${R.jobs.some(j => j.how !== "recorded") ? "at least " : ""}${durText(R.seconds)}${R.jobs.length > 1 ? ` over ${R.jobs.length} jobs` : ""}`; };
// the header line: the bundle's atoms, grains and size, then (set apart) how long the run in view took
function showRunSub() {
  const e = S.stage && S.M.byId[S.stage], rt = e && runTimeText(e);
  $("run-sub").innerHTML = S.subBase + (rt ? ` <span class="sep" aria-hidden="true">·</span> <span id="run-time" title="how long VAMPIRE ran this run (wall clock, from its log${e.run_time.jobs.length > 1 ? "s" : ""}); Run details gives each job">run time ${rt}</span>` : "");
}
function timeText(d, t) {
  if (d.e.monte_carlo) return `MC step ${Math.round(t / d.e.dt).toLocaleString()}`;
  return t < 1e-9 ? `${+(t * 1e12).toFixed(2)} ps` : `${fmt(t * 1e9, 3)} ns`;
}
function drawClock() {
  const d = cur(), el = $("clock");
  if (d.nF <= 1) { el.innerHTML = ""; return; }
  const parts = [[`t`, `${timeText(d, d.time[S.f])} / ${timeText(d, d.time[d.nF - 1])}`]];
  if (d.model) {
    const step = d.steps[S.f], hd = d.model.head(step), bt = d.model.bit(step), B = d.model.field(step) * d.model.p.field_uz;
    parts.push(["laser x", hd.on ? `${fmt(hd.x)} nm` : "off"], ["bit", bt ? `${bt[1] + 1} / ${d.model.p.bits_per_track}` : "–"],
               ["B<sub>z</sub> head", U.headSigned(B)]);
  }
  el.innerHTML = parts.map(([k, v]) => `<span>${k} <b>${v}</b></span>`).join("");
}

const SCRUB_ALL_ROWS = 16384;
// scrubber: system magnetisation under a draggable cursor, bit windows shaded
function drawScrub() {
  const d = cur(), c = $("scrub");
  $("transport").hidden = d.nF <= 1;
  if (d.nF <= 1) return;
  const { ctx, w, h } = fit(c, 46);
  ctx.clearRect(0, 0, w, h);
  // shortcut: frames are placed by index while the magnetisation trace is placed by time; exact for evenly spaced
  // frames (every bundle so far), drifts after --grain-every keeps an extra last frame. Place by time if that matters.
  const tx = f => f / (d.nF - 1) * w;
  if (d.model) {
    const p = d.model.p;
    for (let t = 0; t < p.n_tracks; t++) for (let b = 0; b < p.bits_per_track; b++) {
      const s0 = p.eq + d.model.slotOf(t) * p.nt + leadSteps(p) + b * p.nb + 1, x0 = tx(frameAt(d, s0)), x1 = tx(frameAt(d, s0 + p.nb - 1));
      ctx.fillStyle = rgb(LUT.m, idxDiv(Math.sign(p.sequence[t * p.bits_per_track + b] * p.field_uz) * .3)); ctx.fillRect(x0, 0, x1 - x0, h);
    }
  }
  if (d.out) {
    const ci = n => d.cols.findIndex(c => c.endsWith(n)), iz = ci("M_norm_z"), il = ci("M_norm_l"), nc = d.cols.length, rows = d.out.length / nc;
    const tcol = d.cols.indexOf("Real_time"), t1 = d.time[d.nF - 1] || 1;
    const series = [];
    if (il >= 0) series.push({ key: "M_l", v: r => d.out[r * nc + il], col: css("--muted"), lo: 0, hi: 1 });
    if (iz >= 0) series.push({ key: "M_z", v: r => d.out[r * nc + iz] * (il >= 0 ? d.out[r * nc + il] : 1), col: css("--ink"), lo: -1, hi: 1 });
    series.push(...componentCurves(d, nc));
    REC.scrub = { w, t1, mode: rows <= SCRUB_ALL_ROWS ? "rows" : "minmax", series: [] };
    for (const s of series) {
      const rec = [];
      ctx.strokeStyle = s.col; ctx.lineWidth = s.thin ? 1 : 1.5; ctx.beginPath();
      const yOf = v => h - 3 - (v - s.lo) / (s.hi - s.lo) * (h - 6), tOf = r => tcol >= 0 ? d.out[r * nc + tcol] : r / rows * t1;
      if (rows <= SCRUB_ALL_ROWS) {
        const stepR = Math.max(1, Math.floor(rows / (w * 2)));
        for (let r = 0; r < rows; r += stepR) {
          const yy = yOf(s.v(r));
          rec.push([r, tOf(r), s.v(r)]);
          r ? ctx.lineTo(tOf(r) / t1 * w, yy) : ctx.moveTo(tOf(r) / t1 * w, yy);
        }
      } else {     // lowest and highest value in each pixel column, so a short event in a long run stays visible
        const lo = new Float64Array(Math.ceil(w) + 1).fill(Infinity), hi = new Float64Array(Math.ceil(w) + 1).fill(-Infinity);
        for (let r = 0; r < rows; r++) { const k = Math.max(0, Math.min(lo.length - 1, Math.floor(tOf(r) / t1 * w))), v = s.v(r); if (v < lo[k]) lo[k] = v; if (v > hi[k]) hi[k] = v; }
        let first = true;
        for (let k = 0; k < lo.length; k++) if (hi[k] >= lo[k]) { rec.push([k, lo[k], hi[k]]); first ? ctx.moveTo(k + .5, yOf(lo[k])) : ctx.lineTo(k + .5, yOf(lo[k])); ctx.lineTo(k + .5, yOf(hi[k])); first = false; }
      }
      ctx.stroke();
      REC.scrub.series.push({ key: s.key, pts: rec });
    }
  }
  const has = n => d.out && d.cols.some(c => c.endsWith(n));
  setNote("scrub", [has("M_norm_l") && "grey: |M| of the film, 0 at the bottom to 1 at the top",
    componentCurves(d, 1).length && "coloured: M<sub>z</sub> of each component (output:material-magnetisation)",
    has("M_norm_z") && "dark: M<sub>z</sub>, −1 at the bottom to +1 at the top", d.model && "bands: bits as written in time (red ↑, blue ↓)", "marker: now"]);
  const x = tx(S.f);
  ctx.fillStyle = css("--ink"); ctx.fillRect(x - 1, 0, 2, h);
  ctx.beginPath(); ctx.moveTo(x - 6, 0); ctx.lineTo(x + 6, 0); ctx.lineTo(x, 8); ctx.fill();
  c.setAttribute("aria-valuemin", 0); c.setAttribute("aria-valuemax", d.nF - 1); c.setAttribute("aria-valuenow", S.f);
  c.setAttribute("aria-valuetext", timeText(d, d.time[S.f]));
}

// M_z of each component against time, from output:material-magnetisation (VAMPIRE's m<k>M_norm_* columns, one per
// material, each normalised by its own moment): the mean over the component's materials weighted by atoms x moment
function componentCurves(d, nc) {
  const C = comps(d.e);
  if (C.length < 2 || !d.out || !C.every(c => c.material_atoms && c.moments)) return [];
  const col = n => d.cols.indexOf(n), out = [];
  C.forEach((c, k) => {
    const parts = c.types.map((t, j) => ({ z: col(`m${t}M_norm_z`), l: col(`m${t}M_norm_l`), w: c.material_atoms[j] * c.moments[j] })).filter(p => p.z >= 0 && p.l >= 0 && p.w > 0);
    if (!parts.length) return;
    const W = parts.reduce((s, p) => s + p.w, 0);
    out.push({ key: `M_z ${c.name}`, v: r => parts.reduce((s, p) => s + p.w * d.out[r * nc + p.z] * d.out[r * nc + p.l], 0) / W, col: MAT_COLOURS[k % MAT_COLOURS.length], lo: -1, hi: 1, thin: true });
  });
  return out;
}

// ------------------------------------------------------------------------------------------------ space-time
// One row per grain (sorted by x, grouped by track), time left to right, as in the first explorer.
let _st = null;
const _stCache = new Map();                                       // space-time images by key: switching back to a tab reuses its own
const ST_MAX_FRAMES = 16384, ST_MAX_PIXELS = 64e6;
// Too many frames or grains for one image: one image pixel per screen pixel (per overview bin, if fewer). Each pixel holds
// the extreme of its frames and grains furthest from the pixel before it in time, so a short event stays visible.
function stResampled(d, rows, pw, ph) {
  const r = dpr(), nt = Math.min(Math.round(pw * r), d.ov ? d.ovB : d.nF), nr = Math.min(Math.round(ph * r), rows.length), c = off(nt, nr), x = c.getContext("2d"), im = x.createImageData(nt, nr);
  const agree = S.colour === "agree", N = d.ov ? d.ovB : d.nF;
  for (let py = 0; py < nr; py++) {
    const r0 = Math.floor(py * rows.length / nr), r1 = Math.max(r0 + 1, Math.floor((py + 1) * rows.length / nr));
    let prev = null;
    for (let px = 0; px < nt; px++) {
      const f0 = Math.floor(px * N / nt), f1 = Math.max(f0 + 1, Math.floor((px + 1) * N / nt));
      let lo = Infinity, hi = -Infinity, anyWant = !agree;
      for (let q = r0; q < r1; q++) {
        const g = rows[q], w = agree ? wantOf(d, g) : 1;
        if (!w) continue;
        anyWant = true;
        for (let f = f0; f < f1; f++) {
          let a, b;
          if (d.ov) { const o = (f * d.nG + g) * 4; a = d.ov[o] / 32767; b = d.ov[o + 1] / 32767; } else a = b = gmz(d, f, g);
          if (w < 0) { const t = a; a = -b; b = -t; }
          if (a < lo) lo = a; if (b > hi) hi = b;
        }
      }
      const v = !anyWant ? 0 : prev == null ? (lo + hi) / 2 : Math.abs(hi - prev) > Math.abs(lo - prev) ? hi : lo;
      prev = v;
      const col = !anyWant ? LUT.mid : rgbOf(agree ? LUT.agree : LUT.m, idxDiv(v)), o = (py * nt + px) * 4;
      im.data[o] = col[0]; im.data[o + 1] = col[1]; im.data[o + 2] = col[2]; im.data[o + 3] = 255;
    }
  }
  x.putImageData(im, 0, 0);
  return c;
}
function stRows(d) {
  const an = d.an, e = d.e;
  let g = [...Array(d.nG).keys()];
  if (an && !S.stAll) g = g.filter(i => isErased(an[i]));
  const tr = i => an ? an[i].track : 0;
  return g.sort((a, b) => tr(a) - tr(b) || e.grains.x[a] - e.grains.x[b]);
}
function drawSt() {
  const d = cur(), sec = $("st-panel");
  sec.hidden = !(d.g && d.nF > 1 && d.e.hamr);
  if (sec.hidden) return;
  const c = $("st"), rows = stRows(d), left = 44, top = 16, bot = 20;
  c.hidden = !rows.length;
  if (!rows.length) { $("st-meta").textContent = "no erased grains (lowest |m| never below the erase threshold): tick all grains to see every grain"; return; }   // e.g. a cap held ordered by exchange
  const rowH = Math.min(8, 520 / rows.length), H = top + bot + rowH * rows.length;
  const { ctx, w, h } = fit(c, H), pw = w - left - 4;
  const key = `${S.stage}|${cur().comp}|${S.stAll}|${S.colour}|${rows.length}|${document.documentElement.dataset.theme || ""}`;
  if ((!_st || _st.key !== key) && !(_st = _stCache.get(key))) {
    const A = d.g, agree = S.colour === "agree";   // whole series here (no overview): read it directly, as gmz does
    const img = d.ov || d.nF > ST_MAX_FRAMES || d.nF * rows.length > ST_MAX_PIXELS ? stResampled(d, rows, pw, rowH * rows.length) : pixImage(d.nF, rows.length, i => { const f = i % d.nF, r = rows.length - 1 - Math.floor(i / d.nF), g = rows[r];
      const o = (f * d.nG + g) * 4, mz = A[o + 2] / d.gs * A[o + 3] / d.gs;
      if (agree) { const wv = wantOf(d, g); return wv ? rgbOf(LUT.agree, idxDiv(mz * wv)) : LUT.mid; }
      return rgbOf(LUT.m, idxDiv(mz)); });
    _st = { key, img };
    _stCache.set(key, _st);
  }
  const t1 = d.steps[d.nF - 1], t0 = d.steps[0], tx = s => left + (s - t0) / (t1 - t0) * pw, ry = r => top + (r + .5) * rowH;
  const bkey = `${_st.key}|${w}|${h}|${dpr()}`;
  if (_st.bkey !== bkey) {   // everything but the time cursor and the selection, drawn once: redraws (hover) reuse it
    const bg = off(c.width, c.height), ctx = bg.getContext("2d");
    ctx.setTransform(dpr(), 0, 0, dpr(), 0, 0);
    ctx.drawImage(_st.img, left, top, pw, rowH * rows.length);
    if (d.model) {
      const p = d.model.p;
      for (let t = 0; t < p.n_tracks; t++) for (let b = 0; b < p.bits_per_track; b++) {   // bit windows along the top
        const s0 = p.eq + d.model.slotOf(t) * p.nt + leadSteps(p) + b * p.nb, want = Math.sign(p.sequence[t * p.bits_per_track + b] * p.field_uz);
        ctx.fillStyle = css(want > 0 ? "--up" : want < 0 ? "--down" : "--rule"); ctx.fillRect(tx(s0) + .5, 4, tx(s0 + p.nb) - tx(s0) - 1, 6);
      }
      ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1.1; ctx.setLineDash([4, 3]); ctx.beginPath();   // laser over each grain
      rows.forEach((g, r) => { const s = d.model.passStep(d.e.grains.x[g], d.an ? d.an[g].track : 0); r ? ctx.lineTo(tx(s), ry(r)) : ctx.moveTo(tx(s), ry(r)); });
      ctx.stroke(); ctx.setLineDash([]);
      if (d.an) {   // decision moments
        ctx.fillStyle = css("--ink");
        rows.forEach((g, r) => { const a = d.an[g]; if (a.decision_step != null) ctx.fillRect(tx(a.decision_step) - 1, ry(r) - rowH / 2, 2, Math.max(rowH, 1.5)); });
      }
    }
    if (d.an && d.model && d.model.p.n_tracks > 1) {   // track separators and names
      ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1.5; ctx.fillStyle = css("--ink"); ctx.font = `600 10.5px ${css("--font")}`; ctx.textAlign = "left";
      rows.forEach((g, r) => { if (r && d.an[g].track !== d.an[rows[r - 1]].track) { ctx.beginPath(); ctx.moveTo(left - 40, top + r * rowH); ctx.lineTo(left + pw, top + r * rowH); ctx.stroke(); } });
      for (let t = 0; t < d.model.p.n_tracks; t++) { const r = rows.findIndex(g => d.an[g].track === t); if (r >= 0) ctx.fillText(`track ${t + 1}`, left + 4, top + r * rowH + 11); }
    }
    ctx.fillStyle = css("--muted"); ctx.font = `500 10.5px ${css("--font")}`; ctx.textAlign = "right";
    const every = Math.ceil(14 / rowH);
    rows.forEach((g, r) => { if (r % every === 0) ctx.fillText(fmt(d.e.grains.x[g], 0), left - 5, ry(r) + 3.5); });
    ctx.textAlign = "center";
    const tEnd = d.time[d.nF - 1], nice = [1, 2, 5].flatMap(m => [1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7].map(e => m * e)).sort((a, b) => a - b);
    const dtick = nice.find(v => v / tEnd * pw >= 80) || tEnd;          // labels at least 80 px apart
    for (let t = 0; t <= tEnd + 1e-15; t += dtick) ctx.fillText(timeText(d, t), Math.min(w - 20, tx(Math.round(t / d.e.dt))), h - 5);
    REC.st = { rows: [...rows], pass: d.model ? rows.map(g => d.model.passStep(d.e.grains.x[g], d.an ? d.an[g].track : 0)) : null,
               dec: d.an ? rows.map(g => d.an[g].decision_step ?? null) : null };
    $("st-meta").innerHTML = `<span>${rows.length} grains${S.stAll ? "" : " (erased)"}, sorted by x (nm)</span><span>dashed: laser centre passes</span><span>tick: decision</span>`;
    _st.bg = bg; _st.bkey = bkey;
  }
  ctx.clearRect(0, 0, w, h);
  ctx.drawImage(_st.bg, 0, 0, w, h);
  const rs = rows.indexOf(S.sel);
  if (rs >= 0) { ctx.strokeStyle = css("--ink"); ctx.lineWidth = 1.5; ctx.strokeRect(left - .5, ry(rs) - rowH / 2 - 1, pw + 1, rowH + 2); }
  const xc = tx(d.steps[S.f]); ctx.fillStyle = css("--ink"); ctx.fillRect(xc - .75, top - 3, 1.5, rowH * rows.length + 6);
  c._map = { rows, left, top, rowH, pw, t0, t1 };
}
function stPick(ev) {
  const c = $("st"), m = c._map, r = c.getBoundingClientRect(), x = ev.clientX - r.left, y = ev.clientY - r.top;
  const row = Math.floor((y - m.top) / m.rowH), s = m.t0 + (x - m.left) / m.pw * (m.t1 - m.t0);
  return { g: row >= 0 && row < m.rows.length ? m.rows[row] : -1, f: frameAt(cur(), s) };
}

// ------------------------------------------------------------------------------------------------ inspector
function drawInspector() {
  const d = cur(), e = d.e, el = $("inspector"), g = S.hov >= 0 ? S.hov : S.sel;
  if (g < 0) { el.innerHTML = `<h2>${stageTitle(S.stage)}</h2>` + kv(stageFacts(S.stage)) + fieldSummary(d) + materialKey(d) + (d.model ? legendHtml() : ""); return; }
  const a = d.an && d.an[g];
  let chip = "";
  if (a) chip = !isErased(a) ? `<span class="chip none">${CAT[a.category]}</span>` : a.category === "undecided" ? `<span class="chip none">undecided</span>`
    : !a.intended ? `<span class="chip none">outside bits</span>` : a.correct ? `<span class="chip ok">✓ intended</span>` : `<span class="chip bad">✗ wrong</span>`;
  const rows = [["x, y", `${fmt(e.grains.x[g])}, ${fmt(e.grains.y[g])} nm`],
    ["magnetic atoms", (e.grains.magnetic_atoms || e.grains.atoms)[g].toLocaleString()]];
  if (d.g) rows.push([mk("m<sub>z</sub>", "r"), fmt(gmz(d, S.f, g), 3)], [mk("|m|", "r"), fmt(gml(d, S.f, g), 3)]);
  if (a) {
    if (a.intended) rows.push([mk("intended", "i"), `${a.intended > 0 ? "↑ +z" : "↓ −z"}, bit ${a.bit + 1}`], [mk("freeze lag", "i"), lagText(e).slice(4)]);
    rows.push([mk("final m<sub>z</sub>", "r"), fmt(a.final, 3)]);
    if (a.decision_step != null) rows.push([mk("decided", "i"), timeText(d, a.decision_step * e.dt)], [mk("T then", "c"), U.temp(a.T_dec)],
      [mk("head B<sub>z</sub> then", "c"), `${U.headSigned(a.B_dec * e.hamr.field_uz)} (${CAT[a.category]})`],
      a.Bz_dec != null && [mk("B<sub>z</sub> at grain then", "c"), `${U.headSigned(a.Bz_dec)}${a.Bz_dec === 0 && a.B_dec !== 0 ? " (outside the field box)" : ""}`],
      [mk("behind laser", "c"), `${fmt(a.lag_dec)} nm`], [mk("off track centre", "c"), `${fmt(a.dy)} nm`]);
    rows.push([mk("peak T", "c"), U.temp(a.peakT)], [mk("lowest |m|", "r"), fmt(a.minM, 3)]);
  }
  el.innerHTML = `<h2>Grain ${e.grains.id[g]} ${chip}</h2>` + kv(rows) + grainComponents(d, g) +
    (d.g && d.nF > 1 ? `<svg id="story" role="img" aria-label="Grain history"></svg>` + (d.model ? `<label class="toggle"><input type="checkbox" id="story-all" ${S.storyAll ? "checked" : ""}> whole run</label>` : "") : "");
  if (d.g && d.nF > 1) drawStory(d, g, a);
  const cb = $("story-all"); if (cb) cb.onchange = () => { S.storyAll = cb.checked; redraw(); };
}
// one row per component of grain g: its atoms, m_z now, lowest |m|, laser T at its decision, outcome (its own analysis)
function grainComponents(d, g) {
  const W = shownWrite(d) || d, e = W.e, C = comps(e), CA = e.grains.component_atoms;
  if (C.length < 2 || !CA) return "";
  const f = W === d ? S.f : writtenFrame(d);
  const rows = C.map((c, k) => {
    const P = W.parts.find(p => p.key === k), ser = P && P.series, V = ser && Object.assign(Object.create(W), { ov: null, ovB: 0 }, ser);
    const a = P && P.own ? partRows(W, P)[g] : null, here = CA[k][g];
    return `<tr${W.comp === k ? ' class="on"' : ""}><td>${c.name}</td><td class="num">${here.toLocaleString()}</td>
      <td class="num">${here && V ? fmt(gmz(V, f, g), 3) : "–"}</td><td class="num">${a ? fmt(a.minM, 3) : "–"}</td>
      <td class="num">${a && a.T_dec != null ? U.temp(a.T_dec) : "–"}</td><td>${a && here ? outcome(a) : "–"}</td></tr>`;
  }).join("");
  return `<table class="mini comps"><tr><th>component</th><th>atoms</th><th>${mk("m<sub>z</sub>", "r")}</th><th>${mk("lowest |m|", "r")}</th><th>${mk("T decided", "c")}</th><th>${mk("outcome", "i")}</th></tr>${rows}</table>`;
}
// the analysis rows of part P scored at the lag in use (the recording layer's: the bits are the same for every component)
function partRows(d, P) {
  const lag = lagOf(d.e).lag;
  if (!P._sc || P._sc.lag !== lag) P._sc = { lag, rows: scoreGrains(P.an0, d.e, lag) };
  return P._sc.rows;
}
const stageTitle = st => S.M.byId[st].title;
const freezingKind = e => freezingOf(e).given ? "given on the command line" : "inferred";
// bits VAMPIRE reports ("Bits to be written") and the ones its loop wrote, with where the written count comes from
function bitsText(p, short) {
  const rep = p.bits_per_track * p.n_tracks, w = (p.written ?? p.bits_per_track) * p.n_tracks;
  if (short) return !p.written_source ? `${rep} reported` : w === rep ? `${rep}` : `${w} of ${rep} reported`;
  if (!p.written_source) return `${rep} reported (bits written not recorded by this bundle's hamrvis)`;
  const src = p.written_source === "log" ? "counted in the log" : "from VAMPIRE's bit loop, the log has no whole track";
  return w === rep && p.written_source === "log" ? `${rep} (${src})` : `${w} written of ${rep} reported (${src})`;
}
// the recording densities and data rate of a write's bit length, track pitch and head speed (industry units only)
const recordingFacts = p => [
  [`<span title="bits per inch along the track, in thousands; with one flux change per bit cell this is also kFCI">linear density</span>`, `${fmt(U.kbpi(p.BL), 0)} kBPI`],
  [`<span title="tracks per inch across the film, in thousands">track density</span>`, `${fmt(U.ktpi(p.TW), 0)} kTPI`],
  [`<span title="bits per square inch, in units of 10^12: linear density times track density">areal density</span>`, `${fmt(U.areal(p.BL, p.TW), 2)} Tb/in²`],
  [`<span title="bits written per second: head speed over bit length">data rate</span>`, `${fmt(U.rate(p.v, p.BL), 2)} Gb/s`]];
function stageFacts(st) {
  const d = D[st], e = d.e;
  if (e.hamr && e.analysis) {
    const an = d.an, erased = an.filter(erasedInBit), ok = erased.filter(a => a.correct).length;
    let now = 0; an.forEach((a, g) => { if (erasedInBit(a) && okAt(d, S.f, a, g)) now++; });
    return [[mk("grains correct now", "i"), `${now} / ${erased.length} (${fmt(100 * now / erased.length, 0)} %)`],
      [mk("grains correct at end", "i"), `${ok} / ${erased.length} (${fmt(100 * ok / erased.length, 0)} %)`],
      ...(() => { const cs = cellParts(d).filter(c => c.want && c.parts.length); if (!cs.length) return [];
        const n = f => cs.filter(c => bitOk(d, c, f)).length;
        return [[mk("bits correct now", "i"), `${n(S.f)} / ${cs.length}`], [mk("bits correct at end", "i"), `${n(d.nF - 1)} / ${cs.length}`]]; })(),
      [mk("freeze lag", "i"), `${fmt(lagOf(e).lag, 2)} nm`], [mk("freezing T", "i"), U.temp(freezingOf(e).T)],
      ["head field", U.head(e.hamr.Hpeak)], ["head speed", `${fmt(e.hamr.v, 0)} m/s`],
      ["bits written", bitsText(e.hamr, true)], ["bit length", `${fmt(e.hamr.BL)} nm`], ["track pitch", `${fmt(e.hamr.TW)} nm`],
      ...(IND() ? recordingFacts(e.hamr) : []), ["laser T", U.tempRange(e.hamr.Tmin, e.hamr.Tmax)]];
  }
  if (e.type === "monte-carlo") return [["integrator", e.input["sim:integrator"]], ["temperature", e.input["sim:temperature"] ? U.tempInput(e.input["sim:temperature"]) : "–"],
    ["steps", d.nF > 1 ? Math.round(d.time[d.nF - 1] / e.dt).toLocaleString() : "–"], ["grains", d.nG]];
  const bits = d.g && cellGeom(d) ? cellParts(d).filter(c => c.want && c.parts.length) : [];
  const generic = e.type !== "dipole-read" && e.type !== "hamr";   // a kind of run with no specific views yet
  return [generic && ["program", e.input["sim:program"] || "–"], generic && ["integrator", e.input["sim:integrator"] || "–"],
    generic && ["temperature", e.input["sim:temperature"] ? U.tempInput(e.input["sim:temperature"]) : "–"], generic && d.nF > 1 && ["steps", Math.round(d.time[d.nF - 1] / e.dt).toLocaleString()],
    generic && ["grains", d.nG], e.ref && !e.v1 && ["written by", S.M.byId[e.ref].title], e.state && ["film read", stateText(e)],
    bits.length && [mk("bits correct", "i"), `${bits.filter(c => bitOk(d, c, d.nF - 1)).length} / ${bits.length}`],
    (e.dipole || !generic) && ["dipole solver", e.input["dipole:solver"] || "–"], e.dipole && ["cells", `${e.dipole.nx - 1} × ${e.dipole.ny - 1} × ${e.dipole.nz - 1}`],
    e.dipole && ["cell size", e.dipole.cell_nm_xyz ? `${e.dipole.cell_nm_xyz.join(" x ")} nm` : `${e.dipole.cell_nm} nm`]];
}
// per track of a read-back, at its centre: separation of the two field levels over their noise, bits written wrong, bits
// where the field disagrees with what was written
function fieldSummary(d) {
  const C = cellGeom(d); if (!d.e.dipole || !C) return "";
  const p = C.p, rows = [];
  for (let t = 0; t < p.n_tracks; t++) {
    const r = fieldBits(d, t, p.TW * (t + .5) + p.pad);
    if (r && !r.unwritten) rows.push(`<tr><td>${t + 1}</td><td>${r.sep != null ? fmt(r.sep, 1) : "–"}</td><td>${r.writeErr}</td><td>${r.fieldErr}</td><td>${r.bits.length}</td></tr>`);
  }
  return rows.length ? `<h3>Bits read</h3><table class="mini"><tr><th>track</th><th>separation / noise</th><th>written ≠ intended</th><th>field ≠ written</th><th>bits</th></tr>${rows.join("")}</table>` : "";
}
// the components and their colours (Colour by Material, the timeline's component curves), the lowest first
// shown while something on screen uses them: Colour by Material, or the timeline's component curves
function materialKey(d) {
  const C = comps(d.e), curves = componentCurves(d, d.cols ? d.cols.length : 1).length > 0, mat = S.colour === "material" && d.volMat;
  if (C.length < 2 || !(curves || mat)) return "";
  const where = [mat && "One layer and the x–z section", curves && "the M<sub>z</sub> curves of the time bar"].filter(Boolean).join("; ");
  return `<div class="legend-mini"><b>components</b> (${where})${C.map((c, k) => `<span><i style="background:${MAT_COLOURS[k % MAT_COLOURS.length]}"></i>${c.name}${k === 0 ? " (recording layer)" : ""}${c.materials && c.materials.join("") !== c.name ? ` · ${c.materials.join(", ")}` : ""}</span>`).join("")}</div>`;
}
function legendHtml() {
  const d = cur(), iso = isotherms(d).sort((a, b) => b.T - a.T).map(({ T, w, dash }) =>
    `<span><svg width="30" height="10" aria-hidden="true"><line x1="1" y1="5" x2="29" y2="5" stroke="currentColor" stroke-width="${w}" stroke-dasharray="${dash.join(" ")}"/></svg>${U.temp(T)}${T === freezingOf(d.e).T ? " (freezing T)" : ""}</span>`).join("");
  return `<div class="legend-mini"><b>laser isotherms</b>${iso}<span><i class="box"></i>head-field box: red ↑, blue ↓, dashed 0 ${U.headUnit()}</span></div>`;
}

// values of one grain at frames f0, f0 + step, ... up to f1, one short byte range per frame
const _samples = new Map();
function grainSamples(d, g, f0, f1, step) {
  const key = `${d.st}|${d.comp}|${g}|${f0}|${f1}|${step}`;
  if (_samples.has(key)) return _samples.get(key);
  if (_samples.size > 64) _samples.delete(_samples.keys().next().value);
  const G = d.g, sz = G.T.BYTES_PER_ELEMENT, res = { ready: false, mz: new Map(), ml: new Map() }, jobs = [];
  for (let f = f0; f <= f1; f += step) jobs.push(getRange(G.path, (f * d.nG + g) * 4 * sz, 4 * sz).then(b => {
    const v = new G.T(b); res.ml.set(f, v[3] / d.gs); res.mz.set(f, v[2] / d.gs * v[3] / d.gs); }));
  _samples.set(key, res);
  Promise.all(jobs).then(() => { res.ready = true; redraw(); }).catch(err => { d.err = `grain series: ${err.message}`; _samples.delete(key); redraw(); });
  return res;
}
function drawStory(d, g, a) {
  const svg = $("story"), w = svg.clientWidth || 288, H = 290, NS = "http://www.w3.org/2000/svg";
  svg.setAttribute("viewBox", `0 0 ${w} ${H}`);
  const el = (tag, at) => { const n = document.createElementNS(NS, tag); for (const k in at) n.setAttribute(k, at[k]); svg.appendChild(n); return n; };
  let f0 = 0, f1 = d.nF - 1;
  const m = d.model, gx = d.e.grains.x[g], gy = d.e.grains.y[g];
  if (m && !S.storyAll) {                     // window around the grain's hottest moment
    let best = 0, bf = 0;
    for (let f = 0; f < d.nF; f += 2) { const T = m.T(gx, gy, d.steps[f]); if (T > best) { best = T; bf = f; } }
    const half = Math.round(3 * m.p.sigma_x / m.p.v * 1e-9 / (d.time[1] - d.time[0] || 1e-12));
    f0 = Math.max(0, bf - half); f1 = Math.min(d.nF - 1, bf + 2 * half);
  }
  // long series: only the values of this grain at the plotted frames are read from the file
  const pst = Math.max(1, Math.floor((f1 - f0) / 300));
  const sampled = d.ov ? grainSamples(d, g, f0, f1, pst) : null;
  const vmz = sampled ? f => sampled.mz.get(f) : f => gmz(d, f, g), vml = sampled ? f => sampled.ml.get(f) : f => gml(d, f, g);
  const panels = [];
  if (m) panels.push({ key: "T", name: `T (${U.tempUnit()})`, lo: m.p.Tmin, hi: m.p.Tmax, v: f => m.T(gx, gy, d.steps[f]), col: css("--ink"), ref: freezingOf(d.e).T });
  panels.push({ key: "m", name: "|m|", lo: 0, hi: 1, v: vml, col: css("--muted"), series: true });
  panels.push({ key: "mz", name: "m<tspan baseline-shift='sub' font-size='9'>z</tspan>", lo: -1, hi: 1, v: vmz, col: css("--up"), ref: 0, series: true });
  if (m) panels.push({ key: "Bz", name: `B<tspan baseline-shift='sub' font-size='9'>z</tspan> (${U.headUnit()})`, lo: -m.p.Hpeak, hi: m.p.Hpeak, v: f => { const hd = m.head(d.steps[f]); return m.inBox(gx, gy, hd) ? m.field(d.steps[f]) * m.p.field_uz : 0; }, col: css("--down"), ref: 0 });
  const fs = []; for (let f = f0; f <= f1; f += pst) fs.push(f);
  REC.story = { g, f0, f1, pst, ready: !(d.ov && !sampled.ready), panels: panels.map(P => ({ key: P.key, pts: fs.map(f => [f, P.v(f)]) })) };
  const L = 6, R = 6, top = 4, gap = 8, bot = 16, ph = (H - top - bot - gap * (panels.length - 1)) / panels.length;
  const tx = f => L + (f - f0) / Math.max(1, f1 - f0) * (w - L - R);
  panels.forEach((P, i) => {
    const y0 = top + i * (ph + gap), yv = v => y0 + ph - (v - P.lo) / (P.hi - P.lo) * ph;
    el("rect", { x: L, y: y0, width: w - L - R, height: ph, fill: "none", stroke: css("--rule") });
    if (P.ref != null) el("line", { x1: L, x2: w - R, y1: yv(P.ref), y2: yv(P.ref), stroke: css("--muted"), "stroke-dasharray": "3 3" });
    let dd = "";
    if (!(P.series && d.ov && !sampled.ready)) for (let f = f0; f <= f1; f += pst) dd += (f === f0 ? "M" : "L") + tx(f).toFixed(1) + " " + yv(P.v(f)).toFixed(1);
    el("path", { d: dd, fill: "none", stroke: P.col, "stroke-width": 1.5 });
    const t = el("text", { x: L + 5, y: y0 + 12, fill: css("--muted"), "font-size": 11, "font-family": css("--font") }); t.innerHTML = P.name;
  });
  const df = a && a.decision_step != null ? frameAt(d, a.decision_step) : null;
  if (df != null && df >= f0 && df <= f1) el("line", { x1: tx(df), x2: tx(df), y1: top, y2: H - bot, stroke: css("--ok"), "stroke-width": 1.2 });
  if (S.f >= f0 && S.f <= f1) el("line", { x1: tx(S.f), x2: tx(S.f), y1: top, y2: H - bot, stroke: css("--ink"), "stroke-width": 1 });
  for (const f of [f0, f1]) {
    const t = el("text", { x: tx(f), y: H - 3, fill: css("--muted"), "font-size": 11, "font-family": css("--font"), "text-anchor": f === f0 ? "start" : "end" });
    t.textContent = timeText(d, d.time[f]);
  }
  svg.onclick = ev => { const r = svg.getBoundingClientRect(); seek(Math.round(f0 + (ev.clientX - r.left - L) / (r.width - L - R) * (f1 - f0))); };
}

// ------------------------------------------------------------------------------------------------ sections
function drawAnalysis() {
  const sec = $("analysis"), d = cur(), e = d.e;
  if (!e.analysis) { sec.hidden = true; return; }
  sec.hidden = false;
  const an = d.an, sc = scoreOf(an), L = lagOf(e), p = e.hamr;
  const cats = {}; an.forEach(a => { const k = a.category; cats[k] = cats[k] || { n: 0, ok: 0 }; cats[k].n++; if (a.correct) cats[k].ok++; });
  const th = e.analysis.thresholds, F = compFreezing(e), given = F.given;
  const opt = (m, label, extra = "") => `<label><input type="radio" name="lag" value="${m}" ${S.lag.mode === m ? "checked" : ""}> ${label}</label>${extra}`;
  const sub = x => `<sub>${x}</sub>`;
  const P = d.part, many = comps(e).length > 1;
  sec.innerHTML = `<h2>Write analysis${many && P ? `: ${P.own ? P.label : `${comps(e)[0].name} (the recording layer; ${P.label} has no analysis of its own)`}` : ""}</h2>
    ${older(S.M.hamrvis_version) ? `<p class="warn">This bundle was reduced with hamrvis ${S.M.hamrvis_version || "older than 0.9"}, before the current analysis model (${ANALYSIS_MODEL}):
      its grain outcomes and freezing temperature may differ from what this version computes. Reduce the run again for current numbers.</p>` : ""}
    <div class="stats">
      <div class="stat"><b>${sc.ok} / ${sc.n} (${fmt(100 * sc.ok / sc.n, 0)} %)</b><span>${mk("erased grains written as intended", "i")}${sc.out ? ` · ${sc.out} outside the bits not counted` : ""}</span></div>
      <div class="stat"><b>${U.temp(F.T)}</b><span>${mk(given ? "freezing T (given)" : F.name ? `freezing T of ${F.name}` : "freezing T", "i")}</span></div>
      <div class="stat"><b>${fmt(inferredLag(e), 2)} nm</b><span>${mk(F.name ? `freeze lag (${comps(e)[0].name}'s: it sets the bits)` : "freeze lag", "i")}</span></div>
      <div class="stat"><b>${U.head(p.Hpeak)}</b><span>${mk("head field", "c")}</span></div>
    </div>
    <div class="lagctl" role="radiogroup" aria-label="Freeze lag">
      <b>Freeze lag</b>
      ${opt("inferred", `${given ? "from the given freezing T" : "inferred"} (${fmt(inferredLag(e), 2)} nm)`)}
      ${opt("none", "none (0 nm)")}
      ${opt("custom", "custom", ` <input type="number" id="lag-custom" step="0.1" value="${S.lag.custom}" aria-label="custom lag (nm)"> nm`)}
      ${opt("centres", "from bit centres", ` <input type="text" id="lag-centres" value="${S.lag.centres}" placeholder="x of bit 1, 2, … (nm)" aria-label="bit centre positions (nm)">`)}
      <span class="lagnow">in use: ${fmt(L.lag, 2)} nm</span>
    </div>
    <div class="figs">
      <div class="fig wide"><h3>Decision positions</h3><svg id="scatter" role="img" aria-label="Decision positions"></svg>
        <div class="figkey"><span><i style="background:var(--ok)"></i>✓</span><span><i style="background:var(--bad)"></i>✗</span><span><i class="line"></i>${U.temp(F.T)} isotherm (freezing T)</span></div></div>
      <div class="fig"><h3>Score against lag</h3><svg id="lagscan" role="img" aria-label="Erased grains matching their intended bit against the freeze lag"></svg>
        <div class="figkey"><span><i class="line solid"></i>lag in use</span><span><i class="line"></i>${given ? "from the given freezing T" : "inferred"}</span></div></div>
      <div class="fig"><h3>Outcome by head field at decision</h3><div class="tablewrap"><table>
        <thead><tr><th>Head field</th><th class="num">Grains</th><th class="num">✓</th></tr></thead><tbody>
        ${Object.entries(cats).map(([k, v]) => `<tr><td>${CAT[k]}</td><td class="num">${v.n}</td><td class="num">${k === "unheated" || k === "undecided" || k === "empty" ? "–" : v.ok}</td></tr>`).join("")}
        </tbody></table></div></div>
    </div>
    ${componentTable(e)}
    <details class="how"><summary>How these are worked out</summary><ul>
      <li><b>Bit cells</b>: bit b of a track covers ${p.lead ? `${fmt(p.lead)} nm + ` : ""}b·BL − lag ≤ x &lt; ${p.lead ? `${fmt(p.lead)} nm + ` : ""}(b + 1)·BL − lag${p.lead ? " (hamr:lead-in-length before the first bit)" : ""}.</li>
      <li><b>Freeze lag</b>: the distance behind the laser centre at which the track centre cools to the freezing temperature,
        <div class="formula">lag = σ${sub("x")} √( 2 ln[ (T${sub("max")} − T${sub("min")}) / (T${sub("f")} − T${sub("min")}) ] )</div></li>
      <li><b>Freezing T</b> (T${sub("f")}): ${given ? "given on the command line when the run was reduced."
        : `the median laser temperature at the grain centre when the erased grains are decided${F.n != null ? ` (${F.n} grains)` : ""}`}; the temperature at which a grain's direction is set under this head (speed, laser profile), not the Curie temperature T${sub("C")} of the material.</li>
      <li><b>Decided</b>: the frame after m${sub("z")}|m| was last below ${th.decision} in its final direction. <b>Erased</b>: |m| fell below ${th.heated} and the grain lost its direction, so the laser erased its previous state.
        <b>Undecided</b>: |final m${sub("z")}| &lt; ${th.settled}. <b>Reversal</b>: |B| &lt; ${th.full_field} B${sub("peak")}.</li>
      <li><b>Head field</b> is the field at the head at the decision moment, so a grain decided outside the field box counts by it too.</li>
      ${many ? `<li><b>Components</b>: the magnetic materials of the same heights (and core–shell size) form one component; each has its own grain series
        (grain:material-magnetisation) and is analysed as above with its own freezing T and lag. VAMPIRE's laser has no z dependence, so every component of a grain
        sees the same temperature: their differences come from the materials. <b>Order lost</b>: the laser temperature at the grain centre on the first frame with |m| below ${th.heated}.
        <b>Parallel</b>: a component's final m${sub("z")} has the sign of its grain's recording layer (both settled). <b>Delay</b>: how long after the recording layer it was decided.</li>` : ""}
    </ul></details>
`;
  sec.querySelectorAll('input[name="lag"]').forEach(r => r.onchange = () => { S.lag.mode = r.value; applyLag(); });
  $("lag-custom").onchange = ev => { S.lag.custom = +ev.target.value || 0; S.lag.mode = "custom"; applyLag(); };
  $("lag-centres").onchange = ev => { S.lag.centres = ev.target.value; S.lag.mode = "centres"; applyLag(); };
  drawLagScan(d, L.lag);
  drawScatter(d, an);
}
// each component's numbers (scored at the recording layer's lag; its own lag for information), and how the others follow the recording layer
function componentTable(e) {
  const C = comps(e).filter(c => c.summary);
  if (C.length < 2) return "";
  const n = c => Object.entries(c.summary.categories).reduce((s, [k, v]) => s + (k === "unheated" || k === "empty" ? 0 : v), 0);
  const rows = C.map(c => { const s = c.summary;
    return `<tr><td>${c.name}</td><td class="num">${n(c)}</td><td class="num">${U.temp(s.freezing.T)}</td><td class="num">${fmt(s.freeze_lag_nm, 2)} nm</td>
      <td class="num">${U.temp(s.T_lost_median)}</td><td class="num">${fmt(s.minM_median, 3)}</td>
      <td class="num">${s.parallel ? `${s.parallel.n} / ${s.parallel.of}` : "–"}</td><td class="num">${s.delay_ps_median != null ? `${fmt(s.delay_ps_median, 2)} ps (${fmt(s.delay_nm_median, 2)} nm)` : "–"}</td>
      <td class="num">${s.written ? `${s.correct} / ${s.written}` : "–"}</td></tr>`; }).join("");
  const follow = C.slice(1).filter(c => c.summary.parallel && c.summary.parallel.of).map(c => { const s = c.summary;
    return `${c.name} ends parallel to the recording layer in ${s.parallel.n} of ${s.parallel.of} grains` +
      (s.delay_ps_median != null ? ` and is decided a median ${fmt(Math.abs(s.delay_ps_median), 2)} ps ${s.delay_ps_median < 0 ? "before" : "after"} it` +
        (s.delay_n != null ? ` (${s.delay_n} grain${s.delay_n === 1 ? "" : "s"} where both are decided)` : "") : ""); });
  return `<div class="fig"><h3>Components</h3><div class="tablewrap"><table>
    <thead><tr><th>Component</th><th class="num">${mk("Erased grains", "i")}</th><th class="num">${mk("Freezing T", "i")}</th><th class="num"><span title="the lag this component's own freezing T would give; every component is scored at the recording layer's">${mk("Own lag", "i")}</span></th>
      <th class="num">${mk("Order lost at", "i")}</th><th class="num">${mk("Lowest |m|", "r")}</th><th class="num">${mk("Parallel", "i")}</th><th class="num">${mk("Delay", "i")}</th><th class="num">${mk("✓", "i")}</th></tr></thead>
    <tbody>${rows}</tbody></table></div>
    <p class="note">Medians over the component's grains; ✓: erased grains written as intended, at the recording layer's lag (the bits are the same for every component). ${follow.join("; ")}${follow.length ? "." : ""}</p></div>`;
}
// share of erased grains matching their bit at each lag from 0 to 3 bits (or twice the inferred lag)
function drawLagScan(d, now) {
  const svg = $("lagscan"), w = svg.clientWidth || 480, h = 280, NS = "http://www.w3.org/2000/svg", e = d.e, inf = e.freeze_lag_nm || 0;
  svg.setAttribute("viewBox", `0 0 ${w} ${h}`); svg.style.height = h + "px";
  const el = (tag, at, txt) => { const n = document.createElementNS(NS, tag); for (const k in at) n.setAttribute(k, at[k]); if (txt != null) n.textContent = txt; svg.appendChild(n); return n; };
  const xmax = Math.max(3 * e.hamr.BL, 2 * inf, now * 1.2, 1), N = 150;
  const pts = Array.from({ length: N + 1 }, (_, i) => { const l = i / N * xmax, s = scoreOf(scoreGrains(d.part.an0, e, l)); return [l, s.n ? s.ok / s.n : 0, s]; });
  REC.lagscan = pts.map(([l, , s]) => [l, s.ok, s.n, s.out]);
  const L = 44, R = 12, T = 10, B = 32, sx = v => L + v / xmax * (w - L - R), sy = v => T + (1 - v) * (h - T - B);
  const dx = [1, 2, 5, 10, 20, 50, 100].find(v => xmax / v <= 8) || 100;
  for (let v = 0; v <= xmax + 1e-9; v += dx) { el("line", { x1: sx(v), x2: sx(v), y1: T, y2: h - B, stroke: css("--rule") }); el("text", { x: sx(v), y: h - B + 14, "text-anchor": "middle", fill: css("--muted"), "font-size": 11 }, v); }
  for (let v = 0; v <= 1; v += .25) { el("line", { x1: L, x2: w - R, y1: sy(v), y2: sy(v), stroke: css("--rule") }); el("text", { x: L - 6, y: sy(v) + 4, "text-anchor": "end", fill: css("--muted"), "font-size": 11 }, `${v * 100}`); }
  el("text", { x: (L + w - R) / 2, y: h - 4, "text-anchor": "middle", fill: css("--muted"), "font-size": 11.5 }, "freeze lag (nm)");
  el("text", { x: 12, y: (T + h - B) / 2, "text-anchor": "middle", fill: css("--muted"), "font-size": 11.5, transform: `rotate(-90 12 ${(T + h - B) / 2})` }, "matching their bit (%)");
  el("path", { d: pts.map(([l, v], i) => (i ? "L" : "M") + sx(l).toFixed(1) + " " + sy(v).toFixed(1)).join(""), fill: "none", stroke: css("--ink"), "stroke-width": 1.6 });
  el("line", { x1: sx(inf), x2: sx(inf), y1: T, y2: h - B, stroke: css("--muted"), "stroke-width": 1.2, "stroke-dasharray": "4 3" });
  el("line", { x1: sx(now), x2: sx(now), y1: T, y2: h - B, stroke: css("--ink"), "stroke-width": 1.6 });
  const s = scoreOf(d.an);
  el("circle", { cx: sx(now), cy: sy(s.n ? s.ok / s.n : 0), r: 4, fill: css("--ink") });
  svg.onmousemove = ev => { const r = svg.getBoundingClientRect(), l = Math.max(0, Math.min(xmax, ((ev.clientX - r.left) / r.width * w - L) / (w - L - R) * xmax)), q = pts[Math.round(l / xmax * N)];
    showTip(ev, kv([["lag", `${fmt(q[0], 2)} nm`], ["matching", `${q[2].ok} / ${q[2].n} (${fmt(100 * q[1], 0)} %)`], ["left out", q[2].out]])); };
  svg.onmouseleave = hideTip;
}
function drawScatter(d, an) {
  const svg = $("scatter"), w = svg.clientWidth || 960, h = 420, NS = "http://www.w3.org/2000/svg", e = d.e, p = e.hamr;
  svg.setAttribute("viewBox", `0 0 ${w} ${h}`); svg.style.height = h + "px";
  const el = (tag, at, txt) => { const n = document.createElementNS(NS, tag); for (const k in at) n.setAttribute(k, at[k]); if (txt != null) n.textContent = txt; svg.appendChild(n); return n; };
  const pts = an.filter(a => a.lag_dec != null && a.intended);
  const Tf = compFreezing(e).T, k = Tf > p.Tmin && Tf < p.Tmax ? 2 * Math.log((p.Tmax - p.Tmin) / (Tf - p.Tmin)) : -1;   // no isotherm without a freezing T
  const xmax = Math.max(5, ...pts.map(a => a.lag_dec)) * 1.1, ymax = Math.max(5, k > 0 ? p.sigma_y * Math.sqrt(k) : 0, ...pts.map(a => Math.abs(a.dy))) * 1.15;   // fit the points and the isotherm
  const L = 44, R = 12, T = 10, B = 32, sx = v => L + v / xmax * (w - L - R), sy = v => T + (1 - (v + ymax) / (2 * ymax)) * (h - T - B);
  for (let v = 0; v <= xmax; v += xmax > 30 ? 10 : 5) { el("line", { x1: sx(v), x2: sx(v), y1: T, y2: h - B, stroke: css("--rule") }); el("text", { x: sx(v), y: h - B + 14, "text-anchor": "middle", fill: css("--muted"), "font-size": 11 }, v); }
  const ty = ymax > 20 ? 10 : 5;
  for (let v = -Math.floor(ymax / ty) * ty; v <= ymax; v += ty) { el("line", { x1: L, x2: w - R, y1: sy(v), y2: sy(v), stroke: css("--rule") }); el("text", { x: L - 6, y: sy(v) + 4, "text-anchor": "end", fill: css("--muted"), "font-size": 11 }, v); }
  el("text", { x: (L + w - R) / 2, y: h - 4, "text-anchor": "middle", fill: css("--muted"), "font-size": 11.5 }, "behind laser centre (nm)");
  el("text", { x: 12, y: (T + h - B) / 2, "text-anchor": "middle", fill: css("--muted"), "font-size": 11.5, transform: `rotate(-90 12 ${(T + h - B) / 2})` }, "off track centre (nm)");
  let dd = "";
  for (let i = 0; i <= 120; i++) { const yy = -p.sigma_y * Math.sqrt(k) + i / 120 * 2 * p.sigma_y * Math.sqrt(k), r = k - yy * yy / p.sigma_y ** 2; if (!(r >= 0) || Math.abs(yy) > ymax) continue; dd += (dd ? "L" : "M") + sx(p.sigma_x * Math.sqrt(r)) + " " + sy(yy); }
  if (dd) el("path", { d: dd, fill: "none", stroke: css("--ink"), "stroke-width": 1.3, "stroke-dasharray": "5 3" });
  for (const a of pts) {
    const c = el("circle", { cx: sx(a.lag_dec), cy: sy(a.dy), r: 3.6, fill: css(a.correct ? "--ok" : "--bad"), "fill-opacity": .85, stroke: css("--lane"), "stroke-width": .8 });
    const g = an.indexOf(a);
    c.style.cursor = "pointer";
    c.addEventListener("mouseenter", ev => showTip(ev, kv([["grain", e.grains.id[g]], ["outcome", outcome(a)], ["behind laser", `${fmt(a.lag_dec)} nm`], ["off centre", `${fmt(a.dy)} nm`], ["T", U.temp(a.T_dec)]])));
    c.addEventListener("mouseleave", hideTip);
    c.addEventListener("click", () => { S.sel = g; S.ysec = e.grains.y[g]; if (a.decision_step != null) seek(frameAt(d, a.decision_step)); window.scrollTo({ top: 0, behavior: "smooth" }); });
  }
}
// what 'hamrvis verify' stored in the manifest, for run id
function verifyText(v, id) {
  if (!v || (v.runs && !v.runs.includes(id))) return "";   // optional: say nothing when it was not run
  const part = [v.runs && `runs ${v.runs.join(", ")} only`, v.every > 1 && `every ${v.every}th snapshot`].filter(Boolean).join(", ");
  return `${v.failed ? `<b>${v.failed} of ${v.checks} checks differ</b>` : `${v.checks} checks, 0 differ`}, ${v.date} with hamrvis ${v.hamrvis_version}${part ? ` (${part})` : ""}`;
}
function drawDetails() {
  const e = cur().e, sec = $("details"), ck = e.checks, ex = v => v.toExponential(1);
  const run = [["source", e.source], ["reduced", `${S.M.created} with hamrvis ${S.M.hamrvis_version || "older than 0.9"}`], ["viewer", `hamrvis ${HAMRVIS_VERSION}`]];
  if (e.segments && e.segments.length > 1) run.splice(1, 0, ["continued in", e.segments.slice(1).join(", ")]);
  if (older(S.M.hamrvis_version) && S.M.runs.some(r => r.analysis)) run.push(["warning", `reduced before the current analysis model (hamrvis ${ANALYSIS_MODEL}): reduce again for current write analysis numbers`]);
  if (e.hamr) run.push(["bits", bitsText(e.hamr)]);
  if (e.analysis) { const x0 = bitX(e.hamr, 0, lagOf(e).lag);          // where the first bit is recorded, at the lag in use
    run.push(["first bit", `recorded from x = ${fmt(x0, 2)} nm${e.hamr.lead ? ` (hamr:lead-in-length ${fmt(e.hamr.lead)} nm, lag ${fmt(lagOf(e).lag, 2)} nm)` : ""}${x0 < 0 ? ": partly off the film" : ""}`]); }
  if (e.hamr && e.hamr.track_order) run.push(["track order", `written in the order ${e.hamr.track_order.map(t => t + 1).join(", ")} (hamr:track-order; tracks numbered from y = 0)`]);
  if (comps(e).length > 1) {
    const gs = e.grain_series || {}, apart = gs.components === "apart" || gs.cap === "left out", CA = e.grains.component_atoms || [];
    comps(e).forEach((c, k) => run.push([k ? c.name : `${c.name} (recording layer)`, [c.materials && `materials ${c.materials.join(", ")}`,
      c.z_nm && `z ${fmt(c.z_nm[0], 2)}–${fmt(c.z_nm[1], 2)} nm`, c.atoms != null && `${c.atoms.toLocaleString()} magnetic atoms`,
      k === 0 ? "scored against the bits as the grains" : c.series ? "own grain series and analysis" : "atom columns only (no grain series of its own)"].filter(Boolean).join(" · ")]));
    if (e.grain_series) run.push(["grain magnetisation", apart ? "each component alone (from grain:material-magnetisation); Whole grain: their moment-weighted mean"
      : "VAMPIRE's grain:magnetisation, which holds every component of each grain (add grain:material-magnetisation for each alone)"]);
    if (e.components_from) run.push(["components", `given with ${e.components_from}`]);
    const only = CA.length ? e.grains.id.filter((_, g) => !CA[0][g] && CA.some(a => a[g])) : [];
    if (only.length) run.push(["grain IDs without a recording layer", `${only.join(", ")}: other components only (a continuous layer over the gaps, which VAMPIRE numbers as a grain); left out of the recording layer's analysis`]);
  }
  if (e.state) run.push(["film read", `${S.M.byId[e.ref].title} ${stateText(e)}: its snapshot ${e.state.snapshot} has this run's starting magnetisation`]);
  if (e.run_time) {   // wall clock against simulated time, and each job's share
    const R = e.run_time, d = D[e.id], sim = d && d.nF > 1 ? timeText(d, d.time[d.nF - 1]) : null;
    run.push(["run time", `${runTimeText(e)} of wall-clock time${sim ? ` for ${sim} simulated` : ""}` +
      (R.jobs.length > 1 ? `: ${R.jobs.map((j, k) => `job ${k + 1} ${j.seconds == null ? "unknown" : (j.how === "recorded" ? "" : "at least ") + durText(j.seconds)}`).join(", ")}` : "") +
      (R.jobs.some(j => j.how === "stamps") ? " (a job stopped before VAMPIRE recorded its run time counts from its log's first to last time stamp)" : "")]);
  }
  if (e.snapshots) run.push(["snapshots", `${e.snapshots.frames.length}${e.snapshots.skipped && e.snapshots.skipped.length ? ` (${e.snapshots.skipped.join(", ")} unreadable and left out: the reduce log says why)` : ""}`]);
  if (e.analysis) run.push(["freezing T", `${U.temp(freezingOf(e).T)} (${freezingKind(e)}${!freezingOf(e).given && freezingOf(e).n != null ? `, from ${freezingOf(e).n} grains` : ""})`], ["freeze lag", lagText(e).slice(4)]);
  for (const n of e.notes || []) run.push(["note", n]);
  if (e.grain_time_note) run.push(["note", e.grain_time_note]);

  // what hamrvis compared while reducing, each as a plain statement of what was compared and what was found
  const checks = [], vt = verifyText(S.M.verify, e.id), bad = (c, n) => c.bad ? `<b>${c.bad} of ${c[n]} differ</b>` : `all ${c[n]} agree`;
  if (vt) checks.push(["raw files (verify)", vt]);
  if (e.hamr) {
    const hc = e.head_check;
    checks.push(["head position and field", !hc ? "not checked (bundle made before hamrvis checked it)" : !hc.B_applied && !hc.positions ? "nothing to compare: no B_applied column in the output and no head positions in the log"
      : [hc.positions && `hamrvis's head model against the head positions in VAMPIRE's log: ${bad(hc.positions, "lines")} (within ${ex(Math.max(hc.positions.max_dx_nm, hc.positions.max_dy_nm))} nm)`,
         hc.B_applied && `against VAMPIRE's B_applied column: ${bad(hc.B_applied, "rows")} rows (within ${ex(hc.B_applied.max_diff)} T${hc.B_applied.left_out ? `; ${hc.B_applied.left_out} rows left out, their printed time is too coarse` : ""})`].filter(Boolean).join("; ")]);
  }
  if (ck) {
    checks.push(["column averages", `stored values within ${fmt(ck.column_rounding_max, 4)} of the exact average m of each column of atoms`]);
    const same = ck.grain_txt_same_step, early = ck.grain_txt_one_step_earlier;
    if ((same && same.n) || (early && early.n)) checks.push(["grain averages", [same && same.n && `the snapshots' grain averages match VAMPIRE's grain.txt within ${ex(same.max_diff)} (${same.n} snapshots)`,
      early && early.n && `${early.n} snapshots are one time step before their grain.txt line and differ by up to ${ex(early.max_diff)}, the motion of one step`].filter(Boolean).join("; ")]);
  }
  if (e.grain_map) { const from = e.grain_map.from_run || e.grain_map.from_stage;
    checks.push(["grain outlines", `drawn from the atom positions${from ? ` of the ${from} ${e.grain_map.from_run ? "run" : "stage"}` : ""}; ${e.grain_map.mixed_columns} columns hold atoms of two grains`]); }
  const shortVal = v => {   // a long list (e.g. hamr:bit-sequence) shortened, whole on hover
    const n = v.split(",").length;
    return v.length <= 48 ? v : `<span title="${v.replace(/"/g, "&quot;")}">${v.slice(0, 40).replace(/,[^,]*$/, "")}, … (${n} values)</span>`;
  };
  const rows = Object.entries(e.input).map(([k, v]) => `<div><span>${k}</span><span>${v === "" ? "on" : shortVal(v)}${e.input_units[k] ? " " + e.input_units[k] : ""}</span></div>`).join("");
  sec.innerHTML = `<h2>Run details</h2><div class="detail-facts">${kv(run)}${checks.length ? `<h3>Checks made when reducing</h3>${kv(checks)}` : ""}</div><div class="params">${rows}</div>`;
}

// ------------------------------------------------------------------------------------------------ tooltip
// re-run on every frame while playing: touch the DOM only when the text or the pointer changed, so the tip stays still
let _tip = { html: "", ev: null };
function showTip(ev, html) {
  const t = $("tip"); if (!html) { t.hidden = true; _tip.html = ""; return; }
  if (html === _tip.html && ev === _tip.ev && !t.hidden) return;
  if (html !== _tip.html) t.innerHTML = html;
  t.hidden = false; _tip = { html, ev };
  const r = t.getBoundingClientRect(), x = ev.clientX + 14 + r.width > innerWidth ? ev.clientX - r.width - 14 : ev.clientX + 14;
  t.style.left = x + "px"; t.style.top = Math.min(ev.clientY + 14, innerHeight - r.height - 8) + "px";
}
function hideTip() { $("tip").hidden = true; _tip.html = ""; }

// ------------------------------------------------------------------------------------------------ controls
function seek(f) { const d = cur(); S.f = Math.max(0, Math.min(d.nF - 1, f)); S.fa = S.f; redraw(); }
// "Go to track" buttons of a multi-track write (and its read-backs): put the section line, and with it the x-z section,
// the read-back waveform and the bit overlays, on that track's centre. Actions, not a state: the section line shows where
// it is
function syncTracks() {
  const C = cellGeom(), n = C ? C.p.n_tracks : 0, el = $("track-btns");
  $("track-ctl").hidden = n < 2;
  if (n < 2 || el.children.length === n) return;
  el.innerHTML = Array.from({ length: n }, (_, t) =>
    `<button data-t="${t}" title="Put the section line on track ${t + 1} (y ${fmt(C.p.TW * (t + .5) + C.p.pad)} nm)">${t + 1}</button>`).join("");
}
function goTrack(t) {
  const p = cellGeom().p, w = $("axis-top").clientWidth || 1000, V = filmScale(w, filmH(w));
  S.ysec = p.TW * (t + .5) + p.pad;
  if (V.scrolled) setY(S.ysec - (V.y1 - V.y0) / 2);               // the track in the lane
  redraw();
}
function syncControls() {
  const d = cur();
  syncTracks();
  for (const [id, v] of [["v-grains", "grains"], ["v-atoms", "atoms"], ["v-layer", "layer"]]) {
    $(id).setAttribute("aria-pressed", S.view === v);
    $(id).disabled = v === "grains" ? !d.nG && !!d.snaps : !(d.snaps && (v === "atoms" || d.e.snapshots.volume));
  }
  // the component selector: one button per part (a read-back follows the write it shows)
  const P = (shownWrite(d) || d).parts || [];
  $("comp-ctl").hidden = P.length < 2;
  const btns = $("comp-btns"), sig = P.map(p => p.key).join();
  if (btns.dataset.sig !== sig) {
    btns.dataset.sig = sig;
    btns.innerHTML = P.map(p => `<button data-k="${p.key}" title="${p.series ? "" : "no grain series of its own (grain views show none); "}${p.own ? "its own write analysis" : "scored with the recording layer's write analysis"}${p.kind === "all" ? "; atom columns of every component" : ""}">${p.label}</button>`).join("");
  }
  const sel = ((shownWrite(d) || d).part || {}).key;
  for (const b of btns.children) b.setAttribute("aria-pressed", String(b.dataset.k) === String(sel));
  const hasAn = !!(d.an || (refD(d) && refD(d).an)), mats = !!d.volMat;
  if (S.colour === "material" && !(mats && S.view === "layer")) S.colour = "mz";   // leaving One layer ends Colour by Material
  for (const [id, v] of [["c-mz", "mz"], ["c-agree", "agree"], ["c-peak", "peak"], ["c-minm", "minm"], ["c-mat", "material"]]) {
    $(id).setAttribute("aria-pressed", S.colour === v);
    $(id).hidden = (v === "agree" && !cellGeom(d)) || (v === "material" && !mats);   // nothing written yet; one component
    $(id).disabled = (v === "peak" && !d.model) || (v === "minm" && (!(d.g || d.snaps) || (S.view === "atoms" && colKind(d) !== "top"))) ||
      (v === "agree" && !hasAn) || (v === "material" && !(d.snaps && d.e.snapshots.volume));
  }
  $("matlines-ctl").hidden = !mats || (S.view !== "layer" && !LANES.some(L => L.id === "xz"));
  $("matlines").checked = S.matLines;
  $("layer-ctl").hidden = S.view !== "layer" || !d.snaps;
  $("smooth-ctl").hidden = S.view === "grains" || !d.snaps || (S.colour !== "mz" && S.colour !== "agree");
  $("smooth").value = S.smooth;
  if (d.grid) { const here = comps(d.e).filter(c => c.layers && S.layer >= c.layers[0] && S.layer <= c.layers[1]).map(c => c.name);
    $("layer").max = d.grid.nz - 1; $("layer-out").textContent = `z ${fmt((S.layer + .5) * d.grid.pitch_z_nm, 2)} nm${comps(d.e).length > 1 && here.length ? " · " + here.join(", ") : ""}`; }
  $("z-ctl").hidden = $("w-ctl").hidden = !d.e.dipole;
  if (d.e.dipole) { $("zsel").max = d.e.dipole.nz - 2; $("zsel").value = S.z; $("z-out").textContent = zText(S.z); $("w-out").textContent = `${S.rw} nm`; }
  $("st-all").checked = S.stAll;
  $("cells-ctl").hidden = !cellGeom(d);   // nothing written yet
  $("pol-ctl").hidden = $("cells-ctl").hidden || !S.cells || !d.g;
}
function bindControls() {
  $("track-btns").onclick = ev => {   // a short flash: the button acts once and keeps no state
    const b = ev.target.closest("button"); if (!b) return;
    goTrack(+b.dataset.t);
    b.classList.add("flash"); setTimeout(() => b.classList.remove("flash"), 250);
  };
  [["v-grains", "grains"], ["v-atoms", "atoms"], ["v-layer", "layer"]].forEach(([id, v]) => $(id).onclick = () => {
    S.view = v; if (v === "atoms" && S.colour === "minm" && colKind(cur()) !== "top") S.colour = "mz"; syncControls(); redraw(); });
  [["c-mz", "mz"], ["c-agree", "agree"], ["c-peak", "peak"], ["c-minm", "minm"], ["c-mat", "material"]].forEach(([id, v]) => $(id).onclick = () => {
    S.colour = v; if (v === "material" && S.view !== "layer") S.view = "layer";   // materials are drawn layer by layer
    syncControls(); redraw(); });
  $("comp-btns").onclick = ev => {
    const b = ev.target.closest("button"); if (!b) return;
    S.comp = /^\d+$/.test(b.dataset.k) ? +b.dataset.k : b.dataset.k;
    for (const d of Object.values(D)) if (d.parts) useComp(d);
    if (S.view === "atoms" && S.colour === "minm" && colKind(cur()) !== "top") S.colour = "mz";
    _st = null; _stCache.clear();
    buildLanes(); syncControls(); drawAnalysis(); drawDetails(); redraw();
  };
  $("matlines").onchange = ev => { S.matLines = ev.target.checked; redraw(); };
  $("layer").oninput = ev => { S.layer = +ev.target.value; syncControls(); redraw(); };
  $("smooth").onchange = ev => { S.smooth = +ev.target.value; redraw(); };
  $("zsel").oninput = ev => { S.z = +ev.target.value; syncControls(); redraw(); };
  $("rw").oninput = ev => { S.rw = +ev.target.value; syncControls(); redraw(); };
  $("st-all").onchange = ev => { S.stAll = ev.target.checked; redraw(); };
  $("play").onclick = togglePlay;
  $("to-start").onclick = () => seek(0);
  $("to-end").onclick = () => seek(cur().nF - 1);
  $("cells").onchange = ev => { S.cells = ev.target.checked; syncControls(); redraw(); };
  $("pol").onchange = ev => { S.pol = ev.target.checked; redraw(); };
  $("theme").onclick = () => {   // header button; the artifact host may also set data-theme
    const root = document.documentElement, dark = root.dataset.theme ? root.dataset.theme === "dark" : matchMedia("(prefers-color-scheme: dark)").matches;
    root.dataset.theme = dark ? "light" : "dark";
    try { localStorage.setItem("hamrvis-theme", root.dataset.theme); } catch (e) { /* storage unavailable */ }
    themeChanged();
  };
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", themeChanged);
  const sc = $("scrub");
  const scrubTo = ev => { const r = sc.getBoundingClientRect(); seek(Math.round((ev.clientX - r.left) / r.width * (cur().nF - 1))); };
  sc.addEventListener("pointerdown", ev => { sc.setPointerCapture(ev.pointerId); scrubTo(ev); });
  sc.addEventListener("pointermove", ev => { if (ev.buttons) scrubTo(ev); });
  const st = $("st");
  st.addEventListener("mousemove", ev => { const { g, f } = stPick(ev), d = cur(); S.hov = g;
    showTip(ev, g >= 0 ? kv([["grain", d.e.grains.id[g]], ["x", `${fmt(d.e.grains.x[g])} nm`], ["t", timeText(d, d.time[f])], ["m<sub>z</sub>", fmt(gmz(d, f, g), 3)]]) : ""); redraw(); });
  st.addEventListener("mouseleave", () => { S.hov = -1; hideTip(); redraw(); });
  st.addEventListener("click", ev => { const { g, f } = stPick(ev); if (g >= 0) { S.sel = g; S.ysec = cur().e.grains.y[g]; } seek(f); });
  document.addEventListener("keydown", ev => {
    if (ev.target.closest("input, select, textarea")) return;
    const n = ev.shiftKey ? 50 : 1;
    if (ev.key === " ") { ev.preventDefault(); togglePlay(); }
    else if (ev.key === "ArrowRight") { ev.preventDefault(); seek(S.f + n); }
    else if (ev.key === "ArrowLeft") { ev.preventDefault(); seek(S.f - n); }
    else if (ev.key === "Home") { ev.preventDefault(); seek(0); }
    else if (ev.key === "End") { ev.preventDefault(); seek(cur().nF - 1); }
    else if (ev.key === "Escape") { S.sel = -1; redraw(); }
    else if (ev.key === "+" || ev.key === "=") $("zoom-in").click();
    else if (ev.key === "-") $("zoom-out").click();
    else if (ev.key === "0") $("zoom-reset").click();
    else if (ev.key === "f" || ev.key === "F") $("zoom-fit").click();
  });
  // the buttons zoom about the middle of the view, in x and y
  const mid = () => { const V = filmScale(laneW(), filmH(laneW())); return [(S.win.x0 + S.win.x1) / 2, (V.y0 + V.y1) / 2]; };
  $("zoom-in").onclick = () => { S.follow = false; const [x, y] = mid(); zoomAt(x, 1 / 1.6, y); };
  $("zoom-out").onclick = () => { S.follow = false; const [x, y] = mid(); zoomAt(x, 1.6, y); };
  $("zoom-reset").onclick = resetView;
  $("zoom-fit").onclick = wholeFilm;
  $("follow").onchange = ev => { S.follow = ev.target.checked; redraw(); };
  const mini = $("minimap");
  const miniTo = ev => {                                          // centre the view on the point of the overview
    const r = mini.getBoundingClientRect(), n = span(), x = (ev.clientX - r.left - mini.clientLeft) / mini.clientWidth * Lx();
    const y = (1 - (ev.clientY - r.top) / r.height) * Ly(), V = filmScale(laneW(), filmH(laneW()));
    S.follow = false; setWindow(x - n / 2, x + n / 2); setY(y - (V.y1 - V.y0) / 2); redraw();
  };
  // a drag that leaves the overview keeps it open until the button is released
  mini.addEventListener("pointerdown", ev => { mini.setPointerCapture(ev.pointerId); $("overview").classList.add("held"); miniTo(ev); });
  mini.addEventListener("pointermove", ev => { if (ev.buttons) miniTo(ev); });
  mini.addEventListener("pointerup", () => { $("overview").classList.remove("held"); redraw(); });
  for (const ev of ["mouseenter", "focusin"]) $("overview").addEventListener(ev, redraw);   // draw the large copy when it opens
  new ResizeObserver(() => document.documentElement.style.setProperty("--controls-h", $("controls").offsetHeight + "px")).observe($("controls"));   // the inspector sticks below the sticky controls
  // units of the readouts: SI until the button is pressed; the choice is remembered for each bundle (unitsKey)
  showUnits();
  $("units").onclick = () => {
    S.units = IND() ? "si" : "industry"; showUnits();
    try { localStorage.setItem(unitsKey(), S.units); } catch (err) { /* storage blocked: for this visit only */ }
    drawAnalysis(); drawDetails(); redraw();
  };
  $("save-png").hidden = !!EMB;
  $("save-png").onclick = savePng;
  window.addEventListener("resize", () => { if (isDefaultWindow()) fitWindow(); redraw(); });
}
function themeChanged() { buildLuts(); _st = null; _stCache.clear(); redraw(); drawAnalysis(); }
let _last = 0;
function togglePlay() {
  S.playing = !S.playing; $("play").textContent = S.playing ? "❚❚" : "▶"; $("play").setAttribute("aria-label", S.playing ? "Pause" : "Play");
  if (S.playing) { if (S.f >= cur().nF - 1) S.f = S.fa = 0; _last = 0; requestAnimationFrame(tick); }
}
function tick(ts) {
  if (!S.playing) return;
  if (ts - _last > 33) {    // ~30 updates per second; speed = frames per update (fractions play in slow motion)
    _last = ts; const d = cur();
    S.fa += +$("speed").value; const f = Math.min(d.nF - 1, Math.floor(S.fa));
    if (f !== S.f) { S.f = f; prefetch(d); redraw(); }
    if (d.ov) frameBlock(d, Math.min(d.nF - 1, f + d.g.frames));   // the next block of a long series before playback reaches it
    if (S.f >= d.nF - 1) togglePlay();
  }
  requestAnimationFrame(tick);
}
// load the next snapshots the visible views will need before playback reaches them
function prefetch(d) {
  if (!d.snaps) return;
  const kinds = [];
  if (S.view !== "grains") kinds.push(...(S.view === "atoms" && colKind(d) === "all" ? colKinds(d.e) : [S.view === "atoms" ? colKind(d) : "top"]));   // the layer view's tooltip reads the columns too
  if (S.view === "layer" || (d.e.snapshots.volume && LANES.some(L => L.id === "xz"))) kinds.push("vol");
  const step = d.steps[S.f];
  for (const s of d.snaps.filter(s => s.step > step).slice(0, 2)) for (const k of kinds) snapArray(d, k, s.index);
}
function savePng() {
  const r = dpr(), cs = LANES.map(L => L.canvas).concat([$("axis-top")]), head = 40 * r;
  const W = Math.max(...cs.map(c => c.width)), H = cs.reduce((s, c) => s + c.height + 6 * r, head);
  const out = off(W, H), x = out.getContext("2d");
  x.fillStyle = css("--bg"); x.fillRect(0, 0, W, H);
  x.fillStyle = css("--ink"); x.font = `700 ${18 * r}px ${css("--font")}`; const wr = writeOf(cur());
  x.fillText(`${S.M.name}: ${stageTitle(S.stage)}, ${timeText(cur(), cur().time[S.f])}${wr && wr.analysis ? `, ${lagText(wr)}` : ""}`, 0, 24 * r);
  let y = head; for (const c of cs) { x.drawImage(c, 0, y); y += c.height + 6 * r; }
  const a = document.createElement("a"); a.href = out.toDataURL("image/png");
  a.download = `${S.M.name}-${S.stage}-${S.f}.png`; a.click();
}

// ------------------------------------------------------------------------------------------------ stages
async function setStage(st) {
  S.stage = st; S.sel = -1; S.hov = -1; _st = null;
  busy(1);
  await new Promise(r => requestAnimationFrame(() => setTimeout(r)));   // paint "Loading…" before the work starts
  try { await setStage0(st); } finally { requestAnimationFrame(() => busy(-1)); }   // after the first drawAll of the tab
}
async function setStage0(st) {
  let d;
  try {
    d = await loadStage(st);
    if (d.e.ref) await loadStage(d.e.ref);                         // intended bits for "vs intended"
    if (shownWrite(d) && shownWrite(d).ov) await loadFrame(shownWrite(d), writtenFrame(d));   // the state the Written lane shows
  } catch (err) {
    console.error(err);
    $("data-error").hidden = false; $("data-error").textContent = `This run could not be loaded: ${err.message}`;
    return;
  }
  const e = d.e;
  fitWindow(); S.follow = true;
  S.f = S.fa = e.hamr ? 0 : d.nF - 1;
  const C = cellGeom(d);
  S.ysec = C ? C.p.TW * (e.state && e.state.track != null ? e.state.track + .5 : .5) + C.p.pad : e.size_nm[1] / 2;   // a read: the track just written
  if (e.dipole) S.z = sensorLayer(d);
  if (S.view !== "grains" && !d.snaps) S.view = "grains";
  useComp(d); if (shownWrite(d)) useComp(shownWrite(d));          // the component selected, as far as this run has it
  if (S.view === "grains" && !d.nG && d.snaps) S.view = "atoms";      // no grains (continuous film): atom views only
  if ((S.colour === "peak" && !d.model) || (S.colour === "agree" && !C)) S.colour = "mz";
  document.querySelectorAll("#chain button").forEach(b => b.setAttribute("aria-pressed", b.dataset.stage === st));
  showRunSub();
  try { history.replaceState(null, "", "#" + st); } catch (err) { /* sandboxed */ }
  buildLanes(); syncControls(); drawAnalysis(); drawDetails(); redraw();
}
// starting sensor height: with the field computed in probe cells only (dipole:field-cells = probe) some layers hold no
// field, so the layer with the most cells holding one; otherwise 55 % of the film height
function sensorLayer(d) {
  const P = d.e.dipole, n = P.nx * P.ny, nz = P.nz - 1, filled = new Array(nz).fill(0);
  for (let z = 0; z < nz; z++) for (let i = 0; i < n; i++)
    if (d.B[z * n + i] || d.B[(P.nz + z) * n + i] || d.B[(2 * P.nz + z) * n + i]) filled[z]++;
  if (filled.some(c => c === 0)) return filled.indexOf(Math.max(...filled));
  return Math.min(P.nz - 2, Math.round(d.e.size_nm[2] * .55 / cellNm(P, 2)));
}
// one tab per run, in run order; the line under the title says what the run is
function runSub(e) {
  const T = e.input["sim:temperature"];
  if (e.hamr) return `${(e.hamr.written ?? e.hamr.bits_per_track) * e.hamr.n_tracks} bits, ${fmt(e.hamr.v, 0)} m/s`;
  if (e.type === "monte-carlo") return `${e.input["sim:integrator"] || "relax"}${T ? `, ${U.tempInput(T)}` : ""}`;
  if (e.dipole) return e.state ? `field ${stateText(e)}` : "dipole field";
  return e.v1 ? "1 step" : [e.input["sim:integrator"], T && U.tempInput(T)].filter(Boolean).join(", ");
}
function buildChain() {
  const nav = $("chain");
  nav.innerHTML = "";
  for (const e of S.M.runs) {
    const b = document.createElement("button");
    b.dataset.stage = e.id;
    b.innerHTML = `<b>${e.title}</b><span>${e.v1 ? "" : e.id + " · "}${runSub(e)}</span>`;
    b.title = e.segments ? e.segments.join("\n") : e.source;
    b.onclick = () => setStage(e.id);
    nav.appendChild(b);
  }
}
// version 1 bundles had three fixed stages; give them the run list of version 2
function normalise(M) {
  if (!M.runs) {
    const T = { relax: "Relaxation", write: "Write", read: "Read-back" };
    M.runs = ["relax", "write", "read"].filter(s => M.stages[s]).map(s => Object.assign(M.stages[s], {
      id: s, title: T[s], v1: true, monte_carlo: s === "relax" && /monte-carlo/.test(M.stages[s].input["sim:integrator"] || ""),
      type: s === "write" ? "hamr" : s === "read" ? "dipole-read" : /monte-carlo/.test(M.stages[s].input["sim:integrator"] || "") ? "monte-carlo" : "generic",
      ref: s === "read" && M.stages.write ? "write" : undefined }));
  }
  for (const e of M.runs) if (e.cap && !e.components) {          // hamrvis 1.1: the grains and a cap, the cap without a series
    const G = e.grains;
    e.components = [{ name: "grains", dir: "top", types: (e.magnetic_types || []).filter(t => !e.cap_types.includes(t)) },
      { name: "cap", dir: "cap", materials: e.cap.materials, types: e.cap_types, atoms: e.cap.atoms, layers: e.cap.layers, z_nm: e.cap.z_nm }];
    if (G.cap_atoms && G.magnetic_atoms) G.component_atoms = [G.magnetic_atoms, G.cap_atoms];
    if (e.snapshots && e.snapshots.cap) e.snapshots.components = ["top", "cap"];
  }
  M.byId = Object.fromEntries(M.runs.map(e => [e.id, e]));
  return M;
}

function showUnits() {                                            // the units button names the units shown
  const b = $("units"); b.textContent = IND() ? "Industry units" : "SI units"; b.classList.toggle("on", IND());
  b.setAttribute("aria-label", `Units: ${IND() ? "industry" : "SI"}; switch to ${IND() ? "SI" : "industry"} units`);
}
// the browser's memory of the units chosen for this bundle: its name and when it was reduced
const unitsKey = () => `hamrvis-units|${S.M ? `${S.M.name}|${S.M.created || ""}` : ""}`;
async function main() {
  try { const t = localStorage.getItem("hamrvis-theme"); if (t && !EMB) document.documentElement.dataset.theme = t; } catch (e) { /* storage unavailable */ }
  buildLuts(); bindControls();
  try {
    S.M = normalise(JSON.parse(new TextDecoder().decode(await getBuf("manifest.json"))));
  } catch (err) {
    $("run-sub").textContent = "";
    document.querySelector(".work").innerHTML = `<div class="error"><h2>No bundle</h2>${kv([["error", err.message], ["start with", "python3 -m hamrvis view &lt;bundle&gt;"]])}</div>`;
    return;
  }
  try { if (localStorage.getItem(unitsKey()) === "industry") { S.units = "industry"; showUnits(); } } catch (err) { /* storage blocked: SI */ }
  const runs = S.M.runs, any = runs.find(e => e.hamr) || runs[0];
  $("run-name").textContent = S.M.name;
  const nat = (runs.find(e => e.hamr && e.n_atoms) || runs.find(e => e.n_atoms) || {}).n_atoms;
  S.subBase = [nat ? `${nat.toLocaleString()} atoms` : null, any.grains.id.length ? `${any.grains.id.length} grains` : "no grains",
    `${any.size_nm.map(v => fmt(v, 0)).join(" × ")} nm`].filter(Boolean).join(", ");
  showRunSub();
  document.title = `${S.M.name} HAMR run`;
  buildChain();
  const want = location.hash.slice(1);
  await setStage(S.M.byId[want] ? want : any.id);
  window.addEventListener("hashchange", () => { const h = location.hash.slice(1); if (S.M.byId[h] && h !== S.stage) setStage(h); });
}
window.HV_TEST = { MAT_COLOURS, pixelNm, scoreGrains, scoreOf, lagOf, applyLag, S, D, REC, LUT, grainAt, cellParts, stageFacts, drawInspector, timeText,
                   filmTip, drawAll, seek, nearestSnap, smoothed, filmScale, filmH, laneW, lanes: () => LANES };   // read back by the tests
main();
