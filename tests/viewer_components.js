// Selects each part the component selector offers (Whole grain, each component) on a run with several magnetic
// components and reads back what changes: the buttons, the write analysis's heading and score, its component table,
// the grain inspector's component rows, a grain's tooltip, the atom column tooltip, the timeline's curves; then the
// material outlines in the x-z section.
// node viewer_components.js <url> <run id>   prints JSON {buttons, parts: [{key, ...}], lines}
const { chromium } = require("playwright");
(async () => {
  const [url, run] = process.argv.slice(2), errors = [];
  const browser = await chromium.launch({ executablePath: process.env.HAMRVIS_CHROMIUM || undefined, args: ["--no-sandbox"] });
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  page.on("pageerror", e => errors.push(e.message));
  const [rid, wv] = run.split("@");                             // <run>@<i>: write window i of the run
  await page.goto(`${url}#${rid}`);
  await page.waitForFunction(r => window.HV_TEST && window.HV_TEST.D[r] && window.HV_TEST.S.stage === r && window.HV_TEST.lanes().length > 0, rid, { timeout: 30000 });
  if (wv) await page.selectOption("#wv", wv);
  await page.waitForTimeout(300);
  const buttons = () => page.evaluate(() => [...document.querySelectorAll("#comp-btns button")].map(b => [b.dataset.k, b.textContent, b.getAttribute("aria-pressed") === "true"]));
  const out = { buttons: await buttons(), parts: [] };
  for (const [key] of out.buttons) {
    await page.click(`#comp-btns button[data-k="${key}"]`);
    await page.waitForTimeout(150);
    out.parts.push(await page.evaluate(async ([run, key]) => {
      const T = window.HV_TEST, S = T.S, d = T.D[run], e = d.e, sleep = ms => new Promise(r => setTimeout(r, ms));
      const text = el => el ? el.innerText.trim() : "";
      S.f = S.fa = d.nF - 1; S.view = "grains"; S.hov = -1;
      // the grain with atoms of every component (the first), selected
      const CA = e.grains.component_atoms, g = e.grains.id.findIndex((_, i) => CA.every(a => a[i] > 0));
      S.sel = g; T.drawAll(); T.drawInspector();
      const comps = [...document.querySelectorAll("#inspector table.comps tr")].slice(1).map(tr => [...tr.cells].map(c => c.innerText.trim()));
      const rows = html => { const el = document.createElement("div"); el.innerHTML = html; return Object.fromEntries([...el.querySelectorAll("dt")].map(dt => [dt.innerText.trim(), dt.nextElementSibling.innerText.trim()])); };
      const grainTip = rows(T.filmTip(e.grains.x[g], e.grains.y[g]));
      // the atom columns tooltip, once the snapshot (every component's, for Whole grain) is in
      S.view = "atoms"; T.drawAll();
      for (let i = 0; i < 200; i++) { const t = rows(T.filmTip(e.grains.x[g], e.grains.y[g])); if (Object.keys(t).some(k => k.includes("column m"))) break; await sleep(25); T.drawAll(); }
      const colTip = rows(T.filmTip(e.grains.x[g], e.grains.y[g]));
      S.view = "grains"; S.sel = -1; T.drawAll();
      const an = document.getElementById("analysis");
      return { key, g, heading: text(an.querySelector("h2")), score: text(an.querySelector(".stat b")), lag: T.lagOf(T.viewE(d)).lag,
               table: [...an.querySelectorAll(".fig table")].filter(t => t.querySelector("th") && t.querySelector("th").innerText === "Component")
                 .flatMap(t => [...t.querySelectorAll("tbody tr")].map(tr => [...tr.cells].map(c => c.innerText.trim()))),
               comps, grainTip, colTip, part: { own: d.part.own, kind: d.part.kind, series: !!d.part.series },
               curves: (T.REC.scrub ? T.REC.scrub.series.map(s => s.key) : []) };
    }, [rid, key]));
  }
  out.after = await buttons();
  // material outlines over the x-z section: per row, the pixels that turn darker when the outlines are switched on
  out.lines = await page.evaluate(async run => {
    const T = window.HV_TEST, S = T.S, d = T.D[run], sleep = ms => new Promise(r => setTimeout(r, ms));
    const L = T.lanes().find(l => l.id === "xz"); if (!L || !d.volMat) return null;
    const grab = async on => { S.matLines = on; T.drawAll(); await sleep(100); T.drawAll(); const c = L.canvas; return { W: c.width, H: c.height, px: c.getContext("2d").getImageData(0, 0, c.width, c.height).data }; };
    const off = await grab(false), on = await grab(true), rows = [];
    const lum = (a, o) => a[o] + a[o + 1] + a[o + 2];
    for (let r = 0; r < on.H; r++) { let n = 0; for (let q = 0; q < on.W - 80 * devicePixelRatio; q++) { const o = (r * on.W + q) * 4; if (lum(off.px, o) - lum(on.px, o) > 90) n++; } rows.push(n); }
    return { H: on.H, W: on.W - 80 * devicePixelRatio, rows, nz: d.grid.nz };
  }, rid);
  await browser.close();
  if (errors.length) { console.error(errors.join("\n")); process.exit(1); }
  console.log(JSON.stringify(out));
})().catch(e => { console.error(e); process.exit(1); });
