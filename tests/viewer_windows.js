// The Write window control of a write of several tracks: what it shows and what the film shows, as the user moves
// through the run and picks a window. Records, after each step, the control's value and text, the window the Write
// analysis shows, the analysis title and the film's stage facts.
// node viewer_windows.js <url> <run id>   prints JSON [{step, value, auto, wv, label, title, facts}, ...]
const { chromium } = require("playwright");
(async () => {
  const [url, run] = process.argv.slice(2), errors = [], out = [];
  const browser = await chromium.launch({ executablePath: process.env.HAMRVIS_CHROMIUM || undefined, args: ["--no-sandbox"] });
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  page.on("pageerror", e => errors.push(e.message));
  await page.goto(`${url}#${run}`);
  await page.waitForFunction(r => window.HV_TEST && window.HV_TEST.D[r] && window.HV_TEST.S.stage === r && window.HV_TEST.lanes().length > 0, run, { timeout: 30000 });
  const settle = () => page.evaluate(() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))));
  const rec = async step => { await settle(); out.push({ step, ...(await page.evaluate(() => {
    const T = window.HV_TEST, S = T.S, sel = document.getElementById("wv"), strip = h => String(h).replace(/<[^>]+>/g, "").trim();
    return { value: sel.value, auto: S.wvAuto, wv: S.wv, label: sel.options[0].textContent, f: S.f,
             title: document.querySelector("#analysis h2").textContent,
             facts: T.stageFacts(S.stage).filter(Boolean).map(([k, v]) => [strip(k), strip(v)]) };
  })) }); };
  // the first frame inside each write window, and the last frame
  const frames = await page.evaluate(r => { const d = window.HV_TEST.D[r];
    return d.e.analysis.map(w => { let f = 0; while (f < d.nF - 1 && d.time[f] * 1e9 < w.window[0]) f++; return f; }).concat([d.nF - 1]); }, run);
  await rec("open");
  for (let i = 1; i < frames.length - 1; i++) { await page.evaluate(f => window.HV_TEST.seek(f), frames[i]); await rec(`window ${i + 1} start`); }
  await page.selectOption("#wv", "0"); await rec("picked window 1");
  await page.evaluate(f => window.HV_TEST.seek(f), frames[frames.length - 1]); await rec("picked, then the end");
  await page.selectOption("#wv", "auto"); await rec("auto again");
  await page.evaluate(() => window.HV_TEST.seek(0)); await rec("auto, back to the start");
  await browser.close();
  if (errors.length) { console.error(errors.join("\n")); process.exit(1); }
  console.log(JSON.stringify(out));
})().catch(e => { console.error(e); process.exit(1); });
