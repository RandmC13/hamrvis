// Reads the text of every part of the page for each run, first in SI units and then after pressing "Industry units":
// the inspector (run facts, and a grain's facts with the grain selected), the clock, the lane notes, the legend, the
// write analysis and the run details.
// node viewer_units.js <url> <run id> ...   prints JSON {run: {si: {...}, industry: {...}}}
const { chromium } = require("playwright");
(async () => {
  const [url, ...runs] = process.argv.slice(2), out = {}, errors = [];
  const browser = await chromium.launch({ executablePath: process.env.HAMRVIS_CHROMIUM || undefined, args: ["--no-sandbox"] });
  for (const run of runs) {
    const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
    page.on("pageerror", e => errors.push(`${run}: ${e.message}`));
    await page.goto(`${url}#${run}`);
    await page.waitForFunction(r => window.HV_TEST && window.HV_TEST.D[r] && window.HV_TEST.S.stage === r && window.HV_TEST.lanes().length > 0, run, { timeout: 30000 });
    await page.waitForTimeout(300);
    const read = () => page.evaluate(() => {
      const T = window.HV_TEST, S = T.S, d = T.D[S.stage], text = id => (document.getElementById(id) || { innerText: "" }).innerText;
      S.f = S.fa = Math.floor(d.nF / 2);                         // mid-run: the head is on, so the clock shows its field
      S.sel = -1; T.drawAll();
      // the isotherm legend apart: it shows round values in the units shown, not the same temperatures converted
      const ins = document.getElementById("inspector"), leg = ins.querySelector(".legend-mini");
      const res = { run: ins.innerText.replace(leg ? leg.innerText : "\0", ""), legend: leg ? leg.innerText : "", clock: text("clock"), analysis: text("analysis"), details: text("details"),
                    notes: [...document.querySelectorAll(".note")].map(n => n.innerText).join("\n") };
      const an = d.an || [], g = an.findIndex(a => a.decision_step != null);
      if (g >= 0) { S.sel = g; T.drawAll(); res.grain = text("inspector"); }
      S.sel = -1; T.drawAll();
      return res;
    });
    const label = () => page.textContent("#units");
    const si = await read(), siLabel = await label();
    await page.click("#units");
    const industry = await read(), indLabel = await label();
    await page.click("#units");
    out[run] = { si, industry, back: (await read()).run === si.run, labels: [siLabel, indLabel, await label()] };
    await page.close();
  }
  await browser.close();
  if (errors.length) { console.error(errors.join("\n")); process.exit(1); }
  console.log(JSON.stringify(out));
})().catch(e => { console.error(e); process.exit(1); });
