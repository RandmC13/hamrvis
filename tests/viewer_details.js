// Prints the "Checks made when reducing" rows of a run's Run details as JSON {row title: text}.
// node viewer_details.js <url> <run id>   (HAMRVIS_CHROMIUM: browser to use instead of Playwright's own)
const { chromium } = require("playwright");
(async () => {
  const [url, run] = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: process.env.HAMRVIS_CHROMIUM || undefined, args: ["--no-sandbox"] });
  const page = await browser.newPage(), errors = [];
  page.on("pageerror", e => errors.push(e.message));
  await page.goto(`${url}#${run}`);
  await page.waitForFunction(() => [...document.querySelectorAll("#details h3")].some(h => h.textContent.startsWith("Checks")), null, { timeout: 30000 });
  const rows = await page.evaluate(() => { const h = [...document.querySelectorAll("#details h3")].find(h => h.textContent.startsWith("Checks")), out = {};
    for (let n = h.nextElementSibling; n; n = n.nextElementSibling) for (const t of n.querySelectorAll("dt")) out[t.textContent] = t.nextElementSibling.textContent;
    return out; });
  await browser.close();
  if (errors.length) { console.error(errors.join("\n")); process.exit(1); }
  console.log(JSON.stringify(rows));
})().catch(e => { console.error(e); process.exit(1); });
