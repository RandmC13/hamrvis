// Moves about the film of each run with the mouse, wheel and keys, as a user does, and records the view after each
// step: x window, y range, scale in x and y, section line, selected grain.
// node viewer_nav.js <url> <run id> ...   prints JSON {run: [{step, view, ...}, ...]}
const { chromium } = require("playwright");
(async () => {
  const [url, ...runs] = process.argv.slice(2), out = {}, errors = [];
  const browser = await chromium.launch({ executablePath: process.env.HAMRVIS_CHROMIUM || undefined, args: ["--no-sandbox"] });
  for (const run of runs) {
    const page = await browser.newPage({ viewport: { width: 1440, height: 1000 }, deviceScaleFactor: 1 });
    page.on("pageerror", e => errors.push(`${run}: ${e.message}`));
    await page.goto(`${url}#${run}`);
    await page.waitForFunction(r => window.HV_TEST && window.HV_TEST.D[r] && window.HV_TEST.S.stage === r && window.HV_TEST.lanes().length > 0, run, { timeout: 30000 });
    await page.waitForTimeout(300);
    const canvas = page.locator("#lane-map > canvas");
    await canvas.scrollIntoViewIfNeeded();
    const settle = () => page.evaluate(() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))));
    // the view of the film lane: window, film y at the lane's bottom and top, pixels per nm, where the canvas is
    const view = async () => { await canvas.scrollIntoViewIfNeeded(); return page.evaluate(() => {
      const T = window.HV_TEST, S = T.S, c = document.querySelector("#lane-map > canvas"), r = c.getBoundingClientRect();
      const w = c.clientWidth, h = r.height, V = T.filmScale(w, h);
      return { x0: S.win.x0, x1: S.win.x1, y0: V.y0, y1: V.y1, sx: V.sx, sy: V.sy, w, h, left: r.left + c.clientLeft, top: r.top,
               ysec: S.ysec, axisW: document.getElementById("axis-top").clientWidth, sel: S.sel, pixel: T.pixelNm(), dspan: S.dspan, L: T.D[S.stage].e.size_nm, mini: !document.getElementById("overview").hidden,
               hint: !!document.getElementById("nav-hint"), fitShown: !document.getElementById("zoom-fit").hidden,
               help: getComputedStyle(document.getElementById("navhelp-pop")).display !== "none" };
    }); };
    // film point under a screen point, and the screen point of a film point
    const film = (v, X, Y) => [v.x0 + (X - v.left) / v.sx, v.y0 + (v.h - (Y - v.top)) / v.sy];
    const steps = [], rec = async (step, extra = {}) => { await settle(); steps.push({ step, ...(await view()), ...extra }); };
    await page.evaluate(() => { try { localStorage.removeItem("hamrvis-nav-hint-seen"); } catch (e) { /* none */ } });
    await rec("open");
    // the ? beside the film lane's title shows the controls while hovered
    await page.hover(".navhelp-btn"); await rec("help-hover");

    // wheel zoom about a point: the film point under the pointer stays there
    let v = await view();
    const PX = v.left + 0.4 * v.w, PY = v.top + 0.45 * v.h, before = film(v, PX, PY);
    await page.mouse.move(PX, PY);
    await page.mouse.wheel(0, -400);
    await rec("wheel-in", { pointer: [PX, PY], before });
    v = await view();
    steps[steps.length - 1].after = film(v, PX, PY);

    // drag pans in x and y: the film point under the pointer follows it
    const A = [v.left + 0.6 * v.w, v.top + 0.6 * v.h], B = [A[0] - 120, A[1] - 40], under = film(v, ...A), sel0 = v.sel;
    await page.mouse.move(...A); await page.mouse.down(); await page.mouse.move(A[0] - 60, A[1] - 20, { steps: 4 }); await page.mouse.move(...B, { steps: 4 }); await page.mouse.up();
    await rec("drag-pan", { under, sel0 });
    steps[steps.length - 1].after = film(await view(), ...B);

    // shift + drag: zoom to the box drawn
    v = await view();
    const b0 = [v.left + 0.3 * v.w, v.top + 0.3 * v.h], b1 = [v.left + 0.6 * v.w, v.top + 0.5 * v.h], box = [film(v, ...b0), film(v, ...b1)];
    await page.keyboard.down("Shift");
    await page.mouse.move(...b0); await page.mouse.down(); await page.mouse.move(...b1, { steps: 6 }); await page.mouse.up();
    await page.keyboard.up("Shift");
    await rec("box", { box });

    // double-click: zoom in twice about the point
    v = await view();
    const D = [v.left + 0.5 * v.w, v.top + 0.5 * v.h], dbefore = film(v, ...D), span0 = v.x1 - v.x0;
    await page.mouse.dblclick(...D);
    await rec("dblclick", { before: dbefore, span0 });
    steps[steps.length - 1].after = film(await view(), ...D);

    // keys: 0 resets the view, F shows the whole film, + zooms in about the middle
    await page.mouse.move(5, 5);
    await page.keyboard.press("0"); await rec("key-0");
    await page.keyboard.press("f"); await rec("key-f");
    await page.keyboard.press("0"); await page.keyboard.press("+"); await rec("key-plus");

    // the section line moves when dragged from it, and the view does not
    await page.keyboard.press("0"); await settle();
    v = await view();
    const ly = v.top + (v.h - (v.ysec - v.y0) * v.sy), lx = v.left + 0.7 * v.w;
    await page.mouse.move(lx, ly); await page.mouse.down(); await page.mouse.move(lx, ly - 30, { steps: 5 }); await page.mouse.up();
    await rec("section", { ysec0: v.ysec, dy: 30, win0: [v.x0, v.x1] });

    // a click (no drag) still selects the grain under it
    v = await view();
    const C = [v.left + 0.25 * v.w, v.top + 0.75 * v.h];
    await page.mouse.click(...C);
    const want = await page.evaluate(([x, y]) => window.HV_TEST.grainAt(x, y), film(v, ...C));
    await rec("click", { want });

    // the overview: after zooming in, a click on it centres the view on that film point
    await page.keyboard.press("0"); await page.keyboard.press("+"); await page.keyboard.press("+"); await settle();
    await page.locator("#mini-thumb").scrollIntoViewIfNeeded();
    await page.hover("#mini-thumb"); await settle();               // the thumbnail opens the larger overview over the film
    const mini = await page.locator("#minimap").boundingBox();
    await page.mouse.click(mini.x + 0.75 * mini.width, mini.y + 0.5 * mini.height);
    await rec("minimap", { target: [0.75, 0.5] });

    // a long film zoomed out past its opening view: the whole film, centred in the lane, true aspect ratio
    await page.evaluate(() => { const S = window.HV_TEST.S; S.dspan = S.dspan / 2; });
    await page.keyboard.press("f"); await rec("whole-centred");
    out[run] = steps;
    await page.close();
  }
  await browser.close();
  if (errors.length) { console.error(errors.join("\n")); process.exit(1); }
  console.log(JSON.stringify(out));
})().catch(e => { console.error(e); process.exit(1); });
