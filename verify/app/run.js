// G4, the app in a browser: every view run with its default inputs in headless Chromium (Playwright) against the dev
// server, the pointer moved over each figure, then the switch-mid-run and back-button paths, an upload, and a release that
// is not there. Fails on an uncaught page error, a console error, a view that reports "error", or a figure that is
// missing. Prints line coverage of app/ as the page ran it (tools/coverage.js; workers, so the engine, are not measured:
// npm run coverage:snapshot covers src/).
// Each figure's pixels are hashed (before the pointer moves); --save writes them to $LD_DATA/verify/app_figures.json,
// and later runs fail on a changed figure (a refactor of app/views must not change a pixel).
// --data <url> reads the release from that URL (the app's ?data=; e.g. CloudFront in CI) instead of the dev server's.
// usage: node verify/app/run.js [--port 8099] [--data <url>] [--headed] [--save] [view...]      (npm run verify:app)
import { spawnSync } from "node:child_process";
import { mkdtempSync, writeFileSync, rmSync, readFileSync, existsSync, mkdirSync } from "node:fs";
import { createHash } from "node:crypto";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { pathToFileURL } from "node:url";
import { gzipSync } from "node:zlib";
import { REPO, DATA } from "../../tools/config.js";
import { TABS as VIEWS, parseArgs, serve, browserPage } from "./browser.js";

const args = parseArgs(["--port", "--data"]), port = +args.opt("--port", 8099), data = args.opt("--data", null), pick = args.rest;
const FIGURE = new Set(["Pyramid", "LDmatrix", "LDproxy", "LDassoc"]); // views that draw a canvas

const server = await serve(port, data), base = `http://127.0.0.1:${port}`, results = [];
const { browser, page, problems } = await browserPage({ headed: args.has("--headed") });
try {
  await page.coverage.startJSCoverage({ resetOnNavigation: false });
  const q = data ? `?data=${encodeURIComponent(data)}` : "";
  await page.goto(`${base}/app/${q}`);
  await page.waitForFunction(() => /^ready/.test(document.querySelector("#status").textContent), null, { timeout: 120_000 });

  const run = async (name, extra) => {
    const t0 = Date.now();
    await page.evaluate(([n, q]) => {
      document.querySelector("#output").replaceChildren();
      location.hash = `#${n}?${q}${q ? "&" : ""}run=1`;
    }, [name, extra]);
    const done = n => { const s = document.querySelector("#status").textContent; return s === "error" || s.startsWith(`${n}: `); };
    await page.waitForFunction(done, name, { timeout: 600_000 });
    await page.waitForFunction(() => document.querySelector("#output").children.length > 0, null, { timeout: 60_000 }).catch(() => {});
    await page.waitForTimeout(300); // show() may still await annotation tracks
    const status = await page.textContent("#status"), canvases = await page.$$("#output canvas"), figures = [];
    for (const cv of canvases) figures.push(createHash("sha256").update(await cv.evaluate(c => c.toDataURL())).digest("hex").slice(0, 16));
    for (const cv of canvases) { // hover over the figure (tooltips, track lookups)
      const b = await cv.boundingBox();
      const at = [[0.2, 0.3], [0.5, 0.5], [0.8, 0.7], [0.5, 0.95]];
      if (b) for (const [fx, fy] of at) await page.mouse.move(b.x + fx * b.width, b.y + fy * b.height);
    }
    await page.mouse.move(0, 0);
    if (status === "error") problems.push(`${name}: ${(await page.textContent("#output")).slice(0, 200)}`);
    if (FIGURE.has(name) && !canvases.length) problems.push(`${name}: no figure`);
    results.push({ view: name, status, figures, seconds: Math.round((Date.now() - t0) / 100) / 10 });
    console.log(JSON.stringify(results.at(-1)));
  };
  for (const [name, extra] of Object.entries(VIEWS)) if (!pick.length || pick.includes(name)) await run(name, extra);

  // a run abandoned by a module switch leaves nothing behind; back returns to the previous inputs
  const stale = await page.evaluate(async () => { // switch inside the page, the moment the run starts
    const st = () => document.querySelector("#status").textContent, wait = ms => new Promise(r => setTimeout(r, ms));
    let started = false; // a status observer sees "running…" however short the run (timer polling can miss it)
    const obs = new MutationObserver(() => {
      if (st() !== "running…" || started) return;
      started = true; obs.disconnect();
      document.querySelector('#modules a[href="#LDhap"]').click();
    });
    obs.observe(document.querySelector("#status"), { childList: true, characterData: true, subtree: true });
    // variants no view above reads: decoded pages are kept, and a run that waits for nothing ends before the switch
    location.hash = "#LDpair?var1=rs1421085&var2=rs9939609&run=1";
    for (const t0 = Date.now(); !started; await wait(10)) if (Date.now() - t0 > 30_000) return { status: st(), out: "never ran" };
    await wait(3000);
    return { status: st(), out: document.querySelector("#output").textContent };
  });
  if (stale.out === "never ran" || stale.out.includes("rs1421085") || stale.status.startsWith("LDpair"))
    problems.push(`stale LDpair result shown after switching: ${JSON.stringify(stale)}`);
  await page.goBack(); await page.waitForTimeout(300);
  if (!(await page.evaluate(() => location.hash)).startsWith("#LDpair")) problems.push("back did not return to LDpair");

  // coverage: Chromium's entries, mapped from URLs to repo files, in NODE_V8_COVERAGE's format for tools/coverage.js
  const entries = (await page.coverage.stopJSCoverage()).filter(e => e.url.startsWith(base) && !e.url.includes("/node_modules/"));
  const dir = mkdtempSync(join(tmpdir(), "ldcov-app-"));
  const result = entries.map(e => ({ url: pathToFileURL(join(REPO, new URL(e.url).pathname)).href, functions: e.functions }));
  writeFileSync(join(dir, "app.json"), JSON.stringify({ result }));
  spawnSync(process.execPath, [join(REPO, "tools/coverage.js"), dir, "--include", "app/"], { stdio: "inherit" });
  rmSync(dir, { recursive: true, force: true });

  // an upload reaches the engine as a file: LDlink's example, gzipped under another name, gives the example's estimate
  const h2 = async file => {
    await page.goto(`${base}/app/${q}#LDherit`); await page.reload();
    if (file) await page.setInputFiles("#form input[type=file]", file);
    await page.click("#form button[type=submit]");
    await page.waitForFunction(() => /^(LDherit: |error)/.test(document.querySelector("#status").textContent), null, { timeout: 60_000 });
    return /h2: .*/.exec(await page.textContent("#output"))?.[0];
  };
  const example = await page.evaluate(async root => (await fetch(`${root}/examples/BBJ_HDLC22.txt`)).text(), data ?? `${base}/release`);
  const [asked, sent] = [await h2(), await h2({ name: "mine.txt.gz", mimeType: "application/gzip", buffer: gzipSync(example) })];
  if (!asked || asked !== sent) problems.push(`an uploaded LDherit example gave ${sent}, the example itself ${asked}`);

  // a release that is not there: the page says so, and its forms stay usable
  const seen = problems.length;
  await page.goto(`${base}/app/?data=${encodeURIComponent(`${base}/nowhere`)}`);
  await page.waitForFunction(() => document.querySelector("#status").textContent.startsWith("failed"), null, { timeout: 30_000 })
    .catch(() => {});
  const said = await page.textContent("#output"); problems.length = seen; // the console errors of this one are expected
  if (!said.includes("No release at") || !await page.$("#form button[type=submit]:enabled")) problems.push(`a missing release: "${said}"`);
} finally {
  await browser.close();
  server.kill();
}
// figures against the saved hashes
const FIG = join(DATA, "verify/app_figures.json"), saved = existsSync(FIG) ? JSON.parse(readFileSync(FIG, "utf8")) : null;
if (args.has("--save")) {
  mkdirSync(join(DATA, "verify"), { recursive: true });
  writeFileSync(FIG, `${JSON.stringify({ ...saved, ...Object.fromEntries(results.map(r => [r.view, r.figures])) }, null, 1)}\n`);
  console.log(`wrote ${FIG}`);
} else if (saved) {
  for (const r of results) if (saved[r.view] && JSON.stringify(saved[r.view]) !== JSON.stringify(r.figures))
    problems.push(`${r.view}: figure changed (${JSON.stringify(saved[r.view])} -> ${JSON.stringify(r.figures)})`);
}
for (const p of problems) console.log(`PROBLEM ${p}`);
console.log(JSON.stringify({ views: results.length, problems: problems.length }));
if (problems.length) process.exitCode = 1;
