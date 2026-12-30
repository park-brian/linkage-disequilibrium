// The live site in a real browser (headless Chromium, Playwright): every view of the LDlink-tabs page and the set
// page's lenses, each run three ways: cold (a new browser profile: nothing cached but the CDN's edge), reload (the
// same profile reloaded: the browser's HTTP cache warm, the page's own caches empty) and again (the same view run a
// second time on the same page: everything warm). Per run: wall time to the answer (from the page's open, or for
// "again" from the run's start), the release requests and bytes (bodies as sent; a browser-cache hit is counted apart,
// as cached), and main-thread task time (CDP Performance.TaskDuration, from the load; workers excluded) and
// the longest freeze, a time the page could not answer (freezeMs).
// The edge cannot be made cold from here: the first cold pass of a view may hit a cold edge, later ones not.
// usage: node bench/live.js [--site <url>] [--data <url>] [--repeat 2] [--json out.json] [view...]
//   defaults: the live site and the release it reads; views are names below (LDproxy, "set:proxies", …)
import { writeFileSync } from "node:fs";
import { chromium } from "playwright";
import { TABS, parseArgs } from "../verify/app/browser.js";

const args = parseArgs(["--site", "--data", "--repeat", "--json"]), opt = args.opt, pick = args.rest;
const SITE = opt("--site", "https://park-brian.github.io/linkage-disequilibrium").replace(/\/$/, "");
const DATA = opt("--data", null), REPEAT = +opt("--repeat", 2), OUT = opt("--json", null);
const q = DATA ? `?data=${encodeURIComponent(DATA)}` : "";

// the LDlink-tabs page: each view's default form (verify/app/browser.js TABS); the set page: its lenses (as verify/app/set.js)
const SET = { "set:matrix": {}, "set:proxies": { q: "rs4442975" }, "set:pair": { q: "rs4442975 rs13387042" },
  "set:locus": { q: "chr22:30,000,000-31,000,000", pop: "EUR" }, "set:haplotypes": { view: "haplotypes" },
  "set:prune": { view: "prune" } };

const browser = await chromium.launch();
const rows = [];
try {
  for (const [name, form] of [...Object.entries(TABS), ...Object.entries(SET)]) {
    if (pick.length && !pick.includes(name)) continue;
    for (let rep = 0; rep < REPEAT; rep++) {
      const ctx = await browser.newContext({ viewport: { width: 1440, height: 1000 } }), page = await ctx.newPage();
      const cdp = await ctx.newCDPSession(page);
      await cdp.send("Performance.enable");
      await page.addInitScript(() => { // the longest time the page could not answer: the gap between two timers
        let last = performance.now(); window.__freeze = 0;
        setInterval(() => { const now = performance.now(); window.__freeze = Math.max(window.__freeze, now - last - 10); last = now; }, 10);
      });
      let net = [];
      ctx.on("requestfinished", async r => { if (DATA ? r.url().startsWith(DATA) : r.url().includes("cloudfront.net"))
        net.push((await r.sizes()).responseBodySize); });
      const task = async () => (await cdp.send("Performance.getMetrics")).metrics.find(m => m.name === "TaskDuration").value;
      const measure = async (how, go) => {
        net = []; const m0 = how === "again" ? await task() : 0, t0 = Date.now(), status = await go(); // a load starts from 0
        await new Promise(r => setTimeout(r, 200)); // late requestfinished events
        const row = { view: name, pass: rep + 1, how, ms: Date.now() - t0, requests: net.filter(b => b >= 0).length,
          cached: net.filter(b => b < 0).length, MB: +(net.reduce((s, b) => s + Math.max(b, 0), 0) / 1e6).toFixed(2),
          mainMs: Math.round((await task() - m0) * 1000),
          freezeMs: await page.evaluate(() => { const f = Math.round(window.__freeze ?? 0); window.__freeze = 0; return f; }), status };
        rows.push(row); console.log(JSON.stringify(row));
      };
      if (name.startsWith("set:")) {
        const url = `${SITE}/app/set.html${q}#${new URLSearchParams(form)}`;
        const go = async () => {
          await page.goto("about:blank"); await page.goto(url);
          await page.waitForFunction(() => / in \d+ ms$/.test(document.querySelector("#status").textContent)
            && !document.querySelector(".busy"), null, { timeout: 300_000, polling: 50 });
          return (await page.textContent("#status")).trim() + ((await page.$(".error")) ? " (error)" : "");
        };
        await measure("cold", go); await measure("reload", go);
      } else {
        const ready = () => page.waitForFunction(() => /^ready/.test(document.querySelector("#status").textContent), null,
          { timeout: 120_000, polling: 50 });
        const once = async (hash) => {
          await page.evaluate(h => { document.querySelector("#output").replaceChildren();
            document.querySelector("#status").textContent = ""; location.hash = h; }, hash);
          await page.waitForFunction(n => { const s = document.querySelector("#status").textContent;
            return s === "error" || s.startsWith(`${n}: `); }, name, { timeout: 600_000, polling: 50 });
          return page.textContent("#status");
        };
        const hash = `#${name}?${form}${form ? "&" : ""}run=1`;
        await measure("cold", async () => { await page.goto(`${SITE}/app/${q}`); await ready(); return once(hash); });
        await measure("reload", async () => { await page.goto("about:blank"); await page.goto(`${SITE}/app/${q}`); await ready();
          return once(hash); });
        await measure("again", () => once(hash)); // the run rewrote the hash, so this one runs again: the page's caches answer
      }
      await ctx.close();
    }
  }
} finally { await browser.close(); }
if (OUT) writeFileSync(OUT, `${JSON.stringify(rows, null, 1)}\n`);
