// What the browser drivers share (verify/app/run.js, verify/app/set.js, bench/live.js): their arguments, the dev
// server, a headless Chromium page that collects page and console errors, and the LDlink-tabs page's views with the
// form each runs by default.
import { spawn } from "node:child_process";
import { join } from "node:path";
import { chromium } from "playwright";
import { REPO } from "../../tools/config.js";

/** every view of the LDlink-tabs page and its default form (extra hash inputs where the default is not a run) */
export const TABS = { Pyramid: "", LDmatrix: "", LDpair: "", LDpop: "", LDhap: "", LDproxy: "", SNPclip: "", SNPchip: "", LDtrait: "",
  LDexpress: "", LDassoc: "example=yes", LDherit: "", LDcorrelation: "", LDscore: "" };

/** argv → { opt(name, default), has(flag), rest: the positional arguments }; `valued`: the options that take a value */
export function parseArgs(valued, argv = process.argv.slice(2)) {
  return { opt: (k, d) => (argv.includes(k) ? argv[argv.indexOf(k) + 1] : d), has: k => argv.includes(k),
    rest: argv.filter((a, i) => !a.startsWith("--") && !valued.includes(argv[i - 1])) };
}

/** tools/serve.js on port (without the local release when the page reads `data` from elsewhere) → the server process */
export async function serve(port, data) {
  const server = spawn(process.execPath, [join(REPO, "tools/serve.js"), String(port), ...(data ? ["--no-release"] : [])],
    { stdio: ["ignore", "pipe", "inherit"] });
  await new Promise((ok, bad) => { server.stdout.once("data", ok); server.once("exit", c => bad(new Error(`serve.js exited (${c})`))); });
  return server;
}

/** a Chromium page whose uncaught errors and console errors land in `problems` → { browser, page, problems } */
export async function browserPage({ headed = false } = {}) {
  const browser = await chromium.launch({ headless: !headed }), page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  const problems = [];
  page.on("pageerror", e => problems.push(`page error: ${e.message}`));
  page.on("console", m => { if (m.type() === "error") problems.push(`console error: ${m.text().slice(0, 200)}`); });
  return { browser, page, problems };
}
