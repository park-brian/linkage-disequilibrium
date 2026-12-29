// G3s, the parity snapshot: every LDlink comparison case (adapters/*.js cases()) through our ports (ours()), hashed and
// compared with verify/ldlink/snapshot.json. The hashes are taken right after a full G3 (compare.js) passes, so a
// matching hash means "still what LDlink returns" without running the oracle. Outputs are canonicalized (sorted keys)
// and the LDscore family's four time lines masked. Needs no Docker; LD_HTTP=<release URL> (or --http <url>) reads the
// release over HTTP with the app's read path (Range, manifest sizes, coalesce).
// The cases are dealt out to --jobs processes (default: one per core and per 3 GB, at most 8: the ldsc cases
// are bound by memory speed; each runs every n-th case of every module on its own context), so the slowest module
// does not set the time.
// usage: node verify/ldlink/snapshot.js [--update] [--http <url>] [--jobs n] [module...]     (npm run verify:snapshot)
import { readFileSync, writeFileSync, existsSync } from "node:fs";
import { fork } from "node:child_process";
import { createHash } from "node:crypto";
import { availableParallelism, totalmem } from "node:os";
import { fileURLToPath } from "node:url";
import { nodeContext, canon, CONFIG, MODULES, httpStats } from "./lib.js";

const args = process.argv.slice(2), opt = k => (args.includes(k) ? args[args.indexOf(k) + 1] : undefined);
const update = args.includes("--update"), http = opt("--http");
const jobs = +(opt("--jobs") ?? Math.max(1, Math.min(8, availableParallelism(), Math.floor(totalmem() / 3e9))));
const pick = args.filter((a, i) => !a.startsWith("--") && !["--http", "--jobs"].includes(args[i - 1]));
const modules = pick.length ? pick : MODULES;
const FILE = CONFIG.repo("verify/ldlink/snapshot.json"), saved = existsSync(FILE) ? JSON.parse(readFileSync(FILE, "utf8")) : {};
const TIME = /^(Conversion finished at|Beginning analysis at|Analysis finished at|Total time elapsed:).*$/gm;
const json = v => JSON.stringify(v, (k, x) => (typeof x === "bigint" ? `${x}n` : typeof x === "string" ? x.replace(TIME, "$1 …") : x));
const hash = v => createHash("sha256").update(json(canon(v))).digest("hex").slice(0, 16);

/** every jobs-th case of each module from the k-th → { done: [[module, cases, [[index, name, hash]], ms]], http } */
async function share(k) {
  const ctx = await nodeContext(undefined, { http }), done = [];
  for (const m of modules) {
    const A = await import(`./adapters/${m}.js`), t0 = performance.now(), cases = await A.cases(ctx), got = [];
    for (let i = k; i < cases.length; i += jobs) got.push([i, cases[i].name, hash(await A.ours(ctx, cases[i]))]);
    done.push([m, cases.length, got, performance.now() - t0]);
  }
  return { done, http: { ...httpStats } };
}
if (process.env.SNAPSHOT_SHARE) { process.send(await share(+process.env.SNAPSHOT_SHARE)); process.exit(); }
/** share k in a process of its own; one that dies without an answer fails the run */
const child = k => new Promise((ok, bad) => {
  let answer;
  fork(fileURLToPath(import.meta.url), args, { env: { ...process.env, SNAPSHOT_SHARE: String(k) } }).on("message", m => { answer = m; })
    .on("exit", code => (answer ? ok(answer) : bad(new Error(`share ${k} ended without an answer (exit ${code})`))));
});
const shares = jobs > 1 ? await Promise.all(Array.from({ length: jobs }, (_, k) => child(k))) : [await share(0)];

const out = { ...saved }, totals = {};
modules.forEach((m, n) => {
  const got = shares.flatMap(s => s.done[n][2]).sort((a, b) => a[0] - b[0]).map(([, name, h]) => [name, h]);
  if (got.length !== shares[0].done[n][1]) throw new Error(`${m}: ${got.length} of ${shares[0].done[n][1]} cases ran`);
  const wantBy = new Map(saved[m] ?? []), differ = got.filter(([name, h]) => wantBy.get(name) !== h);
  totals[m] = { cases: got.length, same: got.length - differ.length, differ: differ.length,
    cpu_seconds: Math.round(shares.reduce((a, s) => a + s.done[n][3], 0) / 1000) };
  for (const [name] of differ.slice(0, 5)) console.log(JSON.stringify({ module: m, case: name, saved: wantBy.get(name) ?? null }));
  console.log(JSON.stringify({ module: m, ...totals[m] }));
  if (update) out[m] = got;
});
// one case per line, so a diff of snapshot.json names the cases that changed
const block = ([m, cs]) => ` ${JSON.stringify(m)}: [\n${cs.map(c => `  ${JSON.stringify(c)}`).join(",\n")}\n ]`;
const write = o => `{\n${Object.entries(o).map(block).join(",\n")}\n}\n`;
if (http) console.log(JSON.stringify({ http, requests: shares.reduce((a, s) => a + s.http.requests, 0),
  MB: +(shares.reduce((a, s) => a + s.http.bytes, 0) / 1e6).toFixed(1) }));
if (update) { writeFileSync(FILE, write(out)); console.log(`wrote ${FILE}`); }
else if (Object.values(totals).some(t => t.differ > 0)) process.exitCode = 1;
