// Round trips: how many reads a cold run waits for one after another. Over a network that waiting outweighs the
// computing, and nothing else notices when it grows. Reads are held until no new one is asked for, then answered
// together: each release is one round trip, however long a real one takes.
// usage: node test/depth.test.js --print      (the table, without the budgets)
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { RELEASE } from "../tools/config.js";

const needData = { skip: process.env.LD_SKIP_DATA === "1" && "LD_SKIP_DATA=1" };
/** turns of the event loop with no new read, and none still on the disk, before a round trip is answered. Turns, not ms:
 *  decoding can hold the loop for longer than any wait worth choosing, and is one turn however slow the machine. */
const QUIET = 4;

/** an opener whose reads are answered in waves → { open, count() → { trips, requests, MB } } */
async function inWaves() {
  const { asyncBufferFromFile } = await import("hyparquet"), { cached, coalesce } = await import("../src/core/parquet.js");
  let held = [], quiet = 0, onDisk = 0, ticking = false, trips = 0, requests = 0, bytes = 0;
  function tick() {
    if (!onDisk && ++quiet > QUIET) { const now = held; held = []; quiet = 0; trips++; for (const go of now) go(); }
    ticking = onDisk > 0 || held.length > 0;
    if (ticking) setTimeout(tick, 1);
  }
  const disk = async work => {
    onDisk++; quiet = 0;
    try { return await work; } finally { onDisk--; quiet = 0; }
  };
  const open = async path => {
    const f = await disk(asyncBufferFromFile(path));
    return cached(coalesce({ byteLength: f.byteLength, async slice(s, e = f.byteLength) {
      requests++; bytes += e - s; const got = await disk(f.slice(s, e));
      await new Promise(go => { held.push(go); if (!ticking) { ticking = true; setTimeout(tick, 1); } });
      return got;
    } }));
  };
  return { open, count: () => ({ trips, requests, MB: +(bytes / 1e6).toFixed(1) }) };
}

const EX = ["rs13426489", "rs4442975", "rs13387042", "rs13412666", "rs6721996", "rs12465506", "rs12613955", "rs12620095"];
const base = { pop: "CEU", build: "grch37" };
const RUNS = {
  ldpair: [{ ...base, var1: "rs1421085", var2: "rs9939609" }], ldpop: [{ ...base, var1: "rs1421085", var2: "rs9939609" }],
  ldmatrix: [{ ...base, inputs: EX }], ldhap: [{ ...base, snps: EX }], snpclip: [{ ...base, snps: EX.join("\n") }],
  ldtrait: [{ ...base, snps: EX.join("\n") }], ldexpress: [{ ...base, snps: "rs3\nrs12465506", tissues: "Whole_Blood+Lung" }],
  ldproxy: [{ ...base, var: "rs3" }, { plot: true }],
  ldassoc: [{ ...base, pop: "EUR", text: () => readFileSync(`${RELEASE}/examples/prostate_example_grch37.txt`, "utf8"),
    columns: ["chr", "pos", "p"], region: "variant", origin: "rs7837688", window: 100000 }, { plot: true }],
};
async function depth(name) {
  const { loadKernel, KERNEL_WASM } = await import("../src/core/ld/kernel.js");
  const { createContext } = await import("../src/parity/ldlink/context.js");
  const port = (await import(`../src/parity/ldlink/${name}.js`))[name], waves = await inWaves();
  const [a, ...rest] = RUNS[name], args = a.text instanceof Function ? { ...a, text: a.text() } : a;
  const ctx = await createContext({ root: RELEASE, open: waves.open, kernel: await loadKernel(readFileSync(KERNEL_WASM)),
    manifest: JSON.parse(readFileSync(`${RELEASE}/manifest.json`, "utf8")) });
  const o = await port(ctx, args, ...rest); assert.ok(!o?.error, `${name}: ${o?.error}`);
  return waves.count();
}
/** round trips allowed: as measured (2026-12-30), the same on a busy machine; LDproxy takes 12 or 13, as its early reads
 *  race the others. Lower a number when a port improves; a higher one needs a reason. */
const BUDGET = { ldpair: 8, ldpop: 8, ldmatrix: 8, ldhap: 8, snpclip: 8, ldtrait: 10, ldexpress: 15, ldproxy: 13, ldassoc: 8 };
if (process.argv.includes("--print")) for (const name of Object.keys(RUNS)) console.log(name.padEnd(10), JSON.stringify(await depth(name)));
else test("round trips: no port waits for more reads in turn than its budget", needData, async () => {
  for (const [name, trips] of Object.entries(BUDGET)) {
    const got = await depth(name); assert.ok(got.trips <= trips, `${name}: ${got.trips} round trips, budget ${trips}`);
  }
});
