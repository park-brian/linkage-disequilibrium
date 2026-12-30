// The pyramid worker pool (app/workers/pool.js) with fake workers that answer out of order: two pyramids at once each
// get their own pixels (the old pool, one onmessage per worker, gave the later run the earlier run's), and a failing
// share rejects only its own call. Synthetic rows; no release needed.
import { test } from "node:test";
import assert from "node:assert/strict";
import { jsKernel } from "../src/core/ld/kernel.js";
import { pixels, pyramid } from "../src/core/ld/pyramid.js";
import { createPool } from "../app/workers/pool.js";

const SAMPLES = 40, HBYTES = Math.ceil((2 * SAMPLES) / 8);
let seed = 7; const rnd = () => ((seed = (seed * 1103515245 + 12345) >>> 0) / 2 ** 32);
const rowsOf = (n, step) => Array.from({ length: n }, (_, i) => ({ pos: 1000 + i * step,
  haps: Uint8Array.from({ length: HBYTES }, () => Math.floor(rnd() * 256)) }));
const query = (rows, stat) => ({ samples: SAMPLES, haploidMales: [], hapIndexes: Array.from({ length: 2 * SAMPLES }, (_, i) => i),
  maxDist: 5000, threshold: 0, stat, W: 120, lo: rows[0].pos, hi: rows.at(-1).pos, radius: 0 });

/** a Worker-like that answers after delay(msg) ms with pixels on its own kernel, or fails when fail(msg) */
function fakeWorker({ delay, fail = () => false }) {
  const kernel = jsKernel(), w = {
    postMessage({ id, message }) {
      setTimeout(() => w.onmessage({ data: fail(message) ? { id, error: { message: "share failed", stack: "" } }
        : { id, value: pixels(kernel, message) } }), delay(message));
    },
  };
  return w;
}

test("pool: pyramids at once each get their own pixels", async () => {
  const a = rowsOf(120, 40), b = rowsOf(90, 55), qa = query(a, "r2"), qb = query(b, "dprime");
  // the first run's replies arrive last
  const run = createPool({ size: 3, make: () => fakeWorker({ delay: m => (m.stat === "r2" ? 40 : 5) }) });
  const [ga, gb] = await Promise.all([run(a, qa, { size: 3 }), run(b, qb, { size: 3 })]);
  const kernel = jsKernel(), [wa, wb] = [await pyramid(a, qa, { kernel }), await pyramid(b, qb, { kernel })];
  for (const [got, want] of [[ga, wa], [gb, wb]]) {
    assert.deepEqual([got.W, got.H, got.pairs], [want.W, want.H, want.pairs]);
    assert.ok(got.grid.every((v, k) => v === want.grid[k] && got.bi[k] === want.bi[k] && got.bj[k] === want.bj[k]), "same pixels");
  }
});

test("pool: a failing share rejects its own call only", async () => {
  const a = rowsOf(60, 40), b = rowsOf(60, 40), qa = query(a, "r2"), qb = query(b, "dprime");
  const run = createPool({ size: 1, make: () => fakeWorker({ delay: () => 5, fail: m => m.stat === "dprime" }) });
  const [ra, rb] = await Promise.allSettled([run(a, qa), run(b, qb)]);
  assert.equal(ra.status, "fulfilled");
  assert.equal(rb.status, "rejected"); assert.match(String(rb.reason), /share failed/);
});
