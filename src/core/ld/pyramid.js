// The LD pyramid of a region: LD for every pair within maxDist (the kernel's band path), aggregated to screen pixels.
// Pair (i, j) sits at x = midpoint, y = half the distance (a 45° pyramid on the genomic axis); a pixel shows the
// strongest pair that lands on it (ties: the smallest (i, j), so the result does not depend on processing order),
// splatted to `radius` pixels when variants are sparse so cells touch. The band's first-variant rows split into shares
// of equal pair counts (each share needs only its rows plus those within maxDist after it), computed one after another
// here or in parallel by a caller's `call` (app/workers/pool.js: Web Workers), and merged by pixel max.
// Imports nothing (workers load it beside the kernel, without an import map).

/** rows sorted by pos → shares [{ r0, r1, end }]: first rows [r0, r1), rows [r0, end) needed; at least minPairs each */
export function shares(pos, maxDist, size, minPairs = 2e6) {
  const n = pos.length, cnt = new Float64Array(n); // pairs per first row (j > i within maxDist), by two pointers
  for (let i = 0, j = 0; i < n; i++) { if (j < i + 1) j = i + 1; while (j < n && pos[j] - pos[i] <= maxDist) j++; cnt[i] = j - i - 1; }
  const total = cnt.reduce((a, b) => a + b, 0), k = Math.max(1, Math.min(size, Math.ceil(total / minPairs)));
  const cuts = [0]; let acc = 0;
  for (let i = 0; i < n && cuts.length < k; i++) { acc += cnt[i]; if (acc >= (total * cuts.length) / k) cuts.push(i + 1); }
  cuts.push(n);
  const out = [];
  for (let s = 0; s + 1 < cuts.length; s++) {
    const r0 = cuts[s], r1 = cuts[s + 1]; if (r1 <= r0) continue;
    let end = r1; while (end < n && pos[end] - pos[r1 - 1] <= maxDist) end++;
    out.push({ r0, r1, end });
  }
  return out;
}

/**
 * one share's pixels: q = { rows, samples, haploidMales: [i], hapIndexes, maxDist, threshold, stat, W, lo, hi, radius,
 * offset (the share's first row in the region), range: [r0, r1) within q.rows } → { W, H, grid, bi, bj, pairs,
 * evaluated, pruned, backend, ms }
 */
export function pixels(kernel, q) {
  const t0 = performance.now();
  const p = kernel.prepare(q.rows, { samples: q.samples, haploidMales: new Set(q.haploidMales), hapIndexes: q.hapIndexes });
  try {
    const b = kernel.band(p, { maxDist: q.maxDist, threshold: q.threshold, stat: q.stat, prune: true,
      ...(q.range ? { rows: q.range } : {}) });
    const t1 = performance.now();
    const { W, lo, hi } = q, span = Math.max(1, hi - lo), H = Math.ceil(((q.maxDist / 2) / span) * W) + 1;
    const grid = new Float32Array(W * H).fill(-1), bi = new Int32Array(W * H), bj = new Int32Array(W * H);
    const pos = q.rows.map(r => r.pos), val = q.stat === "r2" ? b.r2 : b.dprime, R = q.radius, off = q.offset ?? 0;
    for (let k = 0; k < b.count; k++) {
      const li = b.i[k], lj = b.j[k], i = li + off, j = lj + off, v = val[k], a = pos[li], c = pos[lj]; // i, j: region indexes
      const x = Math.round((((a + c) / 2 - lo) / span) * W), y = Math.round((((c - a) / 2) / span) * W);
      for (let dy = -R; dy <= R; dy++) for (let dx = -R; dx <= R; dx++) {
        const xx = x + dx, yy = y + dy; if (xx < 0 || xx >= W || yy < 0 || yy >= H) continue;
        const o = yy * W + xx;
        if (v > grid[o] || (v === grid[o] && (i < bi[o] || (i === bi[o] && j < bj[o])))) { grid[o] = v; bi[o] = i; bj[o] = j; }
      }
    }
    return { W, H, grid, bi, bj, pairs: b.count, evaluated: b.evaluated, pruned: b.pruned, backend: kernel.backend,
      ms: { kernel: Math.round(t1 - t0), aggregate: Math.round(performance.now() - t1) } };
  } finally { kernel.reset(); }
}

/**
 * the whole pyramid: rows [{ pos, haps, missing?, male_haploid? }] sorted by pos, q as pixels() without rows / offset /
 * range; size shares at most (each at least minPairs pairs); call(share index, message) → a share's pixels (default: in
 * this thread on `kernel`)
 * → { W, H, grid, bi, bj, pairs, evaluated, pruned, backend, workers, ms: { kernel (slowest share), aggregate, wall, merge } }
 */
export async function pyramid(rows, q, { size = 1, minPairs, kernel, call = async (_, m) => pixels(kernel, m) } = {}) {
  const parts = shares(rows.map(r => r.pos), q.maxDist, size, minPairs), t0 = performance.now();
  const got = await Promise.all(parts.map(({ r0, r1, end }, s) => call(s, { ...q, rows: rows.slice(r0, end), offset: r0,
    range: [0, r1 - r0] })));
  const t1 = performance.now(), { W, H, grid, bi, bj } = got[0];
  for (let s = 1; s < got.length; s++) { // max per pixel; ties: the smallest (i, j), as within a share
    const g = got[s].grid, pi = got[s].bi, pj = got[s].bj;
    for (let o = 0; o < g.length; o++)
      if (g[o] > grid[o] || (g[o] === grid[o] && g[o] >= 0 && (pi[o] < bi[o] || (pi[o] === bi[o] && pj[o] < bj[o])))) {
        grid[o] = g[o]; bi[o] = pi[o]; bj[o] = pj[o];
      }
  }
  const sum = key => got.reduce((a, p) => a + p[key], 0);
  return { W, H, grid, bi, bj, pairs: sum("pairs"), evaluated: sum("evaluated"), pruned: sum("pruned"), backend: got[0].backend,
    workers: got.length, ms: { kernel: Math.max(...got.map(p => p.ms.kernel)), aggregate: Math.max(...got.map(p => p.ms.aggregate)),
      wall: Math.round(t1 - t0), merge: Math.round(performance.now() - t1) } };
}
