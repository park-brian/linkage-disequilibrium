// A pool of pyramid workers: src/core/ld/pyramid.js splits the band into shares of equal pair counts, each worker
// (pyramid.js) computes one share's pixels, and the shares merge by pixel max. Rows with uncalled or haploid haplotypes
// (chrX males, '.') take the kernel's masked path; they split the same way.
import { pyramid as run } from "../../src/core/ld/pyramid.js";
import { caller } from "./call.js";

/** a pool over make(k) → a Worker-like (k: the share index); size: shares at most */
export function createPool({ make, size }) {
  const workers = []; // k → its call (call.js)
  const call = (k, share) => (workers[k] ??= caller(make(k)))(share);
  /**
   * @param rows [{ pos, haps, missing?, male_haploid? }] sorted by pos
   * @param q the pyramid query (src/core/ld/pyramid.js pixels: samples, haploidMales, hapIndexes, maxDist, threshold, stat,
   *   W, lo, hi, radius); ctx.ld.pyramid builds it
   * → { W, H, grid, bi, bj, pairs, evaluated, pruned, backend, workers, ms: { kernel (slowest share), aggregate, wall, merge } }
   */
  return (rows, q, { size: n = size } = {}) => run(rows, q, { size: n, call });
}

const SIZE = Math.max(1, Math.min(8, (globalThis.navigator?.hardwareConcurrency || 4) - 1));
/** module workers running pyramid.js */
export const pyramid = createPool({ size: SIZE, make: () => new Worker(new URL("./pyramid.js", import.meta.url), { type: "module" }) });
