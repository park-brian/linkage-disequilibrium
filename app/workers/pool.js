// A pool of pyramid workers: src/core/ld/pyramid.js splits the band into shares of equal pair counts, each worker
// (pyramid.js) computes one share's pixels, and the shares merge by pixel max. Rows with uncalled or haploid haplotypes
// (chrX males, '.') take the kernel's masked path; they split the same way.
import { pyramid as run } from "../../src/core/ld/pyramid.js";

const SIZE = Math.max(1, Math.min(8, (navigator.hardwareConcurrency || 4) - 1));
const workers = [];
const worker = k => (workers[k] ??= new Worker(new URL("./pyramid.js", import.meta.url), { type: "module" }));
/** a share's message → its pixels, in worker k */
export const call = (k, msg) => new Promise((res, rej) => {
  const w = worker(k);
  w.onmessage = ({ data }) => (data.ok ? res(data) : rej(new Error(data.error))); w.onerror = e => rej(e);
  w.postMessage(msg);
});

/**
 * @param rows [{ pos, haps, missing?, male_haploid? }] sorted by pos
 * @param q { samples, haploidMales, hapIndexes, maxDist, threshold, stat, W, lo, hi, radius }
 * → { W, H, grid, bi, bj, pairs, evaluated, pruned, backend, workers, ms: { kernel (slowest share), aggregate, merge } }
 */
export const pyramid = (rows, q, { size = SIZE } = {}) => run(rows, q, { size, call });
