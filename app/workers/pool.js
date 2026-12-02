// A pool of pyramid workers: src/core/ld/pyramid.js splits the band into shares of equal pair counts, each worker
// (pyramid.js) computes one share's pixels, and the shares merge by pixel max. Rows with uncalled or haploid haplotypes
// (chrX males, '.') take the kernel's masked path; they split the same way. Every message carries an id and every
// reply echoes it, so pyramids running at once (a new run while one is in flight) never take each other's pixels.
import { pyramid as run } from "../../src/core/ld/pyramid.js";

/** a pool over make(k) → a Worker-like { postMessage, onmessage, onerror } (k: the share index); size: shares at most */
export function createPool({ make, size }) {
  const workers = [];
  let next = 0;
  function worker(k) {
    if (workers[k]) return workers[k];
    const w = make(k), waiting = new Map(); // id → { res, rej }
    w.onmessage = ({ data }) => {
      const p = waiting.get(data.id); if (!p) return; // a reply for a call that is gone
      waiting.delete(data.id); if (data.ok) p.res(data); else p.rej(new Error(data.error));
    };
    w.onerror = e => { for (const p of waiting.values()) p.rej(e?.error ?? new Error(e?.message ?? "worker error")); waiting.clear(); };
    return (workers[k] = { w, waiting });
  }
  /** a share's message → its pixels, in worker k */
  const call = (k, msg) => new Promise((res, rej) => {
    const { w, waiting } = worker(k), id = ++next;
    waiting.set(id, { res, rej });
    w.postMessage({ ...msg, id });
  });
  /**
   * @param rows [{ pos, haps, missing?, male_haploid? }] sorted by pos
   * @param q the pyramid query (src/core/ld/pyramid.js pixels: samples, haploidMales, hapIndexes, maxDist, threshold, stat,
   *   W, lo, hi, radius); ctx.ld.pyramid builds it
   * → { W, H, grid, bi, bj, pairs, evaluated, pruned, backend, workers, ms: { kernel (slowest share), aggregate, wall, merge } }
   */
  return (rows, q, { size: n = size } = {}) => run(rows, q, { size: n, call });
}

const SIZE = Math.max(1, Math.min(8, (globalThis.navigator?.hardwareConcurrency || 4) - 1));
/** the page's pool: module workers running pyramid.js */
export const pyramid = createPool({ size: SIZE, make: () => new Worker(new URL("./pyramid.js", import.meta.url), { type: "module" }) });
