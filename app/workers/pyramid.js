// Pyramid worker: one share of a region's pyramid (src/core/ld/pyramid.js pixels), for the pool in pool.js; the reply
// carries the message's id.
// Imports only the kernel and the pyramid module (both dependency-free), so it needs no import map.
import { loadKernel, KERNEL_WASM } from "../../src/core/ld/kernel.js";
import { pixels } from "../../src/core/ld/pyramid.js";

let kernel;
self.onmessage = async ({ data: q }) => {
  try {
    kernel ??= await loadKernel(new Uint8Array(await (await fetch(KERNEL_WASM)).arrayBuffer()));
    const r = pixels(kernel, q);
    self.postMessage({ ok: true, id: q.id, ...r }, [r.grid.buffer, r.bi.buffer, r.bj.buffer]);
  } catch (e) { self.postMessage({ ok: false, id: q.id, error: String(e?.stack ?? e) }); }
};
