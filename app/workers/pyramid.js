// Pyramid worker: one share of a region's pyramid (src/core/ld/pyramid.js pixels), for the pool in pool.js.
// Imports only the kernel, the pyramid module and call.js (all dependency-free).
import { loadKernel, KERNEL_WASM } from "../../src/core/ld/kernel.js";
import { pixels } from "../../src/core/ld/pyramid.js";
import { answer } from "./call.js";

let kernel;
answer(async share => {
  kernel ??= await loadKernel(new Uint8Array(await (await fetch(KERNEL_WASM)).arrayBuffer()));
  return pixels(kernel, share);
}, r => [r.grid.buffer, r.bi.buffer, r.bj.buffer]);
