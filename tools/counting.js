// A local file opener that counts what it reads as a release read over HTTP would request it: every read below the
// cache is one Range request, tallied overall and by a label of the path (the file, or an area). For benches and
// verifiers that compare read paths by bytes.
// usage: const c = countingOpen({ label }); const pl = await openPlanner(root, c.open); … c.stats → { requests, bytes,
//   by: Map(label → bytes) }; c.reset()
import { openSync, readSync, fstatSync } from "node:fs";
import { cachedAsyncBuffer } from "hyparquet";

/** label(path) → the key bytes are tallied under (default: the path) */
export function countingOpen({ label = path => path } = {}) {
  const stats = { requests: 0, bytes: 0, by: new Map() };
  async function open(path) {
    const fd = openSync(path, "r"), byteLength = fstatSync(fd).size, key = label(path);
    return cachedAsyncBuffer({ byteLength, slice(s, e = byteLength) {
      stats.requests++; stats.bytes += e - s; stats.by.set(key, (stats.by.get(key) ?? 0) + e - s);
      const b = Buffer.allocUnsafe(e - s); readSync(fd, b, 0, e - s, s);
      return Promise.resolve(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
    } }, { minSize: 0 });
  }
  const reset = () => { stats.requests = 0; stats.bytes = 0; stats.by.clear(); };
  return { open, stats, reset };
}
