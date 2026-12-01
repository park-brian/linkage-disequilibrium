// What a direct rsID lookup costs under a layout of the rsID index (dbsnp/rsid/part-*.parquet): bytes and reads, as
// they would go over HTTP, for rsIDs scattered over the genome (one per 5 Mb, from the genotype labels) and for a
// clustered set, read with the three columns core/ld.js uses. Roots are release roots (relative to LD_DATA) holding
// those partitions, e.g. scratch builds by pipeline/dbsnp/build.js with LD_ROW_GROUP / LD_PAGE_SIZE; only rsIDs of
// partitions every root has are used. usage: node bench/rsid_index.js <root>...
import { asyncBufferFromFile, cachedAsyncBuffer } from "hyparquet";
import { existsSync, readdirSync } from "node:fs";
import { createSource } from "../src/core/source.js";
import { createDbsnp } from "../src/core/dbsnp.js";
import { createGenotypes } from "../src/core/genotypes.js";
import { RELEASE, useDataCwd } from "../tools/config.js";
useDataCwd();

const roots = process.argv.slice(2);
const parts = roots.map(r => new Set(readdirSync(`${r}/dbsnp/rsid`).filter(f => f.endsWith(".parquet")).map(f => +f.slice(5, 7))));
const shared = id => parts.every(s => s.has(Number(id >> 26n)));
const g = createGenotypes(createSource(RELEASE, async p => cachedAsyncBuffer(await asyncBufferFromFile(p))).file);
const labels = async (c, lo, hi) => (await g.windowRows("grch37", c, lo, hi, ["common"])).filter(r => r.rsid != null)
  .map(r => BigInt(r.rsid));
const scattered = [], clustered = (await labels("22", 30e6, 31e6)).filter(shared).slice(0, 500);
for (let c = 1; c <= 22; c++) for (let k = 0; k < 30; k++) {
  const id = (await labels(String(c), 10e6 + k * 5e6, 10e6 + k * 5e6 + 2e5)).find(shared); if (id) scattered.push(id);
}
for (const root of roots) for (const [name, ids] of [["scattered", scattered], ["clustered", clustered]]) {
  if (!existsSync(`${root}/dbsnp/rsid`)) continue;
  let reads = 0, bytes = 0;
  const open = async p => { const f = cachedAsyncBuffer(await asyncBufferFromFile(p));
    return { byteLength: f.byteLength, slice: (s, e) => { reads++; bytes += (e ?? f.byteLength) - s; return f.slice(s, e); } }; };
  const db = createDbsnp(createSource(root, open)), t0 = performance.now();
  const got = await db.byRsid(ids, ["rsid", "ref_rsid", "key37"]);
  console.log(JSON.stringify({ root, list: name, n: ids.length, found: got.size, KB_per_rsid: Math.round(bytes / ids.length / 1e3),
    MB: +(bytes / 1e6).toFixed(2), reads, ms: Math.round(performance.now() - t0) }));
}
