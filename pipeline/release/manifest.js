// Build a manifest for a release directory: the one JSON the client reads first, holding only what it reads: every
// Parquet file's size and footer length, so each footer is one exact Range request and no file needs a size probe
// (src/core/source.js), and a listed file is known to exist (no request for an absent tier or partition).
// Version 4 drops the row groups v2 and v3 carried for pricing the rsID strategy, which seed and grow does not need
// (core/rsids.js; decisions.md); readers ignore them in older manifests.
// usage: node pipeline/release/manifest.js <releaseRoot>     → <releaseRoot>/manifest.json
import { readdirSync, statSync, writeFileSync } from "node:fs";
import { parquetMetadataAsync, asyncBufferFromFile } from "hyparquet";
import { useDataCwd } from "../../tools/config.js";
useDataCwd(); // data paths below are relative to LD_DATA (tools/config.js)

const [root] = process.argv.slice(2);
const walk = d => readdirSync(`${root}/${d}`, { withFileTypes: true }).flatMap(e =>
  e.isDirectory() ? walk(`${d}/${e.name}`) : e.name.endsWith(".parquet") ? [`${d}/${e.name}`] : []);
const files = {};
for (const name of readdirSync(root, { withFileTypes: true }).filter(e => e.isDirectory()).flatMap(e => walk(e.name)).sort()) {
  const path = `${root}/${name}`, m = await parquetMetadataAsync(await asyncBufferFromFile(path));
  files[name] = { byteLength: statSync(path).size, footer: { length: m.metadata_length + 8 } };
}
const manifest = { version: 4, created: new Date().toISOString(), files };
writeFileSync(`${root}/manifest.json`, JSON.stringify(manifest));
console.log(JSON.stringify({ files: Object.keys(files).length, bytes: JSON.stringify(manifest).length }));
