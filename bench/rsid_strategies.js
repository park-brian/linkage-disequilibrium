// How to locate a big rsID list (core/rsids.js), measured: bytes and reads (as they would go over HTTP) and wall time
// for three list shapes — one dense cluster, five clusters on different chromosomes, rsIDs scattered over the genome —
// for every rsID looked up directly against the core's strategy (seed and grow); both must answer alike (checked).
// Direct lookups read the three columns core/ld.js uses; --all-columns: all five. --by-file: bytes per release file.
// The comparison that chose seed and grow (against sampling with manifest pricing, and against bracketing unlabelled
// rsIDs between input neighbours) is in decisions.md.
// usage: node bench/rsid_strategies.js [--by-file] [--all-columns]
import { asyncBufferFromFile, cachedAsyncBuffer } from "hyparquet";
import { readFileSync } from "node:fs";
import { createSource } from "../src/core/source.js";
import { createDbsnp } from "../src/core/dbsnp.js";
import { createRsidLocator } from "../src/core/rsids.js";
import { createGenotypes } from "../src/core/genotypes.js";
import { chromName, keyPos } from "../src/core/genome.js";
import { RELEASE } from "../tools/config.js";

const manifest = JSON.parse(readFileSync(`${RELEASE}/manifest.json`, "utf8"));
const TIERS = ["common", "low", "rare"];
let reads = 0, bytes = 0;
const byFile = new Map(); // bytes per release file, for --by-file
const open = async p => {
  const f = cachedAsyncBuffer(await asyncBufferFromFile(p)), rel = p.slice(RELEASE.length + 1).replace(/chr\w+/, "chr*");
  return { byteLength: f.byteLength, slice: (s, e) => { reads++; const n = (e ?? f.byteLength) - s; bytes += n;
    byFile.set(rel, (byFile.get(rel) ?? 0) + n); return f.slice(s, e); } }; };
const fresh = () => { const src = createSource(RELEASE, open, { exists: rel => !!manifest.files[rel] });
  return { src, db: createDbsnp(src) }; };

// the lists: rsIDs of 1000G rows (labels), in position order
const g = createGenotypes(fresh().src.file), ids = async (chrom, lo, hi, n, step = 1) => (await g.windowRows("grch37", chrom, lo, hi,
  ["common"])).filter(r => r.rsid != null).filter((_, i) => i % step === 0).slice(0, n).map(r => BigInt(r.rsid));
const LISTS = {
  "one cluster (2,000 in 1 Mb)": await ids("22", 30e6, 31e6, 2000),
  "five clusters (5 × 200)": (await Promise.all([["2", 217.8e6], ["6", 31e6], ["11", 69e6], ["17", 41e6], ["22", 30e6]]
    .map(([c, p]) => ids(c, p, p + 5e5, 200)))).flat(),
  "scattered (22 × 20, 5 Mb apart)": (await Promise.all(Array.from({ length: 22 }, (_, c) => Promise.all(Array.from({ length: 20 },
    (_, k) => ids(String(c + 1), 20e6 + k * 5e6, 20e6 + k * 5e6 + 2e5, 1)))))).flat(2),
};

/** every-doc direct lookup → Map(index → { chrom, pos } | { found: false }) (one doc per non-duplicated rsID) */
const COLS = process.argv.includes("--all-columns") ? undefined : ["rsid", "ref_rsid", "key37"]; // core/ld.js reads these three
const directOf = (db, list) => async idx => { const d = idx.length ? await db.byRsid(idx.map(i => list[i]), COLS) : new Map();
  return new Map(idx.map(i => { const x = (d.get(String(list[i])) ?? []).find(y => y.key37 != null);
    return [i, x ? { chrom: chromName(Number(BigInt(x.key37) / 1_000_000_000n)), pos: keyPos(x.key37) } : { found: false }]; })); };
const STRATEGIES = {
  direct: async list => { const { db } = fresh(); return directOf(db, list)(list.map((_, i) => i)); },
  core: async list => { const { src, db } = fresh(), loc = createRsidLocator({ file: src.file, has: rel => !!manifest.files[rel] });
    const { results, labels: lab } = await loc.locate({ ids: list, build: "grch37", tiers: TIERS, direct: directOf(db, list) });
    return new Map([...results, ...lab]); },
};
const same = (a, b) => [...b].every(([i, r]) => (r.chrom ? a.get(i)?.chrom === r.chrom && a.get(i)?.pos === r.pos : !a.get(i)?.chrom));
for (const [name, list] of Object.entries(LISTS)) {
  let truth;
  for (const [s, f] of Object.entries(STRATEGIES)) {
    reads = bytes = 0; byFile.clear(); const t0 = performance.now(), got = await f(list);
    truth ??= got;
    console.log(JSON.stringify({ list: name, n: list.length, strategy: s, MB: +(bytes / 1e6).toFixed(2), reads,
      ms: Math.round(performance.now() - t0),
      same: same(got, truth), ...(process.argv.includes("--by-file") ? { byFile: Object.fromEntries([...byFile].sort((x, y) => y[1] - x[1])
        .slice(0, 6).map(([k, v]) => [k, +(v / 1e6).toFixed(2)])) } : {}) }));
  }
}
