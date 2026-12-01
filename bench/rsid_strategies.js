// How to locate a big rsID list (core/rsids.js), measured: bytes and reads (as they would go over HTTP) and wall time
// for three list shapes — one dense cluster, five clusters on different chromosomes, rsIDs scattered over the genome —
// and four strategies:
//   direct   every rsID looked up in the rsID index
//   sample   today's: 32 sampled rsIDs find the regions, a label scan there, the rest direct (core/rsids.js)
//   grow     seed and grow: look up the first unanswered rsID, scan the labels ±1 Mb around it, repeat; after
//            `patience` scans that answer fewer than `minYield` rsIDs, the rest go direct
//   grow+bracket  grow, then an unlabeled rsID between two answered input neighbours on one chromosome is looked for
//            in a dbSNP position scan between their positions (position-sorted lists), the rest direct
// Every strategy must answer like direct (checked). usage: node bench/rsid_strategies.js [--by-file]
import { asyncBufferFromFile, cachedAsyncBuffer } from "hyparquet";
import { compressors } from "hyparquet-compressors";
import { readFileSync } from "node:fs";
import { createSource } from "../src/core/source.js";
import { createDbsnp } from "../src/core/dbsnp.js";
import { createRsidLocator, expandManifest } from "../src/core/rsids.js";
import { createGenotypes } from "../src/core/genotypes.js";
import { rangeScan, sortedLookup } from "../src/core/parquet.js";
import { key, keyPos, tierPath } from "../src/core/genome.js";
import { RELEASE } from "../tools/config.js";

const manifest = expandManifest(JSON.parse(readFileSync(`${RELEASE}/manifest.json`, "utf8")));
const TIERS = ["common", "low", "rare"], WINDOW = 1_000_000;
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
const directOf = (db, list) => async idx => { const d = idx.length ? await db.byRsid(idx.map(i => list[i])) : new Map();
  return new Map(idx.map(i => { const x = (d.get(String(list[i])) ?? []).find(y => y.key37 != null);
    return [i, x ? { chrom: String(Number(x.chrom) === 23 ? "X" : Number(x.chrom)), pos: keyPos(x.key37) } : { found: false }]; })); };
async function labels(src, chrom, lo, hi) {
  const out = new Map();
  for (const t of TIERS) {
    const rel = tierPath("grch37", chrom, t); if (!manifest.files[rel]) continue;
    const { file, metadata } = await src.file(rel);
    const rows = await rangeScan({ file, metadata, column: "pos", lo, hi, columns: ["pos", "rsid", "rsid_source", "rsid_pos_delta"],
      compressors });
    for (const r of rows) if (r.rsid != null && [1, 3, 4].includes(r.rsid_source))
      out.set(String(r.rsid), { chrom, pos: r.pos + (r.rsid_pos_delta ?? 0) });
  }
  return out;
}
async function grow(list, { bracket = false, patience = 3, minYield = 4 } = {}) {
  const { src, db } = fresh(), direct = directOf(db, list), out = new Map(), dupFile = await src.file("dbsnp/duplicated_rsids.parquet");
  const dups = new Set((await sortedLookup({ ...dupFile, column: "rsid", keys: list, columns: ["rsid"], compressors })).rows
    .map(r => String(r.rsid)));
  const pending = list.map((_, i) => i).filter(i => !dups.has(String(list[i]))), scanned = [];
  let dry = 0;
  while (pending.length && dry < patience) {
    const seed = pending.shift(), r = (await direct([seed])).get(seed); out.set(seed, r);
    if (!r.chrom) continue;
    if (scanned.some(w => w.chrom === r.chrom && r.pos >= w.lo && r.pos <= w.hi)) continue; // a label it lacks: its window is read
    const w = { chrom: r.chrom, lo: r.pos - WINDOW, hi: r.pos + WINDOW }; scanned.push(w);
    const lab = await labels(src, w.chrom, w.lo, w.hi), before = pending.length;
    for (let k = pending.length - 1; k >= 0; k--) { const hit = lab.get(String(list[pending[k]])); if (hit) { out.set(pending[k], hit);
      pending.splice(k, 1); } }
    dry = before - pending.length < minYield ? dry + 1 : 0;
  }
  if (bracket && pending.length) { // between answered input neighbours on one chromosome: a dbSNP position scan there
    const near = i => { let a = i - 1, b = i + 1; while (a >= 0 && !out.get(a)?.chrom) a--;
      while (b < list.length && !out.get(b)?.chrom) b++;
      return [out.get(a), out.get(b)]; };
    const spans = [], left = [];
    for (const i of pending) { const [a, b] = near(i); if (a && b && a.chrom === b.chrom && Math.abs(b.pos - a.pos) < 50_000)
      spans.push({ i, chrom: a.chrom, lo: Math.min(a.pos, b.pos), hi: Math.max(a.pos, b.pos) }); else left.push(i); }
    for (const s of spans) {
      const f = await src.file(`dbsnp/grch37/chr${s.chrom}.parquet`);
      const docs = await rangeScan({ ...f, column: "key", lo: key(s.chrom, s.lo), hi: key(s.chrom, s.hi), columns: ["key", "rsid"],
        compressors });
      const d = docs.find(x => String(x.rsid) === String(list[s.i]));
      if (d) out.set(s.i, { chrom: s.chrom, pos: keyPos(d.key) }); else left.push(s.i);
    }
    pending.splice(0, pending.length, ...left);
  }
  const rest = [...pending, ...list.map((_, i) => i).filter(i => dups.has(String(list[i])))];
  for (const [i, r] of await direct(rest)) out.set(i, r);
  return out;
}
const STRATEGIES = {
  direct: async list => { const { db } = fresh(); return directOf(db, list)(list.map((_, i) => i)); },
  sample: async list => { const { src, db } = fresh(), loc = createRsidLocator({ manifest, file: src.file });
    const { results, labels: lab } = await loc.locate({ ids: list, build: "grch37", tiers: TIERS, direct: directOf(db, list) });
    return new Map([...results, ...lab]); },
  grow: list => grow(list),
  "grow+bracket": list => grow(list, { bracket: true }),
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
