// Locating a big rsID list cheaply (moved from src/parity/planner.js, where it was calibrated in the restructure):
// a sample of the list is looked up directly to find its regions, the genotype files' rsID labels there answer most
// of the rest in one scan, and what is left goes direct — chosen only when the manifest prices the scan below the
// direct lookups. Duplicated rsIDs (more than one dbSNP doc) always go direct: which doc answers is the caller's rule.
// The direct lookup is the caller's (the parity resolver's find_one, or core/ld.js's every-doc read); a label answers
// only where it guarantees the rsID's one current doc at that position (rsid_source 1 vcf, 3 pos + type, 4 allele
// match; 2 is a merged VCF ID whose current doc may sit elsewhere). verify/data/planner.js checks hybrid == direct.
import { parquetRead } from "hyparquet";
import { compressors } from "hyparquet-compressors";
import { sortedLookup } from "./parquet.js";
import { tierPath } from "./genome.js";
import { groupBy } from "./collect.js";

const LABEL_COLS = ["pos", "rsid", "rsid_source", "rsid_pos_delta"];
/** the genotype columns whose per-row-group sizes the manifest carries (what the strategy prices) */
export const PRICED_COLUMNS = LABEL_COLS;
// cost-model constants (bytes)
const COST = {
  rsidPage: 8_000,         // pages read per rsID key across the 5 rsID-index columns
  clusterGap: 2_000_000,   // positions closer than this form one region
  hybridSample: 32,        // rsIDs resolved directly to discover regions
  directMax: 32,           // lists up to this size always resolve directly
};

/**
 * The manifest's row groups as objects { min, max, keyIndex?, payloadOffsetIndex?, colBytes? }. Versions 2 and 3
 * store them column-wise ({ min: [...], max: [...], ..., colBytes: { pos: [...], ... } }), and v3 only for the genotype
 * and rsID index files; version 1 as objects (bucket v4/).
 */
export function expandManifest(m) {
  if ((m.version ?? 1) < 2) return m;
  const files = {};
  for (const [path, f] of Object.entries(m.files)) {
    const R = f.rowGroups;
    if (!R) { files[path] = f; continue; } // v3: no row groups where nothing is priced
    const cb = R.colBytes && Object.entries(R.colBytes);
    files[path] = { ...f, rowGroups: R.min.map((min, g) => ({
      // null min / max = no key statistics (v1 leaves them out)
      min: min ?? undefined, max: R.max[g] ?? undefined, keyIndex: R.keyIndex?.[g] ?? null,
      ...(R.payloadOffsetIndex ? { payloadOffsetIndex: R.payloadOffsetIndex[g] } : {}),
      ...(cb ? { colBytes: Object.fromEntries(cb.map(([c, v]) => [c, v[g]])) } : {}),
    })) };
  }
  return { ...m, files };
}

/**
 * over an expanded manifest and file(rel) → { file, metadata } | null:
 * locate({ ids, build, tiers, direct, force }) with ids [BigInt | null] (null: not an rsID) and direct(indexes) →
 * Map(index → the caller's answer; found ones carry chrom and pos), force "direct" to skip the strategy
 * → { results: Map(index → direct answer), labels: Map(index → { chrom, pos }), plan } (every non-null id in one of them)
 */
export function createRsidLocator({ manifest, file }) {
  const tierFiles = (build, chrom, tiers) => tiers.map(t => tierPath(build, chrom, t)).filter(p => manifest.files[p]);
  // estimated compressed bytes of `cols` for rows with lo <= pos <= hi: the footer, the touched row groups' offset
  // indexes of those columns (approximated by the payload / key offset-index length), and their pages prorated by span
  function scanBytes(path, lo, hi, cols) {
    const f = manifest.files[path];
    let b = f.footer.length;
    for (const rg of f.rowGroups) {
      if (rg.max < lo || rg.min > hi) continue;
      b += (rg.payloadOffsetIndex?.[1] ?? rg.keyIndex?.[3] ?? 0) * cols.length;
      const span = Math.max(1, rg.max - rg.min), frac = Math.min(1, (Math.min(hi, rg.max) - Math.max(lo, rg.min) + 1) / span);
      for (const c of cols) b += (rg.colBytes?.[c] ?? 0) * frac;
    }
    return b;
  }
  // Direct rsID lookups: per partition file touched, its footer; per row group touched, the offset indexes of the
  // 5 read columns (~keyIndex offset-index length x 5) plus the key column index; per key, one page of each column.
  function directRsidBytes(ids) {
    const parts = groupBy(ids.filter(id => id !== null).map(id => [Number(id >> 26n), Number(id)]), ([p]) => p);
    let b = 0;
    for (const [p, xs] of parts) {
      const f = manifest.files[`dbsnp/rsid/part-${String(p).padStart(2, "0")}.parquet`]; if (!f) continue;
      b += f.footer.length;
      const touched = new Set();
      for (const [, k] of xs) { const g = f.rowGroups.findIndex(rg => k >= rg.min && k <= rg.max); if (g >= 0) touched.add(g); }
      for (const g of touched) { const ki = f.rowGroups[g].keyIndex; if (ki) b += ki[1] + ki[3] * 5; }
      b += xs.length * COST.rsidPage;
    }
    return b;
  }
  /** positions → regions [lo, hi] of positions closer than COST.clusterGap */
  function clusters(positions) {
    const out = [];
    for (const p of [...new Set(positions)].sort((a, b) => a - b)) {
      const c = out.at(-1);
      if (c && p - c.hi <= COST.clusterGap) c.hi = p; else out.push({ lo: p, hi: p });
    }
    return out;
  }
  async function labelRows(path, lo, hi) {
    const { file: f, metadata } = await file(path);
    let rows = [];
    await parquetRead({ file: f, metadata, compressors, rowFormat: "object", columns: LABEL_COLS, utf8: false,
      filter: { pos: { $gte: lo, $lte: hi } }, onComplete: r => { rows = r; } });
    return rows;
  }

  async function locate({ ids, build, tiers, direct, force }) {
    const all = ids.map((_, i) => i), labels = new Map();
    if (force === "direct" || (!force && ids.length <= COST.directMax))
      return { results: await direct(all), labels, plan: { strategy: "direct", n: ids.length,
        predicted: Math.round(directRsidBytes(ids)) } };
    const dupFile = await file("dbsnp/duplicated_rsids.parquet"); // absent: no duplicates
    const dupRows = dupFile ? (await sortedLookup({ ...dupFile, column: "rsid", keys: ids.filter(x => x !== null), columns: ["rsid"],
      compressors })).rows : [];
    const dups = new Set(dupRows.map(r => String(r.rsid)));
    const eligible = all.filter(i => ids[i] !== null && !dups.has(String(ids[i])));
    // discover regions from a sample
    const step = Math.max(1, Math.floor(eligible.length / COST.hybridSample));
    const sample = eligible.filter((_, k) => k % step === 0).slice(0, COST.hybridSample), res = await direct(sample);
    const found = [...res.values()].filter(r => r.found !== false && r.chrom && r.pos != null);
    const regions = [...groupBy(found, r => r.chrom)].flatMap(([chrom, rs]) => clusters(rs.map(r => r.pos))
      .map(c => ({ chrom, lo: c.lo - COST.clusterGap / 2, hi: c.hi + COST.clusterGap / 2 })));
    const scanCost = regions.reduce((a, g) => a + tierFiles(build, g.chrom, tiers)
      .reduce((b, f) => b + scanBytes(f, g.lo, g.hi, LABEL_COLS), 0), 0);
    const sampleCost = directRsidBytes(sample.map(i => ids[i])),
      dupCost = manifest.files["dbsnp/duplicated_rsids.parquet"]?.byteLength ?? 0;
    const directCost = directRsidBytes(eligible.filter(i => !sample.includes(i)).map(i => ids[i]));
    const plan = { n: ids.length, duplicated: dups.size, sample: sample.length, regions: regions.length,
      scanPredicted: Math.round(scanCost), directPredicted: Math.round(directCost), fixedPredicted: Math.round(sampleCost + dupCost) };
    if (!force && scanCost >= directCost) {
      plan.strategy = "direct"; plan.directPredicted = Math.round(directRsidBytes(ids) + dupCost);
      return { results: await direct(all), labels, plan };
    }
    plan.strategy = "hybrid";
    const label = new Map();
    await Promise.all(regions.flatMap(g => tierFiles(build, g.chrom, tiers).map(async f => {
      for (const r of await labelRows(f, g.lo, g.hi))
        if (r.rsid != null && (r.rsid_source === 1 || r.rsid_source === 3 || r.rsid_source === 4))
          label.set(String(r.rsid), { chrom: g.chrom, pos: r.pos + (r.rsid_pos_delta ?? 0) });
    })));
    const left = [];
    for (const i of all) {
      if (res.has(i)) continue;
      const hit = ids[i] !== null && !dups.has(String(ids[i])) ? label.get(String(ids[i])) : undefined;
      if (hit) labels.set(i, hit); else left.push(i);
    }
    plan.matchedByLabel = labels.size; plan.leftoverDirect = left.length;
    plan.leftoverPredicted = Math.round(directRsidBytes(left.map(i => ids[i])));
    const results = new Map(res);
    for (const [i, r] of await direct(left)) results.set(i, r);
    return { results, labels, plan };
  }
  return { locate };
}
