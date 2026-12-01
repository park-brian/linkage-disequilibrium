// Locating a big rsID list cheaply, by seed and grow: lists are usually clustered (a locus, a fine-mapping set), so
// look the first unanswered rsID up directly, read the genotype files' rsID labels within ±1 Mb of it, and every
// listed rsID labelled there is answered without a lookup; repeat from the next unanswered one. After a few scans
// that answer almost nothing (a scattered list), the rest go direct. Duplicated rsIDs (more than one dbSNP doc) always
// go direct: which doc answers is the caller's rule. The direct lookup is the caller's (the parity resolver's
// find_one, or core/ld.js's every-doc read); a label answers only where it guarantees the rsID's one current doc at
// that position (rsid_source 1 vcf, 3 pos + type, 4 allele match; 2 is a merged VCF ID whose current doc may sit
// elsewhere). verify/data/planner.js checks grow == direct; bench/rsid_strategies.js measured it against the earlier
// sample-and-price strategy (decisions.md).
import { compressors } from "hyparquet-compressors";
import { rangeScan, sortedLookup } from "./parquet.js";
import { tierPath } from "./genome.js";

const LABEL_COLS = ["pos", "rsid", "rsid_source", "rsid_pos_delta"];
const GROW = {
  directMax: 32,      // lists up to this size resolve directly
  window: 1_000_000,  // labels read on each side of a seed
  // a scan (about 0.6 MB of labels over 2 Mb) pays for itself when it answers more rsIDs than its bytes buy as direct
  // lookups (10-40 KB each): after `patience` scans in a row answering fewer than minYield, the rest go direct.
  // Measured (decisions.md): a scattered list costs 4% more than direct, a clustered one 8-23 times less.
  patience: 2,
  minYield: 16,
};

/**
 * over file(rel) → { file, metadata } | null and has(rel) (the release lists the file; default: try it):
 * locate({ ids, build, tiers, direct, force }) with ids [BigInt | null] (null: not an rsID) and direct(indexes) →
 * Map(index → the caller's answer; found ones carry chrom and pos; found: false for none), force "direct" to skip
 * the scans → { results: Map(index → direct answer), labels: Map(index → { chrom, pos }), plan } (every index in one)
 */
export function createRsidLocator({ file, has = () => true }) {
  const tierFiles = (build, chrom, tiers) => tiers.map(t => tierPath(build, chrom, t)).filter(has);
  async function labels(build, chrom, lo, hi, tiers) {
    const out = new Map();
    await Promise.all(tierFiles(build, chrom, tiers).map(async rel => {
      const got = await file(rel); if (!got) return; // a tier with no file for this chromosome
      const { file: f, metadata } = got;
      for (const r of await rangeScan({ file: f, metadata, column: "pos", lo, hi, columns: LABEL_COLS, compressors }))
        if (r.rsid != null && (r.rsid_source === 1 || r.rsid_source === 3 || r.rsid_source === 4))
          out.set(String(r.rsid), { chrom, pos: r.pos + (r.rsid_pos_delta ?? 0) });
    }));
    return out;
  }

  async function locate({ ids, build, tiers, direct, force }) {
    const all = ids.map((_, i) => i), labelled = new Map();
    if (force === "direct" || ids.length <= GROW.directMax)
      return { results: await direct(all), labels: labelled, plan: { strategy: "direct", n: ids.length } };
    const dupFile = await file("dbsnp/duplicated_rsids.parquet"); // absent: no duplicates
    const dups = new Set(dupFile ? (await sortedLookup({ ...dupFile, column: "rsid", keys: ids.filter(x => x !== null), columns: ["rsid"],
      compressors })).rows.map(r => String(r.rsid)) : []);
    let pending = all.filter(i => ids[i] !== null && !dups.has(String(ids[i])));
    const results = new Map(), windows = [], plan = { strategy: "grow", n: ids.length, duplicated: dups.size, seeds: 0, scans: 0 };
    for (let dry = 0; pending.length && dry < GROW.patience;) {
      const seed = pending.shift(), r = (await direct([seed])).get(seed);
      results.set(seed, r); plan.seeds++;
      if (r.found === false || !r.chrom || r.pos == null) continue;
      if (windows.some(w => w.chrom === r.chrom && r.pos >= w.lo && r.pos <= w.hi)) continue; // read already: it has no label
      const w = { chrom: r.chrom, lo: r.pos - GROW.window, hi: r.pos + GROW.window };
      windows.push(w); plan.scans++;
      const lab = await labels(build, w.chrom, Math.max(0, w.lo), w.hi, tiers), before = pending.length;
      pending = pending.filter(i => { const hit = lab.get(String(ids[i])); if (hit) labelled.set(i, hit); return !hit; });
      dry = before - pending.length < GROW.minYield ? dry + 1 : 0;
    }
    const rest = all.filter(i => !results.has(i) && !labelled.has(i));
    plan.matchedByLabel = labelled.size; plan.leftoverDirect = rest.length;
    for (const [i, r] of await direct(rest)) results.set(i, r);
    return { results, labels: labelled, plan };
  }
  return { locate };
}
