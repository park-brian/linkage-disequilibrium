// Asking early. A run learns what it needs step by step, and over a network each step waits a round trip. Decoded pages
// are kept (parquet.js), so the reads a run will need can be started the moment its position is known, and not waited
// for: the code that needs them asks as before and finds them in memory, or on their way. A guess is only a guess: a
// wrong one costs bytes, a failed one is forgotten and the real read tries again and reports. Results cannot change.
//   early(build, chrom, lo, hi, ["genotypes", "dbsnp", …TRACKS names]) → nothing
import { compressors } from "hyparquet-compressors";
import { warmRange } from "./parquet.js";
import { BUILDS, key as gkey, tierPath } from "./genome.js";
import { ROW_COLS, TIERS } from "./genotypes.js";
import { TRACKS, MAX_TRANSCRIPT } from "./annotations.js";

/** over a source's file(rel) → { file, metadata } | null */
export function createEarly(file) {
  async function ask(rel, column, lo, hi, columns) {
    const f = await file(rel); if (!f) return;
    const has = new Set(f.metadata.schema.map(s => s.name));
    await warmRange({ ...f, column, lo, hi, columns: columns.filter(c => has.has(c)), compressors });
  }
  async function askAll(build, chrom, lo, hi, what) {
    const from = Math.max(0, lo), dir = BUILDS[build].positions;
    await Promise.all(what.flatMap(w => {
      if (w === "genotypes") return TIERS.map(t => ask(tierPath(build, chrom, t), "pos", from, hi, [...ROW_COLS, "vcf_id"]));
      const [rel, columns] = w === "dbsnp" ? [`dbsnp/${dir}/chr${chrom}.parquet`, ["rsid", "function"]]
        : [`annotations/${dir}/${TRACKS[w].file}.parquet`, TRACKS[w].columns];
      return ask(rel, "key", gkey(chrom, w === "genes" ? Math.max(0, lo - MAX_TRANSCRIPT) : from), gkey(chrom, hi), ["key", ...columns]);
    }));
  }
  return (...args) => { askAll(...args).catch(() => {}); };
}
