// The region view (pyramid): the core's region pyramid (ctx.ld.pyramid: src/core/ld.js, core/ld/pyramid.js) computed in
// the worker pool, and the annotation tracks drawn above it. Runs in the engine (engine.js).
import { pyramid } from "./workers/pool.js";

const MAX_SPAN = 5_000_000, MAX_VARIANTS = 60_000;
const num = s => +s.replace(/[,_]/g, "");

/** a = the form: region ("chr:start-end" or a variant), width, pop, build, r2_d, tiers, maxDist, threshold, workers, tissues;
 *  room: the pixels across the page */
export async function region(ctx, a, room) {
  let chrom, lo, hi;
  const m = /^\s*(?:chr)?([0-9]{1,2}|X|Y)\s*:\s*([\d,_]+)\s*-\s*([\d,_]+)\s*$/i.exec(a.region);
  if (m) { chrom = m[1].toUpperCase(); lo = num(m[2]); hi = num(m[3]); }
  else {
    const v = (await ctx.planner.query({ build: a.build, inputs: [a.region.trim()] })).variants[0];
    if (!v?.found || v.pos == null) return { error: `${a.region} is not a region (chr:start-end) or a variant in dbSNP 155.` };
    chrom = v.chrom; lo = Math.max(0, v.pos - Math.round(a.width / 2)); hi = v.pos + Math.round(a.width / 2);
  }
  if (!(hi > lo)) return { error: "The region's end must be after its start." };
  if (hi - lo > MAX_SPAN) return { error: `Regions up to ${MAX_SPAN / 1e6} Mb, please.` };
  if (!a.tiers.length) return { error: "Choose at least one MAF tier." };

  const t0 = performance.now(), where = [a.build, chrom, lo, hi], scores = a.scores !== "no";
  let tData = null; // the time until the window's rows reach the pool (the tracks are read meanwhile)
  const run = (rows, q) => {
    tData = Math.round(performance.now() - t0); return pyramid(rows, q, a.workers > 0 ? { size: a.workers } : {});
  };
  const [ld, genes, recomb, gwas, eqtl, forge, regulome] = await Promise.all([
    ctx.ld.pyramid(chrom, lo, hi, { pop: a.pop, build: a.build, tiers: a.tiers, stat: a.r2_d === "r2" ? "r2" : "dprime",
      threshold: a.threshold, maxDist: a.maxDist, W: Math.min(1100, Math.max(600, room - 40)), maxVariants: MAX_VARIANTS, run })
      .catch(e => { if (e.count) return { tooMany: e.count }; throw e; }),
    ctx.genes(...where), ctx.recomb(...where), ctx.gwas(...where), ctx.eqtlRange(...where, a.tissues),
    scores ? ctx.forgeRange(...where) : null, scores ? ctx.regulomeRange(...where) : null]);
  if (ld.tooMany) return { error: `${ld.tooMany.toLocaleString()} variants: narrow the region or the tiers ` +
    `(up to ${MAX_VARIANTS.toLocaleString()}).` };
  if (ld.variants.length < 2) return { error: "Fewer than two 1000G variants in this region and tier." };
  return { ...ld, stat: a.r2_d, chrom, lo, hi, rows: ld.variants, labels: ld.variants.map(v => v.rsid ?? `${chrom}:${v.pos}`), genes,
    recomb, gwas, forge, regulome, eqtl: { rows: eqtl, tissues: a.tissues.length ? a.tissues.join(", ") : "none chosen" }, tData };
}
