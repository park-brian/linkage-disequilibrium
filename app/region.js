// The region view (pyramid): the core's region pyramid (ctx.ld.pyramid: src/core/ld.js, core/ld/pyramid.js) computed in
// the worker pool, under the annotation tracks read on the page.
import { pyramid } from "./workers/pool.js";
import { join } from "./render.js";

const MAX_SPAN = 5_000_000, MAX_VARIANTS = 60000;
const num = s => +s.replace(/[,_]/g, "");

/** a = the form: region ("chr:start-end" or a variant), width, pop, build, r2_d, tiers, maxDist, threshold, workers, tissues */
export async function region(ctx, a, width) {
  let chrom, lo, hi;
  const m = /^\s*(?:chr)?([0-9]{1,2}|X|Y)\s*:\s*([\d,_]+)\s*-\s*([\d,_]+)\s*$/i.exec(a.region);
  if (m) { chrom = m[1].toUpperCase(); lo = num(m[2]); hi = num(m[3]); }
  else {
    const v = (await ctx.planner.query({ build: a.build, inputs: [a.region.trim()] })).variants[0];
    if (!v?.found || v.pos == null) return { error: `${a.region} is not a region (chr:start-end) or a variant in dbSNP 155.` };
    chrom = v.chrom; lo = Math.max(0, v.pos - Math.round(a.width / 2)); hi = v.pos + Math.round(a.width / 2);
  }
  if (!(hi > lo)) return { error: "The region's end must be after its start." };
  if (hi - lo > MAX_SPAN) return { error: "Regions up to 5 Mb, please." };
  if (!a.tiers.length) return { error: "Choose at least one MAF tier." };
  const t0 = performance.now();
  // "data" is the time until the window's rows reach the pool (the tracks are read meanwhile)
  let tData = null;
  const W = Math.min(1100, Math.max(600, width - 40)), run = (rows, q) => {
    tData = Math.round(performance.now() - t0); return pyramid(rows, q, a.workers > 0 ? { size: a.workers } : {});
  };
  let res;
  const [, genes, recomb, gwas, eqtl, forge, regulome] = await Promise.all([
    ctx.ld.pyramid(chrom, lo, hi, { pop: join(a.pop), build: a.build, tiers: a.tiers, stat: a.r2_d === "r2" ? "r2" : "dprime",
      threshold: a.threshold, maxDist: a.maxDist, W, maxVariants: MAX_VARIANTS, run }).then(r => { res = r; }, e => { res = { e }; }),
    ctx.genes(a.build, chrom, lo, hi), ctx.recomb(a.build, chrom, lo, hi),
    ctx.gwas(a.build, chrom, lo, hi), ctx.eqtlRange(a.build, chrom, lo, hi, a.tissues),
    a.scores === "no" ? null : ctx.forgeRange(a.build, chrom, lo, hi), a.scores === "no" ? null : ctx.regulomeRange(a.build, chrom, lo,
      hi)]);
  if (res.e?.count) return { error: `${res.e.count.toLocaleString()} variants: narrow the region or the tiers (up to 60,000).` };
  if (res.e) throw res.e;
  if (res.variants.length < 2) return { error: "Fewer than two 1000G variants in this region and tier." };
  return { ...res, stat: a.r2_d, chrom, lo, hi, rows: res.variants, labels: res.variants.map(v => v.rsid ?? `${chrom}:${v.pos}`), genes,
    recomb, gwas: gwas.map(r => ({ ...r })), forge, regulome,
    eqtl: { rows: eqtl, tissues: a.tissues.length ? a.tissues.join(", ") : "none chosen" }, tData };
}
