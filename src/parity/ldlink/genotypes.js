// A population's genotypes as LDlink's modules read them from its GT strings: which samples are in it, and how many
// REF ('0') and ALT ('1') characters a row has among them (an uncalled sample adds none; a haploid male one).
import { decodeHaps } from "../../core/haps.js";

/** the population on a chromosome → { samples (IDs, sample order), haploidMales, hbytes, panel (member IDs), idx (member
 *  sample indexes) } */
export async function members(ctx, build, chrom, pop) {
  const { ids: samples, haploidMales } = await ctx.samples(build, chrom), panel = await ctx.popIds(pop);
  return { samples, haploidMales, hbytes: Math.ceil((2 * samples.length) / 8), panel,
    idx: samples.flatMap((s, i) => (panel.has(s) ? [i] : [])) };
}

/** a row's [REF count, ALT count] over the members (members() output) */
export function alleleCounts(row, { idx, haploidMales, hbytes }) {
  const bits = decodeHaps(row.haps, hbytes);
  let n0 = 0, n1 = 0;
  for (const s of idx) {
    if (row.missing && (row.missing[(2 * s) >> 3] >> ((2 * s) & 7)) & 1) continue;
    for (const k of row.male_haploid && haploidMales.has(s) ? [2 * s] : [2 * s, 2 * s + 1]) (bits[k >> 3] >> (k & 7)) & 1 ? n1++ : n0++;
  }
  return [n0, n1];
}
