// Populations, as the kernel needs them: which haplotypes of a chromosome's samples belong to a population (the union
// of its panels, "CEU+YRI"), and the kernel's prepare … use … reset. The parity context builds its options with the
// same two functions (src/parity/ldlink/context.js), with LDlink's rule for an unknown population.
import { LDError } from "./errors.js";
import { groupBy, once } from "./util.js";

/** a chromosome's samples ({ ids, haploidMales }) and the member sample IDs → the kernel's options, and the members'
 *  sample indexes */
export function kernelOptions({ ids, haploidMales }, members) {
  const at = ids.flatMap((s, i) => (members.has(s) ? [i] : []));
  return { samples: ids.length, haploidMales, hapIndexes: at.flatMap(i => [2 * i, 2 * i + 1]), members: at };
}

/** rows prepared for the kernel, use(p) run synchronously, the kernel reset: its WASM memory is one arena, so nothing
 *  else may prepare between this prepare and its reset */
export function prepared(kernel, rows, opts, use) {
  const p = kernel.prepare(rows, opts);
  try { return use(p); } finally { kernel.reset(); }
}

/** over the core annotation reads (the panels table) and genotype reads (a chromosome's samples) */
export function createPopulations({ annotations, genotypes }) {
  /** the release's panels, read once: Map(pop → Set(sample IDs)) */
  const panels = once(async () => new Map([...groupBy(await annotations.table("panels"), r => r.pop)].map(([p, xs]) => [p,
    new Set(xs.map(x => x.sample))])));
  /** a population ("CEU" or "CEU+YRI") on a chromosome → kernelOptions; an unknown panel → LDError unknown_population */
  async function options(build, chrom, pop) {
    const m = await panels(), members = new Set();
    for (const p of String(pop).split("+")) {
      if (!m.has(p)) throw new LDError("unknown_population", `unknown population ${p}`);
      for (const s of m.get(p)) members.add(s);
    }
    return kernelOptions(await genotypes.samples(build, chrom), members);
  }
  return { panels, options };
}
