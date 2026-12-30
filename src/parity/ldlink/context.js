// The data an LDlink module port needs, composed from the core over one file cache. Browser-ready apart from `open`,
// which the caller supplies (node: local files; browser: Range requests). What `ctx` holds:
//   the release      root, planner (inputs → variants, LDlink's rules: src/parity/planner.js), kernel, early (start reads a
//                    run will need, without waiting: src/core/early.js)
//   genotypes        row, windowRows, samples (src/core/genotypes.js)
//   populations      popIds (a panel union; an unknown population is empty), withPrepared (kernel options + prepare …
//                    reset: src/core/population.js)
//   dbSNP find_one   dbsnpAt, dbsnpAllAt, dbsnpById, duplicatedRsids (src/parity/resolve.js)
//   annotations      genes, gene, recomb, gwas, eqtl, eqtlRange, regulome, regulomeRange, forge, forgeAt, forgeRange, arrays,
//                    platforms, panels, gtexTissueIds, in LDlink's query forms (src/parity/annotations.js)
//   ldsc             ldscPanel, ldscCounts, mergeAlleles (the LDscore family: src/parity/ldsc/panels.js)
//   ld               the core LD API (src/core/ld.js) on the same files, for views that want numbers, not LDlink's text
// Population panels come from the release (annotations/panels.parquet) unless the caller passes `readPanel`.
import { openPlanner } from "../planner.js";
import { createGenotypes } from "../../core/genotypes.js";
import { createAnnotations } from "../annotations.js";
import { ldscPanel, ldscCounts, mergeAlleles } from "../ldsc/panels.js";
import { memo } from "../../core/util.js";
import { createLD } from "../../core/ld.js";
import { kernelOptions as optionsOf, prepared } from "../../core/population.js";

/**
 * @param {{ root: string, open: (path: string, byteLength?: number) => Promise<AsyncBuffer>, readPanel?: (pop: string) =>
 * Promise<string[]>,
 *   kernel, manifest?: object }} o manifest: the parsed manifest.json when the caller has it (else read through open)
 */
export async function createContext({ root, open, readPanel, kernel, manifest }) {
  const planner = await openPlanner(root, open, { manifest }), panels = new Map();
  const genotypes = createGenotypes(planner.file), annotations = createAnnotations(planner.file);
  if (!readPanel) { // the release's panels, which nearly every module needs: asked early; an unknown one has no samples
    annotations.panels().catch(() => {});
    readPanel = async pop => (await annotations.panels()).get(pop) ?? [];
  }
  /** population sample IDs: the union of the panels in "CEU+YRI" (LDlink: list(set(ids))) */
  async function popIds(pop) {
    return memo(panels, pop, async () => new Set((await Promise.all(pop.split("+").map(readPanel))).flat()));
  }
  /** the kernel options for rows over a population: core/population.js kernelOptions, with LDlink's rules on top (rows
   *  may come from several chromosomes, with the same sample order; an unknown population has no samples) */
  async function kernelOptions(build, rows, pop) {
    const chroms = [...new Set(rows.map(r => r.chrom))], ss = await Promise.all(chroms.map(c => genotypes.samples(build, c)));
    if (ss.some(s => s.ids.join() !== ss[0].ids.join())) throw new Error("sample order differs between chromosomes");
    return optionsOf({ ids: ss[0].ids, haploidMales: new Set(ss.flatMap(s => [...s.haploidMales])) }, await popIds(pop));
  }
  /**
   * rows prepared for the kernel over a population → use(p, opts), whose result is returned; the kernel is reset after.
   * use must be synchronous: the WASM kernel's memory is one arena that reset() frees, so nothing else may prepare
   * between this prepare and its reset (two runs at once would reuse each other's buffers). Reading the samples and
   * the panel (the async part) comes first; prepare, use and reset then run without yielding.
   */
  async function withPrepared(build, rows, pop, use) {
    const opts = await kernelOptions(build, rows, pop);
    return prepared(kernel, rows, opts, p => use(p, opts));
  }
  const ldsc = new Map(), { resolver } = planner; // LD score panels and the HapMap3 list, read once each
  return {
    root, planner, kernel, early: planner.early,
    ...genotypes,
    popIds, withPrepared,
    dbsnpAt: resolver.findAt, dbsnpAllAt: resolver.findAllAt, dbsnpById: resolver.findById, duplicatedRsids: resolver.duplicated,
    ...annotations,
    ldscPanel: (pop, need) => ldscPanel(planner.file, pop, need), ldscCounts: () => memo(ldsc, "counts", () => ldscCounts(planner.file)),
    mergeAlleles: () => memo(ldsc, "w_hm3", () => mergeAlleles(planner.file)),
    ld: createLD({ file: planner.file, kernel, manifest: planner.manifest }),
  };
}
