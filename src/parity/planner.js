// The query planner over a release directory (manifest.json + Parquet files): resolves variant inputs (rsIDs, chr:pos)
// with LDlink parity and, on request, selects each variant's genotype row. Big rsID lists resolve by seed and grow
// (core/rsids.js: genotype rsID labels around looked-up seeds answer most of a clustered list), the direct lookups
// being LDlink's find_one (resolve.js). It fetches
// no genotype rows itself: the ports read the rows they use (select, ctx.row), and the region view reads windows
// (windowRows). decisions.md: "The planner fetches no genotype rows for the ports".
//
//   const pl = await openPlanner(root, openFile)          // openFile(path) → AsyncBuffer
//   const r = await pl.query({ build, inputs, tiers })
//   r.variants    one entry per input: { input, rsid, chrom, pos, found, warning? } (LDlink parity)
//   r.plan        how the rsIDs were located (core/rsids.js: grow or direct, seeds, scans), for verify/data/planner.js
//   query({ ..., located: (v, i) => … }) tells of each variant once its position is known, before rows are selected: the time to
//   ask early for what follows (early(build, chrom, lo, hi, what): src/core/early.js)
//   query({ ..., select: "parity" }) also sets variants[i].selected = { status, row }: the genotype row each variant
//   uses, LDlink's last overlapping row (src/parity/select.js; the core picks by alleles itself, core/variants.js)
import { createResolver, rsidDigits } from "./resolve.js";
import { createSource, required } from "../core/source.js";
import { tierPath } from "../core/genome.js";
import { firstToken } from "./input.js";
import { candidateRows, posRange } from "../core/genotypes.js";
import { pickParity } from "./select.js";
import { groupBy } from "../core/util.js";
import { createEarly } from "../core/early.js";
import { createRsidLocator } from "../core/rsids.js";


/**
 * @param {string} root release root (path or URL prefix)
 * @param {(path: string, byteLength?: number) => Promise<AsyncBuffer>} openFile
 * @param {{ manifest?: object }} [opts] manifest: the parsed manifest.json, when the caller already has it (browser: fetch)
 */
export async function openPlanner(root, openFile, { manifest } = {}) {
  manifest ??= JSON.parse(new TextDecoder().decode(await (await openFile(`${root}/manifest.json`)).slice(0)));
  // one cached { file, metadata } per path, sized from the manifest (no size probe, one exact footer read); a file the
  // manifest does not list is absent, with no request
  const { file: open } = createSource(root, openFile, { manifest }), need = required(open);
  const resolver = createResolver({ file: open });

  const tierFiles = (build, chrom, tiers) => tiers.map(t => tierPath(build, chrom, t)).filter(p => manifest.files[p]);
  const early = createEarly(open);
  const locator = createRsidLocator({ file: open, has: rel => !!manifest.files[rel] });

  /** rsIDs → LDlink's find_one answers, in order; big lists by seed and grow (core/rsids.js), whose labels answer alike */
  async function resolveRsids(rsids, build, tiers, plan, forceRsid) {
    const ids = rsids.map(rsidDigits);
    const direct = async idx => {
      const r = await resolver.resolveRsids(idx.map(i => rsids[i]), build);
      return new Map(idx.map((i, k) => [i, r[k]]));
    };
    const { results, labels, plan: p } = await locator.locate({ ids, build, tiers, direct, force: forceRsid });
    plan.rsid = p;
    const out = new Map(results);
    // labels are current IDs: the direct path returns ref_rsid null for those (the index stores ref_rsid only for merged docs)
    for (const [i, hit] of labels) out.set(i, { input: rsids[i], found: true, rsid: `rs${ids[i]}`, ref_rsid: null, chrom: hit.chrom,
      pos: hit.pos, via: "label" });
    return rsids.map((_, i) => out.get(i));
  }

  /** per variant, LDlink's row: the last row overlapping it in the window [pos - max_ref_len + 1, pos] over all tiers
   *  → variants[i].selected */
  async function selectRows(build, variants, tiers, plan) {
    plan.select = { mode: "parity", windows: 0 };
    const SEL = ["pos", "rsid", "ref", "alt", "vcf_order", "multiallelic_source"];
    for (const [chrom, vs] of groupBy(variants.filter(v => v?.pos != null && v.chrom), v => v.chrom)) {
      // few enough to want their whole rows next: asked for with the columns that choose them
      if (vs.length <= 50) for (const v of vs) early(build, chrom, v.pos, v.pos, ["genotypes"]);
      const files = await Promise.all(tierFiles(build, chrom, tiers).map(async f => ({ tier: f.split(".").at(-2), ...(await need(f)) })));
      const { rows: cand, reach } = await candidateRows(files, vs.map(v => v.pos), { columns: SEL }), range = posRange(cand);
      plan.select.windows += vs.length;
      for (const v of vs) {
        const w = range(v.pos - reach + 1, v.pos);
        v.selected = pickParity(w, v.pos);
      }
    }
  }
  async function query({ build, inputs = [], tiers = ["common", "low", "rare"], forceRsid, select, located }) {
    const plan = { build, tiers };
    const coords = inputs.map(firstToken).filter(t => t && t.slice(0, 2) !== "rs").length;
    if (coords) plan.coords = { n: coords };
    const variants = await resolver.resolveInputs(inputs, build, { rsids: list => resolveRsids(list, build, tiers, plan, forceRsid) });
    if (located) variants.forEach((v, i) => { if (v.pos != null && v.chrom) located(v, i); });
    if (select) await selectRows(build, variants, tiers, plan);
    return { variants, plan };
  }
  // file(rel) → { file, metadata } (cached; footer length from the manifest) and the resolver, shared with callers
  return { query, early, manifest, file: open, resolver };
}
