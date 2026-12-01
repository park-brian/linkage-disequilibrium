// The query planner over a release directory (manifest.json + Parquet files): resolves variant inputs (rsIDs, chr:pos)
// with LDlink parity and, on request, selects each variant's genotype row. Big rsID lists resolve "hybrid"
// (core/rsids.js: a sample finds the regions, the genotype rsID labels there answer most of the list, the rest go
// direct, when the manifest prices that cheaper), the direct lookups being LDlink's find_one (resolve.js). It fetches
// no genotype rows itself: the ports read the rows they use (select, ctx.row), and the region view reads windows
// (windowRows). decisions.md: "The planner fetches no genotype rows for the ports".
//
//   const pl = await openPlanner(root, openFile)          // openFile(path) → AsyncBuffer
//   const r = await pl.query({ build, inputs, tiers })
//   r.variants    one entry per input: { input, rsid, chrom, pos, found, warning? } (LDlink parity)
//   r.plan        the rsID strategy and its predicted bytes
//   query({ ..., select: "parity" | "allele" }) also sets variants[i].selected = { status, row, parity? }: the genotype
//   row each variant uses — LDlink's last overlapping row, or the allele-aware match
import { createResolver } from "./resolve.js";
import { createSource, required } from "../core/source.js";
import { tierPath } from "../core/genome.js";
import { firstToken } from "./input.js";
import { candidateRows, pickAllele, posRange } from "../core/genotypes.js";
import { pickParity } from "./select.js";
import { groupBy } from "../core/collect.js";
import { createRsidLocator, expandManifest, PRICED_COLUMNS } from "../core/rsids.js";

// the manifest's format and the rsID strategy are the core's (core/rsids.js); re-exported for the pipeline and callers
export { expandManifest, PRICED_COLUMNS };

/**
 * @param {string} root release root (path or URL prefix)
 * @param {(path: string, byteLength?: number) => Promise<AsyncBuffer>} openFile
 * @param {{ manifest?: object }} [opts] manifest: the parsed manifest.json, when the caller already has it (browser: fetch)
 */
export async function openPlanner(root, openFile, { manifest } = {}) {
  manifest = expandManifest(manifest ?? JSON.parse(new TextDecoder().decode(await (await openFile(`${root}/manifest.json`)).slice(0))));
  // one cached { file, metadata } per path: size and footer from the manifest (no size probe, one exact footer read)
  const size = rel => { const f = manifest.files[rel]; return f && { byteLength: f.byteLength, footer: f.footer.length }; };
  const { file: open } = createSource(root, openFile, { size }), need = required(open);
  const resolver = createResolver({ file: rel => (manifest.files[rel] ? open(rel) : Promise.resolve(null)) });

  const tierFiles = (build, chrom, tiers) => tiers.map(t => tierPath(build, chrom, t)).filter(p => manifest.files[p]);
  const locator = createRsidLocator({ manifest, file: open });

  /** rsIDs → positions with LDlink parity; large clustered lists via region scans of the genotype rsID labels */
  async function resolveRsids(rsids, build, tiers, plan, forceRsid) {
    const ids = rsids.map(s => { const t = firstToken(s).replace(/^[rs]+|[rs]+$/g, ""); return /^\d+$/.test(t) ? BigInt(t) : null; });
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
    return out;
  }

  /** LDlink's input chain (resolve.js resolveInputs): first token; coordinates → rsID (replace_coord_rsid); then every
   *  rsID → find_one position, through the hybrid/direct rsID resolution → one variant per input */
  async function resolveInputs(build, inputs, tiers, plan, forceRsid) {
    const toks = inputs.map(firstToken), asRs = [...toks], warn = new Map();
    const coIdx = toks.map((t, i) => (t && t.slice(0, 2) !== "rs" ? i : -1)).filter(i => i >= 0);
    if (coIdx.length) {
      plan.coords = { n: coIdx.length };
      const co = await resolver.resolveCoords(coIdx.map(i => toks[i]), build);
      coIdx.forEach((i, k) => { if (co[k].rsid) asRs[i] = co[k].rsid; if (co[k].warning) warn.set(i, co[k].warning); });
    }
    const rsIdx = asRs.map((t, i) => (t && t.slice(0, 2) === "rs" ? i : -1)).filter(i => i >= 0);
    const rs = await resolveRsids(rsIdx.map(i => asRs[i]), build, tiers, plan, forceRsid);
    const variants = inputs.map((input, i) => ({ found: false, input, token: toks[i], rsid: null, ref_rsid: null, chrom: null,
      pos: null }));
    rsIdx.forEach((i, k) => { variants[i] = { ...rs.get(k), input: inputs[i], token: toks[i] }; });
    for (const [i, w] of warn) variants[i].warning = w;
    return variants;
  }
  /** per variant, the row it uses from the overlap window [pos - max_ref_len + 1, pos] over all tiers (LDlink's last
   *  overlapping row, or the allele-aware match) → variants[i].selected */
  async function selectRows(build, variants, tiers, select, plan) {
    plan.select = { mode: select, windows: 0 };
    const SEL = ["pos", "rsid", "ref", "alt", "vcf_order", "multiallelic_source",
      ...(select === "allele" ? ["allele_is_label", "allele_rsids"] : [])];
    for (const [chrom, vs] of groupBy(variants.filter(v => v?.pos != null && v.chrom), v => v.chrom)) {
      const files = await Promise.all(tierFiles(build, chrom, tiers).map(async f => ({ tier: f.split(".").at(-2), ...(await need(f)) })));
      const { rows: cand, reach } = await candidateRows(files, vs.map(v => v.pos), { columns: SEL }), range = posRange(cand);
      plan.select.windows += vs.length;
      for (const v of vs) {
        const w = range(v.pos - reach + 1, v.pos);
        v.selected = select === "allele" ? pickAllele(w, v.pos, v.ref_rsid ?? v.rsid ?? "") : pickParity(w, v.pos);
      }
    }
  }
  async function query({ build, inputs = [], tiers = ["common", "low", "rare"], forceRsid, select }) {
    const plan = { build, tiers };
    const variants = await resolveInputs(build, inputs, tiers, plan, forceRsid);
    if (select) await selectRows(build, variants, tiers, select, plan);
    return { variants, plan };
  }
  // file(rel) → { file, metadata } (cached; footer length from the manifest) and the resolver, shared with callers
  return { query, manifest, file: open, resolver };
}
