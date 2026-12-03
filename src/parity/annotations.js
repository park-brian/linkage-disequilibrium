// Annotation tracks with LDlink's query semantics, on the core reads (src/core/annotations.js: every row, file order =
// (key, dump order)): find_one = the first of those rows; find = all of them, in index order; LDexpress's $lookup
// joins (inner, every match). The shapes are what the ports and the app read.
import { createAnnotations as createCore } from "../core/annotations.js";
import { BUILDS } from "../core/genome.js";
import { groupBy, once } from "../core/util.js";

/** rows in file order → Map(String(row[column]) → the first row with that key): what a Mongo find_one returns */
function firstRows(rows, column) {
  const m = new Map();
  for (const r of rows) { const k = String(r[column]); if (!m.has(k)) m.set(k, r); }
  return m;
}

/** over a source's file(rel) → { file, metadata } (e.g. planner.file) */
export function createAnnotations(file) {
  const core = createCore(file);
  /** FORGEdb find_one({snp_id}) per rsID digits → Map(String(id) → score) */
  const forge = async ids => new Map([...(await core.forgeByRsid(ids))].map(([k, rows]) => [k, rows[0].score]));
  /** FORGEdb by position: the per-build file holds each rsID once, at its first dbSNP doc's position → Map(pos → [{ rsid, score }]) */
  const forgeAt = (build, chrom, positions) => core.at("forge", build, chrom, positions);
  /** RegulomeDB find_one({chromosome, position}) → Map(pos → score | null) */
  async function regulome(build, chrom, positions) {
    return new Map([...(await core.at("regulome", build, chrom, positions))].map(([p, rows]) => [p, rows[0]?.score ?? null]));
  }
  /** db.platforms, in collection order: [{ platform, code }] */
  const platforms = () => core.table("platforms");
  /** LDlink's population sample lists (annotations/panels.parquet, read once): Map(pop → [sample IDs in file order]) */
  const panels = once(async () => new Map([...groupBy(await core.table("panels"), x => x.pop)].map(([pop, xs]) => [pop,
    xs.map(x => x.sample)])));
  /** db.snp_col.find({chromosome, position}) → Map("chrom:pos" → [platforms "a|b" per doc, dump order]); found positions only */
  async function arrays(build, points) {
    const out = new Map();
    for (const [chrom, ps] of groupBy(points, ([c]) => c))
      for (const [p, rows] of await core.at("arrays", build, chrom, ps.map(([, q]) => q)))
        if (rows.length) out.set(`${chrom}:${p}`, rows.map(r => r.platforms ?? ""));
    return out;
  }
  /** db.gwas_catalog.find({chromosome, position: {$gte: lo, $lte: hi}}) in index order (position, then insertion) */
  const gwas = (build, chrom, lo, hi) => core.range("gwas", build, chrom, lo, hi);
  /** gtex_tissues and gtex_genes by id, every row per id (the $lookup targets) */
  const gtexRefs = once(async () => ({ tissues: groupBy(await core.table("gtex_tissues"), t => t.tissueSiteDetailId),
    genes: groupBy(await core.table("gtex_genes"), g => g.gene_id_v26) }));
  /** every eQTL in [lo, hi] for the tissues (a track: position, gene, tissue, slope, p), with the first gene and tissue names */
  async function eqtlRange(build, chrom, lo, hi, tissueIds) {
    const [{ tissues, genes }, rows] = await Promise.all([gtexRefs(), core.range("eqtl", build, chrom, lo, hi)]), want = new Set(tissueIds);
    return rows.filter(r => want.has(r.tissue)).map(r => ({ pos: r.pos, gene: genes.get(r.gene_id)?.[0]?.gene_name_v26 ?? r.gene_id,
      tissue: tissues.get(r.tissue)?.[0]?.tissueSiteDetail ?? r.tissue, slope: r.slope, p: r.pval_nominal }));
  }
  /** the LDexpress $match → $lookup gtex_tissues → $lookup gtex_genes pipeline (both $unwind: inner joins) at positions,
   *  index order → Map(pos → [{ gene_id, slope, pval_nominal, tissueSiteDetail, gene_name_v26, ncbi_id }]); positions with a row */
  async function eqtl(build, chrom, positions, tissueIds) {
    const [{ tissues, genes }, at] = await Promise.all([gtexRefs(), core.at("eqtl", build, chrom, positions)]), want = new Set(tissueIds);
    const out = new Map();
    for (const [pos, rows] of at) for (const r of rows) {
      if (!want.has(r.tissue)) continue;
      if (!out.has(pos)) out.set(pos, []);
      for (const t of tissues.get(r.tissue) ?? []) for (const g of genes.get(r.gene_id) ?? [])
        out.get(pos).push({ gene_id: r.gene_id, slope: r.slope, pval_nominal: r.pval_nominal, tissueSiteDetail: t.tissueSiteDetail,
          gene_name_v26: g.gene_name_v26, ncbi_id: g.ncbi_id });
    }
    return out;
  }
  /** db.genes_name_coords.find_one({name}) → { chrom, begin, end } for the build (null fields = "NA"), or null */
  const geneNames = once(async () => firstRows(await core.table("gene_names"), "name"));
  async function gene(name, build) {
    const g = (await geneNames()).get(name), b = BUILDS[build].positions;
    return g ? { chrom: g[`chromosome_${b}`], begin: g[`begin_${b}`], end: g[`end_${b}`] } : null;
  }
  /** refGene transcripts overlapping [lo, hi] */
  const genes = (build, chrom, lo, hi) => core.genes(build, chrom, lo, hi);
  /** FORGEdb scores of the rsIDs whose first dbSNP doc lies in [lo, hi] (forge.parquet, file order) → [{ pos, rsid, score }] */
  const forgeRange = async (build, chrom, lo, hi) => (await core.range("forge", build, chrom, lo, hi))
    .map(r => ({ pos: r.pos, rsid: r.rsid, score: r.score }));
  /** RegulomeDB ranks in [lo, hi]: the first row per position, as find_one({chromosome, position}) → [{ pos, score }] */
  const regulomeRange = async (build, chrom, lo, hi) => [...firstRows(await core.range("regulome", build, chrom, lo, hi), "pos").values()]
    .map(r => ({ pos: r.pos, score: r.score }));
  /** recombination rate points (cM/Mb) at positions in [lo, hi] */
  const recomb = async (build, chrom, lo, hi) => (await core.range("recomb", build, chrom, lo, hi))
    .map(r => ({ pos: r.pos, rate: r.rate }));
  return { genes, recomb, forge, forgeAt, forgeRange, regulome, regulomeRange, platforms, panels, arrays, gwas, eqtl, eqtlRange, gene,
    gtexTissueIds: async () => [...(await gtexRefs()).tissues.keys()] };
}
