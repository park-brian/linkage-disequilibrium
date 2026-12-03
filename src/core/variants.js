// Variants: what a caller typed (an rsID or chr:pos) → where dbSNP puts it → the 1000G row it is, with a typed status
// instead of a message text. Every call of core/ld.js starts here.
//   located   an rsID's position from its dbSNP docs (big lists through core/rsids.js: seed and grow over the
//             genotype labels); several positions → "ambiguous" (LDlink takes the first doc in dump order)
//   its row   the row in the variant's overlap window that carries the rsID's alleles (NCBI b155, core/genotypes.js
//             pickAllele), not LDlink's last overlapping row; none → "not_in_1000g"; a multi-allelic record listed
//             as one row → "multiallelic"; a coordinate takes the row that starts there (several → "ambiguous")
// A resolved variant is { input, status: "ok", rsid, chrom, pos, ref, alt } with its row kept out of sight (GENOTYPE),
// so passing it back (ld.matrix(variants)) skips the lookups; any other status carries a message.
import { BUILDS, chromName, keyPos, tierPath } from "./genome.js";
import { required } from "./source.js";
import { candidateRows, pickAllele, posRange } from "./genotypes.js";
import { createRsidLocator } from "./rsids.js";
import { LDError } from "./errors.js";
import { groupBy } from "./util.js";

const TIERS = ["common", "low", "rare"];
const COLUMNS = ["pos", "vcf_order", "rsid", "ref", "alt", "multiallelic_source", "allele_is_label", "allele_rsids",
  "haps", "missing", "male_haploid"];
/** a resolved variant's 1000G row (not enumerated: variants print as plain objects) */
export const GENOTYPE = Symbol("1000G row");

/** a row's public face: { rsid ("rs…" or null), chrom, pos, ref, alt } (rsid: the row's label, else the caller's) */
export const brief = (chrom, row, rsid = null) => ({ rsid: row.rsid == null ? rsid : `rs${row.rsid}`, chrom, pos: row.pos, ref: row.ref,
  alt: row.alt });
/** a row as a resolved variant */
export const describe = (input, chrom, row, rsid = null) =>
  Object.defineProperty({ input, status: "ok", ...brief(chrom, row, rsid) }, GENOTYPE, { value: row });
const failed = (input, status, message) => ({ input, status, message });
/** a variant that must be ok → itself, or its status thrown */
export const okOrThrow = v => { if (v.status !== "ok") throw new LDError(v.status, v.message, { input: v.input }); return v; };
export const buildOf = b => { if (!BUILDS[b]) throw new LDError("bad_input", `unknown build ${b}`); return b; };

/** over a source's file(rel), its dbSNP reader and the manifest's has(rel) (optional) */
export function createVariants({ file, dbsnp, has }) {
  const need = required(file), locator = createRsidLocator({ file, ...(has ? { has } : {}) });

  /** inputs → located { input, rsid (digits or null), chrom, pos } or a failed variant, in input order */
  async function locate(inputs, build) {
    const parsed = inputs.map(x => {
      const s = String(x).trim(), rs = /^rs(\d+)$/i.exec(s), co = /^(?:chr)?([1-9]|1\d|2[0-2]|X|Y):(\d+)$/i.exec(s);
      return co ? { input: s, rsid: null, chrom: co[1].toUpperCase(), pos: Number(co[2]) } : rs ? { input: s, id: rs[1] }
        : failed(s, "bad_input", `${s}: neither an rsID (rs123) nor a coordinate (chr7:12345)`);
    });
    const at = parsed.flatMap((p, i) => (p.id ? [i] : [])), ids = at.map(i => BigInt(parsed[i].id)), col = BUILDS[build].dbsnpKey;
    /** an rsID's docs → where it is */
    const placed = (p, docs) => {
      const keys = [...new Set(docs.filter(d => d[col] != null).map(d => String(d[col])))];
      if (!keys.length) return failed(p.input, "not_found", `${p.input} has no ${build} position in dbSNP`);
      if (keys.length > 1) return { ...failed(p.input, "ambiguous", `${p.input} has ${keys.length} positions in dbSNP`), keys };
      const d = docs.find(x => String(x[col]) === keys[0]);
      // a merged rsID's alleles are listed under the rsID it was merged into
      return { input: p.input, rsid: String(d.ref_rsid ?? d.rsid), chrom: chromName(Number(BigInt(keys[0]) / 1_000_000_000n)),
        pos: keyPos(keys[0]) };
    };
    const direct = async idx => {
      // three of the index's five columns: the chromosome is the key's, and one build's key is enough (fewer pages)
      const docs = idx.length ? await dbsnp.byRsid(idx.map(k => ids[k]), ["rsid", "ref_rsid", col]) : new Map();
      return new Map(idx.map(k => { const p = parsed[at[k]]; return [k, placed(p, docs.get(p.id) ?? [])]; }));
    };
    const { results, labels } = await locator.locate({ ids, build, tiers: TIERS, direct });
    const out = [...parsed];
    for (const [k, v] of results) out[at[k]] = v;
    for (const [k, hit] of labels) out[at[k]] = { input: parsed[at[k]].input, rsid: parsed[at[k]].id, chrom: hit.chrom, pos: hit.pos };
    return out;
  }
  /** located variants on one chromosome → resolved (or failed) variants, in input order */
  async function rowsOn(build, chrom, vs) {
    const files = await Promise.all(TIERS.map(async tier => ({ tier, ...(await need(tierPath(build, chrom, tier))) })));
    const { rows: cand, reach } = await candidateRows(files, vs.map(v => v.pos), { columns: COLUMNS }), range = posRange(cand);
    return vs.map(v => {
      if (v.rsid === null) { // a coordinate: the row that starts there
        const at = range(v.pos, v.pos);
        if (!at.length) return failed(v.input, "not_in_1000g", `${v.input}: no 1000G variant starts there`);
        if (at.length > 1) return failed(v.input, "ambiguous", `${v.input}: ${at.length} 1000G variants start there`);
        return describe(v.input, chrom, at[0]);
      }
      const s = pickAllele(range(v.pos - reach + 1, v.pos), v.pos, v.rsid); // the rows that can overlap it, as the planner
      if (s.status === "ok" || s.status === "ok_split_multiallelic") return describe(v.input, chrom, s.row, `rs${v.rsid}`);
      if (s.status === "multiallelic_in_1000g") return failed(v.input, "multiallelic", `${v.input} is a multi-allelic 1000G record`);
      if (s.status === "ambiguous") return failed(v.input, "ambiguous", `${v.input} matches ${s.candidates.length} 1000G rows`);
      return failed(v.input, "not_in_1000g", `${v.input}: no 1000G row carries its alleles`);
    });
  }
  /** inputs (strings, or variants already resolved) → variants, in input order */
  async function resolve(inputs, build) {
    const out = inputs.map(x => (x?.[GENOTYPE] ? x : null)), todo = inputs.flatMap((x, i) => (out[i] ? [] : [[i, x]]));
    const located = await locate(todo.map(([, x]) => x), build);
    const found = located.map((v, k) => [todo[k][0], v]).filter(([, v]) => !v.status); // [input index, located]
    for (const [chrom, group] of groupBy(found, ([, v]) => v.chrom)) {
      const got = await rowsOn(build, chrom, group.map(([, v]) => v));
      group.forEach(([i], k) => { out[i] = got[k]; });
    }
    located.forEach((v, k) => { if (v.status) out[todo[k][0]] = v; });
    return out;
  }
  /** a set → its ok variants (one chromosome) and the others */
  async function set(inputs, build) {
    const vs = await resolve(inputs, build), ok = vs.filter(v => v.status === "ok"), chroms = [...new Set(ok.map(v => v.chrom))];
    if (chroms.length > 1) throw new LDError("chromosomes_differ", `the variants are on chromosomes ${chroms.join(", ")}`);
    return { ok, skipped: vs.filter(v => v.status !== "ok"), chrom: chroms[0] };
  }
  /** two variants that must be ok and on one chromosome */
  async function two(a, b, build) {
    const [A, B] = (await resolve([a, b], build)).map(okOrThrow);
    if (A.chrom !== B.chrom) throw new LDError("chromosomes_differ", `the variants are on chromosomes ${A.chrom}, ${B.chrom}`);
    return [A, B];
  }
  return { resolve, set, two };
}
