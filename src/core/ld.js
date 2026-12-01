// The core's own LD API: numbers and typed statuses, without LDlink's conventions, limits or messages. The parity
// ports (src/parity/ldlink) reproduce LDlink's outputs byte for byte; this is for callers who want the statistics
// over a variant set of any size (the set page, docs/REQUIREMENTS.md).
//   const ld = createLD({ root, open, kernel, manifest? })          open(path, byteLength?) → AsyncBuffer
// Variants
//   await ld.resolve(["rs3", "chr13:32446842", …], { build })  → { variants: [{ input, status, … }] } (never throws for
//                                                       one variant: status "ok" with rsid, chrom, pos, ref, alt, or an
//                                                       error code and message, see below)
//   await ld.variant("rs3", build)                     → the ok variant, or throws its LDError
//   await ld.region("13", lo, hi, { build, tiers })    → { variants } every 1000G row overlapping [lo, hi] (common tier
//                                                       by default), VCF order
// Statistics (inputs: strings or variants from resolve / region; a set's non-ok variants are reported as skipped)
//   await ld.pair(a, b, { pop })                       → { a, b, n, haplotypes (2×2 counts), r2, dprime, chi2, p,
//                                                       correlated: [[allele a, allele b], …] (the coupled alleles) }
//   await ld.matrix(set, { pop })                      → { variants, skipped, r2: [[…]], dprime: [[…]] } (no size limit:
//                                                       computed in blocks; rows are Float64Array views of one buffer)
//   await ld.proxy(input, { pop, window, minR2, tracks }) → { query, proxies: [{ variant, r2, dprime, distance }] }
//                                                       (r² ≥ minR2, descending, then nearest); tracks (core/annotations
//                                                       TRACKS names, e.g. ["gwas"]) add `annotations` per variant
//   await ld.haplotypes(set, { pop })                  → { variants (by position), skipped, n, haplotypes: [{ alleles,
//                                                       count, frequency }] } over whole haplotypes (count descending)
//   await ld.prune(set, { pop, minR2: 0.1, minMaf: 0.01 }) → { kept, removed: [{ variant, reason: "maf" | "ld", maf,
//                                                       by?, r2? }], skipped } (input order: each kept variant removes
//                                                       every later one with r² ≥ minR2)
//   await ld.populations(a, b)                         → [{ pop, n, r2, dprime, haplotypes, freq: { a, b } }] for every
//                                                       population of the release's panels (freq: ALT frequencies)
//   await ld.traits(input, { pop, window, minR2 })     → GWAS Catalog rows at the variant and its proxies, with LD
//   await ld.eqtls(input, { pop, window, minR2, tissues }) → GTEx eQTLs there (gene and tissue names joined)
//   await ld.arrays(set)                               → [{ variant, platforms: [names] }] (genotyping arrays)
//   ld.annotations                                     → the core annotation reads (core/annotations.js)
// Options: pop "CEU" or "CEU+YRI" (union of panels), build "grch37" (default) | "grch38" | "grch38_high_coverage".
// r2 / dprime are doubles (NaN when undefined: a monomorphic variant in the population); counts are over the
// population's haplotypes valid at both variants (n of them; chrX males carry one).
// Choices, where LDlink's are fixed by its code:
//   - an rsID's position: its dbSNP doc; docs at several positions → "ambiguous" (LDlink takes the first in dump order)
//   - its 1000G row: the row carrying the rsID's alleles (NCBI b155, core/genotypes.js pickAllele), not LDlink's last
//     overlapping row; no such row → "not_in_1000g"; a multi-allelic record listed as one row → "multiallelic"
//   - a coordinate (chr7:12345): the row that starts there; several → "ambiguous"
// Statuses and LDError codes: bad_input | not_found | ambiguous | not_in_1000g | multiallelic; thrown only:
// unknown_population | chromosomes_differ.
import { BUILDS, chromName, keyPos, tierPath } from "./genome.js";
import { createSource, isNotFound, once, required } from "./source.js";
import { createRsidLocator, expandManifest } from "./rsids.js";
import { createDbsnp } from "./dbsnp.js";
import { createGenotypes, candidateRows, pickAllele, posRange } from "./genotypes.js";
import { createAnnotations } from "./annotations.js";
import { decodeHaps } from "./haps.js";
import { chi2sf1 } from "./stats.js";
import { groupBy } from "./collect.js";

export class LDError extends Error {
  constructor(code, message, extra = {}) { super(message); this.name = "LDError"; this.code = code; Object.assign(this, extra); }
}
const TIERS = ["common", "low", "rare"];
const COLUMNS = ["pos", "vcf_order", "rsid", "ref", "alt", "multiallelic_source", "allele_is_label", "allele_rsids",
  "haps", "missing", "male_haploid"];
const ROW = Symbol("row"); // a resolved variant's 1000G row (not enumerated: variants print as plain objects)
const BLOCK = 1 << 18; // pairs per kernel call in a matrix (bounds the per-pair count arrays)

export function createLD({ root, open, kernel, manifest }) {
  const size = rel => { const f = manifest.files[rel]; return f && { byteLength: f.byteLength, footer: f.footer.length }; };
  const source = createSource(root, open, manifest ? { exists: rel => !!manifest.files[rel], size } : {});
  const need = required(source.file), db = createDbsnp(source), geno = createGenotypes(source.file);
  const annotations = createAnnotations(source.file);
  const panels = async () => new Map([...groupBy(await annotations.table("panels"), r => r.pop)].map(([p, xs]) => [p,
    new Set(xs.map(x => x.sample))]));
  const buildOf = b => { if (!BUILDS[b]) throw new LDError("bad_input", `unknown build ${b}`); return b; };
  const failed = (input, status, message) => ({ input, status, message });

  // the manifest prices the rsID strategy (core/rsids.js); without one, every rsID is looked up directly
  const priced = once(async () => {
    let m = manifest;
    if (!m) try { m = JSON.parse(new TextDecoder().decode(await (await open(`${root}/manifest.json`)).slice(0))); }
      catch (e) { if (isNotFound(e)) return null; throw e; }
    return createRsidLocator({ manifest: expandManifest(m), file: source.file });
  });
  /** inputs → located { input, rsid, chrom, pos } or a failed variant; the rsIDs located together (core/rsids.js) */
  async function locate(inputs, build) {
    const parsed = inputs.map(x => {
      const s = String(x).trim(), rs = /^rs(\d+)$/i.exec(s), co = /^(?:chr)?([1-9]|1\d|2[0-2]|X|Y):(\d+)$/i.exec(s);
      return co ? { input: s, rsid: null, chrom: co[1].toUpperCase(), pos: Number(co[2]) } : rs ? { input: s, id: rs[1] }
        : failed(s, "bad_input", `${s}: neither an rsID (rs123) nor a coordinate (chr7:12345)`);
    });
    const at = parsed.flatMap((p, i) => (p.id ? [i] : [])), ids = at.map(i => BigInt(parsed[i].id)), col = BUILDS[build].dbsnpKey;
    const one = (p, ds) => {
      const keys = [...new Set(ds.filter(d => d[col] != null).map(d => String(d[col])))];
      if (!keys.length) return failed(p.input, "not_found", `${p.input} has no ${build} position in dbSNP`);
      if (keys.length > 1) return { ...failed(p.input, "ambiguous", `${p.input} has ${keys.length} positions in dbSNP`), keys };
      const d = ds.find(x => String(x[col]) === keys[0]);
      // a merged rsID's alleles are listed under the rsID it was merged into
      return { input: p.input, rsid: String(d.ref_rsid ?? d.rsid), chrom: chromName(Number(d.chrom)), pos: keyPos(keys[0]) };
    };
    const direct = async idx => {
      const docs = idx.length ? await db.byRsid(idx.map(k => ids[k])) : new Map();
      return new Map(idx.map(k => { const p = parsed[at[k]]; return [k, one(p, docs.get(p.id) ?? [])]; }));
    };
    const locator = ids.length ? await priced() : null;
    const { results, labels } = locator ? await locator.locate({ ids, build, tiers: TIERS, direct })
      : { results: await direct(ids.map((_, k) => k)), labels: new Map() };
    const out = [...parsed];
    for (const [k, v] of results) out[at[k]] = v;
    for (const [k, hit] of labels) out[at[k]] = { input: parsed[at[k]].input, rsid: parsed[at[k]].id, chrom: hit.chrom, pos: hit.pos };
    return out;
  }
  const described = (input, chrom, r, rsid) => {
    const v = { input, status: "ok", rsid: r.rsid == null ? rsid && `rs${rsid}` : `rs${r.rsid}`, chrom, pos: r.pos, ref: r.ref,
      alt: r.alt };
    return Object.defineProperty(v, ROW, { value: r });
  };
  /** located variants on one chromosome → resolved variants (their 1000G rows), in input order */
  async function rows(build, chrom, vs) {
    const files = await Promise.all(TIERS.map(async tier => ({ tier, ...(await need(tierPath(build, chrom, tier))) })));
    const { rows: cand, reach } = await candidateRows(files, vs.map(v => v.pos), { columns: COLUMNS }), range = posRange(cand);
    return vs.map(v => {
      if (v.rsid === null) { // a coordinate: the row that starts there
        const at = range(v.pos, v.pos);
        if (!at.length) return failed(v.input, "not_in_1000g", `${v.input}: no 1000G variant starts there`);
        if (at.length > 1) return failed(v.input, "ambiguous", `${v.input}: ${at.length} 1000G variants start there`);
        return described(v.input, chrom, at[0], null);
      }
      const s = pickAllele(range(v.pos - reach + 1, v.pos), v.pos, v.rsid); // the rows that can overlap it, as the planner
      if (s.status === "ok" || s.status === "ok_split_multiallelic") return described(v.input, chrom, s.row, v.rsid);
      if (s.status === "multiallelic_in_1000g") return failed(v.input, "multiallelic", `${v.input} is a multi-allelic 1000G record`);
      if (s.status === "ambiguous") return failed(v.input, "ambiguous", `${v.input} matches ${s.candidates.length} 1000G rows`);
      return failed(v.input, "not_in_1000g", `${v.input}: no 1000G row carries its alleles`);
    });
  }
  /** inputs (strings, or variants already resolved) → variants, in input order */
  async function resolveAll(inputs, build) {
    const out = inputs.map(x => (x?.[ROW] ? x : null)), todo = inputs.flatMap((x, i) => (out[i] ? [] : [[i, x]]));
    const located = await locate(todo.map(([, x]) => x), build);
    for (const [chrom, group] of groupBy(located.map((v, k) => [todo[k][0], v]).filter(([, v]) => !v.status), ([, v]) => v.chrom)) {
      const got = await rows(build, chrom, group.map(([, v]) => v));
      group.forEach(([i], k) => { out[i] = got[k]; });
    }
    located.forEach((v, k) => { if (v.status) out[todo[k][0]] = v; });
    return out;
  }
  const throwIf = v => { if (v.status !== "ok") throw new LDError(v.status, v.message, { input: v.input }); return v; };
  /** a set → its ok variants (one chromosome) and the others */
  async function setOf(inputs, build) {
    const vs = await resolveAll(inputs, build), ok = vs.filter(v => v.status === "ok"), chroms = [...new Set(ok.map(v => v.chrom))];
    if (chroms.length > 1) throw new LDError("chromosomes_differ", `the variants are on chromosomes ${chroms.join(", ")}`);
    return { ok, skipped: vs.filter(v => v.status !== "ok"), chrom: chroms[0] };
  }
  /** the kernel options for a chromosome and population (CEU or CEU+YRI), and the population's sample indexes */
  async function population(build, chrom, pop) {
    const m = await panels(), ids = new Set();
    for (const p of String(pop).split("+")) {
      if (!m.has(p)) throw new LDError("unknown_population", `unknown population ${p}`);
      for (const s of m.get(p)) ids.add(s);
    }
    const ss = await geno.samples(build, chrom), members = ss.ids.flatMap((s, i) => (ids.has(s) ? [i] : []));
    return { samples: ss.ids.length, haploidMales: ss.haploidMales, hapIndexes: members.flatMap(i => [2 * i, 2 * i + 1]), members };
  }
  /** prepare rows, run use(p) synchronously, reset (the WASM kernel's memory is one arena) */
  function prepared(rowsIn, opts, use) {
    const p = kernel.prepare(rowsIn, opts);
    try { return use(p); } finally { kernel.reset(); }
  }
  /** a 2×2 count [n, alt a, alt b, alt both] for alleles (A, B) → the pair's statistics */
  function pairStats([n, a1, a2, both], A, B, e) {
    const haplotypes = { [A.ref + B.ref]: n - a1 - a2 + both, [A.ref + B.alt]: a2 - both, [A.alt + B.ref]: a1 - both,
      [A.alt + B.alt]: both };
    const delta = (n - a1 - a2 + both) * both - (a2 - both) * (a1 - both), chi2 = n * e.r2;
    const correlated = !(delta !== 0 && e.r2 > 0) ? [] : delta > 0 ? [[A.ref, B.ref], [A.alt, B.alt]] : [[A.ref, B.alt], [A.alt, B.ref]];
    return { n, haplotypes, r2: e.r2, dprime: e.dprime, chi2, p: Number.isNaN(chi2) ? NaN : chi2sf1(chi2), correlated };
  }
  const one = (p, i, j) => ({ c: kernel.counts(p, [i], [j])[0], e: kernel.exact(p, [i], [j]) });
  const plain = v => ({ rsid: v.rsid ?? null, chrom: v.chrom, pos: v.pos, ref: v.ref, alt: v.alt });

  async function proxy(input, { pop, build = "grch37", window = 500_000, minR2 = 0.1, tracks = [] } = {}) {
    const [query] = (await resolveAll([input], buildOf(build))).map(throwIf), q = query[ROW], chrom = query.chrom;
    const self = r => r.pos === q.pos && r.vcf_order === q.vcf_order && r.ref === q.ref && r.alt === q.alt;
    const near = (await geno.windowRows(build, chrom, Math.max(1, q.pos - window), q.pos + window)).filter(r => !self(r));
    const opts = await population(build, chrom, pop);
    const m = near.length ? prepared([q, ...near], opts, p => kernel.exact(p, near.map(() => 0), near.map((_, i) => i + 1))) : null;
    const variant = r => ({ rsid: r.rsid == null ? null : `rs${r.rsid}`, chrom, pos: r.pos, ref: r.ref, alt: r.alt });
    const proxies = near.map((r, i) => ({ variant: variant(r), r2: m.r2[i], dprime: m.dprime[i], distance: r.pos - q.pos }))
      .filter(x => x.r2 >= minR2).sort((x, y) => y.r2 - x.r2 || Math.abs(x.distance) - Math.abs(y.distance));
    const out = { query, proxies };
    if (tracks.length) { // each track read once, at the query and every proxy
      const ps = [q.pos, ...proxies.map(x => x.variant.pos)], at = await Promise.all(tracks.map(t => annotations.at(t, build, chrom, ps)));
      const of = pos => Object.fromEntries(tracks.map((t, k) => [t, at[k].get(pos)]));
      out.query = Object.defineProperty({ ...query, annotations: of(q.pos) }, ROW, { value: q });
      for (const x of proxies) x.annotations = of(x.variant.pos);
    }
    return out;
  }
  /** the variant and its proxies with their rows of a track → [{ variant, r2, dprime, distance, row }] */
  async function inLD(track, input, o) {
    const { query, proxies } = await proxy(input, { ...o, tracks: [track] });
    return [{ variant: plain(query), r2: 1, dprime: 1, distance: 0, annotations: query.annotations }, ...proxies]
      .flatMap(x => x.annotations[track].map(({ key: _, ...row }) => ({ variant: x.variant, r2: x.r2, dprime: x.dprime,
        distance: x.distance, row })));
  }

  return {
    annotations,
    async resolve(inputs, { build = "grch37" } = {}) { return { variants: await resolveAll(inputs, buildOf(build)) }; },
    async variant(input, build = "grch37") { return throwIf((await resolveAll([input], buildOf(build)))[0]); },
    async region(chrom, lo, hi, { build = "grch37", tiers = ["common"] } = {}) {
      const c = String(chrom).replace(/^chr/i, "").toUpperCase();
      return { variants: (await geno.windowRows(buildOf(build), c, lo, hi, tiers)).map(r => described(`chr${c}:${r.pos}`, c, r, null)) };
    },
    async pair(a, b, { pop, build = "grch37" } = {}) {
      const [A, B] = (await resolveAll([a, b], buildOf(build))).map(throwIf);
      if (A.chrom !== B.chrom) throw new LDError("chromosomes_differ", `the variants are on chromosomes ${A.chrom}, ${B.chrom}`);
      const { c, e } = prepared([A[ROW], B[ROW]], await population(build, A.chrom, pop), p => one(p, 0, 1));
      return { a: A, b: B, ...pairStats(c, A, B, { r2: e.r2[0], dprime: e.dprime[0] }) };
    },
    async matrix(inputs, { pop, build = "grch37" } = {}) {
      const { ok, skipped, chrom } = await setOf(inputs, buildOf(build)), n = ok.length;
      const r2 = new Float64Array(n * n), dprime = new Float64Array(n * n);
      if (n) prepared(ok.map(v => v[ROW]), await population(build, chrom, pop), p => {
        for (let i0 = 0; i0 < n;) { // rows i0.. with their pairs j >= i, about BLOCK pairs per call, mirrored
          const I = [], J = [];
          let i1 = i0;
          for (; i1 < n && (I.length === 0 || I.length + n - i1 <= BLOCK); i1++) for (let j = i1; j < n; j++) { I.push(i1); J.push(j); }
          const e = kernel.exact(p, I, J);
          for (let k = 0; k < I.length; k++) for (const [i, j] of [[I[k], J[k]], [J[k], I[k]]]) {
            r2[i * n + j] = e.r2[k]; dprime[i * n + j] = e.dprime[k];
          }
          i0 = i1;
        }
      });
      const grid = a => Array.from({ length: n }, (_, i) => a.subarray(i * n, (i + 1) * n));
      return { variants: ok, skipped, r2: grid(r2), dprime: grid(dprime) };
    },
    proxy,
    async haplotypes(inputs, { pop, build = "grch37" } = {}) {
      const { ok, skipped, chrom } = await setOf(inputs, buildOf(build)), vs = [...ok].sort((a, b) => a.pos - b.pos);
      if (!vs.length) return { variants: [], skipped, n: 0, haplotypes: [] };
      const { members, haploidMales, samples } = await population(build, chrom, pop), hbytes = Math.ceil((2 * samples) / 8);
      const haps = new Map();
      const cols = vs.map(v => { const r = v[ROW]; return { r, bits: decodeHaps(r.haps, hbytes) }; });
      for (const s of members) for (const h of [0, 1]) {
        const k = 2 * s + h, alleles = [];
        for (const { r, bits } of cols) {
          const gone = (r.missing && (r.missing[(2 * s) >> 3] >> ((2 * s) & 7)) & 1) || (h === 1 && r.male_haploid && haploidMales.has(s));
          if (gone) { alleles.length = 0; break; }
          alleles.push((bits[k >> 3] >> (k & 7)) & 1 ? r.alt : r.ref);
        }
        if (alleles.length) { const key = alleles.join("\t"); haps.set(key, (haps.get(key) ?? 0) + 1); }
      }
      const total = [...haps.values()].reduce((a, b) => a + b, 0);
      const list = [...haps].map(([key, count]) => ({ alleles: key.split("\t"), count, frequency: count / total }))
        .sort((a, b) => b.count - a.count || (a.alleles.join() < b.alleles.join() ? -1 : 1));
      return { variants: vs, skipped, n: total, haplotypes: list };
    },
    async prune(inputs, { pop, build = "grch37", minR2 = 0.1, minMaf = 0.01 } = {}) {
      const { ok, skipped, chrom } = await setOf(inputs, buildOf(build)), kept = [], removed = [];
      if (!ok.length) return { kept, removed, skipped };
      prepared(ok.map(v => v[ROW]), await population(build, chrom, pop), p => {
        const I = ok.map((_, i) => i), maf = kernel.counts(p, I, I).map(([n, a]) => (n ? Math.min(a, n - a) / n : NaN));
        const alive = ok.map((v, i) => { const lo = !(maf[i] >= minMaf); if (lo) removed.push({ variant: v, reason: "maf", maf: maf[i] });
          return !lo; });
        for (let i = 0; i < ok.length; i++) {
          if (!alive[i]) continue;
          kept.push(ok[i]);
          const J = []; for (let j = i + 1; j < ok.length; j++) if (alive[j]) J.push(j);
          const e = kernel.exact(p, J.map(() => i), J);
          J.forEach((j, k) => { if (e.r2[k] >= minR2) { alive[j] = false;
            removed.push({ variant: ok[j], reason: "ld", maf: maf[j], by: ok[i], r2: e.r2[k] }); } });
        }
      });
      return { kept, removed, skipped };
    },
    async populations(a, b, { build = "grch37" } = {}) {
      const [A, B] = (await resolveAll([a, b], buildOf(build))).map(throwIf);
      if (A.chrom !== B.chrom) throw new LDError("chromosomes_differ", `the variants are on chromosomes ${A.chrom}, ${B.chrom}`);
      const out = [];
      for (const pop of (await panels()).keys()) {
        const { c, e, f } = prepared([A[ROW], B[ROW]], await population(build, A.chrom, pop), p => ({ ...one(p, 0, 1),
          f: kernel.counts(p, [0, 1], [0, 1]) }));
        out.push({ pop, ...pairStats(c, A, B, { r2: e.r2[0], dprime: e.dprime[0] }),
          freq: { a: f[0][1] / f[0][0], b: f[1][1] / f[1][0] } });
      }
      return out;
    },
    traits: (input, o = {}) => inLD("gwas", input, o),
    async eqtls(input, { tissues, ...o } = {}) {
      const [hits, ts, gs] = await Promise.all([inLD("eqtl", input, o), annotations.table("gtex_tissues"),
        annotations.table("gtex_genes")]);
      const tissue = new Map(ts.map(t => [t.tissueSiteDetailId, t.tissueSiteDetail]).reverse()); // the first row per id
      const gene = new Map(gs.map(g => [g.gene_id_v26, g.gene_name_v26]).reverse()), want = tissues && new Set(tissues);
      return hits.filter(x => !want || want.has(x.row.tissue)).map(x => ({ ...x, gene: gene.get(x.row.gene_id) ?? null,
        tissue: tissue.get(x.row.tissue) ?? null }));
    },
    async arrays(inputs, { build = "grch37" } = {}) {
      const vs = (await resolveAll(inputs, buildOf(build))).filter(v => v.status === "ok"), out = [];
      for (const [chrom, group] of groupBy(vs, v => v.chrom)) {
        const at = await annotations.at("arrays", build, chrom, group.map(v => v.pos));
        for (const v of group) out.push({ variant: v, platforms: [...new Set(at.get(v.pos).flatMap(r => (r.platforms ?? "").split("|"))
          .filter(Boolean))] });
      }
      return out.sort((x, y) => vs.indexOf(x.variant) - vs.indexOf(y.variant));
    },
  };
}
