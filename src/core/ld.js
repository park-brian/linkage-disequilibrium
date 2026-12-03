// The core's own LD API: numbers and typed statuses, without LDlink's conventions, limits or messages. The parity
// ports (src/parity/ldlink) reproduce LDlink's outputs byte for byte; this is for callers who want the statistics
// over a variant set of any size (the set page, docs/REQUIREMENTS.md). Reading order: core/variants.js (inputs → rows),
// core/population.js (who is in a population), then the statistics here.
//   const ld = createLD({ root, open, kernel, manifest? })          open(path, byteLength?) → AsyncBuffer
// Variants
//   await ld.resolve(["rs3", "chr13:32446842", …], { build })  → { variants: [{ input, status, … }] } (never throws for
//                                                       one variant: status "ok" with rsid, chrom, pos, ref, alt, or an
//                                                       error code and message, see core/errors.js)
//   await ld.variant("rs3", build)                     → the ok variant, or throws its LDError
//   await ld.region("13", lo, hi, { build, tiers })    → { variants } every 1000G row overlapping [lo, hi] (common tier
//                                                       by default), VCF order
// Statistics (inputs: strings or variants from resolve / region; a set's non-ok variants are reported as skipped)
//   await ld.pair(a, b, { pop })                       → { a, b, n, haplotypes (2×2 counts), r2, dprime, chi2, p,
//                                                       correlated: [[allele a, allele b], …] (the coupled alleles) }
//   await ld.matrix(set, { pop })                      → { variants, skipped, r2: [[…]], dprime: [[…]] } (no size limit:
//                                                       computed in blocks; rows are Float64Array views of one buffer)
//   await ld.proxy(input, { pop, window, stat, min, tracks }) → { query, proxies: [{ variant, r2, dprime, distance }] }
//                                                       (stat "r2" | "dprime" ≥ min (0.1), descending, then nearest);
//                                                       tracks (core/annotations TRACKS names, e.g. ["gwas"]) add
//                                                       `annotations` per variant
//   await ld.haplotypes(set, { pop })                  → { variants (by position), skipped, n, haplotypes: [{ alleles,
//                                                       count, frequency }] } over whole haplotypes (count descending)
//   await ld.prune(set, { pop, minR2: 0.1, minMaf: 0.01 }) → { kept, removed: [{ variant, reason: "maf" | "ld", maf,
//                                                       by?, r2? }], skipped } (input order: each kept variant removes
//                                                       every later one with r² ≥ minR2)
//   await ld.populations(a, b)                         → [{ pop, n, r2, dprime, haplotypes, freq: { a, b } }] for every
//                                                       population of the release's panels (freq: ALT frequencies)
//   await ld.traits(input, { pop, window, stat, min })  → GWAS Catalog rows at the variant and its proxies, with LD
//   await ld.eqtls(input, { pop, window, stat, min, tissues }) → GTEx eQTLs there (gene and tissue names joined)
//   await ld.arrays(set)                               → [{ variant, platforms: [names] }] (genotyping arrays)
//   await ld.pyramid(chrom, lo, hi, { pop, tiers, stat, threshold, maxDist, W, radius, maxVariants, run })
//                                                       → a region's LD pyramid in pixels (core/ld/pyramid.js; run: e.g.
//                                                       the app's worker pool)
//   ld.annotations                                     → the core annotation reads (core/annotations.js)
// Options: pop "CEU" or "CEU+YRI" (union of panels), build "grch37" (default) | "grch38" | "grch38_high_coverage".
// r2 / dprime are doubles (NaN when undefined: a monomorphic variant in the population); counts are over the
// population's haplotypes valid at both variants (n of them; chrX males carry one).
import { createSource } from "./source.js";
import { createDbsnp } from "./dbsnp.js";
import { createGenotypes } from "./genotypes.js";
import { createAnnotations } from "./annotations.js";
import { GENOTYPE, brief, describe, okOrThrow, buildOf, createVariants } from "./variants.js";
import { createPopulations, prepared } from "./population.js";
import { LDError } from "./errors.js";
import { decodeHaps } from "./haps.js";
import { chi2sf1 } from "./stats.js";
import { pyramid as drawPyramid } from "./ld/pyramid.js";
import { groupBy } from "./util.js";

export { LDError };
const BLOCK = 1 << 18; // pairs per kernel call in a matrix (bounds the per-pair count arrays)
const statOf = s => {
  if (s !== "r2" && s !== "dprime") throw new LDError("bad_input", `unknown statistic ${s} (r2 or dprime)`);
  return s;
};
const chromOf = c => String(c).replace(/^chr/i, "").toUpperCase();

/** a 2×2 count [n, alt a, alt b, alt both] for variants A, B and their r², D′ → the pair's statistics */
function pairStats([n, a1, a2, both], A, B, { r2, dprime }) {
  const haplotypes = { [A.ref + B.ref]: n - a1 - a2 + both, [A.ref + B.alt]: a2 - both, [A.alt + B.ref]: a1 - both,
    [A.alt + B.alt]: both };
  const delta = (n - a1 - a2 + both) * both - (a2 - both) * (a1 - both), chi2 = n * r2;
  const correlated = !(delta !== 0 && r2 > 0) ? [] : delta > 0 ? [[A.ref, B.ref], [A.alt, B.alt]] : [[A.ref, B.alt], [A.alt, B.ref]];
  return { n, haplotypes, r2, dprime, chi2, p: Number.isNaN(chi2) ? NaN : chi2sf1(chi2), correlated };
}

/** { root, open, kernel, manifest? }, or { file, kernel, manifest? } to share an opener and its cache (file(rel) →
 *  { file, metadata } | null, e.g. the planner's: src/parity/ldlink/context.js ctx.ld) */
export function createLD({ root, open, file, kernel, manifest }) {
  const source = file ? { file } : createSource(root, open, { manifest });
  const genotypes = createGenotypes(source.file), annotations = createAnnotations(source.file);
  const has = manifest ? { has: rel => !!manifest.files[rel] } : {};
  const variants = createVariants({ file: source.file, dbsnp: createDbsnp(source), ...has });
  const populations = createPopulations({ annotations, genotypes });
  const prepare = (rows, opts, use) => prepared(kernel, rows, opts, use);
  /** prepared rows i, j → their 2×2 count and r², D′ */
  const pairOf = (p, i, j) => {
    const e = kernel.exact(p, [i], [j]);
    return { c: kernel.counts(p, [i], [j])[0], r2: e.r2[0], dprime: e.dprime[0] };
  };

  async function proxy(input, { pop, build = "grch37", window = 500_000, stat = "r2", min = 0.1, tracks = [] } = {}) {
    statOf(stat);
    const [query] = (await variants.resolve([input], buildOf(build))).map(okOrThrow), q = query[GENOTYPE], chrom = query.chrom;
    const self = r => r.pos === q.pos && r.vcf_order === q.vcf_order && r.ref === q.ref && r.alt === q.alt;
    const near = (await genotypes.windowRows(build, chrom, Math.max(1, q.pos - window), q.pos + window)).filter(r => !self(r));
    const opts = await populations.options(build, chrom, pop);
    const m = near.length ? prepare([q, ...near], opts, p => kernel.exact(p, near.map(() => 0), near.map((_, i) => i + 1))) : null;
    const proxies = near.map((r, i) => ({ variant: brief(chrom, r), r2: m.r2[i], dprime: m.dprime[i], distance: r.pos - q.pos }))
      .filter(x => x[stat] >= min).sort((x, y) => y[stat] - x[stat] || Math.abs(x.distance) - Math.abs(y.distance));
    const out = { query, proxies };
    if (tracks.length) { // each track read once, at the query and every proxy
      const ps = [q.pos, ...proxies.map(x => x.variant.pos)], at = await Promise.all(tracks.map(t => annotations.at(t, build, chrom, ps)));
      const of = pos => Object.fromEntries(tracks.map((t, k) => [t, at[k].get(pos)]));
      out.query = Object.defineProperty({ ...query, annotations: of(q.pos) }, GENOTYPE, { value: q });
      for (const x of proxies) x.annotations = of(x.variant.pos);
    }
    return out;
  }
  /** the variant and its proxies with their rows of a track → [{ variant, r2, dprime, distance, row }] */
  async function inLD(track, input, o) {
    const { query, proxies } = await proxy(input, { ...o, tracks: [track] });
    const self = { variant: brief(query.chrom, query[GENOTYPE], query.rsid), r2: 1, dprime: 1, distance: 0,
      annotations: query.annotations };
    return [self, ...proxies].flatMap(x => x.annotations[track].map(({ key: _, ...row }) => ({ variant: x.variant, r2: x.r2,
      dprime: x.dprime, distance: x.distance, row })));
  }

  return {
    annotations,
    async resolve(inputs, { build = "grch37" } = {}) { return { variants: await variants.resolve(inputs, buildOf(build)) }; },
    async variant(input, build = "grch37") { return okOrThrow((await variants.resolve([input], buildOf(build)))[0]); },
    async region(chrom, lo, hi, { build = "grch37", tiers = ["common"] } = {}) {
      const c = chromOf(chrom);
      return { variants: (await genotypes.windowRows(buildOf(build), c, lo, hi, tiers)).map(r => describe(`chr${c}:${r.pos}`, c, r)) };
    },
    /**
     * the LD pyramid of [lo, hi]: every pair within maxDist aggregated to W pixels across (core/ld/pyramid.js), over the
     * region's rows of `tiers`; run(rows, q) computes it (default: in this thread; app/workers/pool.js pyramid: Web
     * Workers) → { variants (by position), W, H, grid (value per pixel, -1 none), bi, bj (the pixel's pair: variant
     * indexes), pairs, … }; more than maxVariants rows → LDError bad_input with `count`
     */
    async pyramid(chrom, lo, hi, { pop, build = "grch37", tiers = ["common"], stat = "r2", threshold = 0, maxDist = 500_000, W = 800,
      radius, maxVariants = Infinity, run } = {}) {
      statOf(stat);
      const c = chromOf(chrom), rows = (await genotypes.windowRows(buildOf(build), c, lo, hi, tiers))
        .filter(r => r.pos >= lo && r.pos <= hi).sort((x, y) => x.pos - y.pos || x.vcf_order - y.vcf_order);
      if (rows.length > maxVariants)
        throw new LDError("bad_input", `${rows.length} variants in the region (up to ${maxVariants})`, { count: rows.length });
      const { samples, haploidMales, hapIndexes } = await populations.options(build, c, pop);
      const q = { samples, haploidMales: [...haploidMales], hapIndexes, maxDist: Math.min(maxDist, hi - lo), threshold, stat, W, lo, hi,
        radius: radius ?? Math.max(0, Math.min(6, Math.floor(W / Math.max(1, rows.length) / 2))) };
      const thin = rows.map(r => ({ pos: r.pos, haps: r.haps, missing: r.missing, male_haploid: r.male_haploid }));
      const res = rows.length < 2 ? { W, H: 0, grid: new Float32Array(0), bi: new Int32Array(0), bj: new Int32Array(0), pairs: 0 }
        : await (run ?? ((rs, o) => drawPyramid(rs, o, { kernel })))(thin, q);
      return { ...res, chrom: c, lo, hi, stat, variants: rows.map(r => describe(`chr${c}:${r.pos}`, c, r)) };
    },
    async pair(a, b, { pop, build = "grch37" } = {}) {
      const [A, B] = await variants.two(a, b, buildOf(build)), opts = await populations.options(build, A.chrom, pop);
      const { c, r2, dprime } = prepare([A[GENOTYPE], B[GENOTYPE]], opts, p => pairOf(p, 0, 1));
      return { a: A, b: B, ...pairStats(c, A, B, { r2, dprime }) };
    },
    async matrix(inputs, { pop, build = "grch37" } = {}) {
      const { ok, skipped, chrom } = await variants.set(inputs, buildOf(build)), n = ok.length;
      const r2 = new Float64Array(n * n), dprime = new Float64Array(n * n);
      if (n) prepare(ok.map(v => v[GENOTYPE]), await populations.options(build, chrom, pop), p => {
        // the pairs j ≥ i of rows i0 … i1 - 1, about BLOCK per kernel call, each written to both triangles
        for (let i0 = 0, i1; i0 < n; i0 = i1) {
          const I = [], J = [];
          for (i1 = i0; i1 < n && (I.length === 0 || I.length + n - i1 <= BLOCK); i1++)
            for (let j = i1; j < n; j++) { I.push(i1); J.push(j); }
          const e = kernel.exact(p, I, J);
          for (let k = 0; k < I.length; k++) {
            r2[I[k] * n + J[k]] = r2[J[k] * n + I[k]] = e.r2[k];
            dprime[I[k] * n + J[k]] = dprime[J[k] * n + I[k]] = e.dprime[k];
          }
        }
      });
      const grid = a => Array.from({ length: n }, (_, i) => a.subarray(i * n, (i + 1) * n));
      return { variants: ok, skipped, r2: grid(r2), dprime: grid(dprime) };
    },
    proxy,
    async haplotypes(inputs, { pop, build = "grch37" } = {}) {
      const { ok, skipped, chrom } = await variants.set(inputs, buildOf(build)), vs = [...ok].sort((a, b) => a.pos - b.pos);
      if (!vs.length) return { variants: [], skipped, n: 0, haplotypes: [] };
      const { members, haploidMales, samples } = await populations.options(build, chrom, pop), hbytes = Math.ceil((2 * samples) / 8);
      const cols = vs.map(v => { const r = v[GENOTYPE]; return { r, bits: decodeHaps(r.haps, hbytes) }; }), haps = new Map();
      for (const s of members) for (const h of [0, 1]) { // a haplotype counts when every variant has its allele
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
      const { ok, skipped, chrom } = await variants.set(inputs, buildOf(build)), kept = [], removed = [];
      if (!ok.length) return { kept, removed, skipped };
      prepare(ok.map(v => v[GENOTYPE]), await populations.options(build, chrom, pop), p => {
        const I = ok.map((_, i) => i), maf = kernel.counts(p, I, I).map(([n, a]) => (n ? Math.min(a, n - a) / n : NaN));
        const alive = maf.map(m => m >= minMaf);
        alive.forEach((a, i) => { if (!a) removed.push({ variant: ok[i], reason: "maf", maf: maf[i] }); });
        for (let i = 0; i < ok.length; i++) { // in input order, each kept variant removes every later one in LD with it
          if (!alive[i]) continue;
          kept.push(ok[i]);
          const J = []; for (let j = i + 1; j < ok.length; j++) if (alive[j]) J.push(j);
          const e = kernel.exact(p, J.map(() => i), J);
          J.forEach((j, k) => {
            if (!(e.r2[k] >= minR2)) return;
            alive[j] = false; removed.push({ variant: ok[j], reason: "ld", maf: maf[j], by: ok[i], r2: e.r2[k] });
          });
        }
      });
      return { kept, removed, skipped };
    },
    async populations(a, b, { build = "grch37" } = {}) {
      const [A, B] = await variants.two(a, b, buildOf(build)), out = [];
      for (const pop of (await populations.panels()).keys()) {
        const { c, r2, dprime, f } = prepare([A[GENOTYPE], B[GENOTYPE]], await populations.options(build, A.chrom, pop),
          p => ({ ...pairOf(p, 0, 1), f: kernel.counts(p, [0, 1], [0, 1]) }));
        out.push({ pop, ...pairStats(c, A, B, { r2, dprime }), freq: { a: f[0][1] / f[0][0], b: f[1][1] / f[1][0] } });
      }
      return out;
    },
    traits: (input, o = {}) => inLD("gwas", input, o),
    async eqtls(input, { tissues, ...o } = {}) {
      const [hits, ts, gs] = await Promise.all([inLD("eqtl", input, o), annotations.table("gtex_tissues"),
        annotations.table("gtex_genes")]);
      // the first row per id names it
      const first = (rows, id, name) => new Map([...groupBy(rows, r => r[id])].map(([k, xs]) => [k, xs[0][name]]));
      const tissue = first(ts, "tissueSiteDetailId", "tissueSiteDetail"), gene = first(gs, "gene_id_v26", "gene_name_v26");
      const want = tissues && new Set(tissues);
      return hits.filter(x => !want || want.has(x.row.tissue)).map(x => ({ ...x, gene: gene.get(x.row.gene_id) ?? null,
        tissue: tissue.get(x.row.tissue) ?? null }));
    },
    async arrays(inputs, { build = "grch37" } = {}) {
      const vs = (await variants.resolve(inputs, buildOf(build))).filter(v => v.status === "ok"), out = [];
      for (const [chrom, group] of groupBy(vs, v => v.chrom)) {
        const at = await annotations.at("arrays", build, chrom, group.map(v => v.pos));
        for (const v of group) out.push({ variant: v, platforms: [...new Set(at.get(v.pos).flatMap(r => (r.platforms ?? "").split("|"))
          .filter(Boolean))] });
      }
      return out.sort((x, y) => vs.indexOf(x.variant) - vs.indexOf(y.variant));
    },
  };
}
