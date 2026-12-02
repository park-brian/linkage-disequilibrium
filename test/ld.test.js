// The core LD API (src/core/ld.js) against the LDlink ports on the release: the same statistics where both pick the
// same rows (the example SNPs: the allele-aware row is LDlink's row) — pair, matrix, proxy, haplotypes (LDhap),
// pruning (SNPclip), populations (LDpop) — its typed statuses and errors, and the set reads the ports have no limit-free
// form of (a blocked matrix, traits, eQTLs and arrays in LD).
import { test } from "node:test";
import assert from "node:assert/strict";
import { existsSync } from "node:fs";
import { RELEASE } from "../tools/config.js";

const needData = { skip: process.env.LD_SKIP_DATA === "1" && "LD_SKIP_DATA=1" };
const EX = ["rs13426489", "rs4442975", "rs13387042", "rs13412666", "rs6721996", "rs12465506", "rs12613955", "rs12620095"];
async function setup() {
  assert.ok(existsSync(`${RELEASE}/manifest.json`), `no release at ${RELEASE}`);
  const { asyncBufferFromFile, cachedAsyncBuffer } = await import("hyparquet");
  const { jsKernel } = await import("../src/core/ld/kernel.js");
  const { createLD } = await import("../src/core/ld.js");
  const { createContext } = await import("../src/parity/ldlink/context.js");
  const open = async p => cachedAsyncBuffer(await asyncBufferFromFile(p));
  const ctx = await createContext({ root: RELEASE, open, kernel: jsKernel() });
  return { ld: createLD({ root: RELEASE, open, kernel: jsKernel() }), ctx };
}

test("core LD API: pair, matrix and proxy agree with LDpair / LDmatrix on the example SNPs", needData, async () => {
  const { ld, ctx } = await setup();
  const { ldpair } = await import("../src/parity/ldlink/ldpair.js");
  const { ldmatrix } = await import("../src/parity/ldlink/ldmatrix.js");
  const p = await ld.pair("rs3", "rs4", { pop: "CEU" });
  const port = (await ldpair(ctx, { var1: "rs3", var2: "rs4", pop: "CEU", build: "grch37" }))[0];
  assert.equal(p.r2.toFixed(4), (+port.statistics.r2).toFixed(4));
  assert.equal(p.dprime.toFixed(4), (+port.statistics.d_prime).toFixed(4));
  assert.equal(Object.values(p.haplotypes).reduce((a, b) => a + b, 0), p.n);
  assert.deepEqual([p.a.pos, p.b.pos], [32446842, 32447222]);
  const m = await ld.matrix(EX, { pop: "CEU" }), pm = await ldmatrix(ctx, { inputs: EX, pop: "CEU", build: "grch37" });
  const ix = pm.ids.map(id => m.variants.findIndex(v => v.input === id)); // the port sorts by position
  for (let i = 0; i < pm.ids.length; i++) for (let j = 0; j < pm.ids.length; j++) {
    if (pm.r2[i][j] !== "NA") assert.ok(Math.abs(+pm.r2[i][j] - m.r2[ix[i]][ix[j]]) <= 5e-4, `${pm.ids[i]} × ${pm.ids[j]}`);
  }
  const { query, proxies } = await ld.proxy("rs3", { pop: "CEU", window: 100_000 });
  assert.equal(query.rsid, "rs3");
  assert.ok(proxies.every((x, k) => x.r2 >= 0.1 && (k === 0 || x.r2 <= proxies[k - 1].r2)), "r² ≥ min, descending");
  const byD = (await ld.proxy("rs3", { pop: "CEU", window: 100_000, stat: "dprime", min: 0.9 })).proxies;
  assert.ok(byD.length && byD.every((x, k) => x.dprime >= 0.9 && (k === 0 || x.dprime <= byD[k - 1].dprime)), "D′ ≥ min, descending");
  assert.equal(proxies.find(x => x.variant.rsid === "rs4")?.r2.toFixed(6), p.r2.toFixed(6));
});

test("core LD API: typed errors", needData, async () => {
  const { ld } = await setup();
  const code = async f => { try { await f(); return "none"; } catch (e) { assert.equal(e.name, "LDError"); return e.code; } };
  assert.equal(await code(() => ld.pair("xyz", "rs4", { pop: "CEU" })), "bad_input");
  assert.equal(await code(() => ld.pair("rs3", "rs4", { pop: "NOPE" })), "unknown_population");
  assert.equal(await code(() => ld.pair("rs3", "rs13426489", { pop: "CEU" })), "chromosomes_differ");
  assert.equal(await code(() => ld.pair("rs99999999999", "rs4", { pop: "CEU" })), "not_found");
  assert.equal(await code(() => ld.variant("rs3", "hg19")), "bad_input");
  assert.equal((await ld.variant("chr13:32446842")).rsid, "rs3"); // a coordinate: the row that starts there
});

test("core LD API: a set resolves with a status per variant; pair statistics as LDpair's", needData, async () => {
  const { ld, ctx } = await setup();
  const { ldpair } = await import("../src/parity/ldlink/ldpair.js");
  const { variants } = await ld.resolve(["rs3", "chr13:32446842", "banana", "rs99999999999", ...EX]);
  assert.deepEqual(variants.slice(0, 4).map(v => v.status), ["ok", "ok", "bad_input", "not_found"]);
  assert.ok(variants.slice(4).every(v => v.status === "ok"));
  const p = await ld.pair(variants[0], "rs4", { pop: "CEU" }), port = (await ldpair(ctx, { var1: "rs3", var2: "rs4", pop: "CEU",
    build: "grch37" }))[0];
  assert.equal(p.chi2.toFixed(4), (+port.statistics.chisq).toFixed(4));
  assert.ok(p.p < 1e-4 && port.statistics.p === "<0.0001");
  assert.deepEqual(p.correlated.map(([x, y]) => `rs3(${x}) allele is correlated with rs4(${y}) allele`), port.corr_alleles);
});

test("core LD API: haplotypes, pruning and populations agree with LDhap, SNPclip and LDpop", needData, async () => {
  const { ld, ctx } = await setup();
  const { ldhap } = await import("../src/parity/ldlink/ldhap.js");
  const { snpclip } = await import("../src/parity/ldlink/snpclip.js");
  const { ldpop } = await import("../src/parity/ldlink/ldpop.js");
  const h = await ld.haplotypes(EX, { pop: "CEU" }), lh = await ldhap(ctx, { snps: EX, pop: "CEU", build: "grch37" });
  assert.deepEqual(h.haplotypes.map(x => `${x.alleles.join("_")} ${x.count}`),
    Object.values(lh.haplotypes).map(x => `${x.Haplotype} ${x.Count}`));
  const pr = await ld.prune(EX, { pop: "CEU" }), text = (await snpclip(ctx, { snps: EX.join("\n"), pop: "CEU" })).text;
  const keptPort = text.split("\n").filter(l => l.endsWith("Variant kept.")).map(l => l.split("\t")[0]);
  assert.deepEqual(pr.kept.map(v => v.input), keptPort);
  assert.ok(pr.removed.every(x => x.reason === "ld" && x.r2 >= 0.1 && x.by.input === keptPort[0]));
  const pops = await ld.populations("rs3", "rs4"), table = (await ldpop(ctx, { var1: "rs3", var2: "rs4", pop: "ALL",
    build: "grch37" })).text.split("\n").slice(1).filter(Boolean).map(l => l.split("\t"));
  for (const row of table) { // Population Abbrev N freq1 freq2 R2 D' Chisq P
    const x = pops.find(q => q.pop === row[1]);
    assert.equal(x.r2.toFixed(4), (+row[5]).toFixed(4), `${row[1]} r2`);
    assert.equal(x.n, 2 * +row[2], `${row[1]} haplotypes`);
  }
});

test("core LD API: a matrix of any size in blocks; traits, eQTLs and arrays in LD", needData, async () => {
  const { ld } = await setup();
  const { variants } = await ld.region("22", 30_000_000, 30_300_000);
  const m = await ld.matrix([...variants, "banana"], { pop: "EUR" }), n = m.variants.length;
  assert.equal(n, variants.length); assert.deepEqual(m.skipped.map(v => v.status), ["bad_input"]);
  for (const [i, j] of [[0, n - 1], [3, 7], [n >> 1, n >> 2]]) assert.equal(m.r2[i][j], m.r2[j][i]);
  const two = await ld.pair(variants[3], variants[7], { pop: "EUR" });
  assert.ok(Object.is(two.r2, m.r2[3][7]) || Math.abs(two.r2 - m.r2[3][7]) < 1e-12);
  const traits = await ld.traits("rs4442975", { pop: "CEU", min: 0.5 });
  assert.ok(traits.some(t => t.distance === 0) && traits.every(t => t.r2 >= 0.5 && t.row.trait));
  const eq = await ld.eqtls("rs4442975", { pop: "CEU", tissues: ["Testis"] });
  assert.ok(eq.every(x => x.row.tissue === "Testis" && x.tissue === "Testis" && x.r2 >= 0.1));
  const arr = await ld.arrays(["rs13426489", "banana"]);
  assert.equal(arr.length, 1); assert.ok(arr[0].platforms.includes("Illumina Infinium OncoArray-500K"));
});

test("core LD API: a large rsID list resolves the same through the label scan as directly", needData, async () => {
  const { ld } = await setup();
  const ids = (await ld.region("22", 30_000_000, 30_400_000)).variants.filter(v => v.rsid).slice(0, 400).map(v => v.rsid);
  const inputs = [...ids.slice(0, 150), "rs3", "rs99999999999", "banana", ...ids.slice(150), "rs13426489"];
  assert.ok(ids.length >= 300);
  const grown = (await ld.resolve(inputs)).variants, direct = []; // lists of up to 32 always resolve directly
  for (let k = 0; k < inputs.length; k += 30) direct.push(...(await ld.resolve(inputs.slice(k, k + 30))).variants);
  assert.deepEqual(grown.map(v => ({ ...v })), direct.map(v => ({ ...v })));
});

test("core LD API: a region's pyramid — shares merge to the same pixels, and a pixel holds its pair's LD", needData, async () => {
  const { ld } = await setup();
  const { jsKernel } = await import("../src/core/ld/kernel.js");
  const { pyramid } = await import("../src/core/ld/pyramid.js");
  const o = { pop: "EUR", maxDist: 200_000, W: 400 }, kernel = jsKernel();
  const one = await ld.pyramid("22", 30_000_000, 30_400_000, o);
  const four = await ld.pyramid("22", 30_000_000, 30_400_000, { ...o,
    run: (rows, q) => pyramid(rows, q, { size: 4, minPairs: 1e4, kernel }) });
  assert.ok(one.variants.length > 500 && one.pairs > 0 && four.workers > 1);
  assert.deepEqual([four.pairs, four.W, four.H], [one.pairs, one.W, one.H]);
  assert.ok(one.grid.every((v, k) => v === four.grid[k] && one.bi[k] === four.bi[k] && one.bj[k] === four.bj[k]), "same pixels");
  const k = one.grid.reduce((b, v, i) => (v > one.grid[b] ? i : b), 0);
  const p = await ld.pair(one.variants[one.bi[k]], one.variants[one.bj[k]], o);
  assert.ok(Math.abs(p.r2 - one.grid[k]) < 1e-6, `pixel ${one.grid[k]} vs pair ${p.r2}`);
  const code = async f => { try { await f(); return "none"; } catch (e) { return e.code; } };
  assert.equal(await code(() => ld.pyramid("22", 30_000_000, 30_400_000, { ...o, maxVariants: 10 })), "bad_input");
});

