// The engine: a worker that holds the release, the kernel and every module, so the page never waits for a computation.
// It answers three questions (workers/call.js): ["open"], ["run", module, form, room], ["options", list]. A run's answer
// carries all its view draws (the figure's genes and recombination too): the page reads no data itself.
import { asyncBufferFromUrl } from "../src/deps.js";
import { loadKernel, KERNEL_WASM } from "../src/core/ld/kernel.js";
import { cached, coalesce } from "../src/core/parquet.js";
import { createContext } from "../src/parity/ldlink/context.js";
import { ldmatrix } from "../src/parity/ldlink/ldmatrix.js";
import { ldpair } from "../src/parity/ldlink/ldpair.js";
import { ldpop } from "../src/parity/ldlink/ldpop.js";
import { ldhap, ldhapText } from "../src/parity/ldlink/ldhap.js";
import { ldproxy } from "../src/parity/ldlink/ldproxy.js";
import { snpclip } from "../src/parity/ldlink/snpclip.js";
import { snpchip } from "../src/parity/ldlink/snpchip.js";
import { ldtrait } from "../src/parity/ldlink/ldtrait.js";
import { ldexpress } from "../src/parity/ldlink/ldexpress.js";
import { ldassoc } from "../src/parity/ldlink/ldassoc.js";
import { ldherit } from "../src/parity/ldlink/ldherit.js";
import { ldcorrelation } from "../src/parity/ldlink/ldcorrelation.js";
import { ldscore } from "../src/parity/ldlink/ldscore.js";
import { secureFilename } from "../src/parity/ldsc/normalize.js";
import { region } from "./region.js";
import { releaseUrl, readManifest } from "./site.js";
import { answer } from "./workers/call.js";

let opening;
/** the release, opened once; a failed load is tried again by the next question */
function open() {
  return (opening ??= (async () => {
    const t0 = performance.now(), root = releaseUrl();
    const [kernel, manifest] = await Promise.all([
      fetch(KERNEL_WASM).then(async r => loadKernel(new Uint8Array(await r.arrayBuffer()))), readManifest(root)]);
    // byteLength from the manifest: no HEAD request per file; reads issued together share Range requests
    const openFile = async (url, byteLength) => cached(coalesce(await asyncBufferFromUrl({ url, byteLength })));
    const ctx = await createContext({ root, open: openFile, kernel, manifest });
    return { ctx, ready: { backend: kernel.backend, ms: Math.round(performance.now() - t0) } };
  })().catch(err => { opening = undefined; throw err; }));
}

// ---- files: uploads and LDlink's examples ----

/** one of LDlink's example inputs from the release's examples/ → a Blob (a failed fetch throws, naming the file) */
async function example(ctx, name) {
  const res = await fetch(`${ctx.root}/examples/${name}`);
  if (!res.ok) throw new Error(`could not read the example ${name} (HTTP ${res.status})`);
  return res.blob();
}
/**
 * an uploaded sumstats file's text as LDlink's normalizer reads it: gunzipped when the name ends in .gz, UTF-8 with a
 * BOM kept (Python reads it as a character); a file that is not UTF-8 fails as LDlink's validation does
 */
async function uploadText(file) {
  let stream = file.stream();
  if (file.name.endsWith(".gz")) stream = stream.pipeThrough(new DecompressionStream("gzip"));
  const bytes = new Uint8Array(await new Response(stream).arrayBuffer());
  try { return new TextDecoder("utf-8", { fatal: true, ignoreBOM: true }).decode(bytes); }
  catch { throw new Error("An error occurred while validating the file."); }
}
/** a sumstats input: the uploaded file, or LDlink's example from the release → { text, filename, isExample } */
async function sumstats(ctx, file, name) {
  if (file) return { text: await uploadText(file), filename: file.name, isExample: false };
  return { text: await (await example(ctx, name)).text(), filename: name, isExample: true };
}

// ---- the modules: a form's values → the port's call → what its view draws ----

const lines = s => s.split(/\r?\n/);
/** a locus result with its figure's genes and recombination */
async function withTracks(ctx, a, o) {
  if (!o.plot) return o;
  const { chrom, lo, hi } = o.plot, where = [a.build, chrom, lo, hi];
  const [genes, recomb] = await Promise.all([ctx.genes(...where), ctx.recomb(...where)]);
  return { ...o, genes, recomb };
}
/** a matrix with its variants' positions and the genes around them */
async function withAxis(ctx, a, o) {
  if (!o.ids.length) return o;
  const { variants } = await ctx.planner.query({ build: a.build, inputs: o.ids }), pos = variants.map(v => v.pos), { chrom } = variants[0];
  const from = Math.min(...pos), to = Math.max(...pos), pad = Math.max(5000, (to - from) * 0.025);
  const genes = await ctx.genes(a.build, chrom, Math.max(0, from - pad), to + pad);
  return { ...o, chrom, pos, from, to, lo: from - pad, hi: to + pad, genes };
}
const RUN = {
  Pyramid: region,
  LDmatrix: async (ctx, a) => withAxis(ctx, a, await ldmatrix(ctx, { ...a, inputs: lines(a.snps) })),
  LDpair: ldpair, LDpop: ldpop, LDtrait: ldtrait, SNPclip: snpclip,
  LDhap: async (ctx, a) => {
    const o = await ldhap(ctx, { ...a, snps: lines(a.snps) });
    return o.error ? o : { text: ldhapText(o, a.build), warning: o.warning };
  },
  LDproxy: async (ctx, a) => withTracks(ctx, a, await ldproxy(ctx, a, { plot: true })),
  SNPchip: (ctx, a) => snpchip(ctx, { ...a, platforms: a.platforms.join("+") }),
  LDexpress: (ctx, a) => ldexpress(ctx, { ...a, tissues: a.tissues.join("+") }),
  LDassoc: async (ctx, a) => {
    // no file chosen: LDlink's bundled prostate-cancer example for the build, only when asked for (a 17 MB download)
    if (!a.file && a.example !== "yes") throw new Error("Choose an association file, or LDlink's prostate example.");
    const text = await (a.file ?? await example(ctx, `prostate_example_${a.build === "grch37" ? "grch37" : "grch38"}.txt`)).text();
    return withTracks(ctx, a, await ldassoc(ctx, { ...a, text, columns: a.columns.split(",").map(s => s.trim()),
      origin: a.origin || undefined, window: a.region === "region" ? undefined : a.window }, { plot: true, stat: a.r2_d }));
  },
  LDherit: async (ctx, a) => ldherit(ctx, { ...a, ...(await sumstats(ctx, a.file, a.example)) }),
  LDcorrelation: async (ctx, a) => {
    const [s1, s2] = await Promise.all([sumstats(ctx, a.file, a.example), sumstats(ctx, a.file2, a.example2)]);
    return ldcorrelation(ctx, { ...a, text: s1.text, filename: s1.filename, text2: s2.text, filename2: s2.filename,
      isExample: s1.isExample && s2.isExample });
  },
  LDscore: async (ctx, a) => {
    const picked = a.files?.length ? a.files : null, names = picked ? picked.map(f => f.name) : ["22.bed", "22.bim", "22.fam"], files = {};
    for (const [k, n] of names.entries()) {
      const blob = picked ? picked[k] : await example(ctx, n), key = picked ? secureFilename(n) : n; // the name LDlink saves it under
      files[key] = n.endsWith(".bed") ? new Uint8Array(await blob.arrayBuffer()) : await blob.text();
    }
    return ldscore({ ...a, filename: names.join(","), isExample: !picked, files });
  },
};
/** option lists read from the release, as [value, text] */
const OPTIONS = {
  platforms: async ctx => (await ctx.platforms()).map(p => [p.code, p.platform]),
  tissues: async ctx => (await ctx.gtexTissueIds()).map(id => [id, id]),
};

answer(async ([ask, name, form, room]) => {
  const { ctx, ready } = await open();
  if (ask === "open") return ready;
  if (ask === "options") return OPTIONS[name](ctx);
  return RUN[name](ctx, { ...form, pop: [form.pop].flat().join("+") }, room); // several populations are one: "CEU+YRI"
});
