// The module table: each module's form fields and how its result is shown (render.js); what a run does with them is the
// engine's (engine.js). buildForm(name) draws one module's form into #form.
import { POPS } from "../src/parity/ldlink/common.js";
import { $, show, notice, showText, showPair, showPyramid, showMatrix, showProxy, showAssoc, showLog } from "./render.js";

const EXAMPLE = ["rs13426489", "rs4442975", "rs13387042", "rs13412666", "rs6721996", "rs12465506", "rs12613955", "rs12620095"];
const f = {
  snps: (name = "snps", value = EXAMPLE.join("\n"), label = "Variants (rsID or chr:pos, one per line)") => ({ name, type: "textarea", label,
    value }),
  pop: (multiple = true, value = ["CEU"]) => ({ name: "pop", type: "select", label: "Population", options: POPS, multiple, value }),
  build: () => ({ name: "build", type: "select", label: "Genome build", options: ["grch37", "grch38", "grch38_high_coverage"],
    value: ["grch37"] }),
  stat: () => ({ name: "r2_d", type: "select", label: "Statistic", options: ["r2", "d"], value: ["r2"] }),
  num: (name, label, value) => ({ name, type: "number", label, value }),
  text: (name, label, value) => ({ name, type: "text", label, value }),
  annotate: () => ({ name: "annotate", type: "select", label: "Plot labels", options: [["forge", "FORGEdb score"], ["regulome",
    "RegulomeDB rank"], ["no", "none"]], value: ["forge"] }),
  transcripts: () => ({ name: "collapse", type: "select", label: "Genes", options: [["yes", "collapse transcripts"], ["no",
    "all transcripts"]], value: ["yes"] }),
  ldscPop: () => ({ name: "pop", type: "select", label: "LD score population", options: LDSC_POPS, value: ["EUR"] }),
  scale: () => ({ name: "scale", type: "select", label: "Scale", options: ["observed", "liability"], value: ["observed"] }),
  tissues: (label = "Tissues") => ({ name: "tissues", type: "select", label, options: [], multiple: true, value: ["Whole_Blood", "Lung"],
    source: "tissues" }),
};

// LDlink's LD score populations (client/src/components/select/ldscore-pop-select.tsx)
const LDSC_POPS = ["EUR", "EAS", "AFR", "AMR", "ASJ", "EST", "FIN", "NFE", "NWE", "SEU"];
const SUMSTATS = ["BBJ_HDLC22.txt", "BBJ_LDLC22.txt"];
const example = (name, label, value) => ({ name, type: "select", label, options: SUMSTATS, value: [value] });
export const MODULES = {
  Pyramid: { show: showPyramid, fields: [
    f.text("region", "Region (chr:start-end) or a variant ± half the width", "chr22:30,000,000-31,000,000"),
    f.num("width", "Width around a variant (bp)", 500000), f.pop(true, ["EUR"]), f.build(), f.stat(),
    { name: "tiers", type: "select", label: "Variants (MAF tiers)", multiple: true, value: ["common"],
      options: [["common", "common (MAF ≥ 5%)"], ["low", "low (1–5%)"], ["rare", "rare (< 1%)"]] },
    f.num("maxDist", "Max pair distance (bp)", 500000), f.num("threshold", "Hide pairs below", 0.05),
    f.num("workers", "Workers (0 = one per core, up to 8)", 0), f.tissues("eQTL tissues"),
    { name: "scores", type: "select", label: "FORGEdb / RegulomeDB track", options: [["yes", "show"], ["no", "hide"]], value: ["yes"] }] },
  LDmatrix: { show: showMatrix, fields: [f.snps(), f.pop(), f.build(), f.stat()] },
  LDpair: { show: showPair, fields: [f.text("var1", "Variant 1", "rs3"), f.text("var2", "Variant 2", "rs4"), f.pop(), f.build()] },
  LDpop: { show: showText, fields: [f.text("var1", "Variant 1", "rs3"), f.text("var2", "Variant 2", "rs4"), f.pop(true, ["EUR"]),
    f.build()] },
  LDhap: { show: showText, fields: [f.snps(), f.pop(), f.build()] },
  LDproxy: { show: showProxy, fields: [f.text("var", "Variant", "rs3"), f.pop(), f.build(), f.stat(),
    f.num("window", "Window (bp)", 500000), f.annotate(), f.transcripts()] },
  SNPclip: { show: showText, fields: [f.snps(), f.pop(), f.build(), f.num("r2_threshold", "r² threshold", 0.1),
    f.num("maf_threshold", "MAF threshold", 0.01)] },
  SNPchip: { show: showText, fields: [f.snps(), f.build(),
    { name: "platforms", type: "select", label: "Arrays", options: [], multiple: true, value: "all", source: "platforms" }] },
  LDtrait: { show: showText, fields: [f.snps(), f.pop(), f.build(), f.stat(), f.num("r2_d_threshold", "Threshold", 0.1),
    f.num("window", "Window (bp)", 500000)] },
  LDexpress: { show: showText, fields: [f.snps("snps", "rs3\nrs12465506"), f.pop(), f.build(), f.tissues(), f.stat(),
    f.num("r2_d_threshold", "LD threshold", 0.1), f.num("p_threshold", "p threshold", 0.1), f.num("window", "Window (bp)", 500000)] },
  LDassoc: { show: showAssoc, fields: [{ name: "file", type: "file", label: "Association file" },
    { name: "example", type: "select", label: "No file: use", value: ["no"],
      options: [["no", "nothing (choose a file)"], ["yes", "LDlink's prostate example (17 MB)"]] },
    f.text("columns", "Column names (chr, pos, p)", "chr,pos,p"),
    { name: "region", type: "select", label: "Region", options: ["variant", "gene", "region"], value: ["variant"] },
    f.text("origin", "Index variant (rsID; blank = lowest p)", "rs7837688"), f.text("name", "Gene (gene mode)", "MYC"),
    f.text("start", "Start (region mode)", "chr8:128000000"), f.text("end", "End (region mode)", "chr8:128700000"),
    f.num("window", "Window (bp)", 100000), f.pop(true, ["EUR"]), f.build(), f.stat(), f.annotate(), f.transcripts()] },
  LDherit: { show: showLog, fields: [{ name: "file", type: "file", label: "Summary statistics (blank: LDlink's example)" },
    example("example", "Example", SUMSTATS[0]), f.ldscPop(), f.scale(), f.text("samp_prev", "Sample prevalence (liability)", ""),
    f.text("pop_prev", "Population prevalence (liability)", "")] },
  LDcorrelation: { show: showLog, fields: [{ name: "file", type: "file", label: "Summary statistics 1 (blank: example)" },
    example("example", "Example 1", SUMSTATS[0]), { name: "file2", type: "file", label: "Summary statistics 2 (blank: example)" },
    example("example2", "Example 2", SUMSTATS[1]), f.ldscPop(), f.scale(),
    f.text("samp_prev", "Sample prevalences (two, comma-separated)", ""), f.text("pop_prev", "Population prevalences (two)", "")] },
  LDscore: { show: showLog, fields: [
    { name: "files", type: "file", multiple: true, label: "PLINK .bed, .bim, .fam (blank: LDlink's chromosome 22 example)" },
    { ...f.num("ldwindow", "Window", 1), asText: true },
    { name: "windUnit", type: "select", label: "Window unit", options: [["cm", "cM"], ["kb", "kb"]], value: ["cm"] }] },
};

/** a field; `given` (from the hash query) replaces its default: text as is, selections split on "+" */
function field(fd, engine, given, loading) {
  if (given != null) fd = { ...fd, value: fd.type === "select" ? given.split("+") : given };
  let el;
  if (fd.type === "textarea") { el = document.createElement("textarea"); el.value = fd.value; }
  else if (fd.type === "select") {
    el = document.createElement("select"); el.multiple = !!fd.multiple;
    // value "all" selects every option (SNPchip: LDlink's form starts with all platforms, client/src/app/snpchip/form.tsx)
    const fill = opts => el.replaceChildren(...opts.map(o => { const [v, t] = Array.isArray(o) ? o : [o, o]; const op = new Option(t, v);
      op.selected = fd.value === "all" || fd.value.includes(v); return op; }));
    fill(fd.options);
    // a list that fails to load keeps its defaults (a linked run still goes ahead, and reports what it can)
    if (fd.source) loading.push(engine(["options", fd.source]).then(fill).catch(err => console.error(`${fd.label} list:`, err)));
  } else { el = document.createElement("input"); el.type = fd.type; if (fd.value !== undefined) el.value = fd.value;
    if (fd.type === "number") el.step = "any"; if (fd.multiple) el.multiple = true; }
  el.name = fd.name;
  return el;
}
/** a field's value: selections as arrays (multiple) or strings, files as File(s), number fields as numbers (unless
 *  asText: the port parses the text itself, as LDlink does) */
const value = (fd, el) => (fd.type === "select" ? (fd.multiple ? [...el.selectedOptions].map(o => o.value) : el.value)
  : fd.type === "file" ? (fd.multiple ? [...el.files] : el.files[0]) : fd.type === "number" && !fd.asText ? +el.value : el.value);

/** a module's inputs as the hash query: every field but files, selections joined with "+" */
const toQuery = (name, a) => new URLSearchParams(Object.entries(a)
  .filter(([k]) => MODULES[name].fields.some(fd => fd.name === k && fd.type !== "file"))
  .map(([k, v]) => [k, Array.isArray(v) ? v.join("+") : String(v ?? "")])).toString();

let run = null; // the run whose result will be shown: another run, or another form, takes its place
/**
 * draw module `name`'s form; engine(question): engine.js; status(msg) → the status line; query: initial field values
 * (URLSearchParams from the hash), with run=1 to run at once. Running writes the inputs back to the hash.
 */
export function buildForm(name, { engine, status, query = new URLSearchParams() }) {
  const form = $("#form"), m = MODULES[name], loading = []; // loading: option lists read from the release
  if (run) { run = null; status(""); } // the run in flight no longer reports
  const go = Object.assign(document.createElement("button"), { type: "submit", textContent: `Run ${name}` });
  form.replaceChildren(...m.fields.map(fd => {
    const label = document.createElement("label"); label.append(fd.label, field(fd, engine, query.get(fd.name), loading)); return label;
  }), go);
  form.onsubmit = async e => {
    e.preventDefault(); go.disabled = true;
    const mine = run = {}, a = Object.fromEntries(m.fields.map(fd => [fd.name, value(fd, form.elements[fd.name])]));
    history.replaceState(null, "", `${location.search}#${name}?${toQuery(name, a)}`);
    status("running…");
    try {
      const t0 = performance.now(), o = await engine(["run", name, a, $("#output").clientWidth]);
      if (run !== mine) return;
      m.show(o, a); status(`${name}: ${Math.round(performance.now() - t0)} ms`);
    } catch (err) {
      console.error(err);
      if (run === mine) { show([notice(err.message, true)]); status("error"); }
    } finally { go.disabled = false; if (run === mine) run = null; }
  };
  if (query.get("run") === "1") Promise.all(loading).then(() => form.requestSubmit(go)); // run once the options are there
}
