// Annotation reads over the release's annotation files (docs/DATA.md, "annotations/"): every row that matches, in file
// order, which is (genome key, dump order). Which of several rows LDlink shows (find_one = the first), its $lookup
// joins and its return shapes are the parity layer's (src/parity/annotations.js).
//   annotations/<grch37|grch38>/<track>.parquet   key · the track's columns (TRACKS)
//   annotations/forge_rsid.parquet                rsid · score (FORGEdb by rsID)
//   annotations/<table>.parquet                   the small reference tables (TABLES), read whole
// Every row carries `pos` (from its key) beside the columns asked for.
import { parquetRead } from "hyparquet";
import { compressors } from "hyparquet-compressors";
import { rangeScan, sortedLookup } from "./parquet.js";
import { BUILDS, key as gkey, keyPos } from "./genome.js";
import { once, required } from "./source.js";
import { groupBy } from "./collect.js";

/** per-build position tracks: file name and the columns read by default */
export const TRACKS = {
  genes: { file: "genes", columns: ["txStart", "txEnd", "name", "name2", "strand", "cdsStart", "cdsEnd", "exonStarts", "exonEnds"] },
  recomb: { file: "recomb", columns: ["rate"] },
  regulome: { file: "regulome", columns: ["score"] },
  forge: { file: "forge", columns: ["rsid", "score"] }, // each rsID once, at its first dbSNP doc's position
  gwas: { file: "gwas", columns: ["trait", "pubmedid", "snp_id_current", "risk_allele_frequency", "or_beta", "ci_95_text", "p_value",
    "chromosome"] },
  eqtl: { file: "gtex_eqtl", columns: ["gene_id", "tissue", "slope", "pval_nominal"] },
  arrays: { file: "arrays", columns: ["platforms"] },
};
/** reference tables, read whole once each */
export const TABLES = { platforms: ["platform", "code"], panels: ["pop", "sample"], gtex_tissues: ["tissueSiteDetailId",
  "tissueSiteDetail"], gtex_genes: ["gene_id_v26", "gene_name_v26", "ncbi_id"], gene_names: null };
/** refGene rows are keyed by txStart; the longest human transcript (DMD) is about 2.2 Mb */
const MAX_TRANSCRIPT = 2_500_000;

/** over a source's file(rel) → { file, metadata } | null (e.g. the planner's, sharing its cache) */
export function createAnnotations(file) {
  const need = required(file);
  const path = (track, build) => `annotations/${BUILDS[build].positions}/${TRACKS[track].file}.parquet`;
  const withPos = rows => rows.map(r => ({ ...r, pos: keyPos(r.key) }));

  /** a track's rows at positions on one chromosome → Map(pos → [rows in file order]), every position present */
  async function at(track, build, chrom, positions, columns = TRACKS[track].columns) {
    const out = new Map(positions.map(p => [p, []]));
    if (!positions.length) return out;
    const { file: f, metadata } = await need(path(track, build));
    const { rows } = await sortedLookup({ file: f, metadata, column: "key", keys: [...out.keys()].map(p => gkey(chrom, p)),
      columns: ["key", ...columns], compressors });
    for (const r of withPos(rows)) out.get(r.pos).push(r);
    return out;
  }
  /** a track's rows with lo <= position <= hi on one chromosome, in file order */
  async function range(track, build, chrom, lo, hi, columns = TRACKS[track].columns) {
    const { file: f, metadata } = await need(path(track, build));
    return withPos(await rangeScan({ file: f, metadata, column: "key", lo: gkey(chrom, Math.max(0, lo)), hi: gkey(chrom, hi),
      columns: ["key", ...columns], compressors }));
  }
  /** refGene transcripts overlapping [lo, hi] (txStart <= hi and txEnd >= lo), in file order (txStart, txEnd, dump) */
  async function genes(build, chrom, lo, hi, columns = TRACKS.genes.columns) {
    const cols = [...new Set([...columns, "txEnd"])];
    return (await range("genes", build, chrom, lo - MAX_TRANSCRIPT, hi, cols)).filter(r => r.txEnd >= lo);
  }
  /** FORGEdb by rsID (digits, BigInt or Number) → Map(String(rsid) → [rows in file order]) */
  async function forgeByRsid(ids) {
    const keys = [...new Set(ids.map(String))].map(BigInt);
    if (!keys.length) return new Map();
    const { file: f, metadata } = await need("annotations/forge_rsid.parquet");
    return groupBy((await sortedLookup({ file: f, metadata, column: "rsid", keys, columns: ["rsid", "score"], compressors })).rows,
      r => String(r.rsid));
  }
  const tables = Object.fromEntries(Object.entries(TABLES).map(([name, columns]) => [name, once(async () => {
    const { file: f, metadata } = await need(`annotations/${name}.parquet`); let rows = [];
    await parquetRead({ file: f, metadata, compressors, ...(columns ? { columns } : {}), rowFormat: "object",
      onComplete: x => { rows = x; } });
    return rows;
  })]));
  /** a reference table's rows in file order (TABLES), read once */
  const table = name => tables[name]();
  return { at, range, genes, forgeByRsid, table };
}
