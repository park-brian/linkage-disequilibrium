// Reads on Parquet files sorted by a key column: point lookups (sortedLookup) and ranges (rangeScan), through one read
// path (matchRows) that decodes each page once and keeps it (up to PAGE_BYTES in all); plus the AsyncBuffer wrappers the
// app reads the release through (cached, coalesce).
import { compressors, parquetRead, readColumnIndex, readOffsetIndex } from "../deps.js";
import { boundedMemo, limiter, memo } from "./util.js";

const cmp = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
/** does the sorted list have a value in [lo, hi]? */
function anyInRange(sorted, lo, hi) {
  let a = 0, b = sorted.length;
  while (a < b) { const m = (a + b) >> 1; if (sorted[m] < lo) a = m + 1; else b = m; }
  return a < sorted.length && sorted[a] <= hi;
}
/** reads in flight, over every call: a list of thousands would open as many files (Node) or requests (a browser refuses
 *  them past about a thousand); many at a time, so that coalesce still finds neighbours to merge */
const inFlight = limiter(400);
const view = (file, start, length) => inFlight(async () => new DataView(await file.slice(Number(start), Number(start) + length)));

// ---- page indexes ----

/** a column chunk's page boundaries as file rows, the group's end last (no offset index: the group is one page) */
async function cutsOf(file, chunk, first, end) {
  if (!chunk.offset_index_length) return [first, end];
  const oi = readOffsetIndex({ view: await view(file, chunk.offset_index_offset, chunk.offset_index_length), offset: 0 });
  return [...oi.page_locations.map(l => first + Number(l.first_row_index)), end];
}
/** the key column chunk's index, each page's { min_values, max_values }; null without one */
const keyIndexOf = async (file, chunk, schema) => (chunk.column_index_length && chunk.offset_index_length
  ? readColumnIndex({ view: await view(file, chunk.column_index_offset, chunk.column_index_length), offset: 0 }, schema) : null);

// ---- decoded pages ----

const PAGE_BYTES = 64e6; // below this LDtrait's overlapping windows decode again; above it little is gained (decisions.md)
/** about what a page's values hold in memory: the bytes of binary values, and a slot (with its small object) each */
const bytesOf = values => values.reduce((n, v) => n + 32 + (v instanceof Uint8Array ? v.byteLength + 96 : 0), 0);
const pages = boundedMemo(PAGE_BYTES, bytesOf), fileIds = new WeakMap(); // a file is known by its metadata object
let files = 0;
/** the values of one column's page, file rows [start, end) */
function page({ file, metadata }, column, start, end) {
  if (!fileIds.has(metadata)) fileIds.set(metadata, files++);
  return pages(`${fileIds.get(metadata)}:${column}:${start}`, () => inFlight(async () => {
    const out = new Array(end - start);
    // utf8 false: hyparquet would decode un-annotated BYTE_ARRAY columns (haps, missing) as text; STRING ones stay strings
    await parquetRead({ file, metadata, compressors, columns: [column], rowStart: start, rowEnd: end, useOffsetIndex: true, utf8: false,
      onChunk: ({ columnData, rowStart }) => { // a chunk may run past the page on either side
        for (let i = Math.max(0, start - rowStart); i < columnData.length && rowStart + i < end; i++)
          out[rowStart + i - start] = columnData[i];
      } });
    return out;
  }));
}

// ---- the read path ----

/**
 * The rows whose key matches, on a file sorted by `column`:
 *   1. the row groups whose key statistics may hold a match (`may(min, max)`);
 *   2. their page indexes, every column's at once → the key pages that may;
 *   3. pages: the key's first, then each other column's own pages that hold a matching row: a key page spans thousands of
 *      rows, as many as hundreds of pages of haplotypes. A range (`share(min, max)`: how much of a span it asks for)
 *      saves that second step where it costs little: a column with few pages there, or a range that wants much of them.
 * → [{ …columns in the requested order }] in file order
 */
async function matchRows({ column, columns: asked, may, match, share, warm = false, ...src }) {
  const { file, metadata } = src, columns = asked.includes(column) ? asked : [column, ...asked];
  const names = metadata.row_groups[0]?.columns.map(c => c.meta_data.path_in_schema.join(".")) ?? [];
  const schema = metadata.schema.find(s => s.name === column), groups = [];
  let first = 0;
  for (const rg of metadata.row_groups) {
    const chunk = name => rg.columns[names.indexOf(name)], st = chunk(column).meta_data.statistics, end = first + Number(rg.num_rows);
    const min = st.min_value ?? st.min, max = st.max_value ?? st.max;
    if (may(min, max)) groups.push({ chunk, first, end, min, max });
    first = end;
  }
  const parts = await Promise.all(groups.map(async ({ chunk, first, end, min, max }) => {
    const [ci, ...cuts] = await Promise.all([keyIndexOf(file, chunk(column), schema),
      ...columns.map(c => cutsOf(file, chunk(c), first, end))]);
    /** the pages of column k that pass(start, stop, page number) → [first row, values] */
    const read = (k, pass) => Promise.all(cuts[k].slice(0, -1).map((start, p) => [start, cuts[k][p + 1], p]).filter(x => pass(...x))
      .map(async ([start, stop]) => [start, await page(src, columns[k], start, stop)]));
    const keyAt = columns.indexOf(column), mayHold = (start, stop, p) => !ci || may(ci.min_values[p], ci.max_values[p]);
    const ps = cuts[keyAt].slice(0, -1).map((_, p) => p).filter(p => mayHold(0, 0, p)); if (!ps.length) return [];
    // a range: the rows its key pages span, and whether it asks for much of them
    const lo = cuts[keyAt][ps[0]], hi = cuts[keyAt][ps.at(-1) + 1], among = (start, stop) => start < hi && stop > lo;
    const much = share && share(ci?.min_values[ps[0]] ?? min, ci?.max_values[ps.at(-1)] ?? max) > 0.8;
    const withKey = k => k === keyAt || share && (much || cuts[k].slice(1).filter((stop, p) => among(cuts[k][p], stop)).length <= 2);
    const early = await Promise.all(columns.map((_, k) => (withKey(k) ? read(k, k === keyAt ? mayHold : among) : null))), rows = [];
    for (const [start, values] of early[keyAt]) values.forEach((v, i) => { if (match(v)) rows.push(start + i); });
    if (!rows.length) return [];
    const pagesOf = await Promise.all(early.map((got, k) => got ?? read(k, (start, stop) => anyInRange(rows, start, stop - 1))));
    if (warm) return [];
    const cur = columns.map(() => 0); // rows ascend, so each column walks its pages once
    return rows.map(row => {
      const out = {};
      for (let k = 0; k < columns.length; k++) {
        const ps = pagesOf[k]; while (row >= ps[cur[k]][0] + ps[cur[k]][1].length) cur[k]++;
        const [start, values] = ps[cur[k]]; out[columns[k]] = values[row - start];
      }
      return out;
    });
  }));
  return parts.flat();
}

/** Every row whose key is one of `keys` (any order, duplicates and Number / BigInt alike), in file order. */
export async function sortedLookup({ keys, ...o }) {
  const big = o.metadata.schema.find(s => s.name === o.column).type === "INT64"; // keys as the column holds them
  const want = new Set(keys.map(k => (big ? BigInt(k) : typeof k === "bigint" ? Number(k) : k))), sorted = [...want].sort(cmp);
  return matchRows({ ...o, may: (lo, hi) => anyInRange(sorted, lo, hi), match: v => want.has(v) });
}

/** (min, max) → the part of that span [lo, hi] covers */
const shareOf = (lo, hi) => (mn, mx) => (mx > mn
  ? (Math.min(Number(hi), Number(mx)) - Math.max(Number(lo), Number(mn))) / (Number(mx) - Number(mn)) : 1);

/** The rows with lo <= key <= hi, in file order. (hyparquet's `filter` prunes row groups but not pages.) */
export const rangeScan = ({ lo, hi, ...o }) => matchRows({ ...o, share: shareOf(lo, hi), may: (mn, mx) => !(mx < lo || mn > hi),
  match: v => v >= lo && v <= hi });

/** rangeScan for its pages alone: read and kept, no rows made of them (early.js) */
export const warmRange = ({ lo, hi, ...o }) => matchRows({ ...o, share: shareOf(lo, hi), may: (mn, mx) => !(mx < lo || mn > hi),
  warm: true, match: v => v >= lo && v <= hi });

/** a file's rows read whole, not kept: for small tables (o: parquetRead's columns, rowFormat, rowStart, rowEnd) */
export async function readAll({ file, metadata }, o) {
  let rows = [];
  await parquetRead({ file, metadata, compressors, ...o, onComplete: r => { rows = r; } });
  return rows;
}

// ---- the AsyncBuffers under it ----

/**
 * hyparquet's cachedAsyncBuffer (a file under minSize is read whole once; larger files cache each slice by range),
 * except that a failed read is not kept: the next read of that range tries again (one network error would otherwise
 * poison the range for the session).
 */
export function cached(file, { minSize = 1 << 19 } = {}) {
  const m = new Map(), n = file.byteLength;
  if (n < minSize) return { byteLength: n, slice: async (s, e) => (await memo(m, "all", () => file.slice(0, n))).slice(s, e) };
  return { byteLength: n, slice: (s, e = n) => memo(m, `${s}:${e}`, () => file.slice(s, e)) };
}

/**
 * An AsyncBuffer that merges reads issued together: slices requested in the same task are sorted and any within `gap`
 * bytes of each other (up to `maxSpan` per request) become one read of the outer range. Over HTTP this turns the
 * page-by-page reads of a pruned lookup into a few Range requests; the bytes each caller gets are unchanged.
 */
export function coalesce(file, { gap = 32 << 10, maxSpan = 8 << 20 } = {}) {
  let queue = [], timer = null;
  function flush() {
    const q = queue.sort((a, b) => a.start - b.start); queue = []; timer = null;
    for (let i = 0; i < q.length;) {
      const start = q[i].start; let end = q[i].end, j = i + 1;
      while (j < q.length && q[j].start - end <= gap && Math.max(end, q[j].end) - start <= maxSpan) end = Math.max(end, q[j++].end);
      const group = q.slice(i, j);
      Promise.resolve(file.slice(start, end)).then(buf => { for (const r of group) r.resolve(buf.slice(r.start - start, r.end - start)); },
        err => group.forEach(r => r.reject(err)));
      i = j;
    }
  }
  return {
    byteLength: file.byteLength,
    slice(start, end = file.byteLength) {
      return new Promise((resolve, reject) => { queue.push({ start, end, resolve, reject }); timer ??= setTimeout(flush, 0); });
    },
  };
}
