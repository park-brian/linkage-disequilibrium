// The two packages the browser code uses, named by path: this file is the only one in src/ and app/ that imports a
// package. A path resolves the same way in Node, on a page and in a worker, so there is no import map to keep (workers
// ignore one) and nothing to rewrite when the site is built (tools/build_site.js copies the same two folders).
export { parquetRead, parquetMetadataAsync, readColumnIndex, readOffsetIndex, asyncBufferFromUrl }
  from "../node_modules/hyparquet/src/index.js";
import { decompress } from "../node_modules/fzstd/esm/index.mjs";

/** the release's one codec: every column chunk is ZSTD (docs/DATA.md) */
export const compressors = { ZSTD: bytes => decompress(bytes) };
