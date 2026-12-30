# Decisions

Short records of choices that shape the code. The newest are at the bottom. Each says what was decided, why, and
what would change it.

## Browser-only, static Parquet, hyparquet (2026-11)

**What:** the app reads Parquet files with Range requests. There is no API server.

**Why:** LDlink's cost is a fleet of servers plus a Mongo cluster; static files on a CDN cost almost nothing to
host. hyparquet reads page indexes, so a query touches megabytes, not gigabytes.

**Revisit if:** a module needs data too large to stream per query.

## Parity first, opt-in improvements (2026-11)

**What:** every port reproduces LDlink's output exactly, including LDlink's bugs ([PARITY.md](PARITY.md)). The
allele-aware row choice is a separate mode (`select: "allele"`).

**Why:** a byte-for-byte oracle makes every change checkable. A new implementation of an existing tool is only
trusted when it can show it agrees.

**Revisit if:** we stop needing LDlink as the reference. Then the bug-compatibility rules become fixes.

## One LD kernel API, WASM + plain-JS backends (2026-11-22)

**What:** `src/core/ld/kernel.js` exposes one API; `kernel.wasm` (C, scalar popcount, blocked) and `kernel_js.js` give
identical results.

**Why:** WASM is 3.5–5.3× faster on large unthresholded bands and 1.7–3.1× with pruning; at module sizes both take
milliseconds. JS is the test oracle and the fallback. SIMD was dropped: it was never faster in V8.

**Revisit if:** WebGPU becomes worth it for genome-wide views.

## The rsID label rule (2026-11)

**What:** each 1000G row carries the rsID LDlink would show:
1. the VCF rsID (merged → current);
2. else an NCBI allele match;
3. else position + variant type.

The label is searched where LDlink's dump stores the variant (POS + 1 for deletions).

**Why:** this reproduces LDlink's labels without its Mongo lookups at query time.

## `vcf_id` column (2026-11-22)

**What:** GRCh37 rows store the raw VCF ID when it contains "rs" and is not the label.

**Why:** LDlink prints it in warnings and in LDproxy's RS_Number; 0.65% of rows differed without it. The cost is
about 0.15% in size.

## Positional annotation fast path (2026-11-23)

**What:** dbSNP function and FORGEdb score are looked up at the rsID's known position (POS + `rsid_pos_delta`). An
rsID with several dump docs (`duplicated_rsids`) falls back to the exact `find_one` path.

**Why:** LDproxy went from 7.4 s / 11,912 reads to 1.2 s / 874 reads, with identical output.

## Data outside the repo (2026-11-23)

**What:** generated data lives under `$LD_DATA` (default `../data`). Every machine path comes from
`tools/config.js` and `config.sh`, and scripts run with the working directory at `$LD_DATA`.

**Why:** 993 GB of outputs inside the tree made search and backup dangerous; there were about 25 hardcoded paths.

## Our page-index lookups, not hyparquet's (2026-11-23)

**What:** `src/core/parquet.js` `sortedLookup` stays. hyparquet 1.33's own pruning (`parquetScan` with a `$in`
`pruningFilter` and `usePageIndex: true`) returned identical rows in every case of bench/pruning.js (since deleted; in
git history), but it did not
win on every measure (cold reads, local release; `$LD_DATA/bench/results/pruning.json`):

| case | ours: requests / bytes / ms | hyparquet: requests / bytes / ms |
|---|---|---|
| rsID index, 32 keys | 264 / 3.0 MB / 218 | 193 / 1.8 MB / 357 |
| rsID index, 512 keys | 3,620 / 38.1 MB / 2,009 | 3,109 / 8.6 MB / 4,809 |
| dbSNP by position, 200 keys | 1,154 / 4.8 MB / 2,203 | 762 / 6.8 MB / 7,331 |
| genotypes, 50 points (`haps` payload) | 243 / 2.9 MB / 216 | 233 / 2.4 MB / 264 |

**Why:** the plan's rule was to adopt only if neither requests nor bytes regress; bytes regress on the position file
and CPU is 1.2–3.3× higher.

**What it showed about ours:** without a payload column, `sortedLookup` reads every requested column over the key
pages' whole row spans; hyparquet reads each column only on its own pages, which is why 512 rsIDs cost 8.6 MB there
and 38 MB here. Mapping every column to its own pages, as the `payloadColumn` path already does for one column, is
the follow-up.

**Revisit if:** hyparquet batches row reads per page (its per-row `readColumn` decodes a page once per row), or the
follow-up above lands and a re-run favours either side.

**Follow-up (2026-11-23, cleanup slice 6):** done. `sortedLookup` and `rangeScan` share one read path
(`src/core/parquet.js` `matchRows`): the key column alone over its candidate pages gives the exact matched rows, and every
other column is read on its own pages (its offset index) holding those rows. A range keeps one read of all columns
over the key pages, because a range's rows are contiguous and every column's pages there are needed anyway
(per-column reads measured 3 → 11 reads for a 1 Mb genotype window). Measured as the app reads, one cached
AsyncBuffer per file, before → after (reads / MB):

| case | before | after |
|---|---|---|
| rsID index, 32 keys | 240 / 2.40 | 300 / 1.82 |
| rsID index, 512 keys | 2,634 / 13.8 | 2,644 / 8.38 (hyparquet, uncached: 3,109 / 8.6) |
| dbSNP by position, 200 keys | 542 / 2.27 | 473 / 2.17 |
| genotypes, 50 points | 149 / 1.77 | 137 / 1.74 |
| genotypes 1 Mb window (rangeScan) | 3 / 1.16 | 3 / 1.16 |
| recombination 3 Mb (rangeScan) | 5 / 0.04 | 4 / 0.08 (the column and offset indexes in one span) |

Single-column reads take hyparquet's decoded arrays (`onChunk`), not row objects: building objects for whole page
spans was 3x slower than before and ran the parity check out of memory. With arrays, CPU falls too (local, 200
position keys: 1.18 → 0.62 s; 512 rsIDs: 1.49 → 1.17 s). The `payloadColumn` option is gone (every column now gets
that treatment).

## The planner fetches no genotype rows for the ports (2026-11-23, plan slice 1)

**What was measured:** bench/planner_modes.js (since deleted, with the strategy it priced) ran each list module cold
over HTTP with the app's read path, in four planner modes, counting requests and bytes; every mode gave identical
outputs. Over CloudFront (warm edge), as the planner is → without its row fetch (`rows: false`):

| case | as is: requests / MB / s | without the row fetch |
|---|---|---|
| LDmatrix 8 SNPs | 62 / 2.66 / 0.63 | 54 / 2.55 / 0.59 |
| LDmatrix 300 | 248 / 6.1 / 7.1 | 230 / 5.4 / 7.3 |
| LDproxy rs3 | 435 / 11.5 / 2.0 | 426 / 11.5 / 1.6 |
| SNPclip 1,000 | 499 / 30.0 / 29.4 | 435 / 21.3 / 29.0 |
| SNPclip 200 spread over chr22 | 745 / 34.3 / 9.4 | 469 / 30.7 / 8.9 |
| SNPchip 1,000 on four chromosomes | 4,419 / 102 / 16.6 | 3,380 / 83 / 16.0 |
| LDassoc example | 53 / 3.28 / 1.08 | 45 / 3.22 / 0.78 |

Locally, SNPclip 5,000: 720 / 56.1 → 545 / 38.3.

**Why:** `planner.query` fetched genotype rows for every resolved variant, priced as region scans or point reads, and
no port used them: the ports take their rows from `select` (its own candidate reads) and `ctx.row`. The other modes
answer the plan's question about the pricing: resolving big lists directly ("simple") costs 3–7× the requests, so
the hybrid rsID strategy stays; always scanning is about 20% cheaper on dense lists but reads up to 1.8× the bytes on
sparse or genome-wide ones, so neither fixed rule replaces the pricing where a fetch is wanted.

**Consequence:** the fetch goes from `query` (plan slice 2): with it the scan-or-points pricing for genotype rows,
`plan.fetch` and the region option (the region view reads with `windowRows`). The hybrid rsID strategy and its label
scan pricing stay.

**Also found:** Node's `fetch` opens more HTTP/2 streams than CloudFront accepts (REFUSED_STREAM) when the read path
issues hundreds of reads at once; browsers queue them. Anything running the read path from Node against CloudFront
(the bench; CI in plan slice 3) caps reads in flight (64).

## The engine in a worker (2026-12-30)

**Context:** every module ran on the page's thread, so it could not scroll, switch views or draw while ldsc worked (up to
3 s at a stretch).

**Decision:** `app/engine.js` holds the release, the kernel and all modules in one worker; the page sends a form and
draws the answer. One worker, not one per module: they share the kept pages and the kernel. The pyramid's pool starts
from inside it. The set page still computes on its own thread, since it passes functions to `ctx.withPrepared`; its
`ctx.ld` calls could cross (functions cannot).

## Packages named by path in one file, no import map (2026-12-30)

**Context:** bare package names in browser code need an import map, which workers ignore: the read path, and so every
module, could only run on the page, and the site build had to rewrite the map. `hyparquet-compressors` also brought
brotli, gzip, lz4 and snappy decoders, and every column chunk of the release is ZSTD.

**Decision:** `src/deps.js` imports hyparquet and fzstd by path and is the only browser file that imports a package
(`test/layers.test.js`). The built site keeps the two folders at the same paths. Startup on the built site: 92 requests,
620 KB, with nothing downloaded that never runs (107 and 769 KB before, on the dev server). A new codec in the release
would need a line there. `hyparquet-compressors` stays a development dependency, for the pipeline and the verifiers.

## Reads asked for early, narrow ranges read late (2026-12-29)

**Context:** over a network a run's time is mostly its round trips, the reads it waits for in turn. The ports follow
LDlink step by step, and parity depends on that order.

**Decision:** the order stays; the reads start earlier. Pages are kept once decoded, so `early` can start the reads a run
will need as soon as a position is known, without waiting; the port asks as before and finds them there. A wrong guess
costs bytes, a failed one is forgotten, and results cannot change. A list asks one variant ahead (50 variants over the
genome, computing alone / at 50 ms per read: none ahead 7.4 / 24.5 s, one 6.9 / 16.9, two 8.0 / 16.0, three 8.5 / 15.7).

A key page spans thousands of rows, and as many haplotypes as 80 pages hold. A range reads every column with the key
only where a column has at most 2 pages there or the range covers over 80% of the span; otherwise it finds its rows
first, one more round trip for far fewer bytes. **Tried and dropped:** keeping parsed page indexes (3%).

## One read path, decoded pages kept up to 64 MB (2026-12-29)

**Context:** point lookups and ranges had separate paths, and every read decoded its pages again: LDtrait read nearly
the same 1 Mb window once per variant, SNPclip the same pages once per rsID. Reads were also issued in more steps than
needed (the key's page index, then the key pages, then the other columns' indexes, then their pages; the MAF tiers one
after another), and each step waits for the network.

**Decision:** `matchRows` fetches every column's page index at once and serves both kinds of read; a page is decoded once
and kept. Time by limit (local; LDtrait on 8 variants, SNPclip on 1,500, then a 5 Mb read of every tier; what stays in
memory afterwards):

| limit | LDtrait | SNPclip | 5 Mb, again | kept |
|---|---|---|---|---|
| none kept | 1.19 s | 36.1 s | 0.34 s | 90 MB |
| 16 MB | 1.14 s | 2.7 s | 0.33 s | 107 MB |
| 32 MB | 0.88 s | 1.2 s | 0.32 s | 121 MB |
| **64 MB** | 0.42 s | 1.3 s | 0.21 s | 170 MB |
| 128 MB | 0.39 s | 1.3 s | 0.09 s | 149 MB |

At most 400 reads are in flight over all calls: unbounded, a list of thousands opens as many files.

## Big rsID lists: seed and grow, three index columns (2026-12-01)

**Context:** the strategy from the restructure looked 32 sampled rsIDs up directly to find a list's regions, scanned
the genotype rsID labels there, and chose that over direct lookups when the manifest priced it cheaper (the reason
the manifest carried row groups). The user's observation: rsIDs come in clusters, so grow from them.

**Measured** (`bench/rsid_strategies.js`, bytes as they would go over HTTP; every strategy answered like direct):

| list | direct | sample + price | seed and grow | grow + bracketing |
|---|---|---|---|---|
| one cluster, 2,000 in 1 Mb | 75 MB | 7.7 MB | 5.7 MB | 5.7 MB |
| five clusters, 5 × 200 | 49 MB | 10.5 MB | 7.5 MB | 7.5 MB |
| scattered, 350 over 22 chromosomes | 26 MB | 30 MB | 28 MB | 28 MB |

Bracketing (an unlabelled rsID between two answered input neighbours, looked for in a dbSNP position scan between
them) found nothing more; a dbSNP position scan costs 1.6 MB per Mb against 0.25 MB for the labels. Most of what is
left is the rsID index itself: a direct lookup read about 80 KB, 65 KB of it the page indexes of a million-row row
group for five columns.

**Decision:** `src/core/rsids.js` grows from seeds: look the first unanswered rsID up, scan the labels ±1 Mb around
it, repeat; after 2 scans in a row that answer fewer than 16 rsIDs the rest go direct (a scan, about 0.6 MB, pays only
when it saves more lookups than that; with 4 and 3 a list scattered over two chromosomes cost 28 MB against 22 MB
direct, now 23 MB; in `verify/data/planner.js`'s scattered case 10.3 MB against 8.7 MB direct, its clustered ones 3.6
and 4.1 MB against 12.5 and 47.7 MB). The manifest prices nothing, so it drops its row groups (version 4: 29 KB instead of 0.91 MB).
`core/ld.js` reads three of the index's five columns (the chromosome is the key's; one build's key): direct lookups
37-40% fewer bytes. Results: one cluster 4.2 MB, five clusters 6.6 MB, scattered 18 MB (direct 16 MB). (These benches counted every
slice, cache hits included; since 2026-12-03 they count below the cache, as a browser's requests go out
(`tools/counting.js`): about 12–17% less, the same ratios.)

**Then (published 2026-12-01):** the rsID index in 100,000-row row groups (now `pipeline/dbsnp/build.js`'s default for
it; tried with `--row-group`, measured by `bench/rsid_index.js` on partitions 0–2): a scattered lookup 41 → 15 KB, a
clustered one 27 → 10 KB, footers 7 → 63 KB per partition, the 32 files 9.984 → 9.989 GB. 50,000 rows: 13 and 8 KB with footers
twice that; 4 KB pages: no gain. Rebuilt whole, every row compared with the old files (same rows, same order); with
it the core reads one cluster in 1.9 MB (was 4.2), five clusters 5.3 MB (6.6), a scattered list 8.0 MB (18; direct
6.2 MB). The old files are at `$LD_DATA/rsid_backup_2026-12-01/`.

## Annotation dictionaries capped at 64 KB (2026-11-28, plan slice 1b)

**Context:** a page of a dictionary-encoded column cannot be decoded without the column chunk's dictionary page, so
every lookup reads that page whole. hyparquet-writer keeps any dictionary that halves the encoded size, however
large: `arrays` `platforms` had a 5.2 MB one per row group (each array combination a value), read on every set-page
load and every SNPchip run; `gwas` (`ci_95_text` and others) 0.7 MB; `gtex_eqtl` `pval_nominal` up to 1.45 MB.

**Decision:** `pipeline/annotations/build.js` writes with `dictionarySize: 64 << 10`: a column chunk whose distinct
values pass 64 KB is written plain. The files under the cap come out byte-identical; the six changed files hold the
same rows (annotation checks 0 mismatches, snapshot 1,488 / 1,488).

**Cost and gain:** the files grow (arrays 79 → 253 MB, gwas 28 → 49 MB, gtex_eqtl +0.5%); what is read shrinks.
`bench/annotations.js`, chr22 1 Mb window: arrays 5.0 → 0.39 MB, gwas 1.6 → 0.49 MB, gtex_eqtl unchanged (523 KB).
In Chromium on the local server: the set page 10.1 → 4.5 MB (pair) and 10.4 → 4.8 MB (matrix), SNPchip 6.8 → 2.3
MB, LDtrait 6.1 → 5.1 MB.
