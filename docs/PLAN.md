# Plan: the one module on the core

**Written:** 2026-11-27, on `main` = `f9105d1`, after `docs/history/PLAN_2026-11-24.md`. Each slice ends green on its
gates and is one commit (or a few); this file moves to `docs/history/` with an outcome when done.

**Why this, now.** [REQUIREMENTS.md](REQUIREMENTS.md)'s goal is one LD module over a variant set; the set page
(`app/set/`, the visual work) is its prototype. Today it runs on the LDlink ports and reaches into the parity
context: `ldmatrix` (≤ 300 variants), `ldhap` (≤ 30), `snpclip` (≤ 5,000), `ldpair` / `ldpop`, `ldproxy`, `ldtrait`,
`ldexpress`, `snpchip`, plus `ctx.withPrepared` / `ctx.kernel` for its own statistics and `ctx.gwas`, `ctx.genes` …
for its tracks. So it inherits LDlink's limits, LDlink's choices (first match, last overlapping row) and LDlink's
message texts, and it depends on internals. The core has `core/ld.js` (pair, matrix, proxy) and no annotation reads.

**Principles:** the ports stay as they are (the LDlink-tabs app and the parity checks need them, byte for byte);
the core gains what the set page uses, each operation tested against the port where their definitions coincide (as
`test/ld.test.js` does); measure before optimizing; the visual work owns `app/set/`.

## Slices

1. **Measure the live app** (no code changes). Every view of both pages in a real browser against CloudFront,
   cold and warm: wall time, requests, bytes, main-thread time; the slowest views named. LDproxy was 14 s over a cold
   CDN before the read-path work; nothing has been measured in a browser since. Output: STATUS "Speed" rewritten,
   and the slow paths that slices 3–4 should not make worse.
   **Done** (`bench/live.js`; STATUS "Speed"): views answer in 1–6 s on open. Slowest: LDcorrelation 5.9 s (ldsc,
   5.3 s on the main thread), LDherit 4.1 s, LDproxy and the set page's proxies 4.0 s. Found: three annotation columns
   whose dictionary page any lookup reads whole (`arrays` `platforms`, 5.2 MB, on every set-page load), hence slice 1b.
1b. **Annotation columns written plain** (`pipeline/annotations/`): `arrays` `platforms`, `gtex_eqtl` `pval_nominal`,
   `gwas` `ci_95_text` without dictionary encoding, so a lookup reads its pages, not a whole dictionary. A release
   change: rebuilt locally, G2 annotations + G3s, then published under `v5/` with the manifest (your OK, as for v3).
   **Built and checked** (the writer caps dictionaries at 64 KB; decisions.md): six files change, the rest are
   byte-identical; annotation checks 0 mismatches, G3s 1,488 / 1,488, both app drivers clean; the set page reads
   10.1 → 4.5 MB. **Published** 2026-11-28: the six files and the manifest in `release_v4` and `v5/` (the old ones in
   `$LD_DATA/annot_backup_2026-11-28/`), CloudFront invalidated; live, the set page reads 3.8–4.2 MB instead of
   9.5–9.8 (STATUS "Speed").
2. **Core annotation reads.** `src/core/annotations.js`: genes, recombination, RegulomeDB, FORGEdb, GWAS Catalog,
   GTEx eQTL, arrays, each returning every matching row in file order (by region, position or rsID);
   `src/parity/annotations.js` keeps LDlink's query forms (find_one, `$lookup`) on top of them. Gates: G1, G3s,
   `npm run verify` (its annotation checks), full G3.
   **Done** (2026-11-30): `src/core/annotations.js` (`at`, `range`, `genes`, `forgeByRsid`, `table`), the parity reader
   rebuilt on it with the same interface (143 → 77 lines; the core file 76), `test/annotations.test.js`. G1 40 / 40,
   the annotation checks 0 mismatches, G3s 1,488 / 1,488, both app drivers clean. Full G3 not run: the ports read the
   same rows through the same interface, which the snapshot covers.
3. **The core API the set page needs** (`src/core/ld.js` and neighbours), in three steps, each with tests against
   the ports:
   1. a variant set: resolve a list (rsIDs, coordinates) with a typed status per variant (found, ambiguous, not in
      1000G, multi-allelic, …) instead of LDlink's message texts; pair gains the 2×2 table, χ², p and the correlated
      alleles; matrix without a count limit (tiled through the kernel's band / tile calls); proxy with annotations;
   2. haplotypes (LDhap's table), pruning (SNPclip's greedy rule, its MAF and r² thresholds), populations (LDpop's
      per-population pair statistics);
   3. traits and eQTLs in LD (LDtrait / LDexpress) on the core annotation reads, and arrays (SNPchip).
   Gates: G1 with the new tests; G3s unchanged (the ports do not move); `verify:app`.
   **Done** (2026-11-30), the three steps in one change to `src/core/ld.js` (136 → 283 lines): `resolve` (a status
   per variant, rsIDs looked up together), `region`, `pair` (+ χ², p, the coupled alleles), `matrix` (any size, in
   blocks of 2^18 pairs; a 1 Mb region of 4,675 variants in 1.7 s on WASM), `proxy` (+ annotation tracks),
   `haplotypes`, `prune`, `populations`, `traits`, `eqtls`, `arrays`, and `annotations` (the core reads). Every
   operation takes strings or resolved variants. `test/ld.test.js` checks them against LDpair, LDmatrix, LDhap, SNPclip
   and LDpop; G1 43 / 43. The ports and the app are untouched (nothing imports `core/ld.js` but its test), so G3s and
   `verify:app` are unchanged by construction.
   Found: resolving 2,000 rsIDs takes 5.3 s locally, 3.4 s of it dbSNP point lookups scattered over the rsID index;
   the planner's hybrid strategy (a genotype label scan where the manifest prices it cheaper) is in the parity layer.
   Moving it to the core (it is a read strategy, not an LDlink choice) is slice 3b. A matrix holds n² doubles twice
   (4,675 variants: about 350 MB).
3b. **The hybrid rsID strategy in the core** (`src/parity/planner.js` → a core resolver the planner and `core/ld.js`
   share), so large sets resolve as fast as the planner resolves them. Gates: G1, `npm run verify` (planner), G3s.
   **Done** (2026-12-01): `src/core/rsids.js` (the strategy, its pricing and `expandManifest`, moved whole); the
   planner (214 → 99 lines) and `core/ld.js` each pass their own direct lookup. 2,000 rsIDs: 6.0 → 1.8 s in the core,
   identical results; `test/ld.test.js` checks label scan == direct; G1 44 / 44, the planner and parity checks and G3s
   unchanged.
3c. **Seed and grow** (the user's idea; decisions.md "Big rsID lists"). **Done** (2026-12-01): `core/rsids.js`
   grows from seeds instead of sampling and pricing; `core/ld.js` reads three index columns and picks each row among
   the rows that can overlap it (2,000 rsIDs 1.8 → 0.47 s); the manifest writer drops the row groups (version 4, 29 KB).
   Not yet published: the v4 manifest (the app reads v3 as it is).
3d. **The rsID index in 100,000-row row groups** (measured, decisions.md): rebuild `dbsnp/rsid/` (33 files, 9.3 GB,
   `LD_ROW_GROUP=100000`), G2 planner + parity, G3s, then publish with the v4 manifest (your OK). Scattered lookups
   about 2.7× fewer bytes.
   **Done** (2026-12-01): rebuilt (24 min), every row compared with the old files; on a scratch release G1, the
   planner and parity checks, G3s and both app drivers clean; published to `v5/` with the v4 manifest (staged, then
   copied into place), CloudFront invalidated, the snapshot over CloudFront 1,488 / 1,488.
4. **The set page on the core API** (with the visual work, which owns `app/set/`): its views call `core/ld.js`
   instead of the ports and the parity context. LDlink's limits and messages leave the set page; the LDlink-tabs
   page keeps the ports. Gates: `verify:app` (a set-page pass added to the driver: every lens, a list over 300
   variants, an ambiguous rsID), slice 1's measurements re-run.
   **Decided** (2026-12-01): the visual session does it, against `core/ld.js` (`const ld = createLD({ root, open,
   kernel, manifest })`; src/README.md). Each set-page call today and its core form (inputs: strings, or the
   variants `ld.resolve` returned, so a set is resolved once):

   | `app/set/` today | `core/ld.js` |
   |---|---|
   | `set.js:40,50` `ctx.planner.query({ select: "parity" })` + `ctx.row` | `ld.resolve(inputs)`: a status per variant (`ok`, `bad_input`, `not_found`, `ambiguous`, `not_in_1000g`, `multiallelic`) and a message |
   | `set.js:31` `ctx.windowRows(…, ["common"])` (a region as the set) | `ld.region(chrom, lo, hi)` |
   | `set.js:20`, `views.js:114` `ctx.withPrepared` + `kernel.counts` | `ld.matrix(set)`, `ld.pair(a, b)` (2×2 table, χ², p, coupled alleles) |
   | `views.js:152` `ldmatrix` (≤ 300) | `ld.matrix(set)`, no limit; `skipped` lists what was left out |
   | `views.js:193` `ldhap` (≤ 30) | `ld.haplotypes(set)` |
   | `views.js:213` `snpclip` | `ld.prune(set, { minR2, minMaf })` |
   | `ldpair`, `ldpop` | `ld.pair(a, b)`, `ld.populations(a, b)` (every panel) |
   | `views.js:38` `ldproxy` (`r2_d`) | `ld.proxy(v, { stat: "r2" \| "dprime", min, window, tracks })` |
   | `views.js:42`, `table.js:105` `ldtrait` | `ld.traits(v, { stat, min, window })` |
   | `views.js:49-54`, `table.js:105` `ldexpress` per tissue | `ld.eqtls(v, { stat, min, window, tissues })`; the p cut is the caller's (`row.pval_nominal`) |
   | `views.js:65` `snpchip` + `ctx.platforms` | `ld.arrays(set)` |
   | `table.js:85` `ctx.regulome`, `ctx.arrays`, `ctx.gwas` | `ld.annotations.at("regulome", …)`, `ld.arrays(set)`, `ld.annotations.range("gwas", …)` |

   Not in the core yet: the locus figure (`locus.js:24-41, 117`: window rows, tracks, the population's samples for
   the pyramid workers), which is slice 5; and the "LDlink text" downloads, which are the ports' output (keep the
   ports for them, or drop them from the set page).
5. **Regions in the core API.** The region view's pyramid (`app/region.js`, `app/workers/`) as a core call: a region
   → banded LD aggregated to pixels on the worker pool, streamed, with the tracks from slice 2. Gates: G1 (the
   K tests), the pyramid's figure hash unchanged, slice 1's region timings.
   **Done** (2026-12-01): `src/core/ld/pyramid.js` (share planning, pixel aggregation and the merge, moved from
   `app/workers/`) and `ld.pyramid(chrom, lo, hi, { pop, tiers, stat, maxDist, W, maxVariants, run })`; the parity
   context exposes the core API as `ctx.ld` (the planner's files and cache), and the region view calls
   `ctx.ld.pyramid` with the worker pool as `run`. The pool's `pyramid(rows, q)` is unchanged (the set page's locus
   uses it). G1 45 / 45 (four shares give the same pixels; the brightest pixel is its pair's r²), the Pyramid figure
   hash unchanged, both app drivers clean; local timings unchanged (Pyramid 0.6–0.7 s, the set page's locus medians
   within 35 ms). Not built: streaming tiles as they finish (the region view draws once), tracks through the core
   (the view still takes them from the parity context: its FORGEdb / RegulomeDB tracks are LDlink's first row per
   position).

## Waits for your OK

- Still open: the published verifier reports under `ldlink-parquet/v5/`; the bucket's `v2/`–`v4/` (94 GB); the pipeline
  gate's scratch output (about 200 MB); about 870 GB of regenerable intermediates in `$LD_DATA`.
