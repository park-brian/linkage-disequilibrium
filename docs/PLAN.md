# Plan: a small story

**Written:** 2026-12-02, on `main` = `6d622ae`, from [history/REVIEW_2026-12-02.md](history/REVIEW_2026-12-02.md) (what
changed, what is stuck, every finding checked). Each slice ends green on its gates and is one commit (or a few); this
file moves to `docs/history/` with an outcome when done.

**The goal.** Read in order, the code should explain itself:
1. the release on disk;
2. reading it;
3. choosing rows;
4. the LD;
5. LDlink's choices on top;
6. the pages.

Every idea should live in one place, with nothing kept that no one uses. Measured by: fewer files that do two jobs,
fewer lines, no duplicate of a rule, no stale reference, and no exemption from the house rules.

**Principles:**
- Behaviour does not move. The ports stay byte for byte (G3s), the pixels stay (`verify:app` hashes), and the core
  API keeps its calls (`test/ld.test.js`).
- Cleanups come first where they make the moves smaller.
- The visual session owns `app/set/`. Until it moves onto `core/ld.js` (the previous plan's slice 4), the `ctx`
  members it uses keep working: `withPrepared`, `kernel`, `popIds`, `windowRows`, `genes`, `recomb`, `gwas`,
  `samples`, `planner.query`, `row`, `regulome`, `arrays`, `gtexTissueIds`, `platforms`, `ld`.

## Slices

1. **The two defects** (small, first).
   - The worker pool gets a message id per call, so concurrent pyramids cannot cross replies. Add a unit test with a
     fake Worker. The set page's `inTurn` queue can then go (the visual session's call).
   - `app/region.js` times its reads apart from the pyramid, or drops "data ms".

   Gates: G1 with the new test; `verify:app` (the Pyramid hash).
   **Done** (2026-12-02): `createPool({ make, size })` routes replies by message id (the worker echoes it); a worker
   error rejects only its waiting calls. `test/pool.test.js` runs two pyramids at once over fake workers that answer
   out of order (the old pool never settled the first run) and a failing share. The region view's "data" is the time
   until the rows reach the pool (62 ms against 160 ms of LD). G1 47 / 47, the Pyramid hash unchanged, both app
   drivers clean.
2. **What no one uses, and what has drifted.**
   - Delete `bench/threads.js` and `bench/ldmatrix_size.js`, and `bench/genotypes.js` unless it is re-dated. Fold
     `bench/app_requests.js` into `bench/live.js`. Fix `bench/planner_modes.js` to use `httpStats` (or archive it).
     Make `npm run bench` work without arguments.
   - Add one `countingOpen` helper for the five byte-counting copies, and one `verify/app/browser.js` (server,
     browser, args, the views table) for `run.js`, `set.js` and `live.js`.
   - Drop the dead exports and branches (the review's section 4).
   - Refresh the stale headers and references: kernel files, `common.js`, `PARITY.md`, the verify headers.
   - Extend the docs check (`tools/check_docs.js`) to the `docs/…` paths named in code comments.
   - `pipeline/dbsnp/build.js`: the layout knobs apply only to the spec they are given for, and the build says when
     they are set.
   - `.gitignore` and README leftovers.

   Gates: G1, `verify:app`, `verify:set`.
   **Done** (2026-12-03): five bench scripts deleted (`npm run bench` runs with defaults); `tools/counting.js` for
   the four byte counters (it counts below the cache, as requests go out: 12–17% less than the copies counted) and
   `verify/app/browser.js` for the three browser drivers; dead exports and branches gone; the docs check also reads
   code comments (`staleDocRefs`: a doc cited by a bare name must be a living one), which found 9 stale references,
   fixed; the dbSNP writer's layout knobs are flags, not environment variables (part-03 rebuilt byte-identical);
   `.gitignore`, README, the long-line baseline (63 → 58 lines). G1 48 / 48, both app drivers clean, the planner
   checks 0 differences.
3. **The core reads in order.** Split `src/core/ld.js` into three files:
   - `src/core/variants.js`: inputs → located → each variant's row (the overlap window, shared with the planner),
     with `rsids.js` beside it.
   - `src/core/ld/population.js`: panels → kernel options and `prepared`, for core and the parity context.
   - a slimmer `src/core/ld.js`: only the statistics, keeping its header as the API card.

   Also:
   - Move `cached` / `coalesce` to `source.js`, and `memo` / `once` / `pool` / `groupBy` to `util.js`. Move
     `firstRows` and `lastOverlapping` to the parity layer, which is where LDlink's choices live.
   - Have `createSource({ manifest })` derive `exists` and `size`, so the two copies go.
   - Give `createDbsnp` one signature. `rsids.js` takes the dbSNP reader's `duplicated()`.
   - Drop `pickAllele`'s unread `parity` field.
   - Give the names one meaning each (`one`, `rows`, `ROW`, the three variant shapers).

   Gates: G1 (`test/ld.test.js` covers every call), `npm run verify` (planner, parity, annotations, select), G3s,
   both app drivers.
   **Done** (2026-12-03): `core/ld.js` 324 → 233 lines, beside `variants.js` (inputs → rows, 110), `population.js` (36,
   whose `kernelOptions` and `prepared` the parity context now uses) and `errors.js`; `util.js` holds memo / once / pool /
   groupBy and `collect.js` is gone (`firstRows` lives in the parity reader that uses it); `lastOverlapping` moved to
   `parity/select.js` and `pickAllele` lost its unread `parity` field; `createSource({ manifest })` replaced two copies.
   One name per meaning in the API (`describe` / `brief`, `GENOTYPE`, `rowsOn`, `pairOf`, `statOf`, `chromOf`). Kept as
   they are, with reasons: `cached` / `coalesce` stay in `parquet.js` (the set page imports them there), `createDbsnp`'s
   two signatures (the verifiers use the second), and `rsids.js`'s own duplicate lookup (`dbsnp.duplicated()` reads the
   whole 374 KB file). G1 48 / 48, `npm run verify` clean, G3s 1,488 / 1,488, both app drivers clean.
4. **The parity layer reads in order.**
   - The planner becomes `variants.js`: `resolve.js`'s input chain with the core locator injected. That leaves one
     input chain and one rsID-digit parser; the `"allele"` mode goes, and `plan` stays as verify telemetry.
   - Group `ctx` and document it in `context.js`'s header. The FORGEdb / RS annotation pass (`rsAnnotations`) moves
     next to the annotations. Members only a test uses go, except the set page's (above).
   - Split `ldlink/common.js` by theme: input, 2×2 statistics, windows.
   - Add one `members()` and one `alleleCounts()` for the five ports that count, one `pyFloat` / `PYINT`, and one
     warning helper.
   - Move `ldherit` and `ldcorrelation`'s shared summary into `ldsc/summary.js`. Rename `ldscore`'s shadowing
     `BUILDS` / `CHROMS`.
   - Remove the parity layer's long-line exemptions.

   Gates: G3s first, then `node verify/ldlink/compare.js` for each port touched, then full G3 once at the end, plus
   `npm run verify`.
   **Done** (2026-12-03): one input chain (the planner passes its seed-and-grow lookup to `resolve.js` `resolveInputs`,
   one rsID-digit parser `rsidDigits`; the `"allele"` select mode gone); `ldlink/genotypes.js` `members` /
   `alleleCounts` for LDproxy, LDassoc, SNPclip (and LDhap's members); `docPos`, `withWarning` (six spreads),
   `pyFloat`, `PYINT` in one place each; `ldsc/summary.js` for what LDherit and LDcorrelation share (no port imports
   another); `ldscore`'s `LDSC_BUILDS` / `AUTOSOMES`; `ctx` grouped and listed in `context.js`'s header; `common.js` in
   five themed sections. Kept: `common.js` as one file (the set page imports `vcfAlleles`, `cells`, `ldStats` from it),
   LDpop's and LDhap's own counting loops (LDpop's quirk; LDhap builds haplotypes in the same pass), every `ctx` member
   (the set page uses them). No parity file is exempt from the 140-character rule any more (baseline 58 → 36 lines). Net
   +37 lines: the duplicates went (about −60), the wrapped lines and two new file headers came. G1 48 / 48, G3s
   1,488 / 1,488, `npm run verify` clean, both app drivers clean, full G3 (46 min) 0 differences in every module.
**Replanned 2026-12-29**, from measurements (prototypes tried, checked and put back; the patches are kept outside the
repo). The earlier work cut requests and bytes; nobody had measured **depth**, the reads a run waits for one after
another. At 100 ms per read: LDpair 11 round trips, LDmatrix 12, LDtrait 21, LDexpress 45, LDproxy 49. Over a network
that waiting outweighs the computing. The slices below replace the old 5 and 6.

5. **The gates in parallel** (first: every later slice runs them).
   - `verify/ldlink/snapshot.js` one process per module: measured 208 s, against about 13 min in sequence, 1,488 / 1,488.
   - The same split in CI (a matrix by module) and in `verify/run.sh data` (its steps do not depend on each other). The
     comparison with the local LDlink stays serial: one oracle serves it.
   - `verify:set` in CI, so a change to the shared views is checked on both pages.

   Gates: the parallel run reports the same totals as the serial one; a broken port still fails it.
   **Done** (2026-12-29): the snapshot deals every n-th case of every module to 8 processes (no per-module logic, so CI
   needs no matrix): about 13 min → 130 s, 1,488 / 1,488. 16 processes are no faster: an LDherit case takes about 6 s
   alone and 29 s among 16. The data verifiers run together: about 10 min → 73 s, helped by reading the small annotation
   files once instead of per window (290 → 36 s, the same report). Seen to fail: a changed hash, a process that dies, a
   failing data step. `verify:set` runs in CI. Found on the way: one SNPclip case (1,500 rsIDs) takes 56 s decoding the
   same pages for each variant, which slice 6 removes.
6. **One read path** (`src/core/parquet.js`).
   - Today points and ranges take two paths, and every read decodes its pages again (LDtrait decodes nearly the same
     1 Mb window eight times). One path: the page indexes of every column at once, then pages, each decoded once and
     kept.
   - Keys compared as numbers, not strings (31% of LDproxy's warm run); the three MAF tiers read together.
   - The kept pages need a bound: a 5 Mb read of every tier held 134 MB, against 59 MB today. Least recently used
     pages go first; the bound is chosen by measuring.

   Measured: LDtrait 940 → 345 ms, LDmatrix 305 → 127 ms (local); LDproxy 49 → 31 round trips; snapshot 1,488 / 1,488.
   Gates: G1, `npm run verify`, G3s, both app drivers, memory after a 5 Mb region.
   **Done** (2026-12-29): `parquet.js` 170 → 148 lines with one path and none of the options no one passed. Decoded pages
   are kept up to 64 MB (`boundedMemo`: where LDtrait's gain levels off; about 80 MB more held than keeping nothing). At
   50 ms per read: LDproxy 3.8 → 2.5 s, LDtrait 2.1 → 1.2 s, LDexpress 3.4 → 2.7 s, LDmatrix 1.0 → 0.7 s, LDpair 0.9 →
   0.7 s, fewer requests and bytes. SNPclip on 1,500 rsIDs: 36 → 1.3 s. A first version read without a bound and ran out
   of file handles on bulk lookups, which `npm run verify` caught; `limiter` bounds the reads of every call together.
   Fixed on the way: `npm run verify` passed while a unit test failed. In CI the parity job took 472 s (about 20 min
   before slice 5).
7. **Ask early.** A port names the reads it will need as soon as it knows its variant, and does not wait for them; the
   sequential code, LDlink's order kept, then finds them in memory. A wrong guess costs bytes, never a wrong answer.
   LDproxy first (dbSNP, FORGEdb, RegulomeDB, the panels), then LDexpress and LDtrait, whose queries run one by one.

   Measured on LDproxy at 50 ms per read, with slice 6: 3.9 → 1.6 s, 11 fewer requests, the same output. LDexpress with
   slice 6 alone: 3.3 → 2.7 s. Gates: G3s, round trips per port recorded in STATUS and checked by a test (a budget, so
   depth cannot creep back).
   **Done** (2026-12-29): `src/core/early.js` and the planner's `located` callback (a variant's position, the moment it is
   known). At 50 ms per read, before this slice → after: LDproxy 2.5 → 1.6 s, LDexpress 2.8 → 1.4 s, LDtrait 1.2 → 0.9 s,
   LDpair 1.0 → 0.6 s, LDmatrix 0.7 → 0.6 s. Round trips, from the replanning to now: LDproxy 29 → 12 (counted exactly;
   the 49 above was an estimate before slice 6), LDexpress 34 → 15, LDassoc 17 → 8, LDtrait 14 → 10, LDpair 13 → 8.
   `test/depth.test.js` holds them. A list looks one variant ahead: asking for all of 50 pushed pages out of memory before
   their use (11 → 16 s of computing); one ahead costs none and takes 24.5 → 16.9 s over the network.
   Found on the way: a read of one row fetched the haplotypes of every row its key page spans, up to a whole row group.
   A narrow range now finds its rows first: LDpair 1.8 → 0.7 MB, LDmatrix 2.3 → 1.2 MB.
   Left: LDproxy's 386 requests, mostly rsIDs whose dbSNP record is not at the VCF position, looked up one by one.
8. **No import map.** One file, `src/deps.js`, names the two packages by path (hyparquet; fzstd, since all 315,483 column
   chunks of the release are ZSTD); nothing else in `src/` or `app/` imports a package. Gone: the import map in
   `index.html`, its rewriting in `tools/build_site.js`, the brotli, gzip, lz4 and snappy decoders the page downloads and
   never runs, and the rule that worker code may not import packages. Startup: 107 → 90 requests, about 166 KB less.
   `hyparquet-compressors` becomes a development dependency (the pipeline and verifiers read other codecs).
   `app/set.html` keeps its map, harmlessly, until the visual session drops it. Gates: G1, both app drivers, the built
   site.
   **Done** (2026-12-30), as written: startup 107 → 92 requests, 769 → 620 KB; the built site runs both pages from
   `node_modules/` at the same paths, so nothing is rewritten. `compressors` is no longer passed through a dozen calls, and
   `readAll` replaces four copies of reading a small file whole. `app/set/main.js` can import `src/deps.js` and drop its map
   whenever the visual session likes.
9. **The engine in a worker, the page only a page.** `app/engine.js` runs in one worker: it opens the release and
   answers `run(module, inputs)` and the few reads the views make. The page draws forms and results, and never blocks.
   - Measured: LDherit freezes the page for 1,761 ms today, 7 ms from a worker, for about the same total time.
   - It takes in the old slice 5: `main.js` loses its boot, `forms.js` its two run flags, `region.js` its limits named
     once and one await per job; the status line in `render.js` is built in parts.
   - The set page stays on the page thread until slice 4 of the previous plan: it passes functions to
     `ctx.withPrepared`, which cannot cross to a worker. `ctx.ld` calls can.

   Gates: G1, both app drivers (figure hashes), the longest freeze per view recorded by `bench/live.js`.
   **Done** (2026-12-30): longest freeze with everything warm, before → after: LDcorrelation 3,014 → 2 ms, LDscore 2,892 →
   2, LDherit 1,565 → 1, LDproxy 402 → 82 (its table), LDexpress 256 → 5; total times within about a tenth. The page asks
   the engine three things (`workers/call.js`, which the pyramid pool now uses too) and a run's answer holds all its view
   draws, so `render.js` reads no data. `forms.js` is fields and views, with one variable for the run in flight. The app
   driver also uploads a file and opens a release that is not there. Runs queue in the engine: one abandoned mid-way still
   finishes before the next, as it did on the page.
10. **The reading order, written down.** `docs/ARCHITECTURE.md` opens with the story (core, parity, app, tooling);
    STATUS keeps only the present, its finished sections going to history. Also put back above `rsAnnotations` its
    comment, which slice 4 left above `docPos`'s line gap. Gates: the docs check.

**Tried or considered, and left out:** every file's footer in one bundle (21.5 MB together); the browser's own zstd
(Chromium 159 has none); a bundler (a build step to gain what one file of paths gives).

**Size, honestly:** slices 1–4 took 212 lines out of tooling and put 119 back while giving each file one job, not the
"300 fewer" first written here. From here the aim is depth, freezes and downloads; lines fall where a second path or a
shim disappears (6, 8), not as a goal.

## Waits for your OK

- Still open: the published verifier reports under `ldlink-parquet/v5/`; the bucket's `v2/`–`v4/` (94 GB); the
  backups and scratch folders this work left in `$LD_DATA` (`rsid_backup_2026-12-01/`, `annot_backup_2026-11-28/`,
  `scratch_*`); about 870 GB of regenerable intermediates in `$LD_DATA`.
