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
5. **The app reads in order.**
   - `region.js`: one await per job, its limits named once.
   - `forms.js`: one run flag, no redundant spreads, docs above what they document.
   - The status line in `render.js` built in parts.
   - `openRelease()` in `site.js` for the boot both pages repeat; the set page can adopt it.
   - `verify:set` in CI, so a change to the shared views is checked on both pages.

   Gates: G1, both app drivers, CI.
6. **The reading order, written down.** `docs/ARCHITECTURE.md` opens with the story, the files to read in order (core,
   then parity, then app, then tooling), and loses what slices 3–5 made redundant. Gates: the docs check.

**Expected size:** about 300 lines less (the reviews' estimates: bench −120, core −60, parity −90, app and verify
−50), three fewer files that do two jobs, and the long-line baseline down from 63 lines to the generated or vendored
files only.

## Waits for your OK

- Whether slice 4 goes before or after the visual session moves the set page (slice 4 is smaller once it has).
- Still open: the published verifier reports under `ldlink-parquet/v5/`; the bucket's `v2/`–`v4/` (94 GB); the
  backups and scratch folders this work left in `$LD_DATA` (`rsid_backup_2026-12-01/`, `annot_backup_2026-11-28/`,
  `scratch_*`); about 870 GB of regenerable intermediates in `$LD_DATA`.
