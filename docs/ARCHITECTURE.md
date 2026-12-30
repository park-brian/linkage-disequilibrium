# Architecture

**The whole system:** static Parquet files, read in the browser with HTTP Range requests, and LD computed on the
page.
- There is no server-side computation.
- The only server is a static file host.
- The offline pipeline produces the files.
- A local copy of the real LDlink is the oracle for parity.

```
            offline (pipeline/)                                    runtime (src/ + app/, browser or Node)
 1000G VCFs ─┐                                              ┌──────────────────────────────────────────────┐
 LDlink mongodump ─┼─► pipeline/<stage> ─► release/ ─HTTP──►│ source → parquet → dbsnp · genotypes ·        │
 NCBI dbSNP ─┤      (dbsnp, ncbi, genotypes,   (Parquet +    │           annotations → planner                │
 ldsc refs ──┘       annotations, ldscore,      manifest)    │ ld/kernel (WASM | JS, worker-safe)             │
                     release)                                │ ldlink/<module> ports · ldsc/ ports            │
                                                             │ app/ UI · app/workers (LD pyramid pool)        │
                                                             └──────────────────────────────────────────────┘
 local LDlink (tools/ldlink-local) ◄── verify/ldlink compares every module, byte for byte
```

## src/: the runtime (browser-safe, no build step)

Two layers ([history/CLEANUP_REVIEW.md](history/CLEANUP_REVIEW.md) §4):
- **`core/`** reads the release and computes, with no LDlink choices: a read returns *every* matching row in file
  order (the release keeps the dump's order: docs/DATA.md "Order"), and the LD kernel and numerics are generic.
- **`parity/`** is everything LDlink-shaped: which of those rows LDlink would use (first, last, the ref-rsID rule),
  input parsing as Python's `strip` / `int()` do, LDlink's messages, Python's number formatting, ldsc's log and pandas
  layouts, and the 13 module ports.

Dependencies flow one way; core never imports parity:

```
core:    util, genome ─► source ─► parquet ─► dbsnp, genotypes, annotations, rsids ─► variants, population ─► ld
         haps ─► ld/kernel, ld/pyramid (workers load them by path)
         stats
parity:  input, pyfmt ─► resolve (dbsnp), select (genotypes) ─► planner ─► annotations ─► ldlink/* (context, common, ports)
                                                                    ldsc/* (regress, munge, l2, panels, log, pandas)
```

| module | one line |
|---|---|
| `core/genome.js` | chromosome codes and names, genome keys, the `BUILDS` table, tier paths |
| `core/util.js` | `memo` / `once` (promises that forget a failure), `boundedMemo` (the same, least recently used forgotten past a limit), `limiter` / `pool` (bounded concurrency), `groupBy` |
| `core/source.js` | the one cached `{ file, metadata }` per path (sizes and footer lengths from the manifest: no size probe, one exact footer read); `isNotFound`, `kv`; `createSource({ manifest })` takes sizes and membership from it |
| `core/parquet.js` | page-index reads through one path that decodes a page once and keeps it (64 MB): `sortedLookup` (point keys), `rangeScan` (key range); `readAll` (a small file whole); `cached`, `coalesce` (reads issued together share Range requests) |
| `core/dbsnp.js` | the dbSNP index reads: `byRsid`, `atKeys` (every doc, dump order), `duplicated` |
| `core/genotypes.js` | tier-row reads (`row`, `windowRows`, `samples`, `candidateRows`); the overlap helpers (`overlaps`, `posRange`, `overlapping`); allele-aware selection (`pickAllele`) |
| `core/annotations.js` | the annotation reads: `at` (a track's rows at positions), `range` (in a window), `genes` (transcripts overlapping a window), `forgeByRsid`, `table` (the reference tables); every row, file order (`test/annotations.test.js`) |
| `core/early.js` | `early(build, chrom, lo, hi, what)`: starts the reads a run will need, without waiting; they land in the kept pages |
| `core/rsids.js` | locating a big rsID list cheaply, by seed and grow: look one rsID up, the genotype rsID labels ±1 Mb around it answer the rest of its cluster, repeat; direct once scans stop paying (the caller supplies the direct lookup) |
| `core/errors.js` | `LDError`: the codes a caller branches on (a variant's statuses; `unknown_population`, `chromosomes_differ`) |
| `core/variants.js` | inputs → located (dbSNP; big lists through `rsids.js`) → each variant's 1000G row (`pickAllele` in its overlap window) → `{ input, status, … }`; `resolve`, `set` (one chromosome), `two` |
| `core/population.js` | a population's haplotypes as kernel options (`kernelOptions`, shared with the parity context), `prepared` (prepare … use … reset), the release's panels |
| `core/haps.js` | `decodeHaps`: bitset or sparse → bitset (no dependencies, so the kernel stays worker-safe) |
| `core/ld/kernel.js` | one LD API: `prepare`, `band` (row ranges, masked or unmasked), `tile`, `counts`, `exact`. Backends: `kernel.wasm` (C, scalar popcount) and `kernel_js.js`, with identical results. Masked rows carry a mask class: pairs with identical masks take one popcount |
| `core/ld/pyramid.js` | a region's LD pyramid: the band split into shares of equal pair counts, each aggregated to pixels (the strongest pair per pixel, deterministic ties), merged by pixel max; dependency-free (workers load it) |
| `core/ld.js` | the core's own LD API over a variant set of any size, on `variants.js` and `population.js`: `resolve`, `variant`, `region`, `pyramid`, `pair`, `matrix` (in blocks), `proxy` (with annotation tracks), `haplotypes`, `prune`, `populations`, `traits`, `eqtls`, `arrays`; numbers, typed statuses and `LDError`s (`bad_input`, `not_found`, `ambiguous`, `not_in_1000g`, `multiallelic`, `unknown_population`, `chromosomes_differ`), allele-aware rows, no LDlink conventions or limits (`test/ld.test.js` checks it against the ports) |
| `core/stats.js` | the shared numerics (`median`, `erfc`, `chi2sf1`, `normPdf`, `normIsf`) and the allele tables ldsc matches with |
| `parity/input.js` | LDlink's `firstToken` and `parseCoord` (Python's `strip("chr")`, `split(":")`, `int()`) |
| `parity/resolve.js` | LDlink's resolution on the core reads: `resolveRsids`, `resolveCoords`, `resolveInputs`; the `find_one` / `find` forms `findAt`, `findAllAt`, `findById` |
| `parity/select.js` | `pickParity`: LDlink's last overlapping row, and its "not biallelic" / "not in 1000G" statuses |
| `parity/planner.js` | the query planner: LDlink's input chain (`resolve.js` `resolveInputs`) with big rsID lists looked up by seed and grow (`core/rsids.js`), then each variant's LDlink row (`select.js`); owns the shared file cache (`planner.file`). It fetches no genotype rows |
| `parity/annotations.js` | LDlink's annotation queries on the core reads (find_one = the first row, find, the `$lookup` joins): genes, recombination, RegulomeDB, FORGEdb (by rsID and by position), arrays, GWAS, GTEx eQTL, gene coordinates |
| `parity/pyfmt.js` | Python-exact formatting: `round`, `'%.nf'`, `str(float)`; C `%g` |
| `parity/ldsc/` | ldsc, reproduced: regression (`regress`), sumstats munging (`munge`), LD scores (`l2`), the release's panels (`panels`), the log text (`log`), pandas' layouts and numbers (`pandas`), LDlink's upload normalizer (`normalize`), and what LDherit and LDcorrelation share (`summary`: the pop check, prevalences, the h2 summary) |
| `parity/ldlink/context.js` | `ctx`: the release, genotype rows, populations (`popIds`, `withPrepared` on `core/population.js`), dbSNP `find_one`, annotations, the ldsc panels and `ld` (the core API), grouped and listed in its header |
| `parity/ldlink/common.js` | LDlink's shared pieces, by theme: what a module accepts and the messages it returns (`check`, `failFirst`, `withWarning`, …); the inputs (`gate`, `dedupeLists`, `screen`, …); alleles and the 2×2 table (`vcfAlleles`, `cells`, `table2x2`, `ldStats`); windows around a query (`chunkedWindow`, `countsAgainst`); the query variant and its proxies' annotations (`vcfId`, `queryVariant`, `docPos`, `rsAnnotations`) |
| `parity/ldlink/genotypes.js` | a population's genotypes as the modules read them from GT strings: `members` (who is in it, on a chromosome), `alleleCounts` (REF / ALT characters among them) |
| `parity/ldlink/<module>.js` | LDmatrix, LDpair, LDpop, LDhap, LDproxy, SNPclip, SNPchip, LDtrait, LDexpress, LDassoc, LDherit, LDcorrelation, LDscore: each returns LDlink's own output (text / JSON / error), byte for byte, including LDlink's bugs ([PARITY.md](PARITY.md)) |

**Rules:**
- **No Node imports in `src/`**, and packages (hyparquet, fzstd) only through `src/deps.js`, which names them by path: the
  same in Node, on a page and in a worker, with no import map.
- **The kernel chain** (`core/ld/kernel.js`, `kernel_js.js`, `core/ld/pyramid.js`, `core/haps.js`) has no package
  imports, so `app/workers/` can load it alone.
- **Data access goes through a caller-supplied `open(path, byteLength?)`** (local files in Node, Range requests in the
  browser; `byteLength` comes from the manifest, so the browser skips its HEAD request). The browser also passes the
  fetched `manifest` to `createContext`.

## app/: the UI

- **`index.html`:** the page (no bundler, no import map; `set.html` keeps a map until its scripts import `src/deps.js`).
- **`site.js`:** where the release is: `?data=<url>`, else the URL `tools/build_site.js` wrote, else `../release`.
- **`main.js`:** the page: starts the engine and routes `#<Module>` or `#<Module>?<inputs>[&run=1]` to a form.
- **`engine.js`:** a worker with the release, the kernel and every module: a form's values → the port's call → all its view
  draws. The page computes nothing and reads no data.
- **`forms.js`:** the module table: each module's fields and how its result is shown. A form fills
  from the hash query and writes its inputs back when it runs, so results can be bookmarked and linked.
- **`render.js`:** outputs as LDlink prints them (text blocks → tables, LDpair, the matrix, pyramid and locus
  cards), and the links between views (a pyramid pair → LDpair / LDproxy; a locus point → LDpair).
- **`region.js`:** the region view's data (window rows and tracks), LD + pixels on the worker pool; part of the engine.
- **`views/`:**
  - `tracks.js`: annotation tracks on one genomic axis (GWAS, eQTL, FORGEdb / RegulomeDB, recombination, genes
    collapsed or per transcript, the axis), shared by the region view and the locus plots;
  - `matrix.js`: the LDmatrix plot;
  - `pyramid.js`: the region view (tracks + pyramid);
  - `locus.js`: LDlink's LDproxy and LDassoc figures (points, recombination, labels, rug, genes).
- **`workers/`:**
  - `call.js`: asking a worker and answering, replies matched by id (the engine and the pool);
  - `pyramid.js`: one share of a pyramid (`core/ld/pyramid.js` `pixels`) in a worker;
  - `pool.js`: `core/ld/pyramid.js` `pyramid` with the shares run in workers (`ctx.ld.pyramid({ run })`).

## pipeline/: building a release (offline)

`pipeline/build.sh <release> [stage ...]` runs every stage below in order and skips a stage whose output exists
(its header lists each stage's output). SQL files run through `tools/run_sql.py`, whose `@for` blocks expand the
per-chromosome and per-partition statements.

| stage | scripts | produces |
|---|---|---|
| `dbsnp/` | `bson_stream`, `bson2tsv`, `sort.sql`, `dup_ids.sql`, `build`, `dup_rsids` | `dbsnp/` |
| `ncbi/` | `fetch.sh`, `vcf2tsv`, `vcf2parquet.sql`, `merged2tsv.py` | NCBI b155 allele slices (the `allele_rsids` input); the one-off comparisons are in `docs/history/ncbi_analysis/` |
| `genotypes/` | `slices.sql`, `build_all.sh` → `build.js` (uses `rsid_label`, `vcf_gt`), `to_release.sh` | `genotypes/` |
| `annotations/` | `fetch.sh`, `annotations.sql`, `build.js` | `annotations/` |
| `ldscore/` | `convert_ref`, `l2_cli` | `ldscore/` |
| `release/` | `manifest`, `extras`, `check` | `manifest.json`, panels, examples, ldsc counts; the integrity report |

**Working directory:** every script runs with it set to `$LD_DATA` (`tools/config.js` `useDataCwd()`, or
`tools/config.sh` + `cd`). Data paths in JS, SQL and Python are therefore data-relative, and repo files resolve from
the script's own location.

## verify/, test/, bench/, tools/

- **`test/`:** unit tests (`npm test`).
- **`verify/data/`:** data verifiers against the dump and the VCFs (planner, parity, annotations, the kernel against
  LDlink's math, row selection).
- **`verify/ldsc/`:** the ldsc ports against ldsc.
- **`verify/ldlink/`:** the module ports against a local LDlink.
- **`verify/app/`:** the pages in Chromium (`run.js` the LDlink tabs, `set.js` the set page), on a shared harness
  (`browser.js`: arguments, the dev server, a page that collects errors, the views).
- **`verify/run.sh`:** runs them (`npm run verify`, `npm run verify:ldlink`).
- **`bench/`:** the measurements behind decisions.md; results go to `$LD_DATA/bench/`.
- **`tools/`:**
  - `config.js`, `config.sh`: every machine path; `counting.js`: a local opener that counts reads as HTTP requests;
  - `serve.js`: the dev server; `build_site.js`: the static site;
  - `check_docs.js`: every path the docs name exists (in `npm test`);
  - `run_sql.py`: the DuckDB statement runner;
  - `ldlink-local/`: the oracle kit.
