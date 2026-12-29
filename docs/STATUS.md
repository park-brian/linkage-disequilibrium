# Status

**Updated:** 2026-12-02 · **branch:** `restructure` (the live site's `origin/main` plus the cleanup's commits, not pushed) · **release:** `release_v4` · **live:** https://park-brian.github.io/linkage-disequilibrium/ (data: https://d2x2yo644ey89o.cloudfront.net)

## What works

- **Every LDlink module runs on the core and reproduces LDlink.** LDmatrix, LDpair, LDpop, LDhap, LDproxy, SNPclip,
  SNPchip, LDtrait, LDexpress and LDassoc on GRCh37, GRCh38 and GRCh38 High Coverage, and LDherit, LDcorrelation and
  LDscore (ldsc 3.0.1), byte for byte against a real local LDlink. Bugs are reproduced too ([PARITY.md](PARITY.md)).
- **The browser app** (`npm run serve` → `/app/`; live on GitHub Pages, deployed by `.github/workflows/pages.yml` on
  every push to `main`, with the release URL from the repository variable `LD_DATA_URL`):
  - all thirteen modules, plus the region view;
  - LDlink's LDproxy and LDassoc figures; an LDmatrix plot with a gene track;
  - a region view: an LD pyramid up to 5 Mb under GWAS, eQTL, FORGEdb / RegulomeDB, recombination and gene tracks,
    with LD on a pool of up to 8 Web Workers;
  - links: every form reads and writes its inputs in the URL; a pyramid pair opens LDpair / LDproxy, a locus point
    LDpair.
- **The release:** 326 Parquet files + manifest + `examples/`, about 35.2 GB, in `$LD_RELEASE` (self-contained: panels
  and example inputs inside), and **public at `https://d2x2yo644ey89o.cloudfront.net`** (CloudFront over the private
  bucket's `ldlink-parquet/v5/`; DATA.md). The built site runs every view against it.

## Verified

| gate | command | result | last run |
|---|---|---|---|
| G1 | `npm test` | 48 / 48 (docs and usage lines, line length, layers, the correctness lint, K5, D1 panels, F1 numpy formatting, the core LD API against the ports, set operations included, the core annotation reads) | 2026-11-30 |
| G2 | `npm run verify` | planner, parity (12 checks), annotations (incl. 34,805 range-track rows): 0 differences · kernel vs LDlink math, chr1 and chrX (masked): 0 failures · row selection 22,000 / 22,000 (parity and allele) · ldsc ≤ 3e-14 relative | 2026-11-23 (final code) |
| G3 | `npm run verify:ldlink` | LDmatrix 30/30 · LDpair 416/429 + 13 tie order (LDlink randomizes ties) · LDpop 537/537 · LDhap 70/70 · LDproxy 57/57 · SNPclip 49/49 · SNPchip 66/66 · LDtrait 55/55 · LDexpress 58/58 · LDassoc 21/21 · sumstats (the upload normalizer) 30/30 · LDherit 36/36 · LDcorrelation 23/24 + 1 degenerate_z (rg = 1, se ≈ 1e-7) · LDscore 26/26, uploads included | 2026-12-03 (after the review's slice 4) |
| G3s | `npm run verify:snapshot` | 1,488 / 1,488 hashes (48 added for uploads, none changed); also in CI over CloudFront; again over CloudFront after the slice 1b files were published | 2026-12-29 (130 s, dealt out to 8 processes) |
| G4 | `npm run verify:app` | 14 / 14 views in headless Chromium, no page or console errors, every figure's pixels unchanged through the cleanup, a run abandoned by a module switch shows nothing, back returns to the inputs; coverage `app/` 94.9%, `src/` 87% (snapshot: 92%); the built site ran LDproxy on the local release | 2026-11-23 (final code) |
| CI | `.github/workflows/checks.yml` (every pull request and push; Pages deploys only after it) | unit tests without data; the parity snapshot over CloudFront, 1,440 / 1,440 (20 min, 1.1 GB); every view against CloudFront, 14 / 14. A one-word change to an LDpair message turns it red. Since 2026-12-29 the snapshot runs in parallel there too, and the set page is driven as well | 2026-12-29 |

## Speed (the live site in Chromium, 2026-11-27; `bench/live.js`)

Each view with its default inputs on https://park-brian.github.io/linkage-disequilibrium/ over CloudFront, from a
home connection. **open → answer**: a new browser profile, the page loaded and the view run (the second of two passes:
the CDN edge warm, the browser cold); **reload**: the same profile reloaded (the browser's HTTP cache warm);
**again**: the view run again on the same page. **main**: main-thread task time from load to answer (workers not
counted). The edge could not be made cold: the first passes were at most 0.6 s slower (set page: 1.7 s).

| view | open → answer | requests, MB | main | reload | again |
|---|---|---|---|---|---|
| Pyramid | 1.5 s | 64, 5.7 | 0.7 s | 0.7 s | 0.5 s |
| LDmatrix | 1.7 s | 67, 3.4 | 0.5 s | 0.7 s | 0.5 s |
| LDpair / LDpop | 1.0 s | 26, 2.0 | 0.2 s | 0.5 s | 0.3 s |
| LDhap / SNPclip | 1.5–1.6 s | 55, 2.8 | 0.4 s | 0.6 s | 0.5 s |
| LDproxy | 4.0 s | 427, 11.5 | 1.2 s | 3.1 s | 1.1 s |
| SNPchip | 1.7 s | 61, 6.3 | 0.4 s | 0.7 s | 0.4 s |
| LDtrait | 3.1 s | 74, 5.0 | 1.6 s | 1.9 s | 1.7 s |
| LDexpress | 2.5 s | 94, 6.2 | 0.6 s | 0.9 s | 0.5 s |
| LDassoc (example) | 1.8 s | 65, 21.2 | 0.6 s | 1.0 s | 0.7 s |
| LDherit | 4.1 s | 10, 21.1 | 3.2 s | 3.1 s | 2.0 s |
| LDcorrelation | 5.9 s | 11, 22.9 | 5.3 s | 4.7 s | 3.9 s |
| LDscore | 3.6 s | 4, 2.9 | 3.0 s | 3.3 s | 3.4 s |
| set page: matrix (8 variants) | 2.5 s → 2.1 s | 102, 9.8 → 99, 4.2 | 1.3 → 0.8 s | 1.3 → 1.0 s | |
| set page: proxies | 4.0 s → 3.7 s | 328, 14.9 → 325, 9.3 | 1.6 → 1.3 s | 2.6 → 2.7 s | |
| set page: pair / haplotypes / prune | 1.9–2.4 s → 1.6–2.1 s | 82–102, 9.5–9.8 → 79–99, 3.8–4.2 | 0.9–1.1 → 0.6–0.8 s | 0.9–1.2 → 0.8–1.0 s | |
| set page: locus (1 Mb, EUR) | 1.4 s → 1.2 s | 49, 9.1 → 47, 3.2 | 0.7 → 0.4 s | 0.7 → 0.6 s | |

→: after the annotation dictionaries were capped (plan slice 1b, published 2026-11-28); also SNPchip 1.7 → 1.4 s and
6.3 → 1.7 MB, LDtrait 3.1 → 2.8 s and 5.0 → 4.0 MB, and a reload of these views now reads nothing. Since the v4 manifest (29 KB instead of
0.91 MB) and the rsID index in 100,000-row row groups (2026-12-01): LDpair 1.0 s and 1.7 MB, the set page's matrix 1.8 s
and 3.7 MB, its pair 3.4 MB.

What this shows (the slow paths slices 3–5 of [history/PLAN_2026-11-27.md](history/PLAN_2026-11-27.md) were not to make worse):
- **Dictionary pages read whole** (fixed by slice 1b: dictionaries capped at 64 KB, decisions.md). `arrays.parquet`'s
  `platforms` column had a 5.2 MB dictionary page per row group,
  and any lookup reads all of it: 4.7 MB of every set-page load (its table's Arrays column) and of SNPchip, which the browser
  does not keep in its HTTP cache (so a reload reads it again). The same, smaller, for `gtex_eqtl` `pval_nominal`
  (1.1–1.45 MB) and `gwas` `ci_95_text` (0.7 MB).
- **ldsc on the main thread.** LDherit, LDcorrelation and LDscore spend 2–5 s of main-thread time; the page cannot
  respond meanwhile. LDtrait spends 1.5 s even warm.
- **LDproxy is the largest read** (427 requests, 11.5 MB; was 14 s over a cold edge before the read-path work), and
  the browser cache serves only a third of it on reload (303 requests go out again).
- **The set page reads more than LDlink-tabs for the same answer:** every view also draws the locus beside it and
  fills its table's annotation columns (before slice 1b, 4.7 MB of that was the arrays dictionary).

Compute (worker pool, local):

| | |
|---|---|
| Pyramid 1 Mb EUR, common | 0.22 s on 4 workers |
| Pyramid 3 Mb ALL, common + low (228 M pairs) | 1.0 s on 8 workers (7.0 s on 1) |
| Pyramid chrX 2 Mb EUR, common | 0.1 s on 8 workers (0.17–0.24 s before the same-mask path) |
| Pyramid chrX 3 Mb EUR, common + low (226 M pairs) | 0.64 s on 8 workers (1.45 s before) |

**Requests (cold, browser, local server; measured with a console script since replaced by `bench/live.js`):**

| | before the restructure | now |
|---|---|---|
| startup (manifest) | 2 requests, 7.15 MB | 1 request, 1.92 MB (0.61 MB gzipped); 0.91 MB (0.36 MB) as v3, 2026-11-24; now 29 KB (4.4 KB gzipped): v4, 2026-12-01 |
| LDmatrix (8 SNPs) | 97 requests, 2.70 MB | 62 requests, 2.75 MB |
| LDproxy rs3 ±500 kb | 886 requests, 12.6 MB | 505 requests, 13.4 MB |

The cuts: no HEAD per file (sizes from the manifest), one exact footer read per file (the resolver had its own 64 KB
read), reads issued together share Range requests (`coalesce`, 16 KB gap: −24% requests for +9% bytes on LDproxy),
and rsIDs with an unknown doc position try the VCF POS before the rsID index (LDproxy: 88 → 74 index lookups).

## Done: the one module on the core ([history/PLAN_2026-11-27.md](history/PLAN_2026-11-27.md), outcome at its end)

Annotations, variant sets of any size and the region pyramid as core calls (`src/core/annotations.js`, `ld.js`,
`ld/pyramid.js`; `ctx.ld`); big rsID lists by seed and grow on a re-laid rsID index; annotation dictionaries capped;
manifest v4 (29 KB). The set page's move onto it is the visual session's. Next: [PLAN.md](PLAN.md), from
[history/REVIEW_2026-12-02.md](history/REVIEW_2026-12-02.md).

## Done: the cleanup ([history/CLEANUP_PLAN.md](history/CLEANUP_PLAN.md), outcome at its end; the review it came from: [history/CLEANUP_REVIEW.md](history/CLEANUP_REVIEW.md))

Eleven slices, committed on `restructure`, not pushed. What changed for a reader of the code:
- **Two layers:** `src/core` (reads return every match in file order; the LD kernel; `core/ld.js`, an LD API with
  numbers and typed errors) and `src/parity` (LDlink's choices, messages and formatting, the 13 ports). A test keeps
  core from importing parity.
- **Gates that fail**, a parity snapshot (13 minutes then, 2 now) (`verify:snapshot`) for most changes, the app driven in Chromium
  (`verify:app`), coverage (`npm run coverage`, `coverage:snapshot`).
- **One read path** for lookups and ranges (each column on its own pages): 512 rsIDs 13.8 → 8.4 MB.
- **The bugs of the review fixed:** kernel arena reuse, poisoned caches, missing files, stale results, pointer
  offsets, quadratic overlap scans, the server and the Pages workflow.
- **A pipeline runbook** (`pipeline/build.sh`) with every producer scripted; chr22 rebuilt byte-identical (GRCh37).
- **About 6,000 lines deleted**; code lines within 140 characters except 63 verbatim LDlink strings.

## Earlier: the restructure and Phase C

[history/RESTRUCTURE.md](history/RESTRUCTURE.md) (outcome in §12) and [history/PLAN.md](history/PLAN.md) (outcome in §9).

## Done: smaller, checked on every push ([history/PLAN_2026-11-24.md](history/PLAN_2026-11-24.md), outcome at its end)

The planner without its unused row fetch and a manifest half the size; the parity snapshot and the app checked in CI
before every deploy; a correctness lint; LDlink's upload path for the LDscore family (its sumstats normalizer); docs
reconciled. Where the one-module goal stands: [REQUIREMENTS.md](REQUIREMENTS.md).

## Follow-ups

- **LDproxy over CloudFront** took 14 s (505 requests) before the cleanup's read path; not re-measured over the CDN.
- **LDscore uploads:** ldsc's `validBfile` schema messages (malformed .bim / .fam) are not reproduced; they embed
  LDlink's server paths.

## Open decisions (yours)

- **The published verifier reports** under the bucket's `ldlink-parquet/v5/` (slice 1 moved them out of the
  release locally): delete them from the bucket, or keep.
- **Scratch output of the slice 8 gate** in `$LD_DATA`: `scratch_gate_release/`, `phaseB/geno_gate/` (about 200 MB).

- **The test bucket's older prefixes** (`ldlink-parquet/v2/`–`v4/`, 94 GB: 24.5 + 34.8 + 34.8): keep or delete. `v4/` still has
  manifest version 1.
- **About 870 GB of regenerable intermediates** in `$LD_DATA` (`ncbi_dbsnp`, `dbsnp_dump`, `phaseB` build copies):
  keep or delete.
