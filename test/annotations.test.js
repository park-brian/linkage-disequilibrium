// The core annotation reads (src/core/annotations.js) on the release: a range and the point reads at the positions it
// found return the same rows in the same (file) order, every row lies in its window, transcripts overlapping the
// window's start are found, and the parity layer's find_one answers are the first core rows. verify/data/annotations.js
// checks the parity answers against LDlink's own queries.
import { test } from "node:test";
import assert from "node:assert/strict";
import { existsSync } from "node:fs";
import { RELEASE } from "../tools/config.js";

const needData = { skip: process.env.LD_SKIP_DATA === "1" && "LD_SKIP_DATA=1" };
const [CHROM, LO, HI] = ["22", 30_000_000, 31_000_000];
async function setup() {
  assert.ok(existsSync(`${RELEASE}/manifest.json`), `no release at ${RELEASE}`);
  const { asyncBufferFromFile, cachedAsyncBuffer } = await import("hyparquet");
  const { createSource } = await import("../src/core/source.js");
  const core = await import("../src/core/annotations.js"), parity = await import("../src/parity/annotations.js");
  const { file } = createSource(RELEASE, async p => cachedAsyncBuffer(await asyncBufferFromFile(p)));
  return { core: core.createAnnotations(file), parity: parity.createAnnotations(file), TRACKS: core.TRACKS };
}
const keyOf = r => BigInt(r.key);

test("core annotations: range and point reads agree, in file order, every row in its window", needData, async () => {
  const { core, TRACKS } = await setup();
  for (const track of Object.keys(TRACKS).filter(t => t !== "genes")) {
    const rows = await core.range(track, "grch37", CHROM, LO, HI);
    assert.ok(rows.length > 0, `${track}: no rows in the window`);
    assert.ok(rows.every(r => r.pos >= LO && r.pos <= HI), `${track}: a row outside the window`);
    assert.ok(rows.every((r, i) => !i || keyOf(rows[i - 1]) <= keyOf(r)), `${track}: not in key order`);
    const sample = [...new Set(rows.map(r => r.pos))].filter((_, i) => i % 7 === 0).slice(0, 200);
    const at = await core.at(track, "grch37", CHROM, [...sample, 1]); // 1: in the chr22 p-arm gap, no rows
    assert.deepEqual(at.get(1), [], `${track}: a position with no rows`);
    for (const p of sample) assert.deepEqual(at.get(p), rows.filter(r => r.pos === p), `${track} at ${p}: point and range reads differ`);
  }
});

test("core annotations: genes overlapping a window, including those that start before it", needData, async () => {
  const { core } = await setup();
  const genes = await core.genes("grch37", CHROM, LO, HI);
  assert.ok(genes.every(g => g.txStart <= HI && g.txEnd >= LO));
  assert.ok(genes.some(g => g.txStart < LO), "no transcript spanning the window's start");
  const inside = await core.range("genes", "grch37", CHROM, LO, HI);
  assert.ok(inside.every(r => genes.some(g => g.key === r.key && g.name === r.name)));
});

test("core annotations: reference tables and FORGEdb by rsID; the parity find_one is the first core row", needData, async () => {
  const { core, parity } = await setup();
  assert.equal((await core.table("platforms")).length, 83);
  assert.equal((await parity.panels()).get("CEU").length, 99);
  const reg = await core.range("regulome", "grch37", CHROM, LO, HI), ps = [...new Set(reg.map(r => r.pos))].slice(0, 300);
  const first = await parity.regulome("grch37", CHROM, ps), at = await core.at("regulome", "grch37", CHROM, ps);
  for (const p of ps) assert.equal(first.get(p), at.get(p)[0].score);
  const forge = await core.range("forge", "grch37", CHROM, LO, HI), ids = forge.slice(0, 50).map(r => r.rsid);
  const byId = await core.forgeByRsid(ids), scores = await parity.forge(ids);
  for (const id of ids) {
    assert.ok(byId.get(String(id))?.length >= 1, `rs${id}: no FORGEdb row`);
    assert.equal(scores.get(String(id)), byId.get(String(id))[0].score);
  }
});
