// The layer rule (docs/ARCHITECTURE.md, src/): src/core never imports src/parity, and the kernel chain (core/ld/*,
// core/haps.js) imports nothing outside itself, so a worker loads it alone. src/deps.js is the only browser file that
// imports a package, by path: a bare name would need an import map, which workers ignore.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync, readdirSync } from "node:fs";
import { join, posix } from "node:path";
import { REPO } from "../tools/config.js";

const files = dir => readdirSync(join(REPO, dir), { recursive: true })
  .map(f => `${dir}/${String(f).replaceAll("\\", "/")}`).filter(f => f.endsWith(".js"));
const imports = f => [...readFileSync(join(REPO, f), "utf8").matchAll(/(?:from|import)\s*\(?\s*"([^"]+)"/g)]
  .map(m => (m[1].startsWith(".") ? posix.normalize(posix.join(posix.dirname(f), m[1])) : m[1]));

test("layers: src/core imports nothing from src/parity", () => {
  const bad = files("src/core").flatMap(f => imports(f).filter(i => i.startsWith("src/parity/")).map(i => `${f} → ${i}`));
  assert.deepEqual(bad, []);
});

test("layers: only src/deps.js reaches a package, and by path", () => {
  const browser = [...files("src"), ...files("app").filter(f => !f.startsWith("app/set/"))]; // the set page has its own map for now
  const bad = browser.flatMap(f => imports(f).filter(i => !/^(src|app)\/|\s/.test(i)).map(i => `${f} → ${i}`));
  assert.deepEqual(bad, ["src/deps.js → node_modules/hyparquet/src/index.js", "src/deps.js → node_modules/fzstd/esm/index.mjs"]);
});

test("layers: the kernel chain imports only itself", () => {
  const chain = [...files("src/core/ld"), "src/core/haps.js"];
  const bad = chain.flatMap(f => imports(f).filter(i => !chain.includes(i)).map(i => `${f} → ${i}`));
  assert.deepEqual(bad, []);
});
