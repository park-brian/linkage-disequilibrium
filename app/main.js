// The page: a form per module (forms.js), the results drawn (render.js), and routes in the hash. It computes nothing and
// reads no data: the engine does, in a worker of its own (engine.js), so the page answers while a module runs.
import { MODULES, buildForm } from "./forms.js";
import { $, show, notice } from "./render.js";
import { caller } from "./workers/call.js";

// the worker's URL carries the page's ?data=, which is where site.js looks for it
const engine = caller(new Worker(new URL(`./engine.js${location.search}`, import.meta.url), { type: "module" }));
const status = msg => { $("#status").textContent = msg; };

// routes: #<Module> or #<Module>?<field>=<value>&…[&run=1] (forms.js toQuery); a module link opens a fresh form. Each link
// is a history entry; a run rewrites its own entry with its inputs
const nav = $("#modules");
for (const name of Object.keys(MODULES)) nav.append(Object.assign(document.createElement("a"), { href: `#${name}`, textContent: name }));
function route() {
  const [head, q = ""] = location.hash.slice(1).split("?"), name = MODULES[head] ? head : "LDmatrix";
  if (!MODULES[head]) history.replaceState(null, "", `${location.search}#${name}`);
  for (const x of nav.children) if (x.textContent === name) x.setAttribute("aria-current", "page"); else x.removeAttribute("aria-current");
  buildForm(name, { engine, status, query: new URLSearchParams(q) });
  show([]);
}
window.addEventListener("hashchange", route);
status("loading core…");
route();
engine(["open"]).then(({ backend, ms }) => { // a linked run may have started meanwhile: its status stays
  if ($("#status").textContent === "loading core…") status(`ready (${backend} kernel, ${ms} ms)`);
}, err => { console.error(err); status("failed to load the release"); show([notice(err.message, true)]); });
